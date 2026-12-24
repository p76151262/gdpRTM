"""Evaluate all 7 Fig. 4 algorithms normalized to GA=1.0 and render Fig. 4 SVG/PNG."""

import argparse
import csv
import itertools
import json
import math
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from html import escape
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from algorithms.common import parse_file, shift_cost
from algorithms.GA import DEFAULT_GENERATIONS as GA_DEFAULT_GENERATIONS
from algorithms.GA import DEFAULT_SEED as GA_DEFAULT_SEED
from algorithms.RW import DEFAULT_ITERATIONS as RW_DEFAULT_ITERATIONS
from algorithms.RW import DEFAULT_SEED as RW_DEFAULT_SEED
from sim.rtsim_runner import CONFIG_PRESETS, make_method_map, resolve_seq_files


FIG4_ALGORITHMS = (
    ("AFD-Chen", "AFD", "Chen"),
    ("AFD-OFU", "AFD", "OFU"),
    ("AFD-SR", "AFD", "SR"),
    ("DMA-Chen", "DMA", "Chen"),
    ("DMA-OFU", "DMA", "OFU"),
    ("DMA-SR", "DMA", "SR"),
    ("RW", "RW", "RW"),
)
FIG4_ALGO_META = {name: (inter, intra) for name, inter, intra in FIG4_ALGORITHMS}

# Exact colors from per_benchmark.tex (ggplot2 default palette).
INTRA_COLORS = {
    "Chen": "rgb(248,118,109)",
    "OFU": "rgb(124,174,0)",
    "SR": "rgb(0,191,196)",
    "RW": "rgb(199,124,255)",
}

# Marker radii scaled by DBC count, matching per_benchmark.tex proportions.
DBC_RADII = {2: 3.0, 4: 4.0, 8: 5.2, 16: 6.6}

# Filename stem -> canonical benchmark name used in paper_fig4.csv / per_benchmark.tex.
BENCHMARK_ALIASES = {
    "dct_unrolled": "dct",
}


def canonical_benchmark_name(stem: str) -> str:
    return BENCHMARK_ALIASES.get(stem, stem)


def load_paper_benchmarks(paper_csv: str | Path) -> set[str]:
    with Path(paper_csv).open(encoding="utf-8") as f:
        return {r["benchmark"] for r in csv.DictReader(f)}


def _eval_instance_task(task: tuple) -> dict:
    (
        benchmark,
        instance_name,
        variables,
        seq,
        num_dbcs,
        num_domains,
        algos,
        ga_generations,
        ga_seed,
        rw_iterations,
        rw_seed,
        initial_port,
    ) = task
    method_map = make_method_map(
        ga_generations=ga_generations,
        ga_seed=ga_seed,
        rw_iterations=rw_iterations,
        rw_seed=rw_seed,
    )
    ga_layout = method_map["GA"](
        seq, variables, num_dbcs, num_domains, initial_port=initial_port
    )
    ga_cost = sum(shift_cost(ga_layout, seq, initial_port=initial_port))

    costs: dict[str, int | None] = {"GA": ga_cost}
    for name in algos:
        try:
            if name == "RW":
                layout = method_map[name](
                    seq, variables, num_dbcs, num_domains, initial_port=initial_port
                )
            else:
                layout = method_map[name](seq, variables, num_dbcs, num_domains)
            costs[name] = sum(shift_cost(layout, seq, initial_port=initial_port))
        except ValueError:
            costs[name] = None

    return {
        "benchmark": benchmark,
        "instance": instance_name,
        "dbcs": num_dbcs,
        "num_vars": len(variables),
        "seq_len": len(seq),
        "costs": costs,
    }


def aggregate_fig4_rows(
    instance_records: Sequence[dict],
    *,
    agg: str = "arith",
) -> list[dict]:
    """Aggregate per-instance shift costs into normalized Fig. 4 rows (GA = 1.0)."""
    if agg not in ("arith", "geom", "sum"):
        raise ValueError(f"Unsupported agg {agg!r}; expected 'arith', 'geom', or 'sum'")

    grouped: dict[tuple[str, int], list[dict]] = defaultdict(list)
    for rec in instance_records:
        grouped[(rec["benchmark"], rec["dbcs"])].append(rec)

    rows: list[dict] = []
    for benchmark, dbcs in sorted(grouped):
        items = grouped[(benchmark, dbcs)]
        for algo_name, inter_dbc, intra_dbc in FIG4_ALGORITHMS:
            ratios: list[float] = []
            sum_alg = 0
            sum_ga = 0
            for item in items:
                c_ga = item["costs"].get("GA")
                c_alg = item["costs"].get(algo_name)
                if c_ga is None or c_alg is None or c_ga <= 0:
                    continue
                sum_alg += c_alg
                sum_ga += c_ga
                ratios.append(c_alg / c_ga)

            if not ratios and sum_ga == 0:
                continue

            arith_val = sum(ratios) / len(ratios) if ratios else 1.0
            pos_ratios = [r for r in ratios if r > 0]
            geom_val = (
                math.exp(sum(math.log(r) for r in pos_ratios) / len(pos_ratios))
                if pos_ratios
                else 1.0
            )
            sum_val = (sum_alg / sum_ga) if sum_ga > 0 else 1.0
            selected = {"arith": arith_val, "geom": geom_val, "sum": sum_val}[agg]

            rows.append(
                {
                    "benchmark": benchmark,
                    "dbcs": dbcs,
                    "inter_dbc": inter_dbc,
                    "intra_dbc": intra_dbc,
                    "algorithm": algo_name,
                    "normalized_shifts": selected,
                    "norm_arith": arith_val,
                    "norm_geom": geom_val,
                    "norm_sum": sum_val,
                    "instances": len(ratios),
                }
            )
    return rows


def evaluate_fig4(
    seq_inputs: Sequence[str | Path],
    *,
    dbc_counts: Sequence[int] = (2, 4, 8, 16),
    algorithms: Sequence[str] = tuple(name for name, _, _ in FIG4_ALGORITHMS),
    agg: str = "arith",
    strict_capacity: bool = False,
    max_instances: int | None = None,
    workers: int = 1,
    ga_generations: int = GA_DEFAULT_GENERATIONS,
    ga_seed: int = GA_DEFAULT_SEED,
    rw_iterations: int = RW_DEFAULT_ITERATIONS,
    rw_seed: int = RW_DEFAULT_SEED,
    initial_port: int | None = None,
    exclude: Sequence[str] = (),
    include_benchmarks: set[str] | None = None,
    checkpoint_dir: str | Path | None = None,
    verbose: bool = False,
) -> dict:
    """Run GA + Fig. 4 algorithms across benchmarks and return normalized rows."""
    raw_seq_files = resolve_seq_files(seq_inputs)
    exclude_set = set(exclude)
    seq_files: list[Path] = []
    for p in raw_seq_files:
        canon = canonical_benchmark_name(p.stem)
        if p.stem in exclude_set or canon in exclude_set:
            continue
        if include_benchmarks is not None and canon not in include_benchmarks:
            continue
        seq_files.append(p)

    for name in algorithms:
        if name not in FIG4_ALGO_META:
            raise ValueError(f"Unknown Fig. 4 algorithm {name!r}")
    for q in dbc_counts:
        if q not in CONFIG_PRESETS:
            raise ValueError(f"Unsupported DBC count {q}; choose from {sorted(CONFIG_PRESETS)}")

    run_config = {
        "dbc_counts": list(dbc_counts),
        "algorithms": list(algorithms),
        "strict_capacity": strict_capacity,
        "max_instances": max_instances,
        "ga_generations": ga_generations,
        "ga_seed": ga_seed,
        "rw_iterations": rw_iterations,
        "rw_seed": rw_seed,
        "initial_port": initial_port,
    }
    ckpt_root = Path(checkpoint_dir) if checkpoint_dir is not None else None
    if ckpt_root is not None:
        ckpt_root.mkdir(parents=True, exist_ok=True)

    instance_records: list[dict] = []
    skipped = {"empty_seq": 0, "exceeds_capacity": 0}
    total_benchmarks = len(seq_files)
    t_all = time.monotonic()

    pool = ProcessPoolExecutor(max_workers=workers) if workers > 1 else None
    try:
        for idx, seq_file in enumerate(seq_files, start=1):
            benchmark = canonical_benchmark_name(seq_file.stem)
            ckpt_path = ckpt_root / f"{benchmark}.json" if ckpt_root is not None else None

            if ckpt_path is not None and ckpt_path.exists():
                try:
                    cached = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    if cached.get("config") == run_config:
                        bench_records = cached["instances"]
                        bench_skipped = cached.get("skipped", {})
                        instance_records.extend(bench_records)
                        for k in skipped:
                            skipped[k] += int(bench_skipped.get(k, 0))
                        if verbose:
                            print(
                                f"[{idx}/{total_benchmarks}] {benchmark}: "
                                f"loaded {len(bench_records)} cached records",
                                flush=True,
                            )
                        continue
                except (OSError, ValueError, KeyError):
                    pass

            t0 = time.monotonic()
            parsed = parse_file(str(seq_file))
            tasks: list[tuple] = []
            bench_skipped = {"empty_seq": 0, "exceeds_capacity": 0}
            seen = 0
            for instance_name, data in parsed.items():
                variables = data["vars"]
                seq = list(itertools.chain.from_iterable(data["seqs"]))
                if not seq:
                    bench_skipped["empty_seq"] += 1
                    continue
                if strict_capacity and len(variables) > max(
                    q * CONFIG_PRESETS[q][1] for q in dbc_counts
                ):
                    bench_skipped["exceeds_capacity"] += 1
                    continue
                if max_instances is not None and seen >= max_instances:
                    break
                seen += 1

                for q in dbc_counts:
                    num_domains = (
                        CONFIG_PRESETS[q][1]
                        if strict_capacity
                        else max(CONFIG_PRESETS[q][1], len(variables))
                    )
                    if len(variables) > q * num_domains:
                        continue
                    tasks.append(
                        (
                            benchmark,
                            instance_name,
                            variables,
                            seq,
                            q,
                            num_domains,
                            tuple(algorithms),
                            ga_generations,
                            ga_seed,
                            rw_iterations,
                            rw_seed,
                            initial_port,
                        )
                    )

            if pool is not None and len(tasks) > 1:
                bench_records = list(pool.map(_eval_instance_task, tasks))
            else:
                bench_records = [_eval_instance_task(t) for t in tasks]

            instance_records.extend(bench_records)
            for k in skipped:
                skipped[k] += bench_skipped[k]

            if ckpt_path is not None:
                tmp_path = ckpt_path.with_suffix(".json.tmp")
                payload = {
                    "benchmark": benchmark,
                    "seq_file": str(seq_file),
                    "config": run_config,
                    "skipped": bench_skipped,
                    "instances": bench_records,
                }
                tmp_path.write_text(json.dumps(payload), encoding="utf-8")
                tmp_path.replace(ckpt_path)

            if verbose:
                dt = time.monotonic() - t0
                elapsed = time.monotonic() - t_all
                print(
                    f"[{idx}/{total_benchmarks}] {benchmark}: "
                    f"{len(bench_records)} tasks in {dt:.1f}s (total {elapsed:.1f}s)",
                    flush=True,
                )
    finally:
        if pool is not None:
            pool.shutdown(wait=True)

    rows = aggregate_fig4_rows(instance_records, agg=agg)
    return {
        "seq_files": [str(p) for p in seq_files],
        "dbc_counts": list(dbc_counts),
        "agg": agg,
        "skipped": skipped,
        "rows": rows,
        "instances": instance_records,
    }


def write_fig4_csv(rows: Sequence[dict], output_csv: str | Path) -> Path:
    path = Path(output_csv)
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "benchmark",
        "dbcs",
        "inter_dbc",
        "intra_dbc",
        "algorithm",
        "normalized_shifts",
        "norm_arith",
        "norm_geom",
        "norm_sum",
        "instances",
    ]
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})
    return path


def compare_with_paper(rows: Sequence[dict], paper_csv: str | Path) -> list[dict]:
    """Match evaluated rows against paper_fig4.csv on (benchmark, dbcs, algorithm)."""
    paper_map: dict[tuple[str, int, str], float] = {}
    with Path(paper_csv).open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            key = (r["benchmark"], int(r["dbcs"]), r["algorithm"])
            paper_map[key] = float(r["normalized_shifts"])

    comparisons: list[dict] = []
    for row in rows:
        key = (row["benchmark"], int(row["dbcs"]), row["algorithm"])
        if key not in paper_map:
            continue
        paper_val = paper_map[key]
        ours_val = float(row["normalized_shifts"])
        comparisons.append(
            {
                "benchmark": row["benchmark"],
                "dbcs": int(row["dbcs"]),
                "algorithm": row["algorithm"],
                "ours": ours_val,
                "ours_arith": float(row.get("norm_arith", ours_val)),
                "ours_geom": float(row.get("norm_geom", ours_val)),
                "ours_sum": float(row.get("norm_sum", ours_val)),
                "paper": paper_val,
                "ratio_ours_to_paper": ours_val / paper_val if paper_val else 0.0,
            }
        )
    return comparisons


def _marker_svg(inter_dbc: str, cx: float, cy: float, r: float, fill: str) -> str:
    if inter_dbc == "AFD":
        return f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{fill}" fill-opacity="0.88" />'
    if inter_dbc == "DMA":
        # Equilateral-ish upward triangle centered at (cx, cy).
        h = r * 1.15
        w = r * 1.15
        pts = f"{cx:.2f},{cy - h:.2f} {cx + w:.2f},{cy + h * 0.75:.2f} {cx - w:.2f},{cy + h * 0.75:.2f}"
        return f'<polygon points="{pts}" fill="{fill}" fill-opacity="0.88" />'
    # RW: square centered at (cx, cy).
    side = r * 1.65
    return (
        f'<rect x="{cx - side / 2:.2f}" y="{cy - side / 2:.2f}" '
        f'width="{side:.2f}" height="{side:.2f}" fill="{fill}" fill-opacity="0.88" />'
    )


def render_fig4_svg(
    rows: Sequence[dict],
    output_svg: str | Path,
    *,
    zoom_ymax: float = 2.4,
    title: str | None = None,
    convert_png: bool = True,
) -> tuple[Path, Path | None]:
    """Render a two-panel (zoom + full, log Y-axis) Fig. 4 SVG matching per_benchmark.tex."""
    benchmarks = sorted({r["benchmark"] for r in rows})
    if not benchmarks:
        raise ValueError("No rows to plot")

    n_b = len(benchmarks)
    # Scale width cleanly whether plotting 1 benchmark (mp3) or all 31 benchmarks.
    panel_w = max(240.0, min(680.0, n_b * 24.0 + 60.0))
    gap_w = 56.0
    left_margin = 62.0
    legend_w = 155.0
    top_margin = 34.0 if title else 16.0
    panel_h = 280.0
    bottom_margin = 76.0

    total_w = left_margin + panel_w + gap_w + panel_w + legend_w
    total_h = top_margin + panel_h + bottom_margin

    z_x0 = left_margin
    z_x1 = z_x0 + panel_w
    f_x0 = z_x1 + gap_w
    f_x1 = f_x0 + panel_w
    y_top = top_margin
    y_bot = top_margin + panel_h

    zoom_ymin = 0.95
    full_ymin = 0.95
    max_val = max(float(r["normalized_shifts"]) for r in rows)
    full_ymax = max(35.0, max_val * 1.18)

    def map_y(val: float, ymin: float, ymax: float) -> float:
        clamped = max(ymin, val)
        frac = (math.log10(clamped) - math.log10(ymin)) / (
            math.log10(ymax) - math.log10(ymin)
        )
        return y_bot - frac * panel_h

    def map_x(b_idx: int, x0: float, width: float) -> float:
        if n_b == 1:
            return x0 + width / 2.0
        pad = 24.0
        return x0 + pad + b_idx * (width - 2 * pad) / (n_b - 1)

    b_index = {b: i for i, b in enumerate(benchmarks)}

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{total_w:.0f}" height="{total_h:.0f}" '
        f'viewBox="0 0 {total_w:.0f} {total_h:.0f}">',
        '<style>text { font-family: DejaVu Sans, Arial, sans-serif; fill: #222; }</style>',
        f'<rect width="{total_w:.0f}" height="{total_h:.0f}" fill="#ffffff" />',
        '<defs>',
        f'  <clipPath id="clip-zoom"><rect x="{z_x0:.2f}" y="{y_top:.2f}" width="{panel_w:.2f}" height="{panel_h:.2f}" /></clipPath>',
        f'  <clipPath id="clip-full"><rect x="{f_x0:.2f}" y="{y_top:.2f}" width="{panel_w:.2f}" height="{panel_h:.2f}" /></clipPath>',
        '</defs>',
    ]

    if title:
        parts.append(
            f'<text x="{(z_x0 + f_x1) / 2:.1f}" y="22" text-anchor="middle" '
            f'font-size="13" font-weight="bold">{escape(title)}</text>'
        )

    # Gray zoom connector trapezoid between left (zoom) and right (full) panels.
    fy_zoom_top = map_y(zoom_ymax, full_ymin, full_ymax)
    fy_zoom_bot = map_y(zoom_ymin, full_ymin, full_ymax)
    parts.append(
        f'<polygon points="{z_x1:.2f},{y_top:.2f} {f_x0:.2f},{fy_zoom_top:.2f} '
        f'{f_x0:.2f},{fy_zoom_bot:.2f} {z_x1:.2f},{y_bot:.2f}" '
        'fill="#d9d9d9" fill-opacity="0.55" stroke="#555" stroke-width="0.6" />'
    )

    # Panel backgrounds, grids, and ticks.
    for panel_name, x0, x1, ymin, ymax, yticks in (
        ("zoom", z_x0, z_x1, zoom_ymin, zoom_ymax, (1, 1.5, 2)),
        ("full", f_x0, f_x1, full_ymin, full_ymax, (1, 3, 10, 30)),
    ):
        parts.append(
            f'<rect x="{x0:.2f}" y="{y_top:.2f}" width="{panel_w:.2f}" height="{panel_h:.2f}" '
            'fill="#ffffff" stroke="#333" stroke-width="0.9" />'
        )
        # Vertical gridlines & benchmark labels.
        for b in benchmarks:
            bx = map_x(b_index[b], x0, panel_w)
            parts.append(
                f'<line x1="{bx:.2f}" y1="{y_top:.2f}" x2="{bx:.2f}" y2="{y_bot:.2f}" '
                'stroke="#ebebeb" stroke-width="0.8" />'
            )
            parts.append(
                f'<text x="{bx:.2f}" y="{y_bot + 10:.2f}" font-size="9.5" '
                f'text-anchor="end" transform="rotate(-90 {bx:.2f},{y_bot + 10:.2f})">{escape(b)}</text>'
            )
        # Horizontal gridlines & Y ticks.
        for yt in yticks:
            if yt > ymax:
                continue
            yy = map_y(yt, ymin, ymax)
            stroke = "#888" if yt == 1 else "#e5e5e5"
            dash = ' stroke-dasharray="3,2"' if yt == 1 else ""
            parts.append(
                f'<line x1="{x0:.2f}" y1="{yy:.2f}" x2="{x1:.2f}" y2="{yy:.2f}" '
                f'stroke="{stroke}" stroke-width="0.9"{dash} />'
            )
            label = f"{yt:g}"
            parts.append(
                f'<text x="{x0 - 6:.2f}" y="{yy + 3.5:.2f}" font-size="10" text-anchor="end">{label}</text>'
            )

        # Highlight zoom region on full panel.
        if panel_name == "full":
            parts.append(
                f'<line x1="{x0:.2f}" y1="{fy_zoom_top:.2f}" x2="{x1:.2f}" y2="{fy_zoom_top:.2f}" '
                'stroke="#555" stroke-width="0.7" />'
            )

    # Sort rows so smaller markers draw on top of larger markers (matching readability).
    ordered_rows = sorted(rows, key=lambda r: -int(r["dbcs"]))

    # Draw points in both panels.
    parts.append('<g clip-path="url(#clip-zoom)">')
    for r in ordered_rows:
        val = float(r["normalized_shifts"])
        if val > zoom_ymax * 1.08:
            continue
        bx = map_x(b_index[r["benchmark"]], z_x0, panel_w)
        by = map_y(val, zoom_ymin, zoom_ymax)
        rad = DBC_RADII.get(int(r["dbcs"]), 4.0)
        parts.append(
            _marker_svg(r["inter_dbc"], bx, by, rad, INTRA_COLORS[r["intra_dbc"]])
        )
    parts.append("</g>")

    parts.append('<g clip-path="url(#clip-full)">')
    for r in ordered_rows:
        val = float(r["normalized_shifts"])
        bx = map_x(b_index[r["benchmark"]], f_x0, panel_w)
        by = map_y(val, full_ymin, full_ymax)
        rad = DBC_RADII.get(int(r["dbcs"]), 4.0) * 0.72
        parts.append(
            _marker_svg(r["inter_dbc"], bx, by, rad, INTRA_COLORS[r["intra_dbc"]])
        )
    parts.append("</g>")

    # Axis titles.
    parts.append(
        f'<text x="16" y="{(y_top + y_bot) / 2:.1f}" font-size="11.5" text-anchor="middle" '
        f'transform="rotate(-90 16,{(y_top + y_bot) / 2:.1f})">Average Cost (normalized to GA = 1, log)</text>'
    )
    parts.append(
        f'<text x="{(z_x0 + f_x1) / 2:.1f}" y="{total_h - 10:.1f}" font-size="11.5" '
        'text-anchor="middle">Benchmark</text>'
    )

    # Legend (Inter-DBC Dist., Intra-DBC Opt., Number of DBCs).
    lx = f_x1 + 18.0
    ly = y_top + 14.0
    parts.append(f'<text x="{lx:.1f}" y="{ly:.1f}" font-size="10.5" font-weight="bold">Inter-DBC Dist.</text>')
    for idx, (label, shape_key) in enumerate((("AFD", "AFD"), ("DMA", "DMA"), ("RW", "RW"))):
        yy = ly + 18 + idx * 17
        parts.append(_marker_svg(shape_key, lx + 8, yy - 3.5, 4.2, "#333"))
        parts.append(f'<text x="{lx + 22:.1f}" y="{yy:.1f}" font-size="10">{label}</text>')

    ly2 = ly + 82
    parts.append(f'<text x="{lx:.1f}" y="{ly2:.1f}" font-size="10.5" font-weight="bold">Intra-DBC Opt.</text>')
    for idx, intra in enumerate(("Chen", "OFU", "SR", "RW")):
        yy = ly2 + 18 + idx * 17
        parts.append(
            f'<circle cx="{lx + 8:.1f}" cy="{yy - 3.5:.1f}" r="4.2" fill="{INTRA_COLORS[intra]}" />'
        )
        parts.append(f'<text x="{lx + 22:.1f}" y="{yy:.1f}" font-size="10">{intra}</text>')

    ly3 = ly2 + 98
    parts.append(f'<text x="{lx:.1f}" y="{ly3:.1f}" font-size="10.5" font-weight="bold">Number of DBCs</text>')
    for idx, q in enumerate((2, 4, 8, 16)):
        yy = ly3 + 18 + idx * 19
        parts.append(
            f'<circle cx="{lx + 8:.1f}" cy="{yy - 3.5:.1f}" r="{DBC_RADII[q]:.2f}" fill="#333" />'
        )
        parts.append(f'<text x="{lx + 24:.1f}" y="{yy:.1f}" font-size="10">{q}</text>')

    parts.append("</svg>")

    svg_path = Path(output_svg)
    svg_path.parent.mkdir(parents=True, exist_ok=True)
    svg_path.write_text("\n".join(parts) + "\n", encoding="utf-8")

    png_path: Path | None = None
    if convert_png and shutil.which("rsvg-convert"):
        png_path = svg_path.with_suffix(".png")
        subprocess.run(
            ["rsvg-convert", "-z", "2", "-o", str(png_path), str(svg_path)],
            check=True,
        )
    return svg_path, png_path


def _print_comparison(comparisons: Sequence[dict]) -> None:
    print(
        f"\n{'Bench':<10} {'DBCs':>4} {'Algorithm':<10} {'Ours(arith)':>11} "
        f"{'Ours(geom)':>10} {'Ours(sum)':>10} {'Paper':>8} {'Ours/Paper':>10}"
    )
    for c in comparisons:
        print(
            f"{c['benchmark']:<10} {c['dbcs']:>4d} {c['algorithm']:<10} "
            f"{c['ours_arith']:>11.3f} {c['ours_geom']:>10.3f} "
            f"{c['ours_sum']:>10.3f} {c['paper']:>8.3f} {c['ratio_ours_to_paper']:>10.3f}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Evaluate Fig. 4 algorithms (normalized to GA=1) and render Fig. 4 plot"
    )
    parser.add_argument("seq_inputs", nargs="+", help=".seq file(s) or directory")
    parser.add_argument(
        "--dbcs",
        type=int,
        nargs="+",
        default=[2, 4, 8, 16],
        choices=sorted(CONFIG_PRESETS),
    )
    parser.add_argument(
        "--agg",
        default="arith",
        choices=("arith", "geom", "sum"),
        help="Aggregation across instances per benchmark (default: arith)",
    )
    parser.add_argument(
        "--strict-capacity",
        action="store_true",
        help="Skip instances whose variable count exceeds Table I 1024-domain capacity",
    )
    parser.add_argument("--max-instances", type=int, default=None)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--ga-generations", type=int, default=GA_DEFAULT_GENERATIONS)
    parser.add_argument("--ga-seed", type=int, default=GA_DEFAULT_SEED)
    parser.add_argument("--rw-iterations", type=int, default=RW_DEFAULT_ITERATIONS)
    parser.add_argument("--rw-seed", type=int, default=RW_DEFAULT_SEED)
    parser.add_argument(
        "--initial-port",
        type=int,
        default=None,
        help="Initial port offset per DBC (default: None = free first alignment; 0 = RTSim domain 0)",
    )
    parser.add_argument("--paper-csv", default=None, help="Optional paper_fig4.csv for comparison")
    parser.add_argument(
        "--paper-only",
        action="store_true",
        help="Only evaluate benchmarks present in --paper-csv",
    )
    parser.add_argument(
        "--exclude",
        nargs="*",
        default=[],
        help="Benchmark stems/names to exclude (e.g. offsetstone random)",
    )
    parser.add_argument(
        "--checkpoint-dir",
        default=None,
        help="Directory to save/resume per-benchmark raw shift results",
    )
    parser.add_argument("--quiet", action="store_true", help="Suppress per-benchmark progress logs")
    parser.add_argument("--output-csv", default="results/fig4.csv")
    parser.add_argument("--output-json", default=None)
    parser.add_argument("--output-svg", default="results/fig4.svg")
    args = parser.parse_args()

    include_benchmarks = None
    if args.paper_only:
        if not args.paper_csv:
            parser.error("--paper-only requires --paper-csv")
        include_benchmarks = load_paper_benchmarks(args.paper_csv)

    result = evaluate_fig4(
        args.seq_inputs,
        dbc_counts=args.dbcs,
        agg=args.agg,
        strict_capacity=args.strict_capacity,
        max_instances=args.max_instances,
        workers=args.workers,
        ga_generations=args.ga_generations,
        ga_seed=args.ga_seed,
        rw_iterations=args.rw_iterations,
        rw_seed=args.rw_seed,
        initial_port=args.initial_port,
        exclude=args.exclude,
        include_benchmarks=include_benchmarks,
        checkpoint_dir=args.checkpoint_dir,
        verbose=not args.quiet,
    )
    rows = result["rows"]
    print(f"Evaluated {len(result['instances'])} instance-configs; skipped={result['skipped']}")

    csv_path = write_fig4_csv(rows, args.output_csv)
    svg_path, png_path = render_fig4_svg(
        rows, args.output_svg, title=f"GDP-RTM Fig. 4 Replication (agg={args.agg})"
    )
    print(f"Wrote CSV: {csv_path}")
    print(f"Wrote SVG: {svg_path}" + (f" and PNG: {png_path}" if png_path else ""))

    if args.output_json:
        out_json = Path(args.output_json)
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    if args.paper_csv:
        comparisons = compare_with_paper(rows, args.paper_csv)
        _print_comparison(comparisons)


if __name__ == "__main__":
    main()
