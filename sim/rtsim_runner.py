"""Batch RTSim runner and statistics parser for GDP-RTM evaluation."""

import argparse
import itertools
import json
import re
import subprocess
import sys
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from algorithms.AFD import afd_chen, afd_ofu, afd_sr
from algorithms.common import parse_file, shift_cost
from algorithms.DMA import dma_chen, dma_ofu, dma_sr
from algorithms.GA import DEFAULT_GENERATIONS as GA_DEFAULT_GENERATIONS
from algorithms.GA import DEFAULT_SEED as GA_DEFAULT_SEED
from algorithms.GA import ga
from algorithms.RW import DEFAULT_ITERATIONS as RW_DEFAULT_ITERATIONS
from algorithms.RW import DEFAULT_SEED as RW_DEFAULT_SEED
from algorithms.RW import rw
from sim.nvt_trace import write_nvt_trace


PROJECT_DIR = Path(__file__).resolve().parent.parent
DEFAULT_RTSIM_BIN = PROJECT_DIR / "RTSim" / "nvmain.fast"
DEFAULT_TRACE_DIR = PROJECT_DIR / "traces"
DEFAULT_RESULTS_DIR = PROJECT_DIR / "results"
DEFAULT_WORD_SIZE = 32

# Table I iso-capacity 4 KiB RTM presets: num_dbcs -> (config_path, num_domains)
CONFIG_PRESETS: dict[int, tuple[Path, int]] = {
    2: (PROJECT_DIR / "configs" / "2dbcs.config", 512),
    4: (PROJECT_DIR / "configs" / "4dbcs.config", 256),
    8: (PROJECT_DIR / "configs" / "8dbcs.config", 128),
    16: (PROJECT_DIR / "configs" / "16dbcs.config", 64),
}

ALL_METHODS = (
    "AFD-OFU",
    "AFD-Chen",
    "AFD-SR",
    "DMA-OFU",
    "DMA-Chen",
    "DMA-SR",
    "GA",
    "RW",
)
FAST_METHODS = ("AFD-OFU", "AFD-Chen", "AFD-SR", "DMA-OFU", "DMA-Chen", "DMA-SR")

_FLOAT_PATTERN = r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)"

_STAT_PATTERNS: dict[str, tuple[re.Pattern[str], type]] = {
    "totalnumShifts": (re.compile(r"subarray0\.totalnumShifts\s+(\d+)"), int),
    "reads": (re.compile(r"subarray0\.reads\s+(\d+)"), int),
    "writes": (re.compile(r"subarray0\.writes\s+(\d+)"), int),
    "shiftReqs": (re.compile(r"subarray0\.shiftReqs\s+(\d+)"), int),
    "averageLatency": (re.compile(r"\.RTM\.averageLatency\s+" + _FLOAT_PATTERN), float),
    "averageTotalLatency": (
        re.compile(r"\.RTM\.averageTotalLatency\s+" + _FLOAT_PATTERN),
        float,
    ),
    "shiftEnergy": (
        re.compile(r"subarray0\.shiftEnergy\s+" + _FLOAT_PATTERN + r"nJ"),
        float,
    ),
    "activeEnergy": (
        re.compile(r"subarray0\.activeEnergy\s+" + _FLOAT_PATTERN + r"nJ"),
        float,
    ),
    "burstEnergy": (
        re.compile(r"subarray0\.burstEnergy\s+" + _FLOAT_PATTERN + r"nJ"),
        float,
    ),
    "subArrayEnergy": (
        re.compile(r"subarray0\.subArrayEnergy\s+" + _FLOAT_PATTERN + r"nJ"),
        float,
    ),
    "backgroundEnergy": (
        re.compile(r"rank0\.backgroundEnergy\s+" + _FLOAT_PATTERN + r"nJ"),
        float,
    ),
    "backgroundPower": (
        re.compile(r"rank0\.backgroundPower\s+" + _FLOAT_PATTERN + r"W"),
        float,
    ),
    "totalEnergy": (
        re.compile(r"rank0\.totalEnergy\s+" + _FLOAT_PATTERN + r"nJ"),
        float,
    ),
    "totalPower": (
        re.compile(r"rank0\.totalPower\s+" + _FLOAT_PATTERN + r"W"),
        float,
    ),
}

_REQUIRED_STATS = (
    "totalnumShifts",
    "averageLatency",
    "shiftEnergy",
    "backgroundEnergy",
    "totalEnergy",
)


def parse_rtsim_output(
    output: str,
    *,
    word_size: int = DEFAULT_WORD_SIZE,
) -> dict[str, float | int]:
    """Parse key shift, latency, and energy metrics from RTSim stdout/stderr."""
    if type(word_size) is not int or word_size <= 0:
        raise ValueError("word_size must be a positive integer")

    stats: dict[str, float | int] = {}
    for key, (pattern, caster) in _STAT_PATTERNS.items():
        match = pattern.search(output)
        if match is not None:
            stats[key] = caster(match.group(1))

    missing = [key for key in _REQUIRED_STATS if key not in stats]
    if missing:
        raise ValueError(f"Missing required RTSim stats: {', '.join(missing)}")

    total_bit_shifts = int(stats["totalnumShifts"])
    stats["wordShifts"] = (
        total_bit_shifts // word_size
        if total_bit_shifts % word_size == 0
        else total_bit_shifts / word_size
    )
    if "activeEnergy" in stats and "burstEnergy" in stats:
        stats["rwEnergy"] = float(stats["activeEnergy"]) + float(stats["burstEnergy"])
    return stats


def run_rtsim(
    config_path: str | Path,
    trace_path: str | Path,
    *,
    rtsim_bin: str | Path = DEFAULT_RTSIM_BIN,
    cycles: int = 0,
    word_size: int = DEFAULT_WORD_SIZE,
    timeout: int = 120,
) -> dict[str, float | int]:
    """Invoke RTSim on one trace file and return parsed metrics."""
    cmd = [str(rtsim_bin), str(config_path), str(trace_path), str(cycles)]
    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=True,
    )
    return parse_rtsim_output(proc.stdout + proc.stderr, word_size=word_size)


def make_method_map(
    *,
    ga_generations: int = GA_DEFAULT_GENERATIONS,
    ga_seed: int = GA_DEFAULT_SEED,
    rw_iterations: int = RW_DEFAULT_ITERATIONS,
    rw_seed: int = RW_DEFAULT_SEED,
) -> dict[str, Callable]:
    return {
        "AFD-OFU": afd_ofu,
        "AFD-Chen": afd_chen,
        "AFD-SR": afd_sr,
        "DMA-OFU": dma_ofu,
        "DMA-Chen": dma_chen,
        "DMA-SR": dma_sr,
        "GA": partial(ga, generations=ga_generations, seed=ga_seed),
        "RW": partial(rw, iterations=rw_iterations, seed=rw_seed),
    }


def resolve_seq_files(inputs: Sequence[str | Path]) -> list[Path]:
    """Expand file paths and directories into a sorted list of .seq files."""
    resolved: list[Path] = []
    for item in inputs:
        path = Path(item)
        if path.is_dir():
            resolved.extend(sorted(path.glob("*.seq")))
        elif path.is_file():
            resolved.append(path)
        else:
            raise FileNotFoundError(f"Sequence path not found: {path}")
    if not resolved:
        raise ValueError("No .seq files found in provided inputs")
    return resolved


def _safe_filename(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_") or "instance"


def _evaluate_one(
    *,
    benchmark: str,
    instance_name: str,
    variables: list[str],
    seq: list[int],
    num_dbcs: int,
    num_domains: int,
    config_path: Path,
    method_name: str,
    method_fn: Callable,
    trace_dir: Path,
    rtsim_bin: Path,
    op: str,
    cycle_step: int,
    keep_traces: bool,
) -> dict:
    try:
        dbcs = method_fn(seq, variables, num_dbcs, num_domains)
    except ValueError as err:
        return {
            "benchmark": benchmark,
            "instance": instance_name,
            "num_dbcs": num_dbcs,
            "method": method_name,
            "status": "infeasible",
            "error": str(err),
        }

    py_shifts = sum(shift_cost(dbcs, seq))
    trace_path = (
        trace_dir
        / benchmark
        / f"{num_dbcs}dbcs"
        / method_name
        / f"{_safe_filename(instance_name)}.nvt"
    )
    write_nvt_trace(
        trace_path,
        dbcs,
        seq,
        num_domains=num_domains,
        op=op,
        cycle_step=cycle_step,
    )
    try:
        stats = run_rtsim(config_path, trace_path, rtsim_bin=rtsim_bin)
    finally:
        if not keep_traces and trace_path.exists():
            trace_path.unlink()

    return {
        "benchmark": benchmark,
        "instance": instance_name,
        "num_dbcs": num_dbcs,
        "method": method_name,
        "status": "ok",
        "num_vars": len(variables),
        "seq_len": len(seq),
        "python_shifts": py_shifts,
        "trace_path": str(trace_path) if keep_traces else None,
        "rtsim": stats,
    }


def summarize_records(records: list[dict]) -> dict[str, dict[str, dict[str, float | int]]]:
    """Aggregate per-instance records by (num_dbcs, method)."""
    grouped: dict[int, dict[str, list[dict]]] = {}
    for rec in records:
        if rec.get("status") != "ok":
            continue
        grouped.setdefault(rec["num_dbcs"], {}).setdefault(rec["method"], []).append(rec)

    summary: dict[str, dict[str, dict[str, float | int]]] = {}
    for num_dbcs in sorted(grouped):
        dbc_key = f"{num_dbcs}dbcs"
        summary[dbc_key] = {}
        for method, items in grouped[num_dbcs].items():
            count = len(items)
            total_py_shifts = sum(x["python_shifts"] for x in items)
            total_word_shifts = sum(x["rtsim"]["wordShifts"] for x in items)
            total_shift_energy = sum(x["rtsim"]["shiftEnergy"] for x in items)
            total_bg_energy = sum(x["rtsim"]["backgroundEnergy"] for x in items)
            total_rw_energy = sum(x["rtsim"].get("rwEnergy", 0.0) for x in items)
            total_energy = sum(x["rtsim"]["totalEnergy"] for x in items)
            mean_latency = sum(x["rtsim"]["averageLatency"] for x in items) / count
            summary[dbc_key][method] = {
                "instances": count,
                "python_shifts": total_py_shifts,
                "wordShifts": total_word_shifts,
                "meanAverageLatency": mean_latency,
                "shiftEnergy_nJ": total_shift_energy,
                "rwEnergy_nJ": total_rw_energy,
                "backgroundEnergy_nJ": total_bg_energy,
                "totalEnergy_nJ": total_energy,
            }
    return summary


def run_batch(
    seq_inputs: Sequence[str | Path],
    *,
    dbc_counts: Sequence[int] = (2,),
    methods: Sequence[str] = FAST_METHODS,
    trace_dir: str | Path = DEFAULT_TRACE_DIR,
    rtsim_bin: str | Path = DEFAULT_RTSIM_BIN,
    op: str = "R",
    cycle_step: int = 50,
    max_instances: int | None = None,
    keep_traces: bool = True,
    workers: int = 1,
    ga_generations: int = GA_DEFAULT_GENERATIONS,
    ga_seed: int = GA_DEFAULT_SEED,
    rw_iterations: int = RW_DEFAULT_ITERATIONS,
    rw_seed: int = RW_DEFAULT_SEED,
) -> dict:
    """Run placement + .nvt generation + RTSim across .seq files and configs."""
    seq_files = resolve_seq_files(seq_inputs)
    method_map = make_method_map(
        ga_generations=ga_generations,
        ga_seed=ga_seed,
        rw_iterations=rw_iterations,
        rw_seed=rw_seed,
    )
    for m in methods:
        if m not in method_map:
            raise ValueError(f"Unknown method {m!r}; choose from {ALL_METHODS}")
    for q in dbc_counts:
        if q not in CONFIG_PRESETS:
            raise ValueError(f"Unsupported DBC count {q}; choose from {sorted(CONFIG_PRESETS)}")

    trace_root = Path(trace_dir)
    rtsim_path = Path(rtsim_bin)
    tasks: list[dict] = []
    skipped = {"empty_seq": 0, "exceeds_capacity": 0}

    for seq_file in seq_files:
        benchmark = seq_file.stem
        parsed = parse_file(str(seq_file))
        seen_valid = 0
        for instance_name, data in parsed.items():
            variables = data["vars"]
            seq = list(itertools.chain.from_iterable(data["seqs"]))
            if not seq:
                skipped["empty_seq"] += 1
                continue
            max_cap = max(q * CONFIG_PRESETS[q][1] for q in dbc_counts)
            if len(variables) > max_cap:
                skipped["exceeds_capacity"] += 1
                continue
            if max_instances is not None and seen_valid >= max_instances:
                break
            seen_valid += 1

            for q in dbc_counts:
                config_path, num_domains = CONFIG_PRESETS[q]
                if len(variables) > q * num_domains:
                    continue
                for method_name in methods:
                    tasks.append(
                        {
                            "benchmark": benchmark,
                            "instance_name": instance_name,
                            "variables": variables,
                            "seq": seq,
                            "num_dbcs": q,
                            "num_domains": num_domains,
                            "config_path": config_path,
                            "method_name": method_name,
                            "method_fn": method_map[method_name],
                            "trace_dir": trace_root,
                            "rtsim_bin": rtsim_path,
                            "op": op,
                            "cycle_step": cycle_step,
                            "keep_traces": keep_traces,
                        }
                    )

    if workers > 1:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            records = list(pool.map(lambda kw: _evaluate_one(**kw), tasks))
    else:
        records = [_evaluate_one(**kw) for kw in tasks]

    return {
        "seq_files": [str(p) for p in seq_files],
        "dbc_counts": list(dbc_counts),
        "methods": list(methods),
        "skipped": skipped,
        "summary": summarize_records(records),
        "records": records,
    }


def _print_summary(result: dict) -> None:
    print(f"Skipped: {result['skipped']}")
    for dbc_key, methods_summary in result["summary"].items():
        print(f"\n=== {dbc_key} ===")
        baseline = methods_summary.get("AFD-OFU")
        header = (
            f"{'Method':<10} {'Inst':>4} {'PyShifts':>10} {'RTShifts':>10} "
            f"{'AvgLat':>8} {'ShiftE(nJ)':>11} {'LeakE(nJ)':>11} {'TotE(nJ)':>11}"
        )
        if baseline:
            header += f" {'Shift/AFD':>10} {'TotE/AFD':>10}"
        print(header)
        for method, s in methods_summary.items():
            line = (
                f"{method:<10} {s['instances']:>4d} {s['python_shifts']:>10d} "
                f"{s['wordShifts']:>10.0f} {s['meanAverageLatency']:>8.2f} "
                f"{s['shiftEnergy_nJ']:>11.3f} {s['backgroundEnergy_nJ']:>11.3f} "
                f"{s['totalEnergy_nJ']:>11.3f}"
            )
            if baseline:
                s_ratio = (
                    s["wordShifts"] / baseline["wordShifts"]
                    if baseline["wordShifts"]
                    else 0.0
                )
                e_ratio = (
                    s["totalEnergy_nJ"] / baseline["totalEnergy_nJ"]
                    if baseline["totalEnergy_nJ"]
                    else 0.0
                )
                line += f" {s_ratio:>10.3f} {e_ratio:>10.3f}"
            print(line)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run placement heuristics + RTSim on one or more .seq files or directories"
    )
    parser.add_argument(
        "seq_inputs",
        nargs="+",
        help="Path(s) to .seq file(s) or a directory containing .seq files",
    )
    parser.add_argument(
        "--dbcs",
        type=int,
        nargs="+",
        default=[2],
        choices=sorted(CONFIG_PRESETS),
        help="DBC counts from GDP-RTM Table I (default: 2)",
    )
    parser.add_argument(
        "--methods",
        nargs="+",
        default=list(FAST_METHODS),
        choices=ALL_METHODS,
        help="Placement methods to evaluate (default: AFD-OFU DMA-OFU DMA-Chen DMA-SR)",
    )
    parser.add_argument(
        "--trace-dir",
        default=str(DEFAULT_TRACE_DIR),
        help="Directory for generated .nvt traces (gitignored)",
    )
    parser.add_argument(
        "--output-json",
        default=None,
        help="Optional path to save full JSON results (e.g. results/mp3.json)",
    )
    parser.add_argument("--op", default="R", choices=("R", "W"))
    parser.add_argument("--cycle-step", type=int, default=50)
    parser.add_argument("--max-instances", type=int, default=None)
    parser.add_argument("--no-keep-traces", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--ga-seed", type=int, default=GA_DEFAULT_SEED)
    parser.add_argument("--ga-generations", type=int, default=GA_DEFAULT_GENERATIONS)
    parser.add_argument("--rw-seed", type=int, default=RW_DEFAULT_SEED)
    parser.add_argument("--rw-iterations", type=int, default=RW_DEFAULT_ITERATIONS)
    args = parser.parse_args()

    result = run_batch(
        args.seq_inputs,
        dbc_counts=args.dbcs,
        methods=args.methods,
        trace_dir=args.trace_dir,
        op=args.op,
        cycle_step=args.cycle_step,
        max_instances=args.max_instances,
        keep_traces=not args.no_keep_traces,
        workers=args.workers,
        ga_generations=args.ga_generations,
        ga_seed=args.ga_seed,
        rw_iterations=args.rw_iterations,
        rw_seed=args.rw_seed,
    )
    _print_summary(result)

    if args.output_json:
        out_path = Path(args.output_json)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        print(f"\nSaved results to {out_path}")


if __name__ == "__main__":
    main()
