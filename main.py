import argparse
import itertools
from pathlib import Path

from algorithms.common import parse_file, shift_cost
from algorithms.DMA import dma
from algorithms.GA import DEFAULT_GENERATIONS as GA_DEFAULT_GENERATIONS
from algorithms.GA import DEFAULT_SEED as GA_DEFAULT_SEED
from algorithms.RW import DEFAULT_ITERATIONS, DEFAULT_SEED
from sim.nvt_trace import write_nvt_trace
from sim.rtsim_runner import (
    ALL_METHODS,
    CONFIG_PRESETS,
    DEFAULT_TRACE_DIR,
    make_method_map,
    run_rtsim,
)


def algo1(seq: list, variables: list, num_dbcs: int, num_domains: int):
    """Compatibility entry point for DMA distribution, without OFU ordering."""
    dbcs, _ = dma(seq, variables, num_dbcs, num_domains)
    return dbcs


def main():
    parser = argparse.ArgumentParser(description="Compare placements on a .seq file")
    parser.add_argument(
        "--seq",
        default="./seq/example.seq",
        help="Path to input .seq file (default: ./seq/example.seq)",
    )
    parser.add_argument(
        "--dbcs",
        type=int,
        default=2,
        help="Number of DBCs (default: 2)",
    )
    parser.add_argument(
        "--domains",
        type=int,
        default=None,
        help="Number of domains per DBC (default: Table I match for 2/4/8/16 DBCs, else 512)",
    )
    parser.add_argument(
        "--methods",
        nargs="+",
        default=list(ALL_METHODS),
        choices=ALL_METHODS,
        help="Placement methods to run (default: all)",
    )
    parser.add_argument("--max-instances", type=int, default=None)
    parser.add_argument("--rw-seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--rw-iterations", type=int, default=DEFAULT_ITERATIONS)
    parser.add_argument("--ga-seed", type=int, default=GA_DEFAULT_SEED)
    parser.add_argument("--ga-generations", type=int, default=GA_DEFAULT_GENERATIONS)
    parser.add_argument(
        "--rtsim",
        action="store_true",
        help="Also emit .nvt traces under --trace-dir and run RTSim",
    )
    parser.add_argument("--trace-dir", default=str(DEFAULT_TRACE_DIR))
    parser.add_argument("--cycle-step", type=int, default=50)
    args = parser.parse_args()

    if args.dbcs <= 0:
        parser.error("--dbcs must be positive")
    if args.domains is None:
        num_domains = CONFIG_PRESETS[args.dbcs][1] if args.dbcs in CONFIG_PRESETS else 512
    else:
        if args.domains <= 0:
            parser.error("--domains must be positive")
        num_domains = args.domains
    if args.rw_iterations <= 0:
        parser.error("--rw-iterations must be positive")
    if args.ga_generations <= 0:
        parser.error("--ga-generations must be positive")
    if args.rtsim and args.dbcs not in CONFIG_PRESETS:
        parser.error(f"--rtsim requires --dbcs in {sorted(CONFIG_PRESETS)}")

    method_map = make_method_map(
        ga_generations=args.ga_generations,
        ga_seed=args.ga_seed,
        rw_iterations=args.rw_iterations,
        rw_seed=args.rw_seed,
    )
    seq_path = Path(args.seq)
    parsed = parse_file(str(seq_path))

    shown = 0
    for instance in parsed:
        variables = parsed[instance]["vars"]
        seqs = parsed[instance]["seqs"]
        seq = list(itertools.chain.from_iterable(seqs))
        if not seq:
            continue
        if len(variables) > args.dbcs * num_domains:
            print(
                f"instance: {instance} (skipped: {len(variables)} vars > "
                f"{args.dbcs * num_domains} domains)"
            )
            continue
        if args.max_instances is not None and shown >= args.max_instances:
            break
        shown += 1

        print(f"instance: {instance}")
        print(f"    {len(variables)} vars: {variables}")
        print(f"    {len(seqs)} seqs:")
        for s in seqs:
            print(f"{8 * ' '}{s}")

        print(f"GA seed: {args.ga_seed}, generations: {args.ga_generations}")
        print(f"RW seed: {args.rw_seed}, evaluations: {args.rw_iterations}")
        for name in args.methods:
            method = method_map[name]
            try:
                dbcs = method(seq, variables, args.dbcs, num_domains)
            except ValueError as err:
                print(f"{name}: skipped ({err})")
                continue
            shifts = shift_cost(dbcs, seq)
            print(f"{name} DBCs: {[[variables[v] for v in dbc] for dbc in dbcs]}")
            print(f"{name} shift cost: {shifts} (total {sum(shifts)})")
            if args.rtsim:
                config_path, _ = CONFIG_PRESETS[args.dbcs]
                trace_path = (
                    Path(args.trace_dir)
                    / seq_path.stem
                    / f"{args.dbcs}dbcs"
                    / name
                    / f"{instance}.nvt"
                )
                write_nvt_trace(
                    trace_path,
                    dbcs,
                    seq,
                    num_domains=num_domains,
                    cycle_step=args.cycle_step,
                )
                stats = run_rtsim(config_path, trace_path)
                print(
                    f"{name} RTSim: wordShifts={stats['wordShifts']}, "
                    f"avgLat={stats['averageLatency']:.2f}, "
                    f"shiftE={stats['shiftEnergy']:.4f}nJ, "
                    f"leakE={stats['backgroundEnergy']:.4f}nJ, "
                    f"totalE={stats['totalEnergy']:.4f}nJ"
                )


if __name__ == "__main__":
    main()
