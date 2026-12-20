import argparse
import itertools
from functools import partial

from common import parse_file, shift_cost
from AFD_OFU import afd_ofu
from DMA_Chen import dma_chen
from DMA_OFU import dma, dma_ofu
from DMA_SR import dma_sr
from RW import DEFAULT_ITERATIONS, DEFAULT_SEED, rw


def algo1(seq: list, variables: list, num_dbcs: int, num_domains: int):
    """Compatibility entry point for DMA distribution, without OFU ordering."""
    dbcs, _ = dma(seq, variables, num_dbcs, num_domains)
    return dbcs


def main():
    parser = argparse.ArgumentParser(description="Compare placements on example.seq")
    parser.add_argument("--rw-seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--rw-iterations", type=int, default=DEFAULT_ITERATIONS)
    args = parser.parse_args()
    if args.rw_iterations <= 0:
        parser.error("--rw-iterations must be positive")
    search = partial(rw, iterations=args.rw_iterations, seed=args.rw_seed)
    parsed = parse_file("./seq/example.seq")

    for instance in parsed:
        print(f"instance: {instance}")
        variables = parsed[instance]["vars"]
        seqs = parsed[instance]["seqs"]
        print(f"    {len(variables)} vars: {variables}")
        print(f"    {len(seqs)} seqs:")
        for seq in seqs:
            print(f"{8 * ' '}{seq}")

        seq = list(itertools.chain.from_iterable(seqs))

        print(f"RW seed: {args.rw_seed}, evaluations: {args.rw_iterations}")
        for name, method in (
            ("AFD-OFU", afd_ofu),
            ("DMA-OFU", dma_ofu),
            ("DMA-Chen", dma_chen),
            ("DMA-SR", dma_sr),
            ("RW", search),
        ):
            dbcs = method(seq, variables, 2, 512)
            shifts = shift_cost(dbcs, seq)
            print(f"{name} DBCs: {[[variables[v] for v in dbc] for dbc in dbcs]}")
            print(f"{name} shift cost: {shifts} (total {sum(shifts)})")




if __name__ == "__main__":
    main()
