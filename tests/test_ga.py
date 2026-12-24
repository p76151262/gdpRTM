import random
import unittest
from itertools import permutations
from pathlib import Path

from algorithms.common import parse_file, shift_cost
from algorithms.DMA import dma_sr
from algorithms.GA import (
    DEFAULT_GENERATIONS,
    DEFAULT_LAMBDA,
    DEFAULT_MU,
    DEFAULT_TOURNAMENT_SIZE,
    _crossover,
    _mutate,
    ga,
)


class GATests(unittest.TestCase):
    def assert_valid_placement(self, dbcs, nvars, q, capacity):
        self.assertEqual(len(dbcs), q)
        self.assertTrue(all(len(dbc) <= capacity for dbc in dbcs))
        self.assertEqual(sorted(v for dbc in dbcs for v in dbc), list(range(nvars)))

    def test_paper_defaults(self):
        self.assertEqual(DEFAULT_MU, 100)
        self.assertEqual(DEFAULT_LAMBDA, 100)
        self.assertEqual(DEFAULT_GENERATIONS, 200)
        self.assertEqual(DEFAULT_TOURNAMENT_SIZE, 4)

    def test_example_seq_matches_or_beats_heuristics(self):
        instance = parse_file(Path(__file__).resolve().parent.parent / "seq" / "example.seq")["example"]
        variables, seq = instance["vars"], instance["seqs"][0]
        sr_cost = sum(shift_cost(dma_sr(seq, variables, 2, 512), seq))
        layout = ga(seq, variables, 2, 512, mu=20, lambd=20, generations=25, seed=0)
        self.assert_valid_placement(layout, len(variables), 2, 512)
        self.assertLessEqual(sum(shift_cost(layout, seq)), sr_cost)

    def test_small_instance_reaches_exhaustive_optimum(self):
        seq = [0, 2, 0, 1, 3, 2, 1, 0, 3]

        def transitions(row):
            trace = [v for v in seq if v in row]
            return sum(a != b for a, b in zip(trace, trace[1:]))

        optimum = min(
            transitions(p[:2]) + transitions(p[2:]) for p in permutations(range(4))
        )
        layout = ga(
            seq,
            list("abcd"),
            2,
            2,
            mu=20,
            lambd=20,
            generations=20,
            seed=0,
            seed_heuristics=False,
        )
        self.assert_valid_placement(layout, 4, 2, 2)
        self.assertEqual(sum(shift_cost(layout, seq)), optimum)

    def test_crossover_preserves_validity_and_tight_capacity(self):
        rng = random.Random(42)
        p1 = [[0, 1], [2, 3]]
        p2 = [[3, 0], [1, 2]]
        for _ in range(50):
            c1, c2 = _crossover(p1, p2, [0, 1, 2, 3], num_domains=2, rng=rng)
            self.assert_valid_placement(c1, 4, 2, 2)
            self.assert_valid_placement(c2, 4, 2, 2)
        # Parents must not be mutated.
        self.assertEqual(p1, [[0, 1], [2, 3]])
        self.assertEqual(p2, [[3, 0], [1, 2]])

    def test_mutate_preserves_validity_across_all_operators(self):
        rng = random.Random(7)
        base = [[0, 1, 2], [3, 4]]
        for _ in range(100):
            mutated = _mutate(base, num_domains=3, rng=rng)
            self.assert_valid_placement(mutated, 5, 2, 3)
        self.assertEqual(base, [[0, 1, 2], [3, 4]])

        # Single-DBC mutation (only transpose/permute apply).
        single = [[0, 1, 2, 3]]
        for _ in range(30):
            mutated = _mutate(single, num_domains=4, rng=rng)
            self.assert_valid_placement(mutated, 4, 1, 4)

    def test_reproducible_and_no_global_rng_side_effects(self):
        state = random.getstate()
        seq = [0, 1, 3, 0, 2, 4, 1, 2]
        variables = list("abcde")
        first = ga(seq, variables, 2, 3, mu=10, lambd=10, generations=5, seed=123)
        second = ga(seq, variables, 2, 3, mu=10, lambd=10, generations=5, seed=123)
        self.assertEqual(first, second)
        self.assertEqual(random.getstate(), state)
        self.assertEqual(seq, [0, 1, 3, 0, 2, 4, 1, 2])
        self.assertEqual(variables, list("abcde"))

    def test_handles_infeasible_dma_and_edge_cases(self):
        # DMA is infeasible here (a has freq 7 > 6, leaving 3 vars for 1 DBC of size 2),
        # but GA must still succeed cleanly.
        seq = [0, 1, 0, 2, 0, 3, 0, 1, 0, 2, 0, 3, 0]
        layout = ga(seq, list("abcd"), 2, 2, mu=10, lambd=10, generations=5, seed=0)
        self.assert_valid_placement(layout, 4, 2, 2)

        # Zero variables and single variable.
        self.assertEqual(ga([], [], 2, 4, mu=4, lambd=4, generations=2), [[], []])
        self.assertEqual(
            ga([0, 0], ["a"], 2, 2, mu=4, lambd=4, generations=2, seed=0),
            [[0], []],
        )

    def test_invalid_inputs(self):
        for kwargs in (
            {"num_dbcs": 0, "num_domains": 2},
            {"num_dbcs": 2, "num_domains": 0},
            {"num_dbcs": 1, "num_domains": 1},
            {"num_dbcs": 2, "num_domains": 2, "mu": 0},
            {"num_dbcs": 2, "num_domains": 2, "lambd": 0},
            {"num_dbcs": 2, "num_domains": 2, "generations": 0},
            {"num_dbcs": 2, "num_domains": 2, "tournament_size": 0},
            {"num_dbcs": True, "num_domains": 2},
        ):
            with self.subTest(kwargs=kwargs):
                with self.assertRaises(ValueError):
                    ga([], list("ab"), **kwargs)
        for bad in (-1, 2, True, 0.5):
            with self.assertRaisesRegex(ValueError, "Invalid variable index"):
                ga([bad], list("ab"), 2, 2, mu=4, lambd=4, generations=1)


if __name__ == "__main__":
    unittest.main()
