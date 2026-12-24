import random
import unittest
from itertools import permutations
from unittest.mock import patch

from algorithms.AFD import afd_ofu
from algorithms.DMA import dma_ofu
from algorithms.common import shift_cost
from algorithms.RW import DEFAULT_ITERATIONS, rw


class RWTests(unittest.TestCase):
    def test_shared_interface_and_independent_cost(self):
        seq = [0, 1, 0, 1, 2, 0, 2, 0, 3, 3, 0, 8,
               4, 5, 4, 5, 6, 4, 6, 7, 6, 8, 7, 8]
        for method in (afd_ofu, dma_ofu, rw):
            with self.subTest(method=method.__name__):
                dbcs = method(seq, list("abcdefghi"), 2, 512)
                self.assertEqual(len(dbcs), 2)
                self.assertEqual(sorted(v for row in dbcs for v in row), list(range(9)))
                expected = []
                for row in dbcs:
                    offsets = [row.index(v) for v in seq if v in row]
                    expected.append(sum(abs(a - b) for a, b in zip(offsets, offsets[1:])))
                self.assertEqual(shift_cost(dbcs, seq), expected)

    def test_small_search_against_exhaustive_optimum(self):
        # Four variables fill two DBCs of two domains each. Each change
        # between variables in the same DBC costs exactly one shift.
        seq = [0, 2, 0, 1, 3, 2, 1, 0, 3]

        def transitions(row):
            trace = [v for v in seq if v in row]
            return sum(a != b for a, b in zip(trace, trace[1:]))

        optimum = min(transitions(p[:2]) + transitions(p[2:])
                      for p in permutations(range(4)))
        for seed in range(10):
            dbcs = rw(seq, list("abcd"), 2, 2, iterations=100, seed=seed)
            self.assertEqual(sum(shift_cost(dbcs, seq)), optimum)

    def test_selects_first_minimum_and_uses_full_budget(self):
        candidates = [[[0, 2, 1], []], [[0, 2], [1]], [[1], [2, 0]], [[0, 1], [2]]]
        with patch("algorithms.RW._sample", side_effect=candidates) as sample:
            best = rw([0, 1, 0], list("abc"), 2, 3, iterations=4)
        self.assertEqual(best, candidates[1])
        self.assertEqual(sample.call_count, 4)
        self.assertEqual(DEFAULT_ITERATIONS, 60_000)

    def test_reproducible_without_global_random_state(self):
        state = random.getstate()
        seq = [0, 1, 3, 0, 2]
        variables = list("abcde")
        first = rw(seq, variables, 2, 3, iterations=20, seed=7)
        self.assertEqual(first, rw(seq, variables, 2, 3, iterations=20, seed=7))
        self.assertEqual(random.getstate(), state)
        self.assertEqual(seq, [0, 1, 3, 0, 2])
        self.assertEqual(variables, list("abcde"))

    def test_capacity_and_unused_variables(self):
        for n in (0, 1, 7, 9):
            for seed in range(10):
                dbcs = rw([], list(range(n)), 3, 3, iterations=1, seed=seed)
                self.assertEqual(len(dbcs), 3)
                self.assertTrue(all(len(dbc) <= 3 for dbc in dbcs))
                self.assertEqual(sorted(v for dbc in dbcs for v in dbc), list(range(n)))

    def test_single_dbc_search_optimizes_order(self):
        seq = [0, 2, 1, 3]
        dbcs = rw(seq, list("abcd"), 1, 4, iterations=200, seed=5)
        self.assertEqual(shift_cost(dbcs, seq), [3])

    def test_invalid_inputs(self):
        for q, capacity, budget in [(0, 2, 1), (1, 0, 1), (1, 1, 1), (2, 1, 0)]:
            with self.assertRaises(ValueError):
                rw([], list("ab"), q, capacity, iterations=budget)
        for index in (-1, 2, True, 0.5):
            with self.assertRaisesRegex(ValueError, "Invalid variable index"):
                rw([index], list("ab"), 2, 1)
