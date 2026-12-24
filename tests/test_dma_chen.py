import unittest
from pathlib import Path

from algorithms.common import parse_file, shift_cost
from algorithms.DMA import dma_chen


PROJECT_DIR = Path(__file__).resolve().parent.parent


class DMAChenTests(unittest.TestCase):
    def test_gdp_example(self):
        instance = parse_file(PROJECT_DIR / "seq" / "example.seq")["example"]
        variables, seq = instance["vars"], instance["seqs"][0]
        layout = dma_chen(seq, variables, 2, 512)
        self.assertEqual(["".join(variables[v] for v in dbc) for dbc in layout],
                         ["bcdeh", "afgi"])
        self.assertEqual(shift_cost(layout, seq), [4, 7])

    def test_multiple_disjoint_and_non_disjoint_dbcs(self):
        # 0..3 have disjoint lifetimes. Each of 4..7 overlaps 3.
        seq = [0, 1, 2, 3, 4, 5, 6, 7, 3, 4, 5, 6, 7]
        layout = dma_chen(seq, list("abcdefgh"), 4, 2)
        self.assertEqual(layout, [[0, 2], [1, 3], [6, 4], [7, 5]])

    def test_all_disjoint_dbcs_keep_first_use_order(self):
        seq = [2, 0, 3, 1]
        self.assertEqual(dma_chen(seq, list("abcd"), 2, 2), [[2, 3], [0, 1]])

    def test_single_port_preserves_odd_and_empty_dbcs(self):
        seq = [0, 1, 0, 1]
        self.assertEqual(dma_chen(seq, list("ab"), 3, 2), [[0], [1], []])


if __name__ == "__main__":
    unittest.main()
