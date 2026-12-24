import unittest
from unittest.mock import mock_open, patch

from algorithms.common import access_stats, parse_file, shift_cost


class ParseFileTests(unittest.TestCase):
    def test_offsetstone_terminator(self):
        data = "instance x 2 vars a b 1 seqs seq0 len 2 1 0 END"
        with patch("builtins.open", mock_open(read_data=data)):
            self.assertEqual(parse_file("x.seq")["x"]["seqs"], [[1, 0]])

    def test_unexpected_token(self):
        with patch("builtins.open", mock_open(read_data="unexpected")):
            with self.assertRaises(ValueError):
                parse_file("bad.seq")

    def test_access_stats_unaccessed_last_is_minus_one(self):
        freq, first, last = access_stats([0, 2, 0], 3)
        self.assertEqual(freq, [2, 0, 1])
        self.assertEqual(first, [0, -1, 1])
        self.assertEqual(last, [2, -1, 1])

    def test_shift_cost_initial_port_zero(self):
        self.assertEqual(shift_cost([[0, 1, 2]], [2, 1]), [1])
        self.assertEqual(shift_cost([[0, 1, 2]], [2, 1], initial_port=0), [3])
