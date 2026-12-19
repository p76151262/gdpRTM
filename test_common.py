import unittest
from unittest.mock import mock_open, patch

from common import parse_file


class ParseFileTests(unittest.TestCase):
    def test_offsetstone_terminator(self):
        data = "instance x 2 vars a b 1 seqs seq0 len 2 1 0 END"
        with patch("builtins.open", mock_open(read_data=data)):
            self.assertEqual(parse_file("x.seq")["x"]["seqs"], [[1, 0]])

    def test_unexpected_token(self):
        with patch("builtins.open", mock_open(read_data="unexpected")):
            with self.assertRaises(ValueError):
                parse_file("bad.seq")
