import unittest
from pathlib import Path

from algorithms.common import parse_file, shift_cost
from algorithms.DMA import dma_sr
from algorithms.ShiftsReduce import order_vertices, shifts_reduce


def graph_from_edges(size, edges):
    graph = {v: {} for v in range(size)}
    for u, v, weight in edges:
        graph[u][v] = graph[v][u] = weight
    return graph


class ShiftsReduceTests(unittest.TestCase):
    def test_journal_example(self):
        # ACM TACO 2019, Figs. 3(a), 8 and 10. Fig. 10 mirrors Fig. 8.
        variables = "abcdef"
        seq = [variables.index(v) for v in "bcbaefdacedacadef"]
        layout = shifts_reduce([list(range(6))], seq, 6)
        self.assertEqual("".join(variables[v] for v in layout[0]), "fedacb")
        self.assertEqual(shift_cost(layout, seq), [21])
        self.assertEqual(shift_cost([layout[0][::-1]], seq), [21])

    def test_global_score_counts_center_once(self):
        # Vertex 4 beats 3 by 6 to 4. Counting the center twice would pick 3.
        graph = graph_from_edges(5, [(0, 1, 10), (0, 2, 9), (0, 3, 4),
                                     (2, 4, 6), (3, 4, 1)])
        self.assertEqual(order_vertices(graph), [3, 4, 2, 0, 1])

    def test_inter_group_tie_favors_stronger_outer_edge(self):
        # Vertex 5 scores 2 on both sides but only touches the left endpoint 3.
        graph = graph_from_edges(6, [(0, 1, 10), (0, 2, 9), (2, 3, 7),
                                     (1, 4, 6), (5, 3, 2), (5, 1, 2)])
        self.assertEqual(order_vertices(graph), [5, 3, 2, 0, 1, 4])

    def test_intra_group_tie_moves_new_vertex_closer_to_fixed_vertex(self):
        # After adding 4, vertices 3 and 4 each score 7 against {0, 2, 4}.
        # Vertex 4 has the stronger edge to fixed vertex 2 (5 vs 3).
        graph = graph_from_edges(5, [(0, 1, 10), (0, 2, 9), (0, 3, 3),
                                     (2, 3, 3), (1, 3, 2), (2, 4, 5),
                                     (0, 4, 2), (3, 4, 1)])
        self.assertEqual(order_vertices(graph), [3, 4, 2, 0, 1])

    def test_filter_each_dbc_and_preserve_global_ids(self):
        dbcs = [[6, 4, 2], [1, 3, 5]]
        # 0 is outside these DBCs. Filtering yields 6-4-2 and 1-5-3.
        seq = [6, 1, 0, 4, 5, 2, 3]
        layout = shifts_reduce(dbcs, seq, 7)
        self.assertEqual(layout, [[2, 4, 6], [3, 5, 1]])
        self.assertEqual(dbcs, [[6, 4, 2], [1, 3, 5]])

    def test_short_dbcs_and_unaccessed_vertices(self):
        dbcs = [[], [7], [2, 4], [3, 1, 5, 0]]
        result = shifts_reduce(dbcs, [7, 7], 8)
        self.assertEqual(result, [[], [7], [2, 4], [5, 3, 1, 0]])
        result[2].clear()
        self.assertEqual(dbcs[2], [2, 4])

    def test_invalid_global_ids_or_duplicate_members(self):
        for dbcs, seq in [([[0], [0]], []), ([[-1]], []), ([[2]], []),
                          ([[0]], [True]), ([[1]], [2])]:
            with self.subTest(dbcs=dbcs, seq=seq), self.assertRaises(ValueError):
                shifts_reduce(dbcs, seq, 2)

    def test_dma_sr_example(self):
        instance = parse_file(Path(__file__).resolve().parent.parent / "seq" / "example.seq")["example"]
        variables, seq = instance["vars"], instance["seqs"][0]
        layout = dma_sr(seq, variables, 2, 512)
        self.assertEqual(["".join(variables[v] for v in dbc) for dbc in layout],
                         ["bcdeh", "fgia"])
        self.assertEqual(shift_cost(layout, seq), [4, 5])


if __name__ == "__main__":
    unittest.main()
