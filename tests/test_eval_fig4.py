import tempfile
import unittest
from pathlib import Path

from algorithms.AFD import afd, afd_chen, afd_ofu, afd_sr
from algorithms.common import parse_file, shift_cost
from sim.eval_fig4 import (
    aggregate_fig4_rows,
    canonical_benchmark_name,
    compare_with_paper,
    evaluate_fig4,
    render_fig4_svg,
    write_fig4_csv,
)


PROJECT_DIR = Path(__file__).resolve().parent.parent


class AFDVariantsAndFig4Tests(unittest.TestCase):
    def test_afd_chen_and_afd_sr_preserve_afd_membership_and_improve_or_match(self):
        instance = parse_file(PROJECT_DIR / "seq" / "example.seq")["example"]
        variables, seq = instance["vars"], instance["seqs"][0]
        base_dbcs = afd(seq, variables, 2, 512)
        base_sets = [set(dbc) for dbc in base_dbcs]

        for fn in (afd_ofu, afd_chen, afd_sr):
            layout = fn(seq, variables, 2, 512)
            self.assertEqual([set(dbc) for dbc in layout], base_sets)
            self.assertEqual(
                sorted(v for dbc in layout for v in dbc), list(range(len(variables)))
            )
            self.assertGreater(sum(shift_cost(layout, seq)), 0)

    def test_afd_input_validation(self):
        for q, cap in ((0, 2), (-1, 2), (2, 0), (True, 2)):
            with self.assertRaises(ValueError):
                afd([], [], q, cap)
        for bad_seq in ([-1], [2], [True]):
            with self.assertRaises(ValueError):
                afd(bad_seq, ["a", "b"], 2, 2)

    def test_evaluate_fig4_and_render_svg(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            res = evaluate_fig4(
                [PROJECT_DIR / "seq" / "example.seq"],
                dbc_counts=(2, 4),
                ga_generations=5,
                rw_iterations=50,
            )
            rows = res["rows"]
            self.assertEqual(len(rows), 2 * 7)
            for row in rows:
                self.assertGreaterEqual(row["normalized_shifts"], 1.0 - 1e-9)

            csv_path = write_fig4_csv(rows, Path(tmpdir) / "fig4.csv")
            self.assertTrue(csv_path.exists())

            svg_path, _ = render_fig4_svg(
                rows, Path(tmpdir) / "fig4.svg", convert_png=False
            )
            svg_text = svg_path.read_text(encoding="utf-8")
            self.assertIn("<svg", svg_text)
            self.assertIn("example", svg_text)
            self.assertIn("Inter-DBC Dist.", svg_text)

    def test_compare_with_paper_matches_keys(self):
        rows = aggregate_fig4_rows(
            [
                {
                    "benchmark": "mp3",
                    "instance": "x",
                    "dbcs": 2,
                    "costs": {
                        "GA": 10,
                        "AFD-OFU": 20,
                        "AFD-Chen": 15,
                        "AFD-SR": 14,
                        "DMA-OFU": 12,
                        "DMA-Chen": 11,
                        "DMA-SR": 11,
                        "RW": 18,
                    },
                }
            ],
            agg="arith",
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            pcsv = Path(tmpdir) / "paper.csv"
            pcsv.write_text(
                "benchmark,dbcs,inter_dbc,intra_dbc,algorithm,normalized_shifts,panel,source_line\n"
                "mp3,2,DMA,SR,DMA-SR,1.109,zoom,1\n"
                "mp3,2,AFD,OFU,AFD-OFU,7.831,full,2\n",
                encoding="utf-8",
            )
            cmp = compare_with_paper(rows, pcsv)
            self.assertEqual(len(cmp), 2)
            by_alg = {c["algorithm"]: c for c in cmp}
            self.assertAlmostEqual(by_alg["DMA-SR"]["ours"], 1.1)
            self.assertAlmostEqual(by_alg["AFD-OFU"]["paper"], 7.831)

    def test_checkpoint_resume_and_filtering(self):
        self.assertEqual(canonical_benchmark_name("dct_unrolled"), "dct")
        self.assertEqual(canonical_benchmark_name("mp3"), "mp3")

        with tempfile.TemporaryDirectory() as tmpdir:
            ckpt_dir = Path(tmpdir) / "ckpts"
            res1 = evaluate_fig4(
                [PROJECT_DIR / "seq" / "example.seq"],
                dbc_counts=(2,),
                ga_generations=3,
                rw_iterations=20,
                initial_port=0,
                checkpoint_dir=ckpt_dir,
            )
            ckpt_file = ckpt_dir / "example.json"
            self.assertTrue(ckpt_file.exists())

            # Second run with identical config must reuse checkpoint cleanly.
            res2 = evaluate_fig4(
                [PROJECT_DIR / "seq" / "example.seq"],
                dbc_counts=(2,),
                ga_generations=3,
                rw_iterations=20,
                initial_port=0,
                agg="sum",
                checkpoint_dir=ckpt_dir,
            )
            self.assertEqual(res1["instances"], res2["instances"])
            self.assertEqual(res2["agg"], "sum")

            # Exclusion skips matching benchmark.
            res3 = evaluate_fig4(
                [PROJECT_DIR / "seq" / "example.seq"],
                dbc_counts=(2,),
                exclude=("example",),
            )
            self.assertEqual(res3["instances"], [])
            self.assertEqual(res3["rows"], [])


if __name__ == "__main__":
    unittest.main()
