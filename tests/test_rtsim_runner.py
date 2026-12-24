import tempfile
import unittest
from pathlib import Path

from sim.rtsim_runner import (
    DEFAULT_RTSIM_BIN,
    parse_rtsim_output,
    run_batch,
    summarize_records,
)


PROJECT_DIR = Path(__file__).resolve().parent.parent


class RTSimRunnerTests(unittest.TestCase):
    def test_parse_rtsim_output_extracts_all_metrics(self):
        sample = """
i0.defaultMemory.channel0.RTM.channel0.rank0.bank0.subarray0.subArrayEnergy 24.6928nJ
i0.defaultMemory.channel0.RTM.channel0.rank0.bank0.subarray0.activeEnergy 0.1469nJ
i0.defaultMemory.channel0.RTM.channel0.rank0.bank0.subarray0.burstEnergy 0.027411nJ
i0.defaultMemory.channel0.RTM.channel0.rank0.bank0.subarray0.reads 24
i0.defaultMemory.channel0.RTM.channel0.rank0.bank0.subarray0.writes 0
i0.defaultMemory.channel0.RTM.channel0.rank0.bank0.subarray0.shiftReqs 24
i0.defaultMemory.channel0.RTM.channel0.rank0.bank0.subarray0.shiftEnergy 0.01962nJ
i0.defaultMemory.channel0.RTM.channel0.rank0.bank0.subarray0.totalnumShifts 288
i0.defaultMemory.channel0.RTM.channel0.rank0.totalEnergy 10.5nJ
i0.defaultMemory.channel0.RTM.channel0.rank0.backgroundEnergy 8.475nJ
i0.defaultMemory.channel0.RTM.channel0.rank0.totalPower 0.00345W
i0.defaultMemory.channel0.RTM.channel0.rank0.backgroundPower 0.00339W
i0.defaultMemory.channel0.RTM.averageLatency 12.5
i0.defaultMemory.channel0.RTM.averageTotalLatency 13.0
"""
        stats = parse_rtsim_output(sample)
        self.assertEqual(stats["totalnumShifts"], 288)
        self.assertEqual(stats["wordShifts"], 9)
        self.assertAlmostEqual(stats["averageLatency"], 12.5)
        self.assertAlmostEqual(stats["shiftEnergy"], 0.01962)
        self.assertAlmostEqual(stats["backgroundEnergy"], 8.475)
        self.assertAlmostEqual(stats["totalEnergy"], 10.5)
        self.assertAlmostEqual(stats["rwEnergy"], 0.1469 + 0.027411)

    def test_parse_rtsim_output_raises_when_missing_required(self):
        with self.assertRaisesRegex(ValueError, "Missing required RTSim stats"):
            parse_rtsim_output("empty output")

    def test_summarize_records_aggregates_by_dbc_and_method(self):
        records = [
            {
                "num_dbcs": 2,
                "method": "AFD-OFU",
                "status": "ok",
                "python_shifts": 10,
                "rtsim": {
                    "wordShifts": 12,
                    "averageLatency": 20.0,
                    "shiftEnergy": 0.1,
                    "rwEnergy": 0.05,
                    "backgroundEnergy": 1.0,
                    "totalEnergy": 1.15,
                },
            },
            {
                "num_dbcs": 2,
                "method": "AFD-OFU",
                "status": "ok",
                "python_shifts": 20,
                "rtsim": {
                    "wordShifts": 22,
                    "averageLatency": 30.0,
                    "shiftEnergy": 0.2,
                    "rwEnergy": 0.05,
                    "backgroundEnergy": 2.0,
                    "totalEnergy": 2.25,
                },
            },
            {
                "num_dbcs": 2,
                "method": "DMA-OFU",
                "status": "infeasible",
                "error": "ignored",
            },
        ]
        summary = summarize_records(records)
        afd = summary["2dbcs"]["AFD-OFU"]
        self.assertEqual(afd["instances"], 2)
        self.assertEqual(afd["python_shifts"], 30)
        self.assertEqual(afd["wordShifts"], 34)
        self.assertAlmostEqual(afd["meanAverageLatency"], 25.0)
        self.assertAlmostEqual(afd["totalEnergy_nJ"], 3.4)
        self.assertNotIn("DMA-OFU", summary["2dbcs"])

    @unittest.skipUnless(DEFAULT_RTSIM_BIN.exists(), "RTSim binary not built")
    def test_run_batch_on_example_seq(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            res = run_batch(
                [PROJECT_DIR / "seq" / "example.seq"],
                dbc_counts=(2, 4),
                methods=("AFD-OFU", "DMA-SR"),
                trace_dir=tmpdir,
                keep_traces=True,
            )
            self.assertEqual(res["skipped"], {"empty_seq": 0, "exceeds_capacity": 0})
            self.assertEqual(len(res["records"]), 4)
            for rec in res["records"]:
                self.assertEqual(rec["status"], "ok")
                self.assertTrue(Path(rec["trace_path"]).exists())
            self.assertLess(
                res["summary"]["2dbcs"]["DMA-SR"]["wordShifts"],
                res["summary"]["2dbcs"]["AFD-OFU"]["wordShifts"],
            )


if __name__ == "__main__":
    unittest.main()
