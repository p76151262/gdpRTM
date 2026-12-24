import re
import subprocess
import tempfile
import unittest
from pathlib import Path

from algorithms.common import parse_file, shift_cost
from algorithms.DMA import dma_ofu, dma_sr
from sim.nvt_trace import (
    CACHELINE_SIZE,
    TRACE_HEADER,
    ZERO_DATA_BLOCK,
    build_address_map,
    decode_address,
    encode_address,
    generate_nvt_lines,
    write_nvt_trace,
)


PROJECT_DIR = Path(__file__).resolve().parent.parent
RTSIM_BIN = PROJECT_DIR / "RTSim" / "nvmain.fast"


class NVTTraceTests(unittest.TestCase):
    def test_encode_decode_roundtrip_for_all_table1_geometries(self):
        for num_dbcs, num_domains in ((2, 512), (4, 256), (8, 128), (16, 64)):
            for dbc in (0, num_dbcs - 1):
                for dom in (0, 1, num_domains // 2, num_domains - 1):
                    addr = encode_address(dbc, dom, num_domains)
                    self.assertEqual(addr % CACHELINE_SIZE, 0)
                    self.assertEqual(
                        decode_address(addr, num_dbcs, num_domains), (dbc, dom)
                    )

    def test_build_address_map_and_generate_lines(self):
        dbcs = [[1, 3], [0, None, 2]]
        seq = [1, 0, 2, 3]
        amap = build_address_map(dbcs, num_domains=64)
        self.assertEqual(amap[1], 0 * 64)
        self.assertEqual(amap[3], 1 * 64)
        self.assertEqual(amap[0], 64 * 64)
        self.assertEqual(amap[2], 66 * 64)

        lines = generate_nvt_lines(
            dbcs, seq, num_domains=64, op=["R", "W", "R", "W"], cycle_start=10, cycle_step=5
        )
        self.assertEqual(len(lines), 5)
        self.assertEqual(lines[0], TRACE_HEADER)
        self.assertEqual(lines[1], f"10 R 0x0 {ZERO_DATA_BLOCK} 0")
        self.assertEqual(lines[2], f"15 W 0x1000 {ZERO_DATA_BLOCK} 0")
        self.assertEqual(lines[3], f"20 R 0x1080 {ZERO_DATA_BLOCK} 0")
        self.assertEqual(lines[4], f"25 W 0x40 {ZERO_DATA_BLOCK} 0")

    def test_validation_errors(self):
        with self.assertRaises(ValueError):
            encode_address(-1, 0, 64)
        with self.assertRaises(ValueError):
            encode_address(0, 64, 64)
        with self.assertRaises(ValueError):
            encode_address(0, 0, 100)  # not power of two
        with self.assertRaises(ValueError):
            build_address_map([[0], [1], [2]], num_domains=64)  # 3 DBCs not power of two
        with self.assertRaises(ValueError):
            build_address_map([[0, 0], []], num_domains=64)  # duplicate var
        with self.assertRaises(ValueError):
            generate_nvt_lines([[0], [1]], [0, 2], num_domains=64)  # missing var
        with self.assertRaises(ValueError):
            generate_nvt_lines([[0], [1]], [0, 1], num_domains=64, op="X")
        with self.assertRaises(ValueError):
            generate_nvt_lines([[0], [1]], [0, 1], num_domains=64, op=["R"])

    @unittest.skipUnless(RTSIM_BIN.exists(), "RTSim binary not built")
    def test_rtsim_end_to_end_exact_reads_and_shifts(self):
        instance = parse_file(PROJECT_DIR / "seq" / "example.seq")["example"]
        variables, seq = instance["vars"], instance["seqs"][0]

        for method in (dma_ofu, dma_sr):
            dbcs = method(seq, variables, 2, 512)
            # RTSim initializes each DBC's single port at domain 0, so the first
            # access to a DBC at offset k incurs k initial shifts in addition to
            # common.shift_cost()'s free-first-alignment shifts.
            loc = {v: (d, off) for d, row in enumerate(dbcs) for off, v in enumerate(row)}
            first_offset = {}
            for v in seq:
                d, off = loc[v]
                if d not in first_offset:
                    first_offset[d] = off
            expected_word_shifts = sum(shift_cost(dbcs, seq)) + sum(first_offset.values())

            with tempfile.TemporaryDirectory() as tmpdir:
                trace_path = write_nvt_trace(
                    Path(tmpdir) / "test.nvt",
                    dbcs,
                    seq,
                    num_domains=512,
                    op="R",
                    # Space accesses wide enough that FR-FCFS queue never reorders them.
                    cycle_step=50,
                )
                proc = subprocess.run(
                    [str(RTSIM_BIN), str(PROJECT_DIR / "configs" / "2dbcs.config"), str(trace_path), "0"],
                    capture_output=True,
                    text=True,
                    timeout=15,
                    check=True,
                )
                out = proc.stdout + proc.stderr
                reads_m = re.search(r"subarray0\.reads\s+(\d+)", out)
                shifts_m = re.search(r"subarray0\.totalnumShifts\s+(\d+)", out)
                self.assertIsNotNone(reads_m, out)
                self.assertIsNotNone(shifts_m, out)
                self.assertEqual(int(reads_m.group(1)), len(seq))
                self.assertEqual(int(shifts_m.group(1)), expected_word_shifts * 32)


if __name__ == "__main__":
    unittest.main()
