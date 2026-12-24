# Replication of the paper "[Generalized Data Placement Strategies for Racetrack Memories](https://arxiv.org/abs/1912.03507)"

## Setup

```bash
git clone --recurse-submodules <url>
```

If you cloned w/o `--recurse-submodules`, please do the following to correctly clone the submodule as well:

```bash
cd gdpRTM
git submodule update --init --recursive
```

If you need to update the submodule:

```bash
git submodule update --remote --merge
```

## RTSim

Prerequisites

- `scons`
- `gcc-11`
- `python` (Python 3.10+, standard library only; optional `rsvg-convert` for SVG-to-PNG conversion)

Make sure that `g++-11` is in your `$PATH`, or pass the `RTSIM_CXX` variable as your `g++-11` executable.

Build RTSim, which utilizes `scons` and `g++-11`:

```bash
RTSIM_CXX=g++-11 make rtsim
```

The executable is at `./RTSim/nvmain.fast`.

## Project Structure

```text
gdpRTM/
├── main.py                # Single-file placement comparison & optional RTSim run
├── algorithms/            # Inter-DBC (AFD, DMA), intra-DBC (OFU, Chen, ShiftsReduce), GA, RW
├── sim/                   # .nvt trace generator, RTSim batch runner, Fig. 4 evaluator & plotter
├── tests/                 # Unit tests (auto-discovered by unittest)
├── configs/               # RTSim Table I configs (2/4/8/16 DBCs x 512/256/128/64 domains)
├── seq/                   # Built-in example.seq
└── RTSim/                 # RTSim simulator submodule
```

> Note: Generated `.nvt` traces (`traces/`) and benchmark outputs (`results/`) are gitignored to comply with OffsetStone redistribution restrictions.

## Usage

### 1. Compare Placements on a Single `.seq` File (`main.py`)

Run from the `gdpRTM/` directory to compare all 8 methods (`AFD-OFU`, `AFD-Chen`, `AFD-SR`, `DMA-OFU`, `DMA-Chen`, `DMA-SR`, `GA`, `RW`). No extra Python dependencies are needed.

```bash
python3 main.py
```

For `seq/example.seq` (2 DBCs × 512 domains, free first alignment), the total shift costs are:

```text
AFD-OFU:  21 shifts
AFD-Chen: 23 shifts
AFD-SR:   18 shifts
DMA-OFU:   9 shifts
DMA-Chen: 11 shifts
DMA-SR:    9 shifts
GA:        9 shifts (seed 0, 200 generations)
RW:        9 shifts (Python 3.14, seed 0, 60000 evaluations)
```

Common options for `main.py`:

```bash
# Quick run on example.seq with smaller RW/GA budgets
python3 main.py --rw-seed 42 --rw-iterations 1000 --ga-generations 50

# Run selected methods on an external OffsetStone trace (e.g. mp3.seq, first 5 instances)
python3 main.py --seq ../OffsetStone/seqs/mp3.seq --dbcs 4 \
    --methods AFD-OFU DMA-OFU DMA-Chen DMA-SR --max-instances 5

# Also emit .nvt traces and simulate with RTSim
python3 main.py --seq ../OffsetStone/seqs/mp3.seq --dbcs 2 \
    --methods AFD-OFU DMA-SR --max-instances 3 --rtsim --trace-dir traces
```

Key flags:
- `--seq PATH`: Input `.seq` file (default: `./seq/example.seq`).
- `--dbcs N`: Number of DBCs (default: `2`; for `2/4/8/16`, `--domains` defaults to Table I's `512/256/128/64`).
- `--domains M`: Override domains per DBC.
- `--methods ...`: Subset of `AFD-OFU AFD-Chen AFD-SR DMA-OFU DMA-Chen DMA-SR GA RW`.
- `--max-instances K`: Limit the number of instances processed from the `.seq` file.
- `--ga-seed`, `--ga-generations`, `--rw-seed`, `--rw-iterations`: Control GA / RW budgets.
- `--rtsim`, `--trace-dir`, `--cycle-step`: Emit `.nvt` traces and invoke `./RTSim/nvmain.fast`.

### 2. Batch RTSim Simulation (`sim.rtsim_runner`)

Run placements and RTSim across multiple DBC configurations (Table I: 2, 4, 8, 16 DBCs) and save parsed metrics (`totalnumShifts`, latencies, energies) to JSON:

```bash
# Simulate mp3.seq across all 4 Table I configs using 8 threads
python3 -m sim.rtsim_runner ../OffsetStone/seqs/mp3.seq \
    --dbcs 2 4 8 16 \
    --methods AFD-OFU DMA-OFU DMA-Chen DMA-SR \
    --workers 8 \
    --no-keep-traces \
    --output-json results/mp3.json
```

Key flags:
- `seq_inputs`: One or more `.seq` files or a directory containing `.seq` files.
- `--dbcs {2,4,8,16} ...`: Table I hardware configs to simulate (default: `2`).
- `--methods ...`: Methods to run (default: `AFD-OFU DMA-OFU DMA-Chen DMA-SR`).
- `--workers N`: Thread count for parallel RTSim runs.
- `--cycle-step N`: Cycle spacing between accesses in `.nvt` traces (default: `50`; use `1` for back-to-back arrival).
- `--no-keep-traces`: Delete temporary `.nvt` files after each RTSim run.
- `--output-json PATH`: Save per-instance and aggregated simulation metrics.

### 3. Fig. 4 Evaluation & Plotting (`sim.eval_fig4`)

Evaluate all 7 Fig. 4 algorithms (`AFD-Chen`, `AFD-OFU`, `AFD-SR`, `DMA-Chen`, `DMA-OFU`, `DMA-SR`, `RW`) normalized to `GA = 1.0`, compare against `paper_fig4.csv`, and render the two-panel (zoom + full log-scale) SVG/PNG plot:

```bash
# Full 31-benchmark evaluation (paper budget: GA=200, RW=60000, Port 0 start)
python3 -m sim.eval_fig4 ../OffsetStone/seqs \
    --workers "$(nproc)" \
    --initial-port 0 \
    --ga-generations 200 \
    --rw-iterations 60000 \
    --agg sum \
    --paper-csv ../paper_fig4.csv \
    --paper-only \
    --checkpoint-dir results/fig4_port0_ckpt \
    --output-csv results/fig4_full_port0_sum.csv \
    --output-json results/fig4_full_port0.json \
    --output-svg results/fig4_full_port0_sum.svg
```

Key flags:
- `--initial-port 0`: Start each DBC's access port at domain 0 (matching RTSim's `SubArray.cpp`); omit for free first alignment.
- `--agg {sum,arith,geom}`: Per-benchmark aggregation across instances (`sum` = `ΣAlgo / ΣGA` matches paper Fig. 4 most closely).
- `--paper-csv PATH` & `--paper-only`: Compare against `paper_fig4.csv` and filter to its 31 benchmarks (automatically maps `dct_unrolled.seq` to `dct` and skips `offsetstone.seq` / `random.seq`).
- `--exclude NAME ...`: Manually exclude specific benchmark stems (e.g. `offsetstone random`).
- `--checkpoint-dir DIR`: Save/resume per-benchmark raw shift counts; re-running with a different `--agg` reuses cached results immediately.
- `--strict-capacity`: Skip instances exceeding 4 KiB (1024 variables), such as `mp3:decode_i486`.

### 4. Running Unit Tests

```bash
python3 -m unittest -v
```

### Algorithm & Modeling Notes

DMA-Chen and DMA-SR preserve first-use order in the first $K$ disjoint DBCs
returned by `dma()`. Each remaining DBC is reordered using its own access
subsequence. With 2 DBCs and 512 domains per DBC, `seq/example.seq` gives:

| Method | Ordering | DBC 1 | DBC 2 | Shifts per DBC |
| --- | --- | --- | --- | --- |
| DMA-Chen | `chen(..., num_ports=1)` | `bcdeh` | `afgi` | 4 + 7 |
| DMA-SR | `shifts_reduce()` | `bcdeh` | `fgia` | 4 + 5 |

Single-port operation is a replication assumption because GDP-RTM Table I
does not specify a port count. See Section 4.1 of the
[ShiftsReduce journal article](https://doi.org/10.1145/3372489) for the
single-port Chen ordering and Algorithm 1 for ShiftsReduce.

RW follows Sections III-C and IV-A. Each of the 60,000 trials independently
shuffles the variables and appends each to a uniformly chosen non-full DBC.
This randomizes both assignment and order. The first placement with the
lowest total shift cost wins. For custom traces, call
`algorithms.RW.rw(seq, variables, num_dbcs, num_domains, seed=0, iterations=60000)`
with a flat sequence of zero-based variable indices.

## TODOs

### 1. Algorithm Implementation

- [x] Main logics of Algorithm 1 (DMA)
- [x] [Chen](https://ieeexplore.ieee.org/document/7445241)'s S-DBC-P algorithm for intra-DBC placement of variables in $V_{ndj}$
- [x] [ShiftsReduce](https://doi.org/10.1145/3372489) for intra-DBC placement
- [x] AFD-OFU / AFD-Chen / AFD-SR
  - [x] AFD
  - [x] OFU
- [x] DMA-OFU
  - [x] DMA
  - [x] OFU
- [x] DMA-Chen
  - [x] DMA
  - [x] Chen
- [x] DMA-SR
  - [x] DMA
  - [x] ShiftsReduce
- [x] GA (In paper's III-C)
- [x] RW (In paper's III-C)

### 2. RTSim Integration & Automation

- [x] Convert variable DBC placement to `.nvt` trace for RTSim (`sim/nvt_trace.py`)
- [x] Prepare RTSim hardware configurations according to Paper Table I (2, 4, 8, 16 DBCs matching 512, 256, 128, 64 domains)
  - [x] 2 DBCs
  - [x] 4 DBCs
  - [x] 8 DBCs
  - [x] 16 DBCs
- [x] Use Python (`main.py` & `sim/rtsim_runner.py`) to invoke RTSim and store simulation results

### 3. Evaluation & Verification

- [x] Implement a result parser to extract `totalnumShifts`, `*Latency`, and `*Energy` metrics from RTSim output
- [x] Calculate baseline (`GA` for Fig. 4; `AFD-OFU` for Fig. 5) results for normalization
- [x] Generate comparative plots to verify against Paper Fig. 4 (Shift reduction, `sim/eval_fig4.py`)
- [ ] Generate comparative plots to verify against Paper Fig. 5 (Energy breakdown) and Fig. 6 (DBC count trade-off)
