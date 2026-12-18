# Replication of the paper "[Generalized Data Placement Strategies for Racetrack Memories](https://arxiv.org/abs/1912.03507)"

## Setup

```bash
git clone --recurse-submodules <url>
```

If you cloned w/o `--recurse-submodules`, please do the follwoing to correctly clone the submodule as well:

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
- `python`

Make sure that `g++-11` is in your `$PATH`, or modify the `RTSIM_CXX` parameter in `Makefile` to the path of your `g++-11` executable.

Build RTSim, which utilizes `scons` and `g++-11`:

```bash
make rtsim
```

The executable is at `./RTSim/nvmain.fast`

## Usage

Run from the project directory to compare AFD-OFU, DMA-OFU and RW. No extra dependencies are needed.

```bash
python ./main.py
```

For `seq/example.seq`, the total shift costs are:

```text
AFD-OFU: 21 shifts
DMA-OFU: 9 shifts
RW: 9 shifts (Python 3.14.7, seed 0, 60000 evaluations)
```

These are Python single-port, lazy model results with free first alignment per DBC.

RW follows Sections III-C and IV-A. Each of the 60,000 trials independently
shuffles the variables and appends each to a uniformly chosen non-full DBC.
This randomizes both assignment and order. The first placement with the
lowest total shift cost wins. The sampling distribution and default seed (0)
are implementation choices. Results can vary with seed and Python version.

For a shorter run, use `python main.py --rw-seed 42 --rw-iterations 1000`.
For other traces, call `RW.rw(seq, variables, num_dbcs, num_domains, seed=0,
iterations=60000)` with a flat sequence of zero-based variable indices.

Run tests:

```bash
python -m unittest -v
```

## TODOs

### 1. Algorithm Implementation

- [x] Main logics of Algorithm 1 (DMA)
- [ ] [Chen](https://ieeexplore.ieee.org/document/7445241)'s S-DBC-P algorithm for intra-DBC placement of variables in $V_{ndj}$
- [ ] [ShiftReduce](https://arxiv.org/abs/1903.03597) algorithm for same purpose of the Chen's algorithm
- [x] AFD-OFU
  - [x] AFD
  - [x] OFU
- [x] DMA-OFU
  - [x] DMA
  - [x] OFU
- [ ] DMA-Chen
  - [x] DMA
  - [ ] Chen
- [ ] DMA-SR
  - [x] DMA
  - [ ] ShiftReduce
- [ ] GA (In paper's III-C)
- [x] RW (In paper's III-C)

### 2. RTSim Integration & Automation

- [ ] Convert variable DBC placement to `.nvt` trace for RTSim
- [ ] Prepare RTSim hardware configurations according to Paper Table I (2, 4, 8, 16 DBCs matching 512, 256, 128, 64 domains)
  - [x] 2 DBCs
  - [ ] 4 DBCs
  - [ ] 8 DBCs
  - [ ] 16 DBCs
- [ ] Use python (directly implement in `main.py`) or bash scripts to invoke RTSim and store simulation results

### 3. Evaluation & Verification

- [ ] Implement a result parser to extract `totalnumShifts`, `*Latency`, and `*Energy` metrics from RTSim output
- [ ] Calculate baseline (AFD-OFU) results for normalization
- [ ] Generate comparative plots to verify against Paper Fig. 4 (Shift reduction) and Fig. 5 (Energy consumption)
