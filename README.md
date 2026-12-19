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

Run from the project directory to compare AFD-OFU, DMA-OFU, DMA-Chen and RW. No extra dependencies are needed.

```bash
python ./main.py
```

For `seq/example.seq`, the total shift costs are:

```text
AFD-OFU: 21 shifts
DMA-OFU: 9 shifts
DMA-Chen: 11 shifts
RW: 9 shifts (Python 3.14.7, seed 0, 60000 evaluations)
```

These are Python single-port, lazy model results with free first alignment per DBC.

DMA-Chen preserves the first K disjoint DBCs in DMA's first-use order.
It calls `chen(..., num_ports=1)` on the remaining DBCs, using each DBC's
own access subsequence. On the example, the layouts are `bcdeh` and `afgi`
(4 + 7 shifts). Single-port operation is a replication assumption because
the GDP-RTM paper's Table I does not specify a port count.

For the single-port Chen ordering, we follow Section 4.1 of the
[ShiftsReduce journal article](https://doi.org/10.1145/3372489).
Start with the vertex of greatest total edge weight, then prepend the
vertex with greatest summed edge weight to all placed vertices. Ties favor
higher total edge weight, then the input DBC order. The standalone Chen
test uses the journal's 17 accesses in Fig. 3(a) and checks Fig. 10's
`fbedca` layout and 33 shifts.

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
- [x] [Chen](https://ieeexplore.ieee.org/document/7445241)'s S-DBC-P algorithm for intra-DBC placement of variables in $V_{ndj}$
- [ ] [ShiftsReduce](https://doi.org/10.1145/3372489) for intra-DBC placement
- [x] AFD-OFU
  - [x] AFD
  - [x] OFU
- [x] DMA-OFU
  - [x] DMA
  - [x] OFU
- [x] DMA-Chen
  - [x] DMA
  - [x] Chen
- [ ] DMA-SR
  - [x] DMA
  - [ ] ShiftsReduce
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
