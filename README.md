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

Run from the project directory to compare AFD-OFU, DMA-OFU, DMA-Chen, DMA-SR and RW. No extra dependencies are needed.

```bash
python ./main.py
```

The example uses `seq/example.seq` with 2 DBCs and 512 domains per DBC.
The Python model uses lazy shifting with free first alignment per DBC.
Single-port operation is a replication assumption because Table I of
GDP-RTM does not specify a port count.

| Method | DBC 1 | DBC 2 | Shifts per DBC | Total shifts |
| --- | --- | --- | --- | ---: |
| AFD-OFU | `abdgh` | `cief` | 14 + 7 | 21 |
| DMA-OFU | `bcdeh` | `aifg` | 4 + 5 | 9 |
| DMA-Chen | `bcdeh` | `afgi` | 4 + 7 | 11 |
| DMA-SR | `bcdeh` | `fgia` | 4 + 5 | 9 |
| RW | `aigf` | `bcdeh` | 5 + 4 | 9 |

### DMA-Chen and DMA-SR

Both methods preserve first-use order in the first K disjoint DBCs from
`dma()`. They reorder each remaining DBC using only its own access subsequence.
The ordering rules follow the [ShiftsReduce journal article](https://doi.org/10.1145/3372489).

- **DMA-Chen** calls `chen(..., num_ports=1)` (Section 4.1). It starts with
  the vertex of greatest total edge weight, then prepends the vertex with
  greatest summed edge weight to all placed vertices. Ties favor higher
  total edge weight, then input DBC order.
- **DMA-SR** calls `shifts_reduce()` (Algorithm 1). It grows the layout
  from the center, selecting the next vertex by global adjacency and
  choosing the left or right group by local adjacency.

The standalone tests use the journal's 17 accesses in Fig. 3(a) on one DBC.
Chen produces `fbedca` (33 shifts). ShiftsReduce produces `fedacb` (21 shifts),
the Fig. 8 layout. Its mirror in Fig. 10 has the same cost.

### Random walk

RW follows Sections III-C and IV-A. Each of the 60,000 trials independently
shuffles the variables and appends each to a uniformly chosen non-full DBC.
This randomizes both assignment and order. The first placement with the
lowest total shift cost wins. The sampling distribution and default seed (0)
are implementation choices. The table uses Python 3.14.4 with the defaults.
Results can vary with seed and Python version.

For a shorter run, use `python main.py --rw-seed 42 --rw-iterations 1000`.
For other traces, call `RW.rw(seq, variables, num_dbcs, num_domains, seed=0,
iterations=60000)` with a flat sequence of zero-based variable indices.

### Tests

```bash
python -m unittest -v
```

## TODOs

### 1. Algorithm Implementation

- [x] Main logics of Algorithm 1 (DMA)
- [x] [Chen](https://ieeexplore.ieee.org/document/7445241)'s S-DBC-P algorithm for intra-DBC placement of variables in $V_{ndj}$
- [x] [ShiftsReduce](https://doi.org/10.1145/3372489) for intra-DBC placement
- [x] AFD-OFU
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
