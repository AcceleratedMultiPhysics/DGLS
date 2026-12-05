# 3D Rayleigh–Taylor instability: contour and scaling runs

The paper case: domain [0,d]×[0,d]×[0,4d] with z vertical, periodic in x and y, no-slip walls at the top and bottom.
At = 0.5 (ρ 3/1), Re = √(g d³)/ν = 3000 with equal kinematic viscosity (μ 1e-3 and 1e-3/3), g = 1, so t* = t. The
interface is η = 2d + 0.05d (cos 2πx/d + cos 2πy/d) with the heavy fluid above.

- Data: `data/mpsRayleighTaylor3D.h`.
- Mesh: the libParanumal hex `BOX`. Every rank builds its own part, so there is no mesh file at any size.
  - The box is centred at the origin: x, y in [−a/2, a/2], z in [−2, 2]. The figures shift to paper coordinates.
  - `BOX PERIODIC XY`: periodic in x and y. `BOX BOUNDARY FLAG 1`: walls at z = ±2.
  - `BOX RANKS Z 1`: ranks split only x and y (grid Factor2(P)), so every rank owns full columns.
- Numerics as in the 2D RT case: IPDG velocity and pressure, single-pass split, N = 4, automatic step (CFL 0.5).

## Setups (`make_setups.py`)

Three mesh sizes, h = 1/16, 1/32, 1/64.

| group | setups | size |
|---|---|---|
| `contour/` | `setupRT3DContourH{16,32,64}Hex3D.rc` | one cell, 16 384 / 131 072 / 1 048 576 elements, to t* = 4, log and interface every 0.1 |
| `strong/` | `setupRT3DStrongH16P{1..64}`, `H32P{2..256}`, `H64P{16..1024}` | one cell, fixed size |
| `weak/` | `setupRT3DWeakH16P{1..1024}`, `H32P{4..1024}`, `H64P{16..1024}` | every rank owns a 16×16×4n column (K0 = 16 384 / 32 768 / 65 536) |
| `local/` | checks on a workstation | see below |

**Strong scaling**: the smallest P is set by the memory (40 GB A100), the largest leaves every rank at least 2×2 element
columns. The reference is P0 = the smallest P of each size.

**Weak scaling**: one rank owns a column of 16×16 elements across the full height, i.e. a whole d×d×4d cell for h = 1/16,
a quarter of a cell for h = 1/32 and a sixteenth for h = 1/64. The domain is a×b cells, (a,b) = Factor2(P/r) with r = 1, 4,
16 ranks per cell, so P must be a multiple of r (P0 = 1, 4, 16). Every cell carries the same flow and is split among its
ranks in the same way, so the work per rank does not change with P. (With odd a or b the pattern is shifted by half a
wavelength against the paper coordinates; the work is unchanged.) A whole cell per rank at h = 1/32 (35 GB) or 1/64
(280 GB) does not fit a 40 GB GPU, hence the sub-cell columns.

**Timing runs.** `TIMING WARMUP STEPS 20` untimed steps are followed by `TIMING STEPS 100` timed steps. There is no
output in between, and FINAL TIME is ignored. The wall clock is read after `device.finish()` and an MPI barrier, around
the level-set part and the flow step. Setup, kernel compilation and output are excluded. At the end the log has:

    timing: 4 ranks, 3456 elements (864..864 per rank), N 4, 432000 nodes, dt ..., 100 steps after 20 warm-up steps
    timing: total ... s, per step ... s (level set ... s, flow ... s), mean band elements ..., mean iterations P U V W ...
    TIMING ranks 4 elements 3456 N 4 steps 100 per_step ... levelset ... flow ... band ... itP ... itU ... itV ... itW ...

The timed steps start from rest (t* below 0.1), so the interface is still close to the initial one. Raise the warm-up
steps for a later state; each warm-up step costs as much as a timed one.

**GPU memory** is about 2.15 KB per node, i.e. 270 KB per element at N = 4 (measured on the laptop):

| case | memory | fits a 40 GB A100 |
|---|---|---|
| cell h = 1/16 | 4.4 GB | P ≥ 1 |
| cell h = 1/32 | 35 GB | P ≥ 2 |
| cell h = 1/64 | 280 GB | P ≥ 16 (17.6 GB per rank) |
| weak column, h = 1/16 / 1/32 / 1/64 | 4.4 / 8.8 / 17.6 GB per rank | yes |

## Polaris (account stabCNS)

From `solvers/mps` (one job per setup, 4 ranks per node, nodes = ceil(P/4)):

    # interface snapshots (contour runs; ranks 1 / 4 / 16 by default)
    paperSetup/rayleighTaylor3D/submit_polaris.sh contour H16
    paperSetup/rayleighTaylor3D/submit_polaris.sh contour H32
    paperSetup/rayleighTaylor3D/submit_polaris.sh contour H64
    # scaling series; DRYRUN=1 prints the qsub lines only; a list of P restricts the series
    paperSetup/rayleighTaylor3D/submit_polaris.sh strong H16
    paperSetup/rayleighTaylor3D/submit_polaris.sh strong H32
    paperSetup/rayleighTaylor3D/submit_polaris.sh strong H64
    paperSetup/rayleighTaylor3D/submit_polaris.sh weak H16
    paperSetup/rayleighTaylor3D/submit_polaris.sh weak H32
    paperSetup/rayleighTaylor3D/submit_polaris.sh weak H64 16 32 64

Queues: jobs up to `MAXSMALL` = 10 nodes go to `QUEUE` (default `preemptable`), larger ones to `QUEUE_LARGE` (default
`prod`). Check the node limits of the queues with `qstat -Q` (or the ALCF documentation) and adjust these variables.
`WALLTIME` overrides the defaults (30 min for scaling jobs; 1 h, 2 h, 4 h for the contour runs H16, H32, H64).

Run one small job first (e.g. `weak H16 1`). It compiles the kernels into `OCCA_CACHE_DIR` (default `solvers/mps/.occa`),
and the later jobs reuse them. Outputs go to `runs/rt3d/<group>/<name>/` (log, time, a copy of the setup, interface
triangles for the contour runs).

## Other machines

- **MareNostrum 5** (4 H100 per node): the default CUDA setups. Launch with `srun`, one task per GPU.
- **Aurora** (6 GPUs with 2 tiles each, one rank per tile): libParanumal offers CUDA, HIP and OpenCL, so use OpenCL.
  Generate the setups with

      python3 make_setups.py --tag aurora --model OpenCL --weak 1 3 12 48 192 768 --strong 1 2 3 6 12 24 48 96 192 384 768

  This writes `aurora/{contour,strong,weak}` with outputs in `runs/rt3d/aurora/...`. A rank picks the OpenCL device of
  its node-local rank on `PLATFORM NUMBER` (default 0); check that the 12 tiles show up as 12 devices
  (`ZE_FLAT_DEVICE_HIERARCHY=FLAT`). For the weak runs at h = 1/32 and 1/64 only multiples of 4 and 16 are written.

## Figures and tables for the paper

Copy `solvers/mps/runs/rt3d` back from Polaris and run

    results/rt3d/make_paper.sh <copy of runs/rt3d> [Aurora=<dir> MN5=<dir>]

It writes into `paper/figures` and rebuilds the paper:

- for every contour run present: `rt3d_h{16,32,64}_shape.pdf` (3D views at t* = 0, 0.5, …, 4, no white margin; also .png),
  `_slices.pdf` (planes y = d/2 and y = 0 at t* = 0, 1, 2, 3, 4), `_tips.pdf/.txt` (spike and bubble penetration);
  `rt3d_tips.pdf` (penetration on all meshes);
- `rt3d_strong.{pdf,tex}`, `rt3d_weak.{pdf,tex}`: time per step split into level set and flow, S and E as in the paper;
  one curve per mesh size (strong) or per-rank load K0 (weak) and machine.

Then uncomment the figure and table blocks under `RT3DCONTOURPLACEHOLDER` and `RT3DSCALINGPLACEHOLDER` in `main.tex`
and write the numbers into the text.

## Local checks (laptop, done)

| check | result |
|---|---|
| periodic box (`RT3DLocalPerH8`) against the same cell with slip side walls (`RT3DLocalSlipH8`, `meshes/rt3dz_h8.msh`) at t = 0.6 | volume 1.99998032 vs 1.99998030, area to 3e-7, max\|u\| 0.1897 vs 0.1896 |
| `RT3DLocalPerH8` on 1, 2 and 4 ranks | identical log lines (pressure iterations 1 vs 2) |
| `RT3DLocalWeakH6P4` (2×2 cells, 4 ranks) | 864 elements on every rank |
| `RT3DLocalWeakSubH8P4` (one cell on 4 ranks, the sub-cell weak layout) | 512 elements on every rank |
| `RT3DLocalTimingH12` (6912 elements, 1 rank) | 0.21 s per step on the T2000 (level set 0.017 s, flow 0.19 s) |
| `RT3DLocalContourH12` to t = 4 | the h = 1/12 figures of the paper |
| `make_paper.sh` on a copy of the local runs | all figures and tables written |
