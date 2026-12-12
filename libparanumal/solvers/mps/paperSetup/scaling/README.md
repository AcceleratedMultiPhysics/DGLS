# Parallel scaling runs (Polaris and Aurora)

These runs reproduce the measurements of the "Parallel scalability" section of the draft (DGLS (8).pdf, Sec. 7.2), with
problem sizes set by the GPU memory of this solver. The test case is the 3D Rayleigh–Taylor instability of
`paperSetup/rayleighTaylor3D`:

- domain [0,d]²×[0,4d], z vertical, periodic in x and y, no-slip at the bottom and top;
- At = 0.5, Re = 3000, N = 4, IPDG velocity and pressure, single-pass split, CFL 0.5;
- `data/mpsRayleighTaylor3D.h` on the parallel hexahedral `BOX` mesh. There is no mesh file: every rank builds its own part.

`BOX RANKS Z 1` gives a lateral process grid P = Px × Py, in which every rank owns full vertical columns.

## What is timed

Each run takes `TIMING WARMUP STEPS` = 20 untimed steps, then `TIMING STEPS` = 100 timed steps, and then ends. `FINAL TIME`
is ignored. There is **no I/O**: no field, interface, checkpoint or probe output. The timer covers only the level-set part and
the flow step, read after `device.finish()` and an MPI barrier. Setup, mesh, kernel compilation and output are excluded. All
100 steps lie in the early stage (t* < 0.15). The log ends with

    TIMING ranks <P> elements <K> N 4 steps 100 per_step <T> levelset <T_ls> flow <T_flow> band ... itP ... itU ... itV ... itW ...

One run takes a few minutes, mostly setup. The step counts can be changed with `make_setups.py --steps --warmup`.

## Problem sizes (`make_setups.py`, list in `runs_table.txt`)

Memory is about 270 KB per element at N = 4 (125 nodes per element). A rank is kept below 60 % of its GPU memory.

| | Polaris (4 × A100 40 GB per node) | Aurora (12 PVC tiles of 64 GB per node, one rank per tile) |
|---|---|---|
| strong, one cell, fixed size | h = 1/32 (131 072 el, 1.6×10⁷ nodal points), 1/48 (442 368 el, 5.5×10⁷), 1/64 (1 048 576 el, 1.3×10⁸) | same three sizes |
| strong node counts | 1, 2, 4, 6, 8, 10 nodes (h = 1/32), 2–10 (1/48), 4–10 (1/64) | 1–16 (1/32), 1–32 (1/48), 1–64 (1/64) |
| weak, one cell per GPU, P0 = 1 | h = 1/16 (16 384 el/GPU, 2.0×10⁶ points), 1/24 (55 296, 6.9×10⁶), 1/28 (87 808, 1.1×10⁷) | h = 1/16, 1/24, 1/32 (131 072, 1.6×10⁷) |
| weak GPU counts | 1, 2, 4, 8, 16, 24, 32, 40 (1–10 nodes) | 1, 2, 6, 12, 24, …, 1536 (128 nodes) |

Limits on the strong-scaling node counts:

- The smallest node count is set by the memory.
- The largest leaves at least 2 × 2 element columns per rank.
- The reference P0 is the smallest P of each size.

The weak runs repeat the reference cell periodically. The domain is a × b cells with (a, b) = Factor2(P), the same as the
process grid, so every GPU owns exactly one cell (P0 = 1).

The draft's sizes (strong h = 1/48 and 1/64, weak 1/24 and 1/32 per GPU) are all contained here. The exception is weak
1/32 on Polaris: 35 GB on a 40 GB A100 is too tight, so Polaris uses 1/28 instead.

## Submitting (from `solvers/mps`, after building `mpsMain` on the machine)

There is one job per node count. Each job runs all strong and weak setups that need that many nodes, one after the other.
Weak runs smaller than one node (P = 1, 2, 6) run in the one-node job.

    paperSetup/scaling/submit_scaling.sh polaris 1          # FIRST: one-node job, also fills the kernel cache
    paperSetup/scaling/submit_scaling.sh polaris all        # all node counts (1, 2, 4, 6, 8, 10)
    paperSetup/scaling/submit_scaling.sh aurora 1
    paperSetup/scaling/submit_scaling.sh aurora 2 4 8 16 32 64 128
    GROUP=weak SIZE=H24 paperSetup/scaling/submit_scaling.sh aurora 1 2    # a subset
    DRYRUN=1 paperSetup/scaling/submit_scaling.sh aurora all                # print the qsub lines only

Settings of `submit_scaling.sh`:

- `ACCOUNT`: project, default stabCNS. Set it if your Aurora allocation has another name.
- Queue: every job goes to `debug-scaling` (`QUEUE`). Only node counts up to the queue limit are submitted
  (`MAXNODES`, default 10 on Polaris and 31 on Aurora), i.e. 1, 2, 4, 6, 8, 10 nodes on Polaris (up to 40 GPUs) and 1, 2, 4, 8,
  16 nodes on Aurora (up to 192 tiles); larger node counts are skipped with a note. On Aurora setups for them exist (`QUEUE=prod MAXNODES=128`); on Polaris
  the setups stop at 10 nodes (extend the lists in `make_setups.py`). Check the limits with `qstat -Q`.
- `WALLTIME`: default 1 h. The one-node Aurora job runs 15 setups.

The job script `pbs_scaling.sh` skips a setup whose log already holds a TIMING line, so a job can simply be resubmitted;
`FORCE=1` reruns it.

The machine-specific parts of `pbs_scaling.sh`:

- **Polaris:** `mpiexec --ppn 4 --depth 8 --cpu-bind depth`.
- **Aurora:**
  - `ZE_FLAT_DEVICE_HIERARCHY=FLAT`, so the 12 tiles are 12 devices;
  - rank r on a node takes device r. Do not use `gpu_tile_compact.sh` or `ZE_AFFINITY_MASK`;
  - `--ppn 12` with the standard Aurora CPU binding list.
- Both: `GPU_AWARE=1` sets `MPICH_GPU_SUPPORT_ENABLED` (Polaris) or `MPIR_CVAR_ENABLE_GPU` (Aurora). Use it only if
  libParanumal was built with GPU-aware MPI.
- Both: add the module lines of your build at the marked place.

Thread models:

- Polaris: `CUDA`.
- Aurora: `DPCPP` (OCCA's SYCL mode, with the oneAPI flags of `libs/core/platformProperties.cpp`). mps has not run on Aurora
  yet. If DPCPP fails, regenerate the setups with OpenCL:

      python3 make_setups.py --machines aurora --model OpenCL

Logs: `runs/scaling/<machine>/{strong,weak}/<name>/<name>.log`, plus a `.time` file with the wall time of the whole run.

## Figures and tables

Copy `runs/scaling` back and run

    python3 results/scaling/plot_scaling.py paper/figures Polaris=<copy>/polaris:4 Aurora=<copy>/aurora:12

It writes:

- `scaling_strong_<machine>.pdf`: speed-up against nodes, ideal line, values at the points; curves labelled by nodal points.
- `scaling_weak_<machine>.pdf`: efficiency against GPUs; curves labelled by nodal points per GPU.
- `scaling_<machine>.tex`: P, nodes, elements, points per GPU, T, level-set and flow time, S, E.

S and E are defined as in eqs. (79)–(80) of the draft.

## Local check (laptop, done 2026-12-12)

| setup | result |
|---|---|
| `local/setupLocalStrongH8P1Hex3D.rc` | 2048 elements, 10 timed steps, 0.092 s per step; no output files |
| `local/setupLocalWeakH8P2Hex3D.rc` (2 ranks, 2 cells) | 2048 elements on each rank; TIMING line printed |
