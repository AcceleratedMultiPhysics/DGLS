# Parallel scaling runs (Polaris and Aurora)

These runs reproduce the measurements of the "Parallel scalability" section of the draft (DGLS (8).pdf, Sec. 7.2), with
problem sizes set by the GPU memory of this solver. The test case is the 3D Rayleigh–Taylor instability of
`paperSetup/rayleighTaylor3D`:

- domain [0,d]²×[0,4d], z vertical, periodic in x and y, no-slip at the bottom and top;
- At = 0.5, Re = 3000, N = 4, IPDG velocity and pressure, single-pass split, CFL 0.5;
- `data/mpsRayleighTaylor3D.h` on the parallel hexahedral `BOX` mesh. There is no mesh file: every rank builds its own part.

`BOX RANKS Z 1` gives a lateral process grid P = Px × Py, in which every rank owns full vertical columns.

## Pressure multigrid: V-cycle

The scaling setups use `PRESSURE PARALMOND CYCLE VCYCLE`; the other runs in the paper keep the K-cycle. The K-cycle's inner
products and nested cycles on the small coarse AMG levels dominated the pressure solve on several ranks. In a laptop test with
4 ranks and `MPS_PROFILE=1`, the pressure solve went from 0.147 to 0.085 s per step with the same iteration count.
Logs from before 2026-12-12 (K-cycle) must be rerun with `FORCE=1`.

`MPS_PROFILE=1` in the environment of a timing run prints `PROFILE` lines after the TIMING line: the time per step of each
part of the step, for rank 0 and the maximum over ranks.

## Load sweep (`load` group)

One cell of h = 1/n per rank (n = 8, 10, 13, 16, 20, 24, 28, 30, i.e. 2 048 to 108 000 elements, 0.26 to 13.5 million
nodal points per GPU), on 1 GPU, 1 node and 2 nodes (Polaris: P = 1, 4, 8; Aurora: P = 1, 12, 24). These runs show where one
GPU is fully used and how much the halo exchanges cost at each load. `plot_scaling.py` plots the throughput per GPU and the
efficiency T(1)/T(P) at equal load against the nodal points per GPU. Jobs: `load-P1`, `load-P4`, `load-P8`, 7–8 runs each:

    paperSetup/scaling/submit_scaling.sh polaris load-P1 load-P4 load-P8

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

The ALCF user guide (github.com/argonne-lcf/user-guides, read 2026-12-12) sets these queue limits:

| machine | queue | nodes | walltime | limit |
|---|---|---|---|---|
| Polaris | debug-scaling | 1–10 | 1 h | one job per user, running or queued |
| Aurora | debug-scaling | 2–256 | 1 h | one job per user, running or queued |
| Aurora | debug | 1–2 | 1 h | one job per user |

Because only one job may be queued at a time, the runs are packed into a few jobs. `submit_scaling.sh` submits them one
after another: `qsub -W block=true` waits until each job has finished. Start the chain in the background on a login node,
where it only waits:

    nohup paperSetup/scaling/submit_scaling.sh polaris > scaling_polaris_submit.log 2>&1 &
    nohup paperSetup/scaling/submit_scaling.sh aurora  > scaling_aurora_submit.log  2>&1 &
    LIST=1 paperSetup/scaling/submit_scaling.sh aurora                 # show the jobs and stop
    paperSetup/scaling/submit_scaling.sh polaris strong-H48 weak-H24    # only these jobs
    DRYRUN=1 paperSetup/scaling/submit_scaling.sh aurora               # print the qsub lines

There is one job per group and size (`strong-H32`, …, `weak-H16`, …):

- A job asks for the largest node count of its setups and runs them in order of P. mpiexec places a smaller run on the first
  nodes of the job.
- Polaris: 6 jobs of up to 10 nodes, with 4–8 setups each.
- Aurora: node counts above 16 get their own job (e.g. `weak-H24-n64`), so 32-, 64- and 128-node allocations are not held
  during the small runs. That makes 18 jobs.
- A job skips setups whose log already has a TIMING line, so the chain can simply be restarted. `FORCE=1` reruns them.
- Other settings: `ACCOUNT` (default stabCNS), `QUEUE`, `WALLTIME` (default 1 h), `GPU_AWARE=1`, and `CHAIN=0` to submit
  everything at once (only for queues without the one-job limit).

**Kernels first, interactively.** One interactive node compiles the kernels into the cache that all later jobs read.

Polaris:

    qsub -I -A stabCNS -q debug -l select=1:system=polaris -l walltime=01:00:00 -l filesystems=home:eagle
    cd <path>/solvers/mps; module ...
    export OCCA_CACHE_DIR=$PWD/.occa_polaris
    mkdir -p runs/scaling/polaris/strong/strongpolarish32p4
    mpiexec -n 4 --ppn 4 --cpu-bind list:24-31:16-23:8-15:0-7 ./mpsMain paperSetup/scaling/polaris/strong/setupStrongPolarisH32P4Hex3D.rc

Aurora:

    qsub -I -A <project> -q debug -l select=1 -l walltime=01:00:00 -l filesystems=home:flare
    cd <path>/solvers/mps; module ...
    export OCCA_CACHE_DIR=$PWD/.occa_aurora ZE_FLAT_DEVICE_HIERARCHY=FLAT ONEAPI_DEVICE_SELECTOR=level_zero:gpu \
           ZE_ENABLE_PCI_ID_DEVICE_ORDER=1 MPIR_CVAR_ENABLE_GPU=0
    mkdir -p runs/scaling/aurora/strong/strongaurorah32p12
    mpiexec -n 12 --ppn 12 --cpu-bind=list:1-8:9-16:17-24:25-32:33-40:41-48:53-60:61-68:69-76:77-84:85-92:93-100 \
            ./mpsMain paperSetup/scaling/aurora/strong/setupStrongAuroraH32P12Hex3D.rc

### Ranks, cores and GPUs

**Polaris:** 4 ranks per node, `--cpu-bind list:24-31:16-23:8-15:0-7`. libParanumal gives local rank r GPU r, and on
Polaris GPU r is attached to the cores of NUMA domain 3−r (GPU0: cores 24–31, …, GPU3: cores 0–7; ALCF device affinity
table). The list therefore puts each rank next to its GPU. The earlier `--depth 8 --cpu-bind depth` placed every rank on the
NUMA domain farthest from its GPU, so every host-staged halo copy crossed domains. `NUMA_BIND=0` restores the old binding for
comparison.

**Aurora:** 12 ranks per node, one per GPU tile.

- *CPU:* the list binding of the ALCF guide for 12 ranks per node is
  `--cpu-bind=list:1-8:9-16:17-24:25-32:33-40:41-48:53-60:61-68:69-76:77-84:85-92:93-100`. That is 8 cores per rank,
  ranks 0–5 on socket 0 and 6–11 on socket 1, with cores 0 and 52 left to the OS. The guide warns that `--cpu-bind depth`
  with 12 ranks splits a rank across the sockets.
- *GPU:* the Aurora programming environment defaults to `ZE_FLAT_DEVICE_HIERARCHY=COMPOSITE`, i.e. 6 devices of 2 tiles.
  - ALCF's general recommendation is `gpu_tile_compact.sh`, which sets `ZE_AFFINITY_MASK=<gpu>.<tile>` per rank, so each
    rank sees one tile.
  - libParanumal instead picks device = local rank (`libs/core/platformDeviceConfig.cpp`). The job therefore sets
    `ZE_FLAT_DEVICE_HIERARCHY=FLAT`, which makes the 12 tiles 12 devices, plus `ZE_ENABLE_PCI_ID_DEVICE_ORDER=1`. Device
    2g+t is then GPU g, tile t, which is the same rank↔tile mapping as `gpu_tile_compact.sh`, and no mask is set.
  - `ONEAPI_DEVICE_SELECTOR=level_zero:gpu` leaves only the Level Zero GPU platform, so the DPCPP `PLATFORM NUMBER` 0 is
    the GPUs.
  - `GPU_BIND=compact` switches to `gpu_tile_compact.sh`. libParanumal then prints a harmless "oversubscribing device"
    warning on every rank, because it sees only one device per rank.
- *MPI:* `MPIR_CVAR_ENABLE_GPU` is 1 by default on Aurora. The job sets it to 0 unless `GPU_AWARE=1`, since the guide
  advises turning it off when it is not used.
- *Check once in the interactive session:* `sycl-ls` should list 12 `level_zero:gpu` devices with the variables above.
- *Thread model:* `DPCPP`. mps has not run on Aurora yet. If it fails, run
  `python3 make_setups.py --machines aurora --model OpenCL`. For OpenCL, check the platform number with `clinfo -l`, since
  `ONEAPI_DEVICE_SELECTOR` does not apply to OpenCL.

Logs: `runs/scaling/<machine>/{strong,weak}/<name>/<name>.log`, plus a `.time` file with the wall time of the whole run.
The PBS output is `sc_<mac>_<job>.o<id>` in `solvers/mps`.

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
