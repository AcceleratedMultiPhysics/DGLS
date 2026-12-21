# Building and running on clusters

One folder per machine:

| folder | machine | GPUs per node | thread model | scheduler |
|---|---|---|---|---|
| `polaris/` | Polaris (ALCF) | 4 × NVIDIA A100 40 GB | CUDA | PBS |
| `lonestar6/` | Lonestar6 (TACC), gpu-a100 nodes | 3 × NVIDIA A100 40 GB | CUDA | Slurm (`ibrun`) |
| `truba/` | TRUBA / ARF (TÜBİTAK ULAKBİM) | per partition | CUDA | Slurm |

Each folder has:

- `env.sh`: the modules. Source it before building and in every job; it also sets `LIBP_CLUSTER`.
- `build.mk`: the build settings (compilers, BLAS, OCCA backends). `make.top` includes
  `scripts/$LIBP_CLUSTER/build.mk` when `LIBP_CLUSTER` is set.
- `job.pbs` / `job.slurm`: a job that runs one setup with one MPI rank per GPU and the CPU
  binding of the machine.

`common.sh` holds the helpers of the job scripts.

## Build

On the machine, from the `libparanumal` directory:

```bash
scripts/build.sh polaris            # or lonestar6, truba
```

This is the same as

```bash
source scripts/polaris/env.sh
make mps -j16
```

The first build also builds the `occa` submodule with CMake into `occa/build/install`, with the backends listed
in `build.mk`. Later, `make` from `solvers/mps` is enough once `env.sh` is sourced. If you change the OCCA flags,
or the tree was built for another machine, start clean: `make realclean` (CMake keeps cached values in
`occa/build`).

Settings use `?=`, so the first assignment wins:

```
make VAR=x  >  environment  >  scripts/<cluster>/build.mk  >  make.top
```

e.g. `make mps LIBP_BLAS_DIR=$HOME/OpenBLAS/lib` for another BLAS.

Kernels are compiled at run time on the compute node, so the build itself does not need a GPU (except on TRUBA,
see below). To check OCCA and the devices on a compute node:

```bash
LD_LIBRARY_PATH=$PWD/occa/build/install/lib:$LD_LIBRARY_PATH ./occa/build/install/bin/occa info
```

## Run

Submit from `solvers/mps`, with the setup as a variable:

```bash
cd solvers/mps
qsub -v SETUP=setups/setupRisingBubbleTC1Hex3D.rc ../../scripts/polaris/job.pbs
sbatch -A <account> --export=ALL,SETUP=setups/setupRisingBubbleTC1Hex3D.rc ../../scripts/truba/job.slurm
sbatch -A <allocation> --export=ALL,SETUP=setups/setupRisingBubbleTC1Hex3D.rc ../../scripts/lonestar6/job.slurm
```

Nodes, queue and walltime are set on the command line as usual (`-l select=2 -q prod -l walltime=06:00:00`,
`sbatch -N 2 -t 06:00:00`); `NRANKS` changes the rank count (PBS). Meshes are not in the repository: generate
the one a setup needs first (the command is in the setup's header).

The example setups use `[THREAD MODEL] CUDA`. The job writes a copy of the setup with the machine's thread model
to `.run/` and runs that copy, so the same setup runs everywhere. Compiled kernels are cached in
`.occa_<cluster>/` next to it; the first run of a setup compiles them (a few minutes), later runs reuse them.

libParanumal gives each rank the GPU whose number is its local rank on the node; the job scripts set up the
devices and the CPU binding so that this is also the GPU closest to the rank's cores.

## Polaris

- Account `stabCNS`; queues `debug` (1–2 nodes, 1 h), `debug-scaling` (1–10 nodes, 1 h), `prod`, `preemptable`.
- GPU r is next to cores 24–31, 16–23, 8–15, 0–7 (r = 0..3), so the job binds rank r to those cores
  (`--cpu-bind list:24-31:16-23:8-15:0-7`).
- BLAS is the group's OpenBLAS in `/home/karakusa/OpenBLAS` (read access needed).
- Interactive: `qsub -I -A stabCNS -q debug -l select=1 -l walltime=01:00:00 -l filesystems=home:eagle`, then
  `source ../../scripts/polaris/env.sh` and
  `mpiexec -n 4 --ppn 4 --cpu-bind list:24-31:16-23:8-15:0-7 ./mpsMain <setup.rc>` (setup with `CUDA`).

## Lonestar6

- Queues `gpu-a100` (≤ 8 nodes, 48 h), `gpu-a100-dev` (≤ 2 nodes, 2 h), `gpu-a100-small` (1 GPU, 48 h); `qlimits`
  shows the current limits. A node always comes with its 3 GPUs: use `-N <nodes> -n <3 × nodes>`, no `--gres`.
- Launch with `ibrun` (not mpirun/mpiexec). `binding.sh` pins local rank 0 to core 0 (GPU 0 is on socket 0) and
  ranks 1, 2 to cores 64, 96 (GPUs 1, 2 are on socket 1).
- Modules: gcc, Intel MPI, cuda, mkl (BLAS/LAPACK), cmake. Versions can be chosen with `LS6_GCC`, `LS6_CUDA`,
  `LS6_MKL` before sourcing `env.sh`.
- Run in `$WORK` or `$SCRATCH` (purged after 10 days without access); `$HOME` is 10 GB.
- Example of a long run with automatic stop and restart: `solvers/mps/runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom/`
  (`job_ls6.slurm`, `README.md`).

## TRUBA

- Build in an interactive job on the GPU partition you will run on: `-march=native` code built on a login node
  can stop with an illegal instruction on a compute node. From `/arf/scratch/<user>`:

  ```bash
  srun -p debug -C barbun-cuda -N 1 -n 1 -c 20 --gres=gpu:1 -A <account> --time=01:00:00 --pty bash -i
  scripts/build.sh truba
  ```

  (replace `barbun-cuda` by the partition you use).
- In `job.slurm`, set the partition (`-p`) and the GPUs per node (`--gres=gpu:N` with `--ntasks-per-node=N`) for
  that partition.

## Adding a machine

Copy one of the folders to `scripts/<name>/`, set `LIBP_CLUSTER=<name>` in its `env.sh`, and set in `build.mk`
only what differs from `make.top`: `LIBP_ARCH` (`GNU` or `INTEL`), `LIBP_CC`/`LIBP_CXX`/`LIBP_LD`,
`LIBP_BLAS_DIR` and `LIBP_BLAS_LIB`, `LIBP_OCCA_CMAKE_FLAGS` (OCCA backends) and `LIBP_OCCA_JOBS`, or `OCCA_DIR`
for an existing OCCA (>= 2.0) install.
