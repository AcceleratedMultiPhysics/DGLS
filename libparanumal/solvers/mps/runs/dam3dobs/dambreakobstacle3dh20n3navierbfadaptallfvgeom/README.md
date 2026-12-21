# 3D dam break with obstacle (Kleefsman), h = 0.02 m, on Lonestar6

The same model and numerics as the h = 0.04 m desktop run that is in the paper. The mesh is twice as fine:
422,262 hexahedra at N = 3, run on 24 A100 GPUs (8 nodes × 3), about 17,600 elements per GPU, from t = 0 to 6 s.

| file | what it is |
|---|---|
| `setupDamBreakObstacleH20N3NavierBFAdaptAllFVGeomHex3D.rc` | the setup (all physical and numerical settings) |
| `job_ls6.slurm` | the Lonestar6 job: 8 nodes, 48 h, stop and continue from a checkpoint |
| `../../../../../scripts/lonestar6/` | modules (`env.sh`), build settings (`build.mk`), GPU/CPU binding, a general job |

All commands below start in `libparanumal/` or `libparanumal/solvers/mps/`, as written.

## 1. Get the code (once)

Work in `$WORK` (1 TB, not purged) or `$SCRATCH` (no quota, but **files not accessed for 10 days are purged**).
`$HOME` is only 10 GB: keep nothing large there.

```bash
cd $WORK
git clone git@github.com:AcceleratedMultiPhysics/DGLS.git
cd DGLS/libparanumal
```

## 2. Build (once, and after every `git pull` that changes code)

On a login node:

```bash
cd $WORK/DGLS/libparanumal
scripts/build.sh lonestar6          # = source scripts/lonestar6/env.sh; make mps -j16
```

- The first build also builds OCCA (`occa/build/install`), which takes a few minutes.
- If a module is not found, `module spider cuda` (or `gcc`, `mkl`) lists the versions. Choose one before
  building, e.g. `export LS6_CUDA=cuda/12.2`. The variables are `LS6_GCC`, `LS6_CUDA`, `LS6_MKL`.
- Later rebuilds: `source scripts/lonestar6/env.sh; cd solvers/mps; make -j16`.
- If you change modules or OCCA flags: `make realclean` first.
- If the job stops with `Illegal instruction`, the login node's CPU differs from the GPU nodes' (the build
  uses `-march=native`). Then build on a GPU node: `idev -p gpu-a100-dev -N 1 -t 01:00:00`, then `make realclean`
  and `scripts/build.sh lonestar6` there.

## 3. Mesh (once, 4 s)

```bash
cd $WORK/DGLS/libparanumal/solvers/mps
python3 meshes/genTankObstacleHex.py meshes/dam3d_obs_h20.msh 0.02
#   -> 163 x 51 x 51 grid, 422262 hexes
```

The mesh is not in git. If `python3` lacks numpy: `module load python3`.

## 4. Short test first (gpu-a100-dev, 1 hour)

This test checks the build, the GPUs, the kernel compilation and the time per step before the long job.

```bash
cd $WORK/DGLS/libparanumal/solvers/mps
sbatch -A <allocation> -p gpu-a100-dev -N 2 -n 6 -t 01:00:00 \
  --export=ALL,RESTART=none,CHECKPOINT_MARGIN=10 \
  runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom/job_ls6.slurm
```

- The test runs on 6 GPUs. The dev queue allows at most 2 nodes. It stops after 50 minutes and writes a
  checkpoint for 6 ranks.
- **Delete the test's outputs before the real run.** Its checkpoint can't be used with 24 ranks, and the job
  would refuse to start:
  ```bash
  cd runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom
  rm -f dambreakobstacle3dh20n3navierbfadaptallfvgeom_*.tri dambreakobstacle3dh20n3navierbfadaptallfvgeom_probes.txt \
        dambreakobstacle3dh20n3navierbfadaptallfvgeom_chk_*
  ```
- From the test, look at:
  - `dam3d_h20_<jobid>.out`: modules, ranks and the line `lonestar6: ... CHECKPOINT WALLTIME ...`;
  - `runs/.../dambreakobstacle3dh20n3navierbfadaptallfvgeom_<jobid>.log`: the solver log. Each report line
    reads `time (step): ...`. Steps per hour ≈ (last step) / (minutes run − compile time) × 60. The first run
    compiles the kernels (a few minutes); later runs reuse `.occa_lonestar6/`.
- The whole run needs roughly 380,000 steps: the h = 0.04 run took 190,000 steps to reach 6 s, and the time
  step here is half as large. At 4× more elements per GPU than in the test, divide the test's rate by about 4
  to estimate the production rate.

## 5. Production run (gpu-a100, 8 nodes, 48 h per job)

```bash
cd $WORK/DGLS/libparanumal/solvers/mps
sbatch -A <allocation> runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom/job_ls6.slurm
```

- The job stops 30 minutes before its 48 h limit (`CHECKPOINT WALLTIME`), writes the checkpoint and exits.
- **To continue, submit the same command again.** The job finds the checkpoint and restarts from it
  (`restart '...chk'` in the `.out` file). Repeat until the log shows `6.00000`.
- You can queue the next job to start only after the current one ends:
  `sbatch -A <allocation> -d afterany:<jobid> runs/.../job_ls6.slurm`.
- A restart needs the same 24 ranks: don't change `-N 8 -n 24`.
- Start again from t = 0 (discarding the run): `--export=ALL,RESTART=none`. Delete the old outputs first
  (the commands in step 4).
- Check a running job:
  ```bash
  squeue -u $USER
  tail -2 runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom/*_<jobid>.log
  ```

### Checkpoint data (kept small)

- There is **one** checkpoint set, `dambreakobstacle3dh20n3navierbfadaptallfvgeom_chk_<rank>.chk`, 24 files,
  about 5 GB in total.
- It is written at t = 1, 2, …, 6 s and at the walltime stop, and each write **overwrites** the previous set
  (`CHECKPOINT KEEP FALSE`). Each file is first written as `.chk.tmp` and then renamed.
- If the job script reports leftover `.tmp` files, a write was interrupted. Look in the last log for the
  last `checkpoint written` line before continuing.
- After the run reaches 6 s, the checkpoint is no longer needed: delete it (`rm *_chk_*.chk`).

## 6. Outputs

All outputs are in `runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom/`.

| file | content | size |
|---|---|---|
| `..._<rank>_<index>.tri` | water–air interface (triangles) of each rank, every 0.05 s (index 0…120 = t 0…6 s) | ~3–4 GB in all |
| `..._probes.txt` | gauges H1–H4 and pressure sensors P1–P8, every 1 ms (appended across restarts) | ~10 MB |
| `..._<jobid>.log` | solver log of each job: settings, time, dt, max\|u\|, volume, iterations | small |
| `..._chk_<rank>.chk` | the restart checkpoint (see above) | ~5 GB |
| `dam3d_h20_<jobid>.out` (in `solvers/mps`) | job output: environment, restart, exit | small |

- Restarts continue the `.tri` numbering and append to the probe file, so a run split over several jobs
  gives one continuous series.
- No full field files are written (`OUTPUT TO FILE FALSE`).

## 7. Copy back for post-processing

Copy everything except the checkpoint, for the plots, renders and the paper (as for h = 0.04):

```bash
# on the laptop/desktop
rsync -av --exclude '*.chk' --exclude '*.tmp' \
  <user>@ls6.tacc.utexas.edu:$WORK/DGLS/libparanumal/solvers/mps/runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom/ \
  ~/Desktop/multiphase/libparanumal/solvers/mps/runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom/
```

On the remote side, `$WORK` must be the expanded path: run `echo $WORK` on Lonestar6.

## Settings that differ from the h = 0.04 run

| setting | h = 0.04 | h = 0.02 |
|---|---|---|
| `MESH FILE` | `meshes/dam3d_obs_h40.msh` (57,289 hexes) | `meshes/dam3d_obs_h20.msh` (422,262 hexes) |
| `TIME STEP` (upper cap of the adaptive dt) | 1.11805e-4 | 5.59025e-5 |
| `WALL SLIP LENGTH` (= h) | 0.04 | 0.02 |
| `FINAL TIME` | 2 (then restarted to 6) | 6 |
| `CHECKPOINT INTERVAL` / `KEEP` | 0.1 / TRUE | 1.0 / FALSE |
| `THREAD MODEL` | CUDA | CUDA |

Everything else is identical: geometric density interpolation, subcell FV in all band elements, Navier slip,
backflow stabilization, CFL 0.2, `PROPERTY THICKNESS 6`, IPDG, SPLIT, 1 pressure iteration.
