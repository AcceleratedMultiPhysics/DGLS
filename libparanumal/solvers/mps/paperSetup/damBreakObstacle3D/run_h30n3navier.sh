#!/bin/bash
# 3D dam break with obstacle, h = 0.03 m (h/2 of the coarse test), N = 3, Navier slip walls (l = h), on a workstation.
# Run from solvers/mps:   paperSetup/damBreakObstacle3D/run_h30n3navier.sh [NRANKS]
#   NRANKS = MPI ranks (default 2; rank r uses GPU r mod #GPUs, libs/core/platformDeviceConfig.cpp). GPU memory: about
#   20-25 GB in total (10-12 GB per rank).
# The mesh is generated if missing. Log, probes (every 1 ms) and interface triangles (every 0.1 s) go to
# runs/dam3dobs/dambreakobstacle3dh30n3navier/. Copy that folder back for postprocessing
# (results/dam3dobs/coarse_test/post_navier.py).
set -e
P=${1:-2}
D=paperSetup/damBreakObstacle3D
S=$D/setupDamBreakObstacle3DH30N3NavierHex3D.rc
M=meshes/dam3d_obs_h30.msh
[ -f $M ] || python3 meshes/genTankObstacleHex.py $M 0.03
OUT=runs/dam3dobs/dambreakobstacle3dh30n3navier
mkdir -p $OUT; cp $S $OUT/
if [ $P -gt 1 ]; then RUN="mpirun -n $P"; else RUN=""; fi
echo "$(date) start, $P rank(s), log $OUT/dambreakobstacle3dh30n3navier.log"
T0=$SECONDS
nohup $RUN stdbuf -oL ./mpsMain $S > $OUT/dambreakobstacle3dh30n3navier.log 2>&1 &
echo "pid $!; follow with: grep 'max|u|' $OUT/dambreakobstacle3dh30n3navier.log | tail"
