#!/bin/bash
# 3D dam break with obstacle, h = 0.03 m (h/2 of the coarse test), N = 3, Navier slip walls (l = h), on a workstation.
# Run from solvers/mps:   paperSetup/damBreakObstacle3D/run_h30n3navier.sh [NRANKS]
#   NRANKS = MPI ranks (default 2; rank r uses GPU r mod #GPUs, libs/core/platformDeviceConfig.cpp). GPU memory: about
#   20-25 GB in total (10-12 GB per rank).
# The top z = 1 is the open p = 0 outflow. The mesh is generated if missing. Log, probes (every 1 ms) and interface
# triangles (every 0.1 s) go to runs/dam3dobs/dambreakobstacle3dh30n3navier/. Copy that folder back for postprocessing
# (results/dam3dobs/coarse_test/post_navier.py).
set -e
P=${1:-2}
D=paperSetup/damBreakObstacle3D
S=$D/setupDamBreakObstacle3DH30N3NavierHex3D.rc
M=meshes/dam3d_obs_h30.msh
N=dambreakobstacle3dh30n3navier
[ -f $D/probes_kleefsman.txt ] || { echo "missing $D/probes_kleefsman.txt (copy it, run from solvers/mps)"; exit 1; }
[ -f okl/mpsWallNavier.okl ] || { echo "missing okl/mpsWallNavier.okl (copy the Navier slip code and rebuild)"; exit 1; }
[ -f $M ] || python3 meshes/genTankObstacleHex.py $M 0.03
OUT=runs/dam3dobs/$N
mkdir -p $OUT; cp $S $OUT/
if [ $P -gt 1 ]; then RUN="mpirun -n $P"; else RUN=""; fi
echo "$(date) start, $P rank(s), log $OUT/$N.log"
nohup $RUN stdbuf -oL ./mpsMain $S > $OUT/$N.log 2>&1 &
echo "pid $!; follow with: grep 'max|u|' $OUT/$N.log | tail"
