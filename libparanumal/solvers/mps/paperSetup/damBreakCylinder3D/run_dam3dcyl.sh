#!/bin/bash
# 3D dam break with a vertical cylinder (Marchandise & Remacle 2006, sec. 4.4; paper sec:damcyl3d), curved hexes on the cylinder.
#   paperSetup/damBreakCylinder3D/run_dam3dcyl.sh 20     # h = 0.2: 2048 hexes, one GPU (~45 min to t = 3 on a laptop T2000)
#   paperSetup/damBreakCylinder3D/run_dam3dcyl.sh 10     # h = 0.1: 13830 hexes (~3.7 GB GPU memory)
# Output: solvers/mps/runs/dam3dcyl/h<n>/ (log dam3dcyl_h<n>.log; interface .tri every 0.05, VTU every 0.1, ~360 MB each on h20).
# The log starts with "mesh: ... curved hexes" and "mesh: volume ..., cylinder wall area ..." (exact 13.3115044, 1.8849556).
# Stop: pkill -x mpsMain
set -e
n=${1:?usage: $0 20|10}
cd "$(dirname "$0")/../.."
S=paperSetup/damBreakCylinder3D/setupDamBreakCylinder3DH${n}Hex3D.rc
M=meshes/mrcyl_h${n}.msh
O=runs/dam3dcyl/h$n
[ -f $S ] || { echo "no setup $S"; exit 1; }
[ -f $M ] || python3 meshes/genTankCylinderHex.py $M 0.$n          # meshes are not in git
[ -x ./mpsMain ] || { echo "build mpsMain first (make -C ../.. mps)"; exit 1; }
mkdir -p $O
LOG=$O/dam3dcyl_h$n.log
echo "running $S, log $LOG"
nohup stdbuf -oL ./mpsMain $S > $LOG 2>&1 &
echo "pid $!"
