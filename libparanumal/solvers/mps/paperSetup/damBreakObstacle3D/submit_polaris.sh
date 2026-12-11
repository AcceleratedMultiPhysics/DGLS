#!/bin/bash
# Submit the 3D dam break with obstacle on Polaris (from solvers/mps):
#   paperSetup/damBreakObstacle3D/submit_polaris.sh H30 [P]     # h = 0.03 m, default 4 ranks (1 node)
#   paperSetup/damBreakObstacle3D/submit_polaris.sh H15 [P]     # h = 0.015 m, default 32 ranks (8 nodes)
#   paperSetup/damBreakObstacle3D/submit_polaris.sh H30N3Navier # h = 0.03 m, N = 3, Navier slip walls (l = h), 4 ranks
# The mesh is generated first if missing (meshes/genTankObstacleHex.py). Environment: QUEUE (default preemptable) up to
# MAXSMALL (10) nodes, QUEUE_LARGE (default prod) above; WALLTIME (default 08:00:00); DRYRUN=1 prints the command.
set -e
D=paperSetup/damBreakObstacle3D
TAG=${1:?usage: $0 H30|H15|H30N3Navier [P]}
case $TAG in H30*) H=0.03; P=${2:-4};; H15*) H=0.015; P=${2:-32};; *) echo "H30, H15, H30N3Navier"; exit 1;; esac
M=meshes/dam3d_obs_$(echo ${TAG:0:3} | tr A-Z a-z).msh
[ -f $M ] || python3 meshes/genTankObstacleHex.py $M $H
NODES=$(( (P + 3) / 4 )); Q=${QUEUE:-preemptable}; [ $NODES -gt ${MAXSMALL:-10} ] && Q=${QUEUE_LARGE:-prod}
CMD="qsub -q $Q -l select=${NODES}:system=polaris -l walltime=${WALLTIME:-08:00:00} -N dam3d_$TAG -v SETUP=$D/setupDamBreakObstacle3D${TAG}Hex3D.rc,NRANKS=$P $D/pbs_dam3d.sh"
echo "$CMD"; [ "${DRYRUN:-0}" = 1 ] || $CMD
