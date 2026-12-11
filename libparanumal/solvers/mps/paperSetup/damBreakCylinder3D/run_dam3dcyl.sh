#!/bin/bash
# 3D dam break with a vertical cylinder (Marchandise & Remacle 2006, sec. 4.4; paper sec:damcyl3d), curved hexes on the
# cylinder, open top (outflow; the level set of the air entering there is at least MPS_DAM_TOPPHI, data header).
#   paperSetup/damBreakCylinder3D/run_dam3dcyl.sh 20       # setupDamBreakCylinder3DH20Hex3D.rc (h 0.2, hc 0.1: 3136 hexes)
#   paperSetup/damBreakCylinder3D/run_dam3dcyl.sh 20NoSlip # the wall tests (20Node1 likewise), or 10, 0625, 15N3NoSlip, 15C05N3NoSlip, 15C05N3 (level set wall slip OUTER), 15C05N3Strong (strong no-slip) (N = 3)
# The mesh is generated from the "# mesh:" line of the setup if it is missing (meshes are not in git).
# Ranks: NP (default 2, one GPU per rank: with more than one rank each rank takes the GPU of its local rank number and
# DEVICE NUMBER is ignored); NP=1 runs a single ./mpsMain on DEVICE NUMBER.  RESUME=1 continues from <name>_chk_<rank>.chk
# (same NP as the run that wrote it).
# Output: the setup's OUTPUT FILE NAME, log <name>.log next to it.  Stop: pkill -x mpsMain
set -e
n=${1:?usage: $0 20|20NoSlip|20Node1|10|0625|15N3NoSlip|15C05N3NoSlip|15C05N3|15C05N3Strong}
cd "$(dirname "$0")/../.."
S=paperSetup/damBreakCylinder3D/setupDamBreakCylinder3DH${n}Hex3D.rc
[ -f $S ] || { echo "no setup $S"; exit 1; }
M=$(awk '/^\[MESH FILE\]/{getline; print; exit}' $S)
if [ ! -f $M ]; then
  ARGS=$(awk '/^# mesh:/{for(i=5;i<=NF;i++){if($i ~ /^\(/) break; printf "%s ", $i}; exit}' $S)
  python3 meshes/genTankCylinderHex.py $ARGS
fi
[ -x ./mpsMain ] || { echo "build mpsMain first (make -C ../.. mps)"; exit 1; }
OUT=$(awk '/^\[OUTPUT FILE NAME\]/{getline; print; exit}' $S)
mkdir -p $(dirname $OUT)
NP=${NP:-2}
if [ "${RESUME:-0}" = 1 ]; then
  [ -f ${OUT}_chk_0.chk ] || { echo "no checkpoint ${OUT}_chk_0.chk"; exit 1; }
  R=$(dirname $OUT)/setup_resume.rc; cp $S $R
  printf '\n[RESTART FILE]\n%s\n' "${OUT}_chk" >> $R
  S=$R; LOG=${OUT}_resume$(date +%Y%m%d%H%M).log
else
  LOG=$OUT.log
fi
echo "running $S on $NP rank(s), log $LOG"
if [ $NP = 1 ]; then
  nohup stdbuf -oL ./mpsMain $S > $LOG 2>&1 &
else
  nohup mpirun -np $NP stdbuf -oL ./mpsMain $S > $LOG 2>&1 &
fi
echo "pid $!"
