#!/bin/bash
# Rising bubble test case 2 on h=1/160 (sec:hysing), explicit viscosity, 2 MPI ranks = 2 GPUs (rank r uses GPU r).
#   paperSetup/risingBubble/run_tc2_h160.sh            # start (about 384 000 steps to t = 3)
#   RESUME=1 paperSetup/risingBubble/run_tc2_h160.sh   # continue from the last checkpoint (every 0.05; needs 2 ranks again)
#   NP=1 ...                                           # one GPU instead (checkpoints are per rank: do not mix NP)
# Output: solvers/mps/runs/risingBubble/tc2_h160/ (log tc2_h160.log at every 0.05, field files every 0.5, checkpoints).
# Copy the logs (and the .pvtu/.vtu frames) to the paper machine.
# Laptop timing (1 T2000): 1.48 s/step -> ~6.6 days; on 2 faster GPUs expect well under half of that.
set -e
cd "$(dirname "$0")/../.."
NP=${NP:-2}
S=paperSetup/risingBubble/setupRisingBubbleTC2H160Quad2D.rc
O=runs/risingBubble/tc2_h160
M=meshes/hysing_h160.msh
[ -f $M ] || python3 meshes/genRectQuad.py $M 0 1 0 2 160 320 1 4 1 4      # same recipe as hysing_h{20,40,80}.msh
[ -x ./mpsMain ] || { echo "build mpsMain first (make -C ../.. mps)"; exit 1; }
mkdir -p $O
if [ "${RESUME:-0}" = 1 ]; then
  [ -f $O/tc2_h160_chk_0.chk ] || { echo "no checkpoint in $O"; exit 1; }
  R=$O/setup_resume.rc; cp $S $R
  printf '\n[RESTART FILE]\n%s\n' "$O/tc2_h160_chk" >> $R
  S=$R; LOG=$O/tc2_h160_resume$(date +%Y%m%d%H%M).log
else
  LOG=$O/tc2_h160.log
fi
echo "running $S on $NP ranks, log $LOG"
nohup mpirun -np $NP stdbuf -oL ./mpsMain $S > $LOG 2>&1 &
echo "pid $!"
