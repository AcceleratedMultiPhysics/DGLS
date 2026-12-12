#!/bin/bash
# Dam break of the paper (sec:dam), Navier slip walls l = h (the *Outer* setups; formerly level set wall slip OUTER),
# on one GPU. Run from anywhere:
#   paperSetup/damBreak/run_outer.sh 64      # h = 1/64:  about 112 000 steps to t = 3.5 (6-7 h on a laptop T2000)
#   paperSetup/damBreak/run_outer.sh 128     # h = 1/128: about 224 000 steps, 4x the elements (roughly 8x the h64 time)
#   RESUME=1 paperSetup/damBreak/run_outer.sh 64   # continue from the last checkpoint (written every 0.25)
# Output: solvers/mps/runs/dambreak/round_nav_h<n>/ (log dam_h<n>.log, VTU frames every 0.05, checkpoints).
# Copy those directories to the paper machine and run results/dambreak/make_paper_dam.sh <dir with round_nav_h*>.
set -e
n=${1:?usage: $0 64|128}
cd "$(dirname "$0")/../.."
S=paperSetup/damBreak/setupDamBreakRoundOuterH${n}Quad2D.rc
O=runs/dambreak/round_nav_h$n
[ -f $S ] || { echo "no setup $S"; exit 1; }
mkdir -p $O
if [ "${RESUME:-0}" = 1 ]; then
  [ -f $O/dam_h${n}_chk_0.chk ] || { echo "no checkpoint in $O"; exit 1; }
  R=$O/setup_resume.rc; cp $S $R
  printf '\n[RESTART FILE]\n%s\n' "$O/dam_h${n}_chk" >> $R
  S=$R; LOG=$O/dam_h${n}_resume$(date +%Y%m%d%H%M).log
else
  LOG=$O/dam_h$n.log
fi
echo "running $S, log $LOG"
nohup stdbuf -oL ./mpsMain $S > $LOG 2>&1 &
echo "pid $!"
