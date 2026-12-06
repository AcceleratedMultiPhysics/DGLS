#!/bin/bash
# Submit one 3D rising bubble run on Polaris (run from solvers/mps):
#   paperSetup/risingBubble3D/submit_polaris.sh TC1|TC2|TC2Impl H32|H64 [test]
# h=1/32: 1 node (4 ranks); h=1/64: 2 nodes (8 ranks). Every job continues from the run's own last checkpoint
# (CONTINUE=1), so the same command resubmits a preempted or timed-out run; it stops CHKMARGIN hours before the walltime
# with a checkpoint. Environment overrides: WALL (hh:mm:ss), QUEUE (default preemptable), CHKMARGIN (h; default 10% of
# the walltime, between 0.1 and 0.5 h).
set -e
TC=${1:?TC1, TC2 or TC2Impl}; H=${2:?H32 or H64}; TEST=${3:-}
D=paperSetup/risingBubble3D
SUF=""; [ "${TEST}" = test ] && SUF=Test
SETUP=${D}/setupRisingBubble3D${TC}${H}${SUF}Hex3D.rc
[ -f ${SETUP} ] || { echo "no setup ${SETUP}"; exit 1; }
case ${H} in
  H32) NODES=1 ;;
  H64) NODES=2 ;;
  *) echo "H32 or H64"; exit 1 ;;
esac
NRANKS=$((4*NODES))
# default walltimes (rough estimates; the *Test runs give the real cost per step: set WALL from them). TC2 H64 is
# ~180k steps: it needs several jobs, each continuing from the last checkpoint (same command again).
if [ "${TEST}" = test ]; then DEF=01:00:00; else
  case ${TC}${H} in
    TC1H32) DEF=03:00:00 ;;  TC1H64) DEF=12:00:00 ;;
    TC2H32) DEF=12:00:00 ;;  TC2H64) DEF=72:00:00 ;;  TC2ImplH64) DEF=48:00:00 ;;
  esac
fi
WALL=${WALL:-$DEF}
QUEUE=${QUEUE:-preemptable}
IFS=: read hh mm ss <<< "${WALL}"
W=$(python3 -c "print(int('${hh}') + int('${mm}')/60)")
CHKWALL=$(python3 -c "w=$W; m=${CHKMARGIN:-min(0.5, max(0.1, 0.1*w))}; print(round(max(0.05, w - m), 2))")
echo "qsub ${SETUP}: ${NODES} node(s), ${NRANKS} ranks, walltime ${WALL}, checkpoint+stop after ${CHKWALL} h, queue ${QUEUE}"
qsub -q ${QUEUE} -l select=${NODES}:system=polaris -l walltime=${WALL} -N rb3d_${TC}${H}${TEST} \
     -v SETUP=${SETUP},NRANKS=${NRANKS},CHKWALL=${CHKWALL},CONTINUE=1 ${D}/pbs_rb3d.sh
