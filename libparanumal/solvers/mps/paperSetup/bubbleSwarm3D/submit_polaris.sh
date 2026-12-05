#!/bin/bash
# Submit bubble swarm runs on Polaris (from solvers/mps), one job per setup, 4 ranks (GPUs) per node:
#   paperSetup/bubbleSwarm3D/submit_polaris.sh                   # all production runs with their default rank counts
#   paperSetup/bubbleSwarm3D/submit_polaris.sh N64L8H8 [P]       # one run, optionally on P ranks
# Default ranks: N1L2H8 1, N8L4H8 1, N64L8H8 4, N64L8H16 32, N512L16H8 32 (about 18 GB per A100).
# Environment: QUEUE (default preemptable) for up to MAXSMALL (10) nodes, QUEUE_LARGE (default prod) above; check the
# node limits with qstat -Q. WALLTIME (default 04:00:00 up to 4 ranks, 08:00:00 above). DRYRUN=1 prints the commands.
set -e
D=paperSetup/bubbleSwarm3D
QUEUE=${QUEUE:-preemptable}; QUEUE_LARGE=${QUEUE_LARGE:-prod}; MAXSMALL=${MAXSMALL:-10}
declare -A RANKS=([N1L2H8]=1 [N8L4H8]=1 [N64L8H8]=4 [N64L8H16]=32 [N512L16H8]=32)
submit () {
  local c=$1 P=$2
  local NODES=$(( (P + 3) / 4 ))
  local Q=$QUEUE; [ $NODES -gt $MAXSMALL ] && Q=$QUEUE_LARGE
  local W=${WALLTIME:-$([ $P -le 4 ] && echo 04:00:00 || echo 08:00:00)}
  local CMD="qsub -q $Q -l select=${NODES}:system=polaris -l walltime=$W -N swarm_$c -v SETUP=$D/setupBubbleSwarm${c}Hex3D.rc,NRANKS=$P $D/pbs_swarm.sh"
  echo "$CMD"; [ "${DRYRUN:-0}" = 1 ] || $CMD
}
if [ $# -gt 0 ]; then submit $1 ${2:-${RANKS[$1]}}; exit 0; fi
for c in N1L2H8 N8L4H8 N64L8H8 N64L8H16 N512L16H8; do submit $c ${RANKS[$c]}; done
