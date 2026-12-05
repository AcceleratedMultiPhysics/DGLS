#!/bin/bash
# Submit 3D Rayleigh-Taylor runs on Polaris (from solvers/mps), one job per setup, 4 ranks (GPUs) per node:
#   paperSetup/rayleighTaylor3D/submit_polaris.sh strong H16             # all setupRT3DStrongH16P*Hex3D.rc
#   paperSetup/rayleighTaylor3D/submit_polaris.sh weak H64 16 32 64      # only these rank counts
#   paperSetup/rayleighTaylor3D/submit_polaris.sh contour H64 16         # contour run on 16 ranks (default 1/4/16)
# nodes = ceil(P/4). Environment:
#   QUEUE        queue for jobs up to MAXSMALL nodes (default preemptable)
#   QUEUE_LARGE  queue for larger jobs (default prod; the preemptable queue is limited in nodes, check qstat -Q)
#   MAXSMALL     largest node count sent to QUEUE (default 10)
#   WALLTIME     default 00:30:00 for strong/weak (setup, kernel loading, 120 steps), 01:00:00 / 02:00:00 / 04:00:00
#                for the contour runs H16 / H32 / H64
#   DRYRUN=1     print the qsub commands only
set -e
GROUP=$1; SIZE=$2; shift 2 || { echo "usage: $0 strong|weak|contour H16|H32|H64 [P ...]"; exit 1; }
D=paperSetup/rayleighTaylor3D
QUEUE=${QUEUE:-preemptable}
QUEUE_LARGE=${QUEUE_LARGE:-prod}
MAXSMALL=${MAXSMALL:-10}

submit () {  # setup file, ranks, walltime
  local f=$1 P=$2 W=$3
  local NODES=$(( (P + 3) / 4 ))
  local Q=$QUEUE; [ $NODES -gt $MAXSMALL ] && Q=$QUEUE_LARGE
  local CMD="qsub -q ${Q} -l select=${NODES}:system=polaris -l walltime=${W} -N rt3d_$(basename $f .rc | sed 's/setupRT3D//;s/Hex3D//') -v SETUP=${f},NRANKS=${P} ${D}/pbs_rt3d.sh"
  echo "$CMD"
  [ "${DRYRUN:-0}" = 1 ] || $CMD
}

if [ "$GROUP" = contour ]; then
  f=${D}/contour/setupRT3DContour${SIZE}Hex3D.rc
  case $SIZE in H16) P=${1:-1}; W=${WALLTIME:-01:00:00};; H32) P=${1:-4}; W=${WALLTIME:-02:00:00};; *) P=${1:-16}; W=${WALLTIME:-04:00:00};; esac
  submit $f $P $W
  exit 0
fi

KIND=$(echo ${GROUP:0:1} | tr a-z A-Z)${GROUP:1}
for f in $(ls ${D}/${GROUP}/setupRT3D${KIND}${SIZE}P*Hex3D.rc | sort -V); do
  P=$(basename $f | sed -E 's/.*P([0-9]+)Hex3D.rc/\1/')
  if [ $# -gt 0 ] && ! [[ " $* " == *" $P "* ]]; then continue; fi
  submit $f $P ${WALLTIME:-00:30:00}
done
