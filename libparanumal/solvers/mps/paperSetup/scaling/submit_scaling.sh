#!/bin/bash
# Submit the scaling runs of one machine (run from solvers/mps), ONE JOB PER NODE COUNT, each running all strong and weak
# setups that need that many nodes (sizes and rank counts in runs_table.txt):
#
#   paperSetup/scaling/submit_scaling.sh polaris 1              # first: the one-node job (also compiles the kernels)
#   paperSetup/scaling/submit_scaling.sh polaris 2 4 8 16       # then the larger node counts
#   paperSetup/scaling/submit_scaling.sh aurora all             # every node count of the machine
#   GROUP=weak SIZE=H24 paperSetup/scaling/submit_scaling.sh aurora 1 2 4   # only these setups
#
# Environment:
#   ACCOUNT      PBS project (default stabCNS)
#   QUEUE        default debug-scaling for every job
#   MAXNODES     largest node count submitted (default the debug-scaling limit: polaris 10, aurora 31); larger node
#                counts are skipped with a note (raise MAXNODES together with QUEUE=prod to run them)
#   WALLTIME     default 01:00:00 (a job runs up to ~10 setups of a few minutes each: mesh, setup, 120 steps)
#   GROUP=strong|weak, SIZE=H32 ...   restrict the setups;  GPU_AWARE=1 for GPU-aware MPI builds
#   DRYRUN=1     print the qsub commands only
# A finished run (log with a TIMING line) is skipped when a job is resubmitted; FORCE=1 reruns it.
set -e
MACH=$1; shift || true
case ${MACH} in
  polaris) GPN=4;  MX=${MAXNODES:-10}; SEL=":system=polaris"; FS=home:eagle;;
  aurora)  GPN=12; MX=${MAXNODES:-31}; SEL="";               FS=home:flare;;
  *) echo "usage: $0 polaris|aurora <nodes ...|all>"; exit 1;;
esac
Q=${QUEUE:-debug-scaling}
D=paperSetup/scaling/${MACH}
[ -x ./mpsMain ] || echo "warning: ./mpsMain not found (run from solvers/mps after building)"

nodes_of () {  # setup -> node count
  local P=$(basename $1 | sed -E 's/.*P([0-9]+)Hex3D.rc/\1/'); echo $(( (P + GPN - 1) / GPN ))
}
ALL=$(ls ${D}/${GROUP:-*}/setup*${SIZE:-}P*Hex3D.rc 2>/dev/null | sort -V)
LIST=$*; [ "${LIST}" = all ] || [ -z "${LIST}" ] && LIST=$(for f in ${ALL}; do nodes_of $f; done | sort -n -u)

for N in ${LIST}; do
  S=""; for f in ${ALL}; do [ $(nodes_of $f) = ${N} ] && S="${S:+$S:}$f"; done
  [ -z "$S" ] && { echo "no setups for ${N} node(s)"; continue; }
  if [ ${N} -gt ${MX} ]; then echo "skip ${N} nodes: above MAXNODES=${MX} (debug-scaling limit)"; continue; fi
  CMD="qsub -A ${ACCOUNT:-stabCNS} -q ${Q} -l select=${N}${SEL} -l walltime=${WALLTIME:-01:00:00} -l filesystems=${FS}
       -N sc_${MACH:0:3}_n${N} -v MACHINE=${MACH},SETUPS=${S},GPU_AWARE=${GPU_AWARE:-0},FORCE=${FORCE:-0}
       paperSetup/scaling/pbs_scaling.sh"
  echo "${N} node(s), $(echo $S | tr ':' '\n' | wc -l) setups: "$CMD
  [ "${DRYRUN:-0}" = 1 ] || $CMD
done
