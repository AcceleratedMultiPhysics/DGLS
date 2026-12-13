#!/bin/bash
# Submit the scaling runs of one machine (run from solvers/mps). The debug-scaling queue allows only ONE job per user
# (running, accruing or queued) on both Polaris and Aurora (ALCF user guide, 2026-12), so the runs are packed into a few
# jobs and submitted ONE AFTER THE OTHER: qsub -W block=true waits until a job has finished before the next is submitted.
# Start the chain on a login node in the background (it only waits):
#
#   nohup paperSetup/scaling/submit_scaling.sh polaris > scaling_polaris_submit.log 2>&1 &
#   nohup paperSetup/scaling/submit_scaling.sh aurora  > scaling_aurora_submit.log 2>&1 &
#   paperSetup/scaling/submit_scaling.sh polaris strong-H48 weak-H24    # only these jobs
#   LIST=1 paperSetup/scaling/submit_scaling.sh aurora                  # show the jobs (nodes, setups, queue) and stop
#
# Jobs: one per group and size (strong-H32, strong-H48, ..., weak-H16, ...), and one per rank count for the load sweep
# (load-P1, load-P4, load-P8). A job asks for the largest node count of its
# setups and runs them in order of P; mpiexec puts a run with fewer ranks on the first nodes of the job. Node counts above
# BUCKET (Aurora 16) get a job of their own (e.g. weak-H24-n64), so large allocations are not held during the small runs.
# Queues (ALCF user guide): Polaris debug-scaling 1-10 nodes; Aurora debug-scaling 2-256 nodes, debug 1-2 nodes; 1 h max.
#
# Environment:
#   ACCOUNT      PBS project (default stabCNS)
#   QUEUE        default debug-scaling (Aurora jobs of 1 node: debug)
#   CHAIN=0      submit all jobs at once without waiting (only for queues without the one-job limit)
#   WALLTIME     default 01:00:00 (the debug-scaling maximum)
#   GPU_AWARE=1  GPU-aware MPI build;  FORCE=1  rerun setups that already have a TIMING line
#   INTERACTIVE=1  run the selected jobs' setups directly inside an interactive allocation (qsub -I), no qsub
#   MPS_PROFILE=1  section times of the step in every log (PROFILE lines; adds a device sync per section)
#   DRYRUN=1     print the qsub lines only
set -e
MACH=$1; shift || true
ONLY="$*"
case ${MACH} in
  polaris) GPN=4;  SEL=":system=polaris"; FS=home:eagle; BUCKET=${BUCKET:-10};;
  aurora)  GPN=12; SEL="";               FS=home:flare; BUCKET=${BUCKET:-16};;
  *) echo "usage: $0 polaris|aurora [job ...]"; exit 1;;
esac
D=paperSetup/scaling/${MACH}
[ -x ./mpsMain ] || echo "warning: ./mpsMain not found (run from solvers/mps after building)"

nodes_of () { local P=$(basename $1 | sed -E 's/.*P([0-9]+)Hex3D.rc/\1/'); echo $(( (P + GPN - 1) / GPN )); }

# jobs: "<name> <nodes> <setup:setup:...>"
JOBS=()
for g in strong weak; do
  for H in $(ls ${D}/${g}/*.rc 2>/dev/null | sed -E 's/.*(H[0-9]+)P.*/\1/' | sort -u -V); do
    small=""; mx=0; large=()
    for f in $(ls ${D}/${g}/setup*${H}P*Hex3D.rc | sort -V); do
      n=$(nodes_of $f)
      if [ $n -le ${BUCKET} ]; then small="${small:+$small:}$f"; [ $n -gt $mx ] && mx=$n; else large+=("$n $f"); fi
    done
    [ -n "$small" ] && JOBS+=("${g}-${H} ${mx} ${small}")
    for e in "${large[@]}"; do JOBS+=("${g}-${H}-n${e%% *} ${e%% *} ${e#* }"); done
  done
done
# load sweep: one job per rank count (all sizes), smallest load first
for P in $(ls ${D}/load/*.rc 2>/dev/null | sed -E 's/.*P([0-9]+)Hex3D.rc/\1/' | sort -u -n); do
  S=$(ls ${D}/load/setup*P${P}Hex3D.rc | sort -V | tr '\n' ':' | sed 's/:$//')
  JOBS+=("load-P${P} $(( (P + GPN - 1) / GPN )) ${S}")
done

for j in "${JOBS[@]}"; do
  set -- $j; NAME=$1; N=$2; S=$3
  if [ -n "${ONLY}" ] && ! [[ " ${ONLY} " == *" ${NAME} "* || " ${ONLY} " == *" ${NAME%-n*} "* ]]; then continue; fi
  NS=$(echo $S | tr ':' '\n' | wc -l)
  Q=${QUEUE:-debug-scaling}; [ ${MACH} = aurora ] && [ ${N} -lt 2 ] && Q=${QUEUE:-debug}
  if [ "${LIST:-0}" = 1 ]; then printf "%-16s %4d nodes  %2d setups  queue %s\n" ${NAME} ${N} ${NS} ${Q}; continue; fi
  if [ "${INTERACTIVE:-0}" = 1 ]; then
    echo "== ${NAME}: ${NS} setups, interactive"
    [ "${DRYRUN:-0}" = 1 ] || PBS_O_WORKDIR=$PWD MACHINE=${MACH} SETUPS=${S} GPU_AWARE=${GPU_AWARE:-0} FORCE=${FORCE:-0} \
      bash paperSetup/scaling/pbs_scaling.sh
    continue
  fi
  BLOCK="-W block=true"; [ "${CHAIN:-1}" = 0 ] && BLOCK=""
  CMD="qsub ${BLOCK} -A ${ACCOUNT:-stabCNS} -q ${Q} -l select=${N}${SEL} -l walltime=${WALLTIME:-01:00:00}
       -l filesystems=${FS} -N sc_${MACH:0:3}_${NAME} -v MACHINE=${MACH},SETUPS=${S},GPU_AWARE=${GPU_AWARE:-0},FORCE=${FORCE:-0}${MPS_PROFILE:+,MPS_PROFILE=1}${NUMA_BIND:+,NUMA_BIND=${NUMA_BIND}}
       paperSetup/scaling/pbs_scaling.sh"
  echo "$(date '+%F %T') ${NAME}: ${N} node(s), ${NS} setups, queue ${Q}"
  if [ "${DRYRUN:-0}" = 1 ]; then echo "  "$CMD; continue; fi
  $CMD || echo "  job ${NAME} ended with status $? (continuing)"
done
echo "$(date '+%F %T') all jobs done"
