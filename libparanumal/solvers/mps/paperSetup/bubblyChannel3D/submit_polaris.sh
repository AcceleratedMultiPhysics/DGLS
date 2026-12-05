#!/bin/bash
# Bubbly channel on Polaris (from solvers/mps):
#   paperSetup/bubblyChannel3D/submit_polaris.sh spinup H40          # single-phase spin-up
#   paperSetup/bubblyChannel3D/submit_polaris.sh N140 H40 [JOBID]    # bubbles into the spin-up flow (after JOBID if given)
#   paperSetup/bubblyChannel3D/submit_polaris.sh N119L1 H40 [JOBID]
#   CONTINUE=1 paperSetup/bubblyChannel3D/submit_polaris.sh N140 H40 # continue a run from its own last checkpoint
# Ranks: H40 8 (2 nodes), H24 32 (8 nodes); the same for every run on a mesh (the checkpoints are per rank).
# Environment: QUEUE (default preemptable) up to MAXSMALL (10) nodes, QUEUE_LARGE (prod) above; WALLTIME (default
# 06:00:00); each job writes a checkpoint and stops 0.25 h before its walltime (CHKWALL); resubmit with CONTINUE=1 until
# FINAL TIME is reached. The bubbly runs start from the spin-up checkpoint, so submit them only when the spin-up has
# reached its FINAL TIME (its log ends with "checkpoint written" at that time); the script checks this.
# DRYRUN=1 prints the commands.
set -e
D=paperSetup/bubblyChannel3D
CASE=${1:?usage: $0 spinup|N140|N119L1|chain H40|H24 [JOBID]}; MESH=${2:?mesh H40 or H24}; AFTER=$3
case $MESH in H40) P=8;; H24) P=32;; *) echo "mesh H40 or H24"; exit 1;; esac
W=${WALLTIME:-06:00:00}
CHKWALL=$(python3 -c "h,m,s=map(int,'$W'.split(':')); print(round(h+m/60+s/3600-0.25,3))")
NODES=$(( (P + 3) / 4 )); Q=${QUEUE:-preemptable}; [ $NODES -gt ${MAXSMALL:-10} ] && Q=${QUEUE_LARGE:-prod}
submit () {  # name, dependency
  local name=$1 dep=$2
  local DEP=""; [ -n "$dep" ] && DEP="-W depend=afterok:$dep"
  local CMD="qsub -q $Q -l select=${NODES}:system=polaris -l walltime=$W $DEP -N ch_${name} -v SETUP=$D/setupBubblyChannel${name}Hex3D.rc,NRANKS=$P,CHKWALL=$CHKWALL,CONTINUE=${CONTINUE:-0} $D/pbs_channel.sh"
  echo "$CMD" >&2
  if [ "${DRYRUN:-0}" = 1 ]; then echo "DRYRUN"; else $CMD; fi
}
case $CASE in
  spinup) submit Spinup$MESH "$AFTER" >/dev/null;;
  N140|N119L1)
    if [ "${CONTINUE:-0}" != 1 ] && [ -z "$AFTER" ]; then
      L=runs/channel3d/bubblychannelspinup$(echo $MESH | tr A-Z a-z)/bubblychannelspinup$(echo $MESH | tr A-Z a-z).log
      TF=$(awk '/^\[FINAL TIME\]/{getline; print; exit}' $D/setupBubblyChannelSpinup${MESH}Hex3D.rc)
      TL=$(grep "checkpoint written" $L 2>/dev/null | tail -1 | awk '{print $1}')
      python3 -c "import sys; sys.exit(0 if '$TL' and float('$TL') >= float('$TF')-1e-6 else 1)" || {
        echo "spin-up not finished (last checkpoint at t = ${TL:-none}, FINAL TIME $TF): resubmit it with CONTINUE=1 first"; exit 1; }
    fi
    submit $CASE$MESH "$AFTER" >/dev/null;;
  *) echo "unknown case $CASE"; exit 1;;
esac
