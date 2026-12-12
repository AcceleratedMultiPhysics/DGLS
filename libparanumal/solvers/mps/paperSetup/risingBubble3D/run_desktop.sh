#!/bin/bash
# 3D rising bubble on a workstation (one MPI rank per GPU; rank r uses GPU r mod #GPUs). Run from solvers/mps:
#   paperSetup/risingBubble3D/run_desktop.sh TC1|TC2 H32|H64 [NRANKS=2]
#   RESUME=1 paperSetup/risingBubble3D/run_desktop.sh TC1 H32   # continue from the run's last checkpoint (same NRANKS)
# The mesh is generated if missing. Output in runs/bubble3d/<tc>_h<n>/: log <tc>_h<n>.log (appended on resume), zero-level
# triangles (.tri) and centre-plane velocity (.pln, OUTPUT PLANE Z 0.5) every 0.02, checkpoints every 0.1.
# Copy that folder back WITHOUT the *.chk files; then results/bubble3d/make_paper.sh <dir holding it> and
# results/bubble3d/plot_plane.py for the velocity figures.
set -e
TC=${1:?TC1 or TC2}; H=${2:?H32 or H64}; P=${3:-2}
n=${H#H}
S=paperSetup/risingBubble3D/setupRisingBubble3D${TC}${H}Hex3D.rc
[ -f $S ] || { echo "no setup $S (run from solvers/mps)"; exit 1; }
[ -x ./mpsMain ] || { echo "no ./mpsMain: build with make -j (from solvers/mps)"; exit 1; }
M=meshes/rb3d_h$n.msh
[ -f $M ] || python3 meshes/genBoxHex.py $M 0 1 0 2 0 1 $n $((2*n)) $n 1 1 1 1 1 1
OUT=$(awk '/^\[OUTPUT FILE NAME\]/{getline; print; exit}' $S)
D=$(dirname $OUT); mkdir -p $D
RUN=$D/$(basename $S .rc)_run.rc; cp $S $RUN
if [ "${RESUME:-0}" = 1 ]; then
  NCHK=$(ls ${OUT}_chk_*.chk 2>/dev/null | wc -l)
  [ $NCHK -eq $P ] || { echo "checkpoint has $NCHK ranks, asked for $P"; exit 1; }
  printf '\n[RESTART FILE]\n%s\n\n[RESTART LEVEL SET]\nFILE\n' "${OUT}_chk" >> $RUN
fi
if [ $P -gt 1 ]; then CMD="mpirun -n $P"; else CMD=""; fi
echo "=== $(date): $RUN, $P rank(s)" >> $OUT.log
nohup $CMD stdbuf -oL ./mpsMain $RUN >> $OUT.log 2>&1 &
echo "pid $!; log $OUT.log; follow with: grep '3D sharp' $OUT.log | tail"
