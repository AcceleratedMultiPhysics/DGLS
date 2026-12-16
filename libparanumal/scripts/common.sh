# Helpers shared by the job scripts in scripts/<cluster>/. Sourced, not run.

# prepare_setup <setup.rc> <thread model> [platform number]
# Writes a copy of the setup with [THREAD MODEL] (and [PLATFORM NUMBER]) replaced to .run/ in the current
# directory and prints its path. The example setups use CUDA; this lets the same file run on every machine.
# The copy lives in the working directory (not /tmp), so that every node of a multi-node job can read it.
prepare_setup() {
  local src=$1 model=$2 plat=${3:-0}
  [ -f "$src" ] || { echo "prepare_setup: no setup file $src" >&2; return 1; }
  mkdir -p .run
  local dst=.run/$(basename "${src%.rc}")_${LIBP_CLUSTER:-local}_${PBS_JOBID:-${SLURM_JOB_ID:-$$}}.rc
  awk -v m="$model" -v p="$plat" -v r="${RESTART:-}" '
    /^\[THREAD MODEL\]/             { print; getline; print m; next }
    /^\[PLATFORM NUMBER\]/          { print; getline; print p; next }
    /^\[RESTART FILE\]/ && r != ""  { getline; next }
    { print }' "$src" > "$dst"
  grep -q '^\[THREAD MODEL\]' "$dst" || printf '\n[THREAD MODEL]\n%s\n' "$model" >> "$dst"
  # RESTART=<checkpoint base name>: continue from <name>_<rank>.chk (written by CHECKPOINT INTERVAL/WALLTIME)
  [ -z "${RESTART:-}" ] || printf '\n[RESTART FILE]\n%s\n' "$RESTART" >> "$dst"
  echo "$dst"
}

# check_solver: the current directory must hold the built solver (SOLVER_EXE, default mpsMain)
check_solver() {
  [ -x "./${SOLVER_EXE:-mpsMain}" ] || {
    echo "no ./${SOLVER_EXE:-mpsMain} in $PWD: submit from the solver directory (e.g. solvers/mps) after building" >&2
    return 1; }
}
