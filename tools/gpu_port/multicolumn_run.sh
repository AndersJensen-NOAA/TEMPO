#!/usr/bin/env bash
# Build a TEMPO commit (or the working tree) with gfortran as CI does and run
# multicolumn_check.F90 against it (see that file for what it checks).
#
# Usage: multicolumn_run.sh <rev|WORKTREE> [work_dir]
#   work_dir  where the build and run go; must not exist yet
#             (default: a new <repo>/build_mc.<date-time>). Nothing is ever deleted.
# Environment: TEMPO_TABLES_DIR (required), FC (default gfortran-12, else gfortran)
set -euo pipefail

if [ $# -lt 1 ] || [ $# -gt 2 ]; then
  sed -n '2,9p' "$0" >&2
  exit 2
fi
rev=$1
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
: "${TEMPO_TABLES_DIR:?set TEMPO_TABLES_DIR to the runtime tables directory}"
tables=$(realpath "$TEMPO_TABLES_DIR")
if [ -z "${FC:-}" ]; then
  FC=$(command -v gfortran-12 || command -v gfortran) || { echo "no gfortran found" >&2; exit 1; }
fi

work=$(realpath -m "${2:-$repo/build_mc.$(date +%Y%m%d-%H%M%S)}")
if [ -e "$work" ]; then echo "error: $work already exists" >&2; exit 1; fi
mkdir -p "$work"
echo "building in $work"
if [ "$rev" = WORKTREE ]; then
  git -C "$repo" ls-files -co --exclude-standard -z | (cd "$repo" && xargs -0 cp --parents -t "$work")
else
  git -C "$repo" archive "$rev" | tar -x -C "$work"
fi

cd "$work"
make tempo_tests -f Makefile.gfortran fc="$FC" > build.log 2>&1 || { tail -30 build.log; exit 1; }
grep -qE "^ *integer, intent\(in\), optional :: stride" src/module_mp_tempo_driver.F90 && extra=-DTEMPO_HAS_STRIDE || extra=
grep -q "hailhyperaware_flag" src/module_mp_tempo_driver.F90 && extra="$extra -DTEMPO_HAS_HAIL"
[ -n "${NSTEPS:-}" ] && extra="$extra -DNSTEPS=$NSTEPS"
[ -n "${DEBUG_LOC:-}" ] && extra="$extra -DDEBUG_LOC"
flags="$extra -g -O0 -fbacktrace -fcheck=all -ffree-line-length-0 -fdefault-real-8 -fdefault-double-8"
"$FC" $flags -I src "$here/multicolumn_check.F90" libtempo.a -o multicolumn_check
mkdir rundir
cd rundir
for f in "$tables"/*; do ln -s "$f" .; done
../multicolumn_check
if [ -n "${MC_STATE_OUT:-}" ]; then cp mc_state.bin "$MC_STATE_OUT"; fi
