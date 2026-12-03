#!/usr/bin/env bash
# Build one TEMPO commit (or the working tree) with gfortran and run the CI
# test programs, saving full-precision output for bit-for-bit comparison.
#
# Usage: bfb_run.sh <rev|WORKTREE> <out_dir>
#
#   <rev>      any git revision in this repository, or WORKTREE to use the
#              current working tree (including uncommitted changes)
#   <out_dir>  where outputs are written (created; must not exist)
#
# Environment:
#   TEMPO_TABLES_DIR  directory holding the runtime tables from the
#                     NCAR/TEMPO tempo_v3.1.0 release (required)
#   TESTDRIVE_DIR     test-drive build directory containing libtest-drive.a
#                     (optional; unit tests are skipped without it)
#   FC                Fortran compiler (default: gfortran-12, else gfortran)
#   RUN_TEMPO_TESTS_ARGS  options for run_tempo_tests, e.g. "-c 3 -s 1"
#
# The test sources print 4-8 significant digits. In a throwaway copy of the
# tree, every E/ES edit descriptor in test/tests.F90 is widened to ES26.17E3,
# enough digits to round-trip a double exactly, so identical text output means
# bit-identical values. Tracked files are never modified. The builds go in
# <out_dir>/build (unit tests and test programs in separate copies), and
# nothing is ever deleted.
set -euo pipefail

if [ $# -ne 2 ]; then
  sed -n '2,22p' "$0" >&2
  exit 2
fi
rev=$1
out_dir=$(realpath -m "$2")

repo=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
: "${TEMPO_TABLES_DIR:?set TEMPO_TABLES_DIR to the runtime tables directory}"
tables=$(realpath "$TEMPO_TABLES_DIR")
if [ -z "${FC:-}" ]; then
  FC=$(command -v gfortran-12 || command -v gfortran) || { echo "no gfortran found" >&2; exit 1; }
fi

if [ -e "$out_dir" ]; then
  echo "error: $out_dir already exists" >&2
  exit 1
fi
mkdir -p "$out_dir"

# copy the sources into a new directory: copy_tree <dir>
copy_tree() {
  mkdir -p "$1"
  if [ "$rev" = WORKTREE ]; then
    # tracked + untracked (not ignored) files, as they are on disk; out_dir itself is
    # excluded in case it is inside the clone
    git -C "$repo" ls-files -co --exclude-standard -z -- . "${exclude[@]}" | \
      (cd "$repo" && xargs -0 cp --parents -t "$1")
  else
    git -C "$repo" archive "$rev" | tar -x -C "$1"
  fi
  # Widen output precision: E12.4, 4E12.4, E16.8, ES11.4, ES10.2, ... -> ES26.17E3
  sed -E -i 's/([0-9]*)(ES|E)[0-9]+\.[0-9]+(E[0-9]+)?/\1ES26.17E3/g' "$1/test/tests.F90"
}
exclude=()
case $out_dir/ in "$repo"/*) exclude=(":(exclude)$(realpath -m --relative-to="$repo" "$out_dir")") ;; esac
if [ "$rev" = WORKTREE ]; then
  desc="working tree of $(git -C "$repo" rev-parse --short HEAD)"
else
  desc="$(git -C "$repo" log -1 --format='%h %s' "$rev")"
fi
work=$out_dir/build/tests
copy_tree "$work"

{
  echo "source: $desc"
  echo "compiler: $("$FC" --version | head -1)"
  echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$out_dir/INFO"

status=0

if [ -n "${TESTDRIVE_DIR:-}" ]; then
  copy_tree "$out_dir/build/unit_tests"
  cd "$out_dir/build/unit_tests"
  if make unit_tests install_unit_tests -f Makefile.gfortran fc="$FC" \
       testdrive_dir="$(realpath "$TESTDRIVE_DIR")" > "$out_dir/build_unit_tests.log" 2>&1; then
    (cd rundir_unit_tests && ./run_unit_tests) > "$out_dir/unit_tests.log" 2>&1 \
      || { echo "unit tests FAILED" | tee -a "$out_dir/INFO"; status=1; }
  else
    echo "unit test build FAILED (see build_unit_tests.log)" | tee -a "$out_dir/INFO"
    status=1
  fi
fi

cd "$work"

if ! make tempo_tests install -f Makefile.gfortran fc="$FC" > "$out_dir/build_tests.log" 2>&1; then
  echo "test build FAILED (see build_tests.log)" | tee -a "$out_dir/INFO"
  exit 1
fi

cd rundir_tests
for f in "$tables"/*; do ln -s "$f" .; done
# shellcheck disable=SC2086 # RUN_TEMPO_TESTS_ARGS is a list of options
if ! ./run_tempo_tests ${RUN_TEMPO_TESTS_ARGS:-} > "$out_dir/run_tempo_tests.log" 2>&1; then
  echo "run_tempo_tests FAILED" | tee -a "$out_dir/INFO"
  status=1
fi
mkdir -p "$out_dir/output"
find . -maxdepth 1 -name '*.txt' -exec cp {} "$out_dir/output/" \;
(cd "$out_dir/output" && find . -name '*.txt' -exec sha256sum {} + | sort -k2) > "$out_dir/output.sha256"

echo "$(ls "$out_dir/output" | wc -l) output files -> $out_dir"
exit $status
