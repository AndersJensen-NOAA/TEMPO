#!/usr/bin/env bash
# Build TEMPO's test programs with the NVIDIA HPC SDK, once for the CPU (cpu/)
# and once with OpenACC for the GPU (gpu/), plus an OpenMP build of the library
# and the tile_bench timing program (cpu_omp/). Run it on a login node, then
# submit nvhpc_run.job to run the tests on a GPU node.
#
# Usage (from anywhere inside the TEMPO clone):
#   module load nvhpc            # check the name with: module avail nvhpc
#   tools/gpu_port/nvhpc_build.sh [build_dir]
#
#   build_dir  where the two builds go; it must not exist yet, or be empty
#              (default: a new <repo>/build_nvhpc.<date-time>, or
#              <repo>/build_pr40.<date-time> with SOURCE=pr40)
#
# The script never deletes or overwrites anything: it only creates the build
# directory and writes inside it, and stops if that directory already has
# files in it. Your clone is only read. Old builds stay until you remove them.
#
# Environment (defaults in brackets):
#   SOURCE    what to build [WORKTREE]:
#               WORKTREE  this clone as it is on disk (the port)
#               pr40      NCAR/TEMPO PR 40 as submitted (da72bb2, fetched from
#                         GitHub if missing) plus pr40_cpu_bfb_fixes.patch, which
#                         it needs to compile; for comparing GPU speed with the port
#               <rev>     any git revision of this clone
#   TEMPO_FC  Fortran compiler [nvfortran]. The usual FC variable is ignored:
#             compiler modules set it (an Intel module sets FC=ifx), and a
#             compiler without OpenACC would build the GPU variant for the CPU.
#             A compiler other than nvfortran needs ALLOW_NON_NVHPC=1.
#   GPU_ARCH  -gpu= target; login nodes have no GPU, so it must be given [cc90 = H100]
#   OPT       optimization [-O2]
#   NVTX      1 = add NVTX ranges for Nsight Systems (links -lnvhpcwrapnvtx) [0]
#   ACC_FLAGS OpenACC flags for the GPU build [-acc=gpu -gpu=$GPU_ARCH -Minfo=accel]
#   OMP_FLAGS OpenMP flags for the cpu_omp build (library and tile_bench only) [-mp]
#   PROMOTE   flags making default REAL 8 bytes, as in all TEMPO builds [-r8]
#   MODFLAG   flag naming the .mod output directory [-module]
#   TEMPO_TABLES_DIR  directory holding the 4 runtime tables; if unset they are
#             downloaded from the NCAR/TEMPO tempo_v3.1.0 release
#
# Every E/ES output format in test/tests.F90 is widened to 17 significant
# digits in the build copies (not in your clone), so the CPU and GPU outputs
# can be compared exactly with bfb_compare.py.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
SOURCE=${SOURCE:-WORKTREE}
stamp=$(date +%Y%m%d-%H%M%S)
if [ "$SOURCE" = pr40 ]; then default_dir=build_pr40.$stamp; else default_dir=build_nvhpc.$stamp; fi
build=$(realpath -m "${1:-$repo/$default_dir}")
FC=${TEMPO_FC:-nvfortran}
GPU_ARCH=${GPU_ARCH:-cc90}
OPT=${OPT:--O2}
NVTX=${NVTX:-0}
ACC_FLAGS=${ACC_FLAGS:--acc=gpu -gpu=$GPU_ARCH -Minfo=accel}
OMP_FLAGS=${OMP_FLAGS:--mp}
PROMOTE=${PROMOTE:--r8}
MODFLAG=${MODFLAG:--module}

command -v "$FC" > /dev/null || { echo "error: $FC not found; load the NVIDIA HPC SDK module first" >&2; exit 1; }
fc_version=$("$FC" --version 2>&1 | grep -m1 .)
echo "$fc_version"
if [[ $fc_version != *nvfortran* ]] && [ "${ALLOW_NON_NVHPC:-0}" != 1 ]; then
  echo "error: $FC is not nvfortran, so the GPU build would run on the CPU." >&2
  echo "       Load the NVIDIA HPC SDK module (or set TEMPO_FC to nvfortran's path)." >&2
  exit 1
fi

# never reuse a directory that has anything in it (nothing is ever deleted)
if [ -e "$build" ] && { [ ! -d "$build" ] || [ -n "$(ls -A "$build")" ]; }; then
  echo "error: $build already exists and is not empty; give a new directory" >&2
  exit 1
fi
mkdir -p "$build"
# exclude the build directory from the copied sources when it is inside the clone
exclude=()
case $build/ in "$repo"/*) exclude=(":(exclude)$(realpath -m --relative-to="$repo" "$build")") ;; esac

# runtime tables, with their sizes in the tempo_v3.1.0 release
declare -A table_size=([qr_acr_qg_data_tempo_v3]=674697960 [qr_acr_qs_data_tempo_v3]=43764192 \
  [freeze_water_data_tempo_v3]=254944800 [ccn_activate.bin]=35288)
release=https://github.com/NCAR/TEMPO/releases/download/tempo_v3.1.0
if [ -n "${TEMPO_TABLES_DIR:-}" ]; then
  tables=$(realpath "$TEMPO_TABLES_DIR")
  downloaded=0
else
  tables=$build/tables
  mkdir -p "$tables"
  for f in "${!table_size[@]}"; do
    echo "downloading $f from $release"
    curl -sSfL --retry 3 --retry-delay 5 -o "$tables/$f" "$release/$f" || {
      echo "error: could not download $f; if this node has no internet access, download the" >&2
      echo "  4 tables elsewhere and set TEMPO_TABLES_DIR to their directory" >&2
      exit 1; }
  done
  downloaded=1
fi
for f in "${!table_size[@]}"; do
  [ -s "$tables/$f" ] && [ -r "$tables/$f" ] || { echo "error: table $tables/$f is missing, empty or unreadable" >&2; exit 1; }
  size=$(stat -L -c %s "$tables/$f")
  if [ "$size" != "${table_size[$f]}" ]; then
    if [ $downloaded = 1 ]; then
      echo "error: downloaded $f is $size bytes, expected ${table_size[$f]} (incomplete download?)" >&2; exit 1
    fi
    echo "warning: $tables/$f is $size bytes; the tempo_v3.1.0 release file is ${table_size[$f]}" >&2
  fi
done
echo "tables: $tables"
echo "$tables" > "$build/TABLES_DIR"
cp "$here/bfb_compare.py" "$here/bench_compare.py" "$build/"

rev=; patch_file=
case $SOURCE in
  WORKTREE) ;;
  pr40)
    rev=da72bb2
    patch_file=$here/pr40_cpu_bfb_fixes.patch
    if ! git -C "$repo" cat-file -e "$rev^{commit}" 2> /dev/null; then
      echo "fetching NCAR/TEMPO PR 40"
      git -C "$repo" fetch -q --no-tags https://github.com/NCAR/TEMPO.git pull/40/head
    fi ;;
  *) rev=$SOURCE ;;
esac

{
  if [ -z "$rev" ]; then
    echo "source: working tree of $(git -C "$repo" log -1 --format='%h %s')"
    if [ -n "$(git -C "$repo" status --porcelain --untracked-files=no)" ]; then echo "  (plus uncommitted changes)"; fi
  else
    echo "source: $(git -C "$repo" log -1 --format='%h %s' "$rev")${patch_file:+ + $(basename "$patch_file")}"
  fi
  echo "compiler: $("$FC" --version | grep -m1 .)"
  echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$build/INFO"

nvtx_def=; nvtx_lib=
if [ "$NVTX" = 1 ]; then nvtx_def=-DTEMPO_NVTX_RANGES; nvtx_lib=-lnvhpcwrapnvtx; fi

# cpu_omp: the library and tile_bench only, with OpenMP, to time a threaded CPU node
variants="cpu gpu"
if [ "$SOURCE" != pr40 ]; then variants="cpu gpu cpu_omp"; fi
for variant in $variants; do
  dir=$build/$variant
  mkdir -p "$dir"
  if [ -z "$rev" ]; then
    # tracked and untracked source files, but not the build directory itself
    git -C "$repo" ls-files -co --exclude-standard -z -- . "${exclude[@]}" | \
      (cd "$repo" && xargs -0 cp --parents -t "$dir")
  else
    git -C "$repo" archive "$rev" | tar -x -C "$dir"
    if [ -n "$patch_file" ]; then (cd "$dir" && git apply "$patch_file"); fi
  fi
  sed -E -i 's/([0-9]*)(ES|E)[0-9]+\.[0-9]+(E[0-9]+)?/\1ES26.17E3/g' "$dir/test/tests.F90"

  acc=; if [ "$variant" = gpu ]; then acc=$ACC_FLAGS; fi
  if [ "$variant" = cpu_omp ]; then acc=$OMP_FLAGS; fi
  fflags="$OPT $PROMOTE $nvtx_def $acc"

  echo "building $variant: $FC $fflags"
  (
    cd "$dir"
    if [ "$variant" = cpu_omp ]; then
      make libtempo.a -f Makefile.gfortran fc="$FC" \
        fcflags="-c $fflags $MODFLAG ./src" ld="$FC $fflags $nvtx_lib" > build.log 2>&1 \
        || { tail -40 build.log; echo "error: $variant build failed, see $dir/build.log" >&2; exit 1; }
      "$FC" $fflags -I src "$here/tile_bench.F90" libtempo.a $nvtx_lib -o tile_bench >> build.log 2>&1 \
        || { tail -40 build.log; echo "error: $variant tile_bench build failed" >&2; exit 1; }
      exit 0
    fi
    make tempo_tests install -f Makefile.gfortran fc="$FC" \
      fcflags="-c $fflags $MODFLAG ./src" ld="$FC $fflags $nvtx_lib" > build.log 2>&1 \
      || { tail -40 build.log; echo "error: $variant build failed, see $dir/build.log" >&2; exit 1; }
    # multicolumn_check needs the v3.3.0 interface (land_input); PR 40 predates it
    if grep -q 'land_input' src/module_mp_tempo_driver.F90; then
      mc_defs=-DTEMPO_HAS_STRIDE
      grep -q 'hailhyperaware_flag' src/module_mp_tempo_driver.F90 && mc_defs="$mc_defs -DTEMPO_HAS_HAIL"
      "$FC" $fflags $mc_defs -I src "$here/multicolumn_check.F90" libtempo.a $nvtx_lib \
        -o multicolumn_check >> build.log 2>&1 \
        || { tail -40 build.log; echo "error: $variant multicolumn_check build failed" >&2; exit 1; }
      "$FC" $fflags -I src "$here/tile_bench.F90" libtempo.a $nvtx_lib -o tile_bench >> build.log 2>&1 \
        || { tail -40 build.log; echo "error: $variant tile_bench build failed" >&2; exit 1; }
    fi
  )
done

nwarn=$(grep -c 'NVFORTRAN-[WS]' "$build/gpu/build.log" || true)
if [ "$nwarn" -gt 0 ]; then echo "note: $nwarn compiler warnings in $build/gpu/build.log"; fi
echo "OpenACC kernels generated: $(grep -c 'Generating NVIDIA GPU code' "$build/gpu/build.log" || true)"
echo
echo "built in $build"
echo "Submit the tests with, for example:"
echo "  sbatch -A <account> -p u1-h100 -q gpu --gpus=h100:1 --export=ALL,BUILD_DIR=$build $here/nvhpc_run.job"
