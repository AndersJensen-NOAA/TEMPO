# Bit-for-bit checks for the GPU port

Tools for porting the GPU version of TEMPO (NCAR/TEMPO PR 40) onto
`tempo_v3.3.0` while keeping CPU results unchanged.

- `bfb_run.sh <rev|WORKTREE> <out_dir>` builds one commit, or the working tree,
  with gfortran exactly as CI does. It runs the unit tests and
  `run_tempo_tests` and saves the outputs.
- `bfb_compare.py <ref_dir> <test_dir>` reports whether two runs are bit for
  bit. If not, it gives the largest absolute and relative difference per file.

The tests print only 4 to 8 significant digits. `bfb_run.sh` widens every
output format in `test/tests.F90` to 17 significant digits (`ES26.17E3`), in a
copy of the tree under `<out_dir>/build`. That is enough to round-trip a double, so
identical text means identical bits. Tracked files are never changed.

None of the scripts here deletes or overwrites anything. Each one builds in a
new directory and stops if that directory already has files in it, so old builds and results stay
until you remove them yourself.

## Setup

```bash
git clone https://github.com/fortran-lang/test-drive.git
cmake -S test-drive -B test-drive/build -DCMAKE_Fortran_COMPILER=gfortran-12
make -C test-drive/build
mkdir tables && for f in qr_acr_qg_data_tempo_v3 qr_acr_qs_data_tempo_v3 \
    freeze_water_data_tempo_v3 ccn_activate.bin; do
  curl -sSfL -o tables/$f https://github.com/NCAR/TEMPO/releases/download/tempo_v3.1.0/$f
done
export TEMPO_TABLES_DIR=$PWD/tables TESTDRIVE_DIR=$PWD/test-drive/build
```

## Example

```bash
tools/gpu_port/bfb_run.sh tempo_v3.3.0-rc.1 /tmp/ref
tools/gpu_port/bfb_run.sh WORKTREE /tmp/new
tools/gpu_port/bfb_compare.py /tmp/ref /tmp/new
```

A run takes under a minute. Two runs of the same commit compare bit for bit
(checked on `tempo_v3.3.0-rc.1` with gfortran 12.4).

## Benchmarking options

`run_tempo_tests` takes two options (from PR 40's test harness):

- `-c <n>` runs every test on an n x n tile of identical columns;
- `-s <n>` sets the `tempo_run` block size (1 = one column per block,
  n = the whole tile; default: whole tile with OpenACC, one column per
  block otherwise).

It prints the wall-clock time of each test to standard output. Output files
always hold column (1,1), so with any options they must match the
single-column run bit for bit (checked for `-c 3`, `-c 3 -s 1`, `-c 4 -s 2`
and `-c 5 -s 2`). `bfb_run.sh` passes options through `RUN_TEMPO_TESTS_ARGS`:

```bash
RUN_TEMPO_TESTS_ARGS="-c 4 -s 2" tools/gpu_port/bfb_run.sh WORKTREE /tmp/c4s2
tools/gpu_port/bfb_compare.py /tmp/ref /tmp/c4s2
```

## Multi-column check

The CI tests use one column, so they never exercise the tiled code.
`multicolumn_run.sh <rev|WORKTREE> [work_dir]` builds a commit in a new
directory (default `build_mc.<date-time>` in the clone) and runs
`multicolumn_check.F90`: a 3 x 2 tile inside a larger memory domain, each
column with a different perturbed profile and land type, full physics with
hail, for 30 timesteps and four configurations (aerosol-aware or not,
semi-Lagrangian sedimentation or not). It runs every column on its own, then
the whole tile, then the tile with `stride = 1`, and fails unless all three
agree bit for bit and the halo columns are untouched. With
`MC_STATE_OUT=<file>` it also saves the per-column results, so two builds can
be compared with `cmp`:

```bash
MC_STATE_OUT=/tmp/rc.bin tools/gpu_port/multicolumn_run.sh tempo_v3.3.0-rc.1
MC_STATE_OUT=/tmp/new.bin tools/gpu_port/multicolumn_run.sh WORKTREE
cmp /tmp/rc.bin /tmp/new.bin
```

## Options check

`options_check.F90` runs 19 combinations of options and optional arguments
that the CI tests do not reach (see section G of `pr40_changes.md`). It
writes every prognostic and diagnostic to `opts_state.bin`, for comparing two
builds with `cmp`. Build it in each source tree with the same flags, run it
from a directory one level below the tree (it reads
`../test/data/mpas_59lev_test.txt`, and the 4 tables must be in the run
directory), then compare:

```bash
make libtempo.a -f Makefile.gfortran
gfortran -O0 -ffree-line-length-0 -fdefault-real-8 -fdefault-double-8 -I src tools/gpu_port/options_check.F90 libtempo.a -o options_check
```

## GPU test with the NVIDIA HPC SDK

`nvhpc_build.sh` builds the tests twice with nvfortran, for the CPU and with
OpenACC for the GPU (H100 by default, `GPU_ARCH=cc90`), plus an OpenMP build
of the library for `tile_bench` (below). Run it on a login node.
`nvhpc_run.job` then runs them on one GPU node and compares them:

```bash
module load nvhpc            # name and version: module avail nvhpc
tools/gpu_port/nvhpc_build.sh
```

The build goes in a new directory, `build_nvhpc.<date-time>` in the clone
(or the directory you pass, which must be new or empty), and the script
prints the `sbatch` command with that directory as `BUILD_DIR`:

```bash
sbatch -A <account> -p u1-h100 -q gpu --gpus=h100:1 \
  --export=ALL,BUILD_DIR=<build dir> tools/gpu_port/nvhpc_run.job
```

The programs read 4 lookup tables from their working directory:
`qr_acr_qg_data_tempo_v3`, `qr_acr_qs_data_tempo_v3`,
`freeze_water_data_tempo_v3` and `ccn_activate.bin` (from the NCAR/TEMPO
`tempo_v3.1.0` release). The build downloads them unless `TEMPO_TABLES_DIR`
names a directory that has them; the job links them into each run directory
from that same directory, or from `TEMPO_TABLES_DIR` if you set it for the job.

Each job runs in new directories `<build dir>/<cpu|gpu>/run_<run>.<job id>`
and puts its results in `<build dir>/results.<job id>`, so the same build can be
run any number of times.

The job's output file (`tempo_gpu.<job id>.out`) has the summary:

- one column vs an `NCOLS` x `NCOLS` tile (default 10), on CPU and on GPU,
  and whole-tile blocks vs one column per block on GPU: these should be bit
  for bit, since every column is computed independently;
- CPU vs GPU: expect small differences (GPU math libraries, fused
  multiply-add), which `bfb_compare.py` lists per file;
- `multicolumn_check` on CPU and GPU (each must pass);
- total compute time of each run, including a larger GPU-only tile
  (`NCOLS_GPU_BIG`, default 40). `NVCOMPILER_ACC_TIME=1` adds a per-kernel
  GPU time summary at the end of each GPU run's log.

### Varied-column timing (`tile_bench`)

The CI tests time poorly as a model: every column in a tile is identical,
39 of their 95 runs switch the microphysics processes off, and many short
runs make fixed per-call costs dominate. `tile_bench.F90` times `tempo_run`
alone, with full physics (aerosol-aware, hail-aware, default diagnostics),
on `N` x 1 columns, the way MPAS passes its cells:

- each column starts from the MPAS test profile, changed by a hash of its
  position, so every build gets the same input: about 30% clear, 40%
  stratiform and 30% convective columns (updrafts of 1-6 m/s), with
  temperature offsets, scaled aerosols and a land/ocean mask;
- water vapor is added where air rises before each step, so cloud keeps
  forming;
- 20 steps of 20 s by default; the first step (allocation, first copies) is
  reported separately from the mean of the rest.

The job runs it after the CI tests for `BENCH_SIZES` (default 1600, 10000
and 40000 columns) on the GPU, on one CPU core, and on `cpu_omp` with OpenMP
threads, each thread calling `tempo_run` on its own slice of the columns, as a
threaded model would. Ask Slurm for the cores, for example `--cpus-per-task=96`,
or set `BENCH_THREADS`. The summary gives microseconds per column per step and
the GPU speedup over one core and over the threaded CPU. It also checks that
the threaded run is bit for bit with one core, and lists the CPU vs GPU
differences per field (`bench_compare.py`).

To time only `tile_bench`, for example on a CPU node for a full-node figure:

```bash
sbatch -A <account> -p <cpu partition> --cpus-per-task=<cores> \
  --export=ALL,BUILD_DIR=<build dir>,BENCH_ONLY=1,BENCH_VARIANTS="cpu cpu_omp" \
  tools/gpu_port/nvhpc_run.job
```

Or run it by hand in a new directory one level below a build variant, with
the 4 tables linked in: `../tile_bench NI NJ [NSTEPS] [NBLOCKS] [STRIDE] [DT]`.

### PR 40 as submitted, for comparison

`SOURCE=pr40` builds NCAR/TEMPO PR 40 (`da72bb2`, fetched from GitHub if
missing) with `pr40_cpu_bfb_fixes.patch`, which it needs to compile, into
a new `build_pr40.<date-time>`. The same job runs it, without the multi-column check (PR 40
predates `land_input`). Then compare the times test by test:

```bash
SOURCE=pr40 tools/gpu_port/nvhpc_build.sh
sbatch -A <account> -p u1-h100 -q gpu --gpus=h100:1 \
  --export=ALL,BUILD_DIR=<pr40 build dir> tools/gpu_port/nvhpc_run.job
tools/gpu_port/compare_times.py <port build dir>/results.<job>/gpu_c40/run.log \
  <pr40 build dir>/results.<job>/gpu_c40/run.log
```

PR 40 runs 25 of the port's tests (52 output files instead of 122), so
compare those, not the totals. Expect the port to be slower where rc.1's
physics does more than PR 40's base: on CPU, rc.1 itself takes about 1.4
times as long as `2856696` in the graupel sedimentation tests, and the port
vs PR 40 shows the same ratio (gfortran 14 `-O2`, one column). A larger
GPU-only ratio would point to the port. PR 40's outputs come from older
physics, so do not compare them with the port's.

`NVTX=1 tools/gpu_port/nvhpc_build.sh` adds NVTX ranges for Nsight Systems.
The scripts were tested only with gfortran in place of nvfortran, with
`TEMPO_FC=gfortran-14 ALLOW_NON_NVHPC=1 ACC_FLAGS=-fopenacc MODFLAG=-J`
`PROMOTE="-fdefault-real-8 -fdefault-double-8 -ffree-line-length-0"`.

## Status of the port

Every change to PR 40's GPU code, with PR line numbers, is listed in
`pr40_changes.md`.

`src/` on this branch is the GPU code of PR 40 brought onto
`tempo_v3.3.0-rc.1`. On CPU with gfortran 12.4 it matches rc.1 bit for bit
in all 122 `run_tempo_tests` outputs and the unit tests (rc.1's unmodified
tests), and in the multi-column check above. Anything not needed for the GPU
behaves as in rc.1:

- the public interface is rc.1's: `(i,k,j)` host arrays (converted in the
  driver's existing copy into the `(k,i,j)` block workspace), `land_input`,
  `tempo_cfgs` `intent(inout)`, `get_version(verbose_flag)`, `check_tables`,
  `TEMPO_IGNORE_CONVERT_ARG`, error codes from `tempo_init`;
- all physics from PRs 48-76 (diagnostic hail, rime density, wet growth,
  depletion scaling, `rhon`, ice substeps and the rest).

Not yet checked: any GPU build or run (nvfortran `-acc`), and host models.

### OpenACC with gfortran (host fallback)

gfortran with `-fopenacc` and no GPU runs the OpenACC regions on the CPU,
with the `_OPENACC` defaults (whole tile per block). Built that way, the
branch matches rc.1 (built with the same compiler) bit for bit in all 122
outputs, with `-c 4`, `-c 4 -s 1` and `-c 5 -s 2` (gfortran 14; `-c 3` with
gfortran 12), and in the multi-column check (gfortran 14). This checks the
directives' data handling on the host, not GPU correctness or speed:

```bash
make tempo_tests -f Makefile.gfortran fc=gfortran-14 ld="gfortran-14 -fopenacc" \
  fcflags="-c -g -O0 -fcheck=all -ffree-line-length-0 -fdefault-real-8 -fdefault-double-8 -fopenacc -J ./src"
```

That build found these problems, fixed on this branch:

| In PR 40 or the port | Problem | Fix |
| --- | --- | --- |
| `parameter` arrays used in `!$acc routine` code (`nc_ml_*` in `ml.F90`, which also had a `declare copyin` on them; `ta_na`, `ta_ww` in `params.F90`) | A named constant cannot appear in a `declare` directive, and without one the routine cannot use it | saved, `protected` module variables with `!$acc declare copyin` |
| `exit` inside `!$acc loop seq` (6 empty-column checks in the fall-speed and sedimentation routines) | Not allowed in a loop with a `loop` directive | `loop seq` line removed; the loops still run in sequence within each column |
| `!$acc loop vector` inside `!$acc loop gang vector collapse(2)` (`riming`, `ice_nucleation`, `ice_processes`, `melting`, `aerosol_scavenging`) | The OpenACC spec forbids a vector loop inside a vector loop | `!$acc loop seq`: one thread per column, levels in sequence, like the other column kernels |
| `tend%...` inside compute regions through `associate (tend => tend_tile_module)` | gfortran reads wrong array bounds through the associate name | `tend_tile_module` referenced directly |
| Optional argument `n` referenced inside compute regions when absent | Segmentation fault on entry to the region | copied to a local first |
| A `private` clause that contained a `parameter` declaration (from the port) | Syntax error | removed |

nvfortran probably accepted the first four as written, but they are outside
the OpenACC standard. For the nested loops, the per-level vector parallelism
the PR asked for was probably not used; if profiling shows those five
routines would gain from it, the portable form is `loop gang collapse(2)`
outside and `loop vector` inside, after checking the levels are independent.

Deviations from the base found in PR 40 and fixed here, in addition to the
patch below. Most of the non-GPU ones are not changes made in the PR: the
rewritten files started from v3.0.x code, so later upstream fixes from
TEMPO 3.0.5 (PR 29) and 3.1.0 (PR 32) were missing from them.

| Deviation in PR 40 | Effect |
| --- | --- |
| First-step aerosol and graupel initialization ran only in the first column of the first call | Other columns never initialized |
| Cloud condensation and ice nucleation always took the aerosol-aware branch | Wrong results when the host is not aerosol-aware |
| Cloud condensation used `exit` instead of `cycle` at RH = 100% | Levels above skipped |
| `snow_fallspeed` declared the rain fall speed `kts:kte` instead of `kts:kte+1` | In a multi-column tile, every column after the first read shifted values |
| The tendency workspace was sized by the first call and shared between threads | Out-of-bounds writes when a later tile is larger; not thread safe for OpenMP hosts |
| Riming `vtboost` slope 0.016, graupel melting ventilation 0.2, inter-substep updates in Eulerian rain and graupel sedimentation | Pre-3.0.5 code (changed upstream in 3.0.5) |
| Gamma functions that stop the model on non-convergence; `intent(out)` on `tempo_cfgs` | Pre-3.0.5 code |
| No `roverrv` setup, `land_input`, `get_nc_val`, `check_tables`, `TEMPO_IGNORE_CONVERT_ARG` or `get_version(verbose_flag)` | Pre-3.1.0 code (added upstream in 3.1.0) |

## Fixes for PR 40

`pr40_cpu_bfb_fixes.patch` applies to the PR 40 commit `da72bb2`. With it,
the PR builds and passes CI's tests, and its CPU output matches its base
(`2856696`) bit for bit in all 52 output files. It fixes:

| Change | Why |
| --- | --- |
| `Makefile.gfortran`: `main.o` and `driver.o` depend on `module_mp_nvtx.o` | The CI failure: `main.F90` compiled before the module it uses |
| `tables.F90`: `get_version(tempo_version)` | `get_version` lost its `verbose_flag` argument |
| `run_tempo_tests.F90`: drop the second `sedi_tests` declaration | Duplicate declaration does not compile |
| `tests.F90`: `../test/data/` paths | CI runs from `rundir_tests/` |
| `main.F90`: test `present()` before reading `column_mp_active` and `n` | Absent optional arguments were read; crashes under `-fcheck=all` |
| `params.F90`: restore `roverrv = rdry / rv` | Without it `roverrv` is 0.622 instead of 0.62197, changing air density by 8e-7 |
| `main.F90`: remove the fall-speed recompute and check-and-update between Eulerian sedimentation substeps, for rain and graupel | The base has this code commented out; the PR re-enabled it. It changed graupel precipitation by up to 59%. |
| `main.F90`: Eulerian `sedimentation` uses the net flux `(sed_r(k+1)-sed_r(k))` again | Splitting it into two updates changed results at rounding level |

The patch is a record of the minimal fixes to PR 40 as submitted; the ported
code in `src/` already includes them.

