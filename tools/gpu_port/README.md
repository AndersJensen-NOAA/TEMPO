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
throwaway copy of the tree. That is enough to round-trip a double, so
identical text means identical bits. Tracked files are never changed.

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

The patch does not change the `(k,i,j)` host interface or restore
`land_input`; those need agreement with the author.

