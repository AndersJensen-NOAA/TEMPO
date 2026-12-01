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
