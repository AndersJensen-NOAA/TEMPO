# Changes to PR 40's GPU code on `gpu_tempo_v3.3.0`

Every OpenACC directive, NVTX range and block-structure element of NCAR/TEMPO
PR 40 (`da72bb2`) was compared with this branch, routine by routine. Line
numbers refer to PR 40's files (`src/` unless noted). Everything not listed
here is carried over unchanged: the other directives (PR 40 has 560
directive statements), all 81 NVTX ranges in `src/`, the block driver with
`stride`, `arguments_on_device` and `TEMPO_STRIDE1`.

## A. GPU bugs fixed

| # | PR 40 location | Problem | Change |
| --- | --- | --- | --- |
| A1 | `main.F90` 2009, 2277, 2707, 2975, 3067 (`rain_check_and_update`, `graupel_check_and_update`, `sedimentation`, `rain_fallspeed`, `graupel_fallspeed`) | Optional argument `n` read inside compute regions, also when absent (implicitly copied in, so dereferenced) | Copied to a local `n_sub` before the region |
| A2 | `main.F90` 2426 (`thermo_vars`) | `tempc`, `otemp` assigned per level in a `loop vector`, but private only to the gang: threads of a gang share them | `private(otemp, tempc)` on the vector loop |
| A3 | `main.F90` 3839, 4229, 4402, 4539, 4644 (`riming`, `ice_nucleation`, `ice_processes`, `melting`, `aerosol_scavenging`) | `loop vector` nested in `loop gang vector collapse(2)`; the standard forbids a vector loop inside a vector loop | Inner loop `seq` (one thread per column), clause lists kept |
| A4 | `main.F90` 2978, 3070, 3166, 3258, 3333 (5 fall-speed routines) | `exit` in a loop with `!$acc loop seq`; not allowed | `loop seq` line removed (the loop still runs in order per column) |
| A5 | `ml.F90` 32-84; `params.F90` 264-268 | `parameter` arrays used in `!$acc routine` code; a `parameter` cannot be in a `declare` (ML), and `ta_na`/`ta_ww` (used at `main.F90` 3655) had none | Saved, `protected` variables with `!$acc declare copyin`; same values |
| A6 | `main.F90` 531 | `associate (tend => tend_tile_module)` used inside compute regions; gfortran gets wrong array bounds | `tend_tile_module` used directly |
| A7 | `main.F90` 270-305, 524 | Tendency workspace sized by the first call and never resized; one module copy shared by all OpenMP threads | Grows when a larger tile arrives (exit/enter data around the reallocation); `!$omp threadprivate` |
| A8 | `main.F90` 3135 (`snow_fallspeed`) | `vtrr` declared `kts:kte`, but the actual is `kts:kte+1`: in a multi-column tile every column after the first read shifted values | `kts:kte+1` |
| A9 | `main.F90` 748, 800 | First-step graupel initialization only for column (`its`,`jts`) of the first call | Every column on the first step |
| A10 | `Makefile.gfortran`, `Makefile.intel` (not changed in the PR) | `module_mp_nvtx.o` not a dependency; CI failed | Dependency rules added |
| A11 | `ml.F90` 106-173 (`tempo_ml_predict_cloud_number`) | `!$acc routine seq` called once per column with work arrays sized by `nz`: each GPU thread took about 25 KB from the CUDA device heap (8 MB by default). A 40x40 tile on an H100 failed with `FORTRAN AUTO ALLOCATION FAILED`, then `CUDA_ERROR_ILLEGAL_ADDRESS` | One level at a time with fixed-size arrays, summed in `matmul`'s order: bit for bit on CPU at `-O2`; at `-O0` 4 ML outputs change in the last bits (3e-14 relative), likely from gfortran's library `matmul` using FMA |
| A12 | `driver.F90` 608-650, 825-831 (`tempo_run`) | Block workspace allocated `bs` x `bs` with `bs` = the stride, by default `max(ni, nj)` under OpenACC: an `N` x 1 tile (how MPAS passes its cells) packed `N` columns into an `N` x `N` workspace. On an H100, 1600 x 1 columns took 5.4 s per step, 10000 x 1 was killed for host memory, and 40000 x 1 asked for 755 GB | Extents `bsi`, `bsj`: the stride clipped to the tile in i and j. Same results (CI at `-s 2` on 3x3, multi-column check, `tile_bench`); OpenACC host build at 1600 x 1: 12.8 GB to 1.1 GB, 17x faster |

A1 and A3-A6 were found by building with gfortran `-fopenacc`; A2 by a scan
for scalars assigned in vector loops without `private`. nvfortran probably
tolerated A2-A6. A11 was found on the H100, and A12 with `tile_bench`.

## B. Physics bugs in the restructured code (not GPU-specific)

| # | PR 40 location | Problem | Change |
| --- | --- | --- | --- |
| B1 | `main.F90` 3406 (`cloud_condensation`) | `exit` instead of `cycle` at RH = 100%: levels above skipped | `cycle`, as in the base |
| B2 | `main.F90` 3423 (`cloud_condensation`), 4235, 4272 (`ice_nucleation`) | Condensation always activated droplets from aerosols; ice nucleation chose the aerosol branch by `present(nifa)`. Non-aerosol-aware runs took the aerosol-aware path | Chosen by the aerosol-aware setting, as in the base |
| B3 | Test harness (`run_tempo_tests.F90`, `tests.F90`, `tables.F90`) | Duplicate `sedi_tests`, data paths, `get_version` call | See `pr40_cpu_bfb_fixes.patch` |

## C. Deliberate design changes (not bug fixes)

| # | PR 40 location | PR 40 | Branch | Decided |
| --- | --- | --- | --- | --- |
| C1 | `driver.F90` 498-530 | Public `tempo_run` arrays `(k,i,j)` | rc.1's public `(i,k,j)`; the driver's pack/unpack converts to the `(k,i,j)` block workspace | Keep the v3.3.0 interface for host models |
| C2 | `driver.F90` 608 | Default block = whole tile | Unchanged with OpenACC; one column per block on CPU builds (whole tile was about 40% slower on CPU, results identical) | Benchmarked on CPU |
| C3 | `aerosols.F90` 50, 122 | `copyin(nwfa3d)`, first-step aerosols not returned to the host | `copy(nwfa3d)` and returned, as rc.1 does; set in the same vector loop as `nwfa` | rc.1 behaviour |

## D. Older code in PR 40 replaced by v3.3.0 code

PR 40's rewritten files started from v3.0.x code, so fixes made upstream
later were missing. These are not changes Pranay made: riming `vtboost`
slope, graupel melting ventilation, Eulerian sedimentation substep updates
and net flux, `roverrv`, gamma functions, `land_input`, `get_nc_val`,
`check_tables`, `TEMPO_IGNORE_CONVERT_ARG`, `get_version(verbose_flag)`,
`tempo_cfgs` intent. See the README table.

## E. Not carried over

- `test/run_tempo_tests.F90`: per-test NVTX ranges, and the `-o` option
  (sedimentation profiles for several columns). `-c` and `-s` are kept.

## F. GPU code added for v3.3.0 physics (not in PR 40)

Written in PR 40's patterns. Checked by scans of the whole tree, plus
reading each new kernel:

- `compute_hail_fraction`, `hail_check_and_update` (gang over columns,
  vector over levels; every level independent), `hail_fallspeed` (as
  `graupel_fallspeed`), `rime_density` (`!$acc routine seq`), the hail
  split and hail sedimentation regions in `tempo_main`, hail terms in
  `riming`, `ice_processes`, `melting`, `rain_snow_rain_graupel`,
  `sum_tendencies`, `check_over_depletion`, and hail diagnostics;
- all 82 tendency fields, including the 8 hail fields, are created and
  deleted on the device; every array local to `tempo_main` is in its data
  region; every array the driver passes is entered on the device;
  `land2d` is entered only when `land_input` is present;
- no host code in `tempo_main` reads or writes device arrays between
  kernels; every procedure called from device code has `!$acc routine`;
  module variables read in compute regions are copied in at each launch
  (all are scalars or small read-only arrays);
- one missing `private` fixed (`cmp_ok` in `aerosol_check_and_update`);
  no other scalars assigned in vector loops without `private`; the only
  per-column write in a vector loop is `column_supersaturated = .true.`
  (same value from every thread, as in PR 40).

Validated on CPU (bit for bit with rc.1) and with gfortran `-fopenacc` on
the host (bit for bit with rc.1, multi-column tiles included). Neither
checks device data movement or GPU races at run time; that needs the
nvfortran run (`nvhpc_build.sh`, `nvhpc_run.job`).

## G. Equivalence with tempo_v3.3.0-rc.1 on CPU

Science: no differences from rc.1 (`4df316e`). Checked by:

- the CI tests (122 outputs) and `multicolumn_check`, bit for bit with rc.1;
- `options_check.F90`, which runs 19 combinations of options and
  optional arguments that the CI tests do not reach: `th`/`pii`,
  aerosol- or hail-aware off, `hailhyperaware`,
  `refl10cm_from_melting`, `ml_for_nc`, `ml_for_bl_nc` with
  `qc_bl`/`qcfrac_bl`, cloud condensation off, diagnostic aerosols,
  semi-Lagrangian sedimentation, BL and radiation tendencies,
  `qcfrac`/`qifrac`, `turn_off_micro`, no `land_input`, first-step
  initialization, and surface emissions. Every prognostic and diagnostic
  is bit for bit with rc.1 (gfortran 12 at `-O0 -fcheck=all`);
- a routine-by-routine comparison with rc.1: the routines that differ have
  only GPU restructuring (block loops, directives), and the outputs above
  confirm they give the same numbers.

CPU with OpenMP, in an MPAS-like test: 4096 columns, threads each calling
`tempo_run` on their own range of cells, gfortran 12 `-O2 -fopenmp`, 4 cores.

- Results are bit for bit with rc.1, and identical with 1, 2 or 4 threads
  and with 4 or 256 tiles.
- Threads scale the same as rc.1: 1 thread 5.24 s (rc.1) vs 5.38 s
  (branch); 4 threads 1.46 s vs 1.57 s; 256 tiles 1.53 s vs 1.56 s
  (averages of 3 runs).
- `tempo_run` executes 4.5% fewer instructions than rc.1 (callgrind).
- Neither version needs more than 128 KB of stack per OpenMP thread.
- New module state:
  - the tendency workspace, `!$omp threadprivate` and grown only when a
    larger tile arrives;
  - the ML and `ta_na`/`ta_ww` arrays, which are read-only constants
    (`save, protected`; module variables are saved anyway).
- No new `save` in any procedure. The ML data is set up once in
  `tempo_init`, as in rc.1.
- On CPU the driver packs and runs one column at a time, as rc.1 does.

`threadprivate` takes effect only when TEMPO itself is compiled with OpenMP
(`-qopenmp`/`-fopenmp`), as MPAS and WRF do when built with OpenMP. A
TEMPO library built without OpenMP and then called from OpenMP threads
would share the tendency workspace between threads.
