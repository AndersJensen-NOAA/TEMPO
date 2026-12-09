program tile_bench
  !! Times tempo_run with full microphysics on a tile of varied columns, closer to a model
  !! grid than the CI tests (whose columns are all identical).
  !!
  !!   tile_bench NI NJ [NSTEPS] [NBLOCKS] [STRIDE] [DT]
  !!
  !!   NI, NJ   tile size: NI x NJ columns (MPAS passes its cells as NI x 1)
  !!   NSTEPS   timesteps [20]; the first is timed separately (allocation, first transfers)
  !!   NBLOCKS  tempo_run calls per step, each on its own slice of the i range, run in an
  !!            OpenMP parallel loop when built with OpenMP, as a threaded model would call it
  !!            [OpenMP threads, else 1]
  !!   STRIDE   tempo_run block size; <= 0 means the build default [-1]
  !!   DT       timestep in seconds [20]
  !!
  !! Every column starts from the 59-level MPAS profile in test/data, changed by a
  !! deterministic hash of (i, j), so CPU and GPU builds get the same input:
  !!   about 30% clear columns: no condensate, drier, slight descent;
  !!   about 40% stratiform: condensate scaled 0.3-1.5, weak vertical motion;
  !!   about 30% convective: moister, updraft of 1-6 m/s, more rain, snow and graupel;
  !! plus a temperature offset of up to +/-3 K, scaled aerosols and a land/ocean mask.
  !! Before each step water vapor is added where the air rises (as in the CI "forced"
  !! tests), so cloud keeps forming. Aerosol-aware, hail-aware and hail-hyperaware physics
  !! run with the default diagnostics (reflectivity, effective radii, hail size).
  !!
  !! Only the tempo_run calls are timed. The final state goes to tile_bench_state.bin
  !! (compare two builds with bench_compare.py) and a summary line starting with
  !! "tile_bench:" goes to standard output.
  use, intrinsic :: iso_fortran_env, only : int64, real64
  use module_mp_tempo_params, only : wp
  use module_mp_tempo_cfgs, only : ty_tempo_cfgs
  use module_mp_tempo_driver, only : tempo_init, tempo_run, ty_tempo_driver_diags
#ifdef _OPENMP
  use omp_lib, only : omp_get_max_threads
#endif
  implicit none

#ifndef DATAFILE
#define DATAFILE '../test/data/mpas_59lev_test.txt'
#endif
  integer, parameter :: nz = 59, kms = 1, kme = nz, kts = 1, kte = nz
  real(wp), parameter :: forcing_gamma = 1.e-6_wp !! vapor added per meter of ascent [kg/kg/m]
  real(wp), parameter :: forcing_w_max = 4._wp    !! vertical velocity cap for the forcing [m/s]

  real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, qg_in, ni_in, nr_in, &
    nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, pressure_in, w_in, dz_in
  real(wp), dimension(:,:,:), allocatable :: t, p, w, dz, qv, qc, qr, qi, qs, qg, ni, nr, nc, &
    nwfa, nifa, ng, qb
  integer, dimension(:,:), allocatable :: land
  real(wp), dimension(:,:,:), allocatable :: precip2d
  type(ty_tempo_driver_diags), dimension(:), allocatable :: diags
  integer, dimension(:), allocatable :: b_its, b_ite
  type(ty_tempo_cfgs) :: cfgs

  integer :: ni_cols, nj_cols, nsteps, nblocks, stride, nthreads
  real(wp) :: dt
  integer :: ims, ime, jms, jme, its, ite, jts, jte
  integer :: io, i, j, k, b, step, nclear, nstrat, nconv, ncloudy
  integer(int64) :: c0, c1, rate
  real(real64) :: t_first, t_rest, t_min, t_max, t_step, precip
  real(wp) :: u(6), shape_k, rain_scale

  call read_args()
  its = 1; ite = ni_cols; jts = 1; jte = nj_cols
  ims = its; ime = ite; jms = jts; jme = jte

  open(newunit=io, file=DATAFILE, status='old')
  read(io, *)
  do k = 1, nz
    read(io, *) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), qg_in(k), ni_in(k), &
      nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), theta_in(k), ng_in(k), volg_in(k), pressure_in(k), &
      w_in(k), dz_in(k)
  enddo
  close(io)

  allocate(t(ims:ime, kms:kme, jms:jme), p(ims:ime, kms:kme, jms:jme), w(ims:ime, kms:kme, jms:jme), &
    dz(ims:ime, kms:kme, jms:jme), qv(ims:ime, kms:kme, jms:jme), qc(ims:ime, kms:kme, jms:jme), &
    qr(ims:ime, kms:kme, jms:jme), qi(ims:ime, kms:kme, jms:jme), qs(ims:ime, kms:kme, jms:jme), &
    qg(ims:ime, kms:kme, jms:jme), ni(ims:ime, kms:kme, jms:jme), nr(ims:ime, kms:kme, jms:jme), &
    nc(ims:ime, kms:kme, jms:jme), nwfa(ims:ime, kms:kme, jms:jme), nifa(ims:ime, kms:kme, jms:jme), &
    ng(ims:ime, kms:kme, jms:jme), qb(ims:ime, kms:kme, jms:jme))
  allocate(land(ims:ime, jms:jme))

  ! varied columns
  nclear = 0; nstrat = 0; nconv = 0
  do j = jts, jte
    do i = its, ite
      do k = 1, 6
        u(k) = hash01(i, j, k)
      enddo
      p(i,:,j) = pressure_in
      dz(i,:,j) = dz_in
      t(i,:,j) = theta_in*(pressure_in/1.e5_wp)**0.286_wp + 6._wp*(u(2) - 0.5_wp)
      nwfa(i,:,j) = nwfa_in*(0.5_wp + 1.5_wp*u(5))
      nifa(i,:,j) = nifa_in*(0.5_wp + 1.5_wp*u(6))
      land(i,j) = merge(1, 0, u(6) < 0.4_wp)
      ng(i,:,j) = ng_in
      qb(i,:,j) = volg_in*1000._wp
      ni(i,:,j) = ni_in
      nr(i,:,j) = nr_in
      nc(i,:,j) = nc_in
      if (u(1) < 0.3_wp) then
        ! clear sky
        nclear = nclear + 1
        qv(i,:,j) = qv_in*(0.6_wp + 0.3_wp*u(3))
        w(i,:,j) = -0.05_wp - 0.2_wp*u(4)
        qc(i,:,j) = 0._wp; qr(i,:,j) = 0._wp; qi(i,:,j) = 0._wp; qs(i,:,j) = 0._wp; qg(i,:,j) = 0._wp
        ni(i,:,j) = 0._wp; nr(i,:,j) = 0._wp; nc(i,:,j) = 0._wp; ng(i,:,j) = 0._wp; qb(i,:,j) = 0._wp
      else if (u(1) < 0.7_wp) then
        ! stratiform
        nstrat = nstrat + 1
        qv(i,:,j) = qv_in*(0.95_wp + 0.07_wp*u(3))
        w(i,:,j) = w_in + 0.5_wp*(u(4) - 0.5_wp)
        qc(i,:,j) = qc_in*(0.3_wp + 1.2_wp*u(3))
        qr(i,:,j) = qr_in*(0.3_wp + 1.2_wp*u(4))
        qi(i,:,j) = qi_in*(0.3_wp + 1.2_wp*u(5))
        qs(i,:,j) = qs_in*(0.3_wp + 1.2_wp*u(2))
        qg(i,:,j) = qg_in*(0.3_wp + 1.2_wp*u(6))
      else
        ! convective: updraft peaking mid-column
        nconv = nconv + 1
        qv(i,:,j) = qv_in*(1.0_wp + 0.08_wp*u(3))
        rain_scale = 1._wp + 2._wp*u(4)
        do k = 1, nz
          shape_k = sin(3.14159265_wp*real(k-1, wp)/real(nz-1, wp))
          w(i,k,j) = w_in(k) + (1._wp + 5._wp*u(5))*shape_k
        enddo
        qc(i,:,j) = qc_in*(1._wp + 2._wp*u(3))
        qr(i,:,j) = qr_in*rain_scale
        qi(i,:,j) = qi_in*(1._wp + 2._wp*u(2))
        qs(i,:,j) = qs_in*(1._wp + 2._wp*u(6))
        qg(i,:,j) = qg_in*(2._wp + 2._wp*u(4))
        qb(i,:,j) = volg_in*1000._wp*(2._wp + 2._wp*u(4))
      endif
    enddo
  enddo

  cfgs = ty_tempo_cfgs()
  call tempo_init(aerosolaware_flag=.true., hailaware_flag=.true., hailhyperaware_flag=.true., &
    ml_for_bl_nc_flag=.true., tempo_cfgs=cfgs)

  ! slices of the i range, one tempo_run call each
  nblocks = max(1, min(nblocks, ni_cols))
  allocate(diags(nblocks), b_its(nblocks), b_ite(nblocks))
  do b = 1, nblocks
    b_its(b) = its + ((b-1)*ni_cols)/nblocks
    b_ite(b) = its + (b*ni_cols)/nblocks - 1
  enddo

  t_first = 0; t_rest = 0; t_min = huge(1._real64); t_max = 0
  do step = 1, nsteps
    ! forcing outside tempo_run (not timed): vapor added in ascent
    qv = qv + forcing_gamma*min(max(w, 0._wp), forcing_w_max)*dt

    call system_clock(c0, rate)
    !$omp parallel do schedule(static) private(b)
    do b = 1, nblocks
      call run_block(b)
    enddo
    !$omp end parallel do
    call system_clock(c1)

    t_step = real(c1 - c0, real64)/real(rate, real64)
    if (step == 1) then
      t_first = t_step
    else
      t_rest = t_rest + t_step
      t_min = min(t_min, t_step); t_max = max(t_max, t_step)
    endif
  enddo

  ncloudy = 0
  precip = 0
  do j = jts, jte
    do i = its, ite
      if (any(qc(i,:,j) + qi(i,:,j) > 1.e-6_wp)) ncloudy = ncloudy + 1
    enddo
  enddo
  do b = 1, nblocks
    precip = precip + sum(real(diags(b)%rain_precip, real64)) + sum(real(diags(b)%snow_liquid_equiv_precip, real64)) &
      + sum(real(diags(b)%graupel_liquid_equiv_precip, real64))
  enddo

  open(newunit=io, file='tile_bench_state.bin', form='unformatted', access='stream', status='new')
  write(io) ni_cols, nj_cols, nz, 14
  write(io) t, qv, qc, qr, qi, qs, qg, ni, nr, nc, nwfa, nifa, ng, qb
  ! surface precipitation of the last step, gathered from the blocks into whole-tile arrays
  allocate(precip2d(its:ite, jts:jte, 3))
  do b = 1, nblocks
    precip2d(b_its(b):b_ite(b), :, 1) = diags(b)%rain_precip(b_its(b):b_ite(b), :)
    precip2d(b_its(b):b_ite(b), :, 2) = diags(b)%snow_liquid_equiv_precip(b_its(b):b_ite(b), :)
    precip2d(b_its(b):b_ite(b), :, 3) = diags(b)%graupel_liquid_equiv_precip(b_its(b):b_ite(b), :)
  enddo
  write(io) precip2d
  close(io)

  write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,F0.1)') 'columns ', ni_cols*nj_cols, ' (', ni_cols, ' x ', &
    nj_cols, '), levels ', nz, ', steps ', nsteps, ', tempo_run calls per step ', nblocks, &
    ', threads ', nthreads, ', stride ', stride, ', dt ', dt
  write(*,'(A,I0,A,I0,A,I0,A,I0,A,ES10.3)') 'start: clear ', nclear, ', stratiform ', nstrat, &
    ', convective ', nconv, '; end: columns with cloud ', ncloudy, ', tile precip sum ', precip
  if (nsteps > 1) then
    write(*,'(A,I0,A,I0,A,I0,A,F0.4,A,F0.4,A,F0.4,A,F0.4,A,F0.3)') 'tile_bench: ni=', ni_cols, ' nj=', nj_cols, &
      ' calls=', nblocks, ' first_step_s=', t_first, ' mean_step_s=', t_rest/(nsteps-1), &
      ' min_step_s=', t_min, ' max_step_s=', t_max, &
      ' us_per_column_step=', 1.e6_real64*t_rest/(nsteps-1)/real(ni_cols*nj_cols, real64)
  else
    write(*,'(A,I0,A,I0,A,I0,A,F0.4)') 'tile_bench: ni=', ni_cols, ' nj=', nj_cols, ' calls=', nblocks, &
      ' first_step_s=', t_first
  endif

contains

  subroutine run_block(bb)
    integer, intent(in) :: bb
    if (stride > 0) then
      call tempo_run(tempo_cfgs=cfgs, dt=dt, itimestep=step, t=t, p=p, w=w, dz=dz, &
        qv=qv, qc=qc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, nc=nc, nwfa=nwfa, nifa=nifa, &
        ng=ng, qb=qb, land_input=land, &
        ids=its, ide=ite, jds=jts, jde=jte, kds=kts, kde=kte, ims=ims, ime=ime, jms=jms, jme=jme, &
        kms=kms, kme=kme, its=b_its(bb), ite=b_ite(bb), jts=jts, jte=jte, kts=kts, kte=kte, &
        tempo_diags=diags(bb), stride=stride)
    else
      call tempo_run(tempo_cfgs=cfgs, dt=dt, itimestep=step, t=t, p=p, w=w, dz=dz, &
        qv=qv, qc=qc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, nc=nc, nwfa=nwfa, nifa=nifa, &
        ng=ng, qb=qb, land_input=land, &
        ids=its, ide=ite, jds=jts, jde=jte, kds=kts, kde=kte, ims=ims, ime=ime, jms=jms, jme=jme, &
        kms=kms, kme=kme, its=b_its(bb), ite=b_ite(bb), jts=jts, jte=jte, kts=kts, kte=kte, &
        tempo_diags=diags(bb))
    endif
  end subroutine run_block

  real(wp) function hash01(ii, jj, kk)
    !! deterministic value in [0, 1) from (ii, jj, kk), the same on every compiler
    integer, intent(in) :: ii, jj, kk
    integer(int64) :: h
    h = int(ii, int64)*73856093_int64 + int(jj, int64)*19349663_int64 + int(kk, int64)*83492791_int64
    h = iand(h, 2147483647_int64)
    h = iand(ieor(h, ishft(h, -13))*1103515245_int64 + 12345_int64, 2147483647_int64)
    h = iand(ieor(h, ishft(h, -7))*1103515245_int64 + 12345_int64, 2147483647_int64)
    h = iand(ieor(h, ishft(h, -11))*1103515245_int64 + 12345_int64, 2147483647_int64)
    hash01 = real(ishft(h, -7), wp)/16777216._wp
  end function hash01

  subroutine read_args()
    character(len=32) :: arg
    integer :: n
    n = command_argument_count()
    if (n < 2) then
      write(*,'(A)') 'usage: tile_bench NI NJ [NSTEPS] [NBLOCKS] [STRIDE] [DT]'
      error stop 2
    endif
    call get_command_argument(1, arg); read(arg, *) ni_cols
    call get_command_argument(2, arg); read(arg, *) nj_cols
    nsteps = 20; stride = -1; dt = 20._wp
    nthreads = 1
#ifdef _OPENMP
    nthreads = omp_get_max_threads()
#endif
    nblocks = nthreads
    if (n >= 3) then; call get_command_argument(3, arg); read(arg, *) nsteps; endif
    if (n >= 4) then; call get_command_argument(4, arg); read(arg, *) nblocks; endif
    if (n >= 5) then; call get_command_argument(5, arg); read(arg, *) stride; endif
    if (n >= 6) then; call get_command_argument(6, arg); read(arg, *) dt; endif
    if (ni_cols < 1 .or. nj_cols < 1 .or. nsteps < 1) error stop 'tile_bench: NI, NJ and NSTEPS must be positive'
  end subroutine read_args

end program tile_bench
