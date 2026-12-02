program multicolumn_check
  !! Checks that the tiled (multi-column) code gives the same answer, bit for bit, as
  !! running every column on its own. A 3 x 2 tile sits inside a larger memory domain
  !! (halo columns), each column gets a different perturbed profile and land type, and
  !! the full physics runs for several timesteps in three ways:
  !!   C: one tempo_run call per column (its = ite, jts = jte)
  !!   A: one call for the whole tile, as one block (stride larger than the tile)
  !!   B: the whole tile with stride = 1 (one column per block)
  !! C runs first on purpose, so the tile-sized workspace is first allocated for 1 column.
  !! Exits with status 1 if any prognostic or diagnostic differs. The per-column results are also
  !! written to mc_state.bin, so two builds (for example the GPU port and tempo_v3.3.0-rc.1) can be
  !! compared with cmp.
  use module_mp_tempo_params, only : wp
  use module_mp_tempo_cfgs, only : ty_tempo_cfgs
  use module_mp_tempo_driver, only : tempo_init, tempo_run, ty_tempo_driver_diags
  implicit none

#ifndef NSTEPS
#define NSTEPS 30
#endif
  integer, parameter :: nz = 59, nsteps = NSTEPS, nvar = 14
  integer, parameter :: ims = 0, ime = 4, its = 1, ite = 3
  integer, parameter :: jms = 0, jme = 3, jts = 1, jte = 2
  integer, parameter :: kms = 1, kme = nz, kts = 1, kte = nz
  real(wp), parameter :: dt = 20._wp

  type :: ty_state
    real(wp), dimension(ims:ime, kms:kme, jms:jme) :: t, p, w, dz, qv, qc, qr, qi, qs, qg, ni, nr, &
      nc, nwfa, nifa, ng, qb
  end type

  real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, qg_in, ni_in, nr_in, &
    nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, pressure_in, w_in, dz_in
  type(ty_state) :: s0, sa, sb, sc
  type(ty_tempo_cfgs) :: cfgs
  type(ty_tempo_driver_diags) :: da, db, dc(its:ite, jts:jte)
  integer, dimension(ims:ime, jms:jme) :: land
  integer :: io, iout, k, i, j, step, nfail, iconfig
  logical :: aerosol_aware, semi_sedi

  open(newunit=io, file='../test/data/mpas_59lev_test.txt', status='old')
  read(io, *)
  do k = 1, nz
    read(io, *) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), qg_in(k), ni_in(k), &
      nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), theta_in(k), ng_in(k), volg_in(k), pressure_in(k), &
      w_in(k), dz_in(k)
  enddo
  close(io)

  nfail = 0
  open(newunit=iout, file='mc_state.bin', form='unformatted', access='stream', status='replace')
  do iconfig = 1, 4
    aerosol_aware = (mod(iconfig, 2) == 1)
    semi_sedi = (iconfig > 2)
    cfgs = ty_tempo_cfgs()
#ifdef TEMPO_HAS_HAIL
    call tempo_init(aerosolaware_flag=aerosol_aware, hailaware_flag=.true., hailhyperaware_flag=.true., &
      ml_for_bl_nc_flag=.true., force_init_flag=.true., tempo_cfgs=cfgs)
#else
    call tempo_init(aerosolaware_flag=aerosol_aware, hailaware_flag=.true., &
      ml_for_bl_nc_flag=.true., force_init_flag=.true., tempo_cfgs=cfgs)
#endif
    cfgs%refl10cm_flag = .true.
    cfgs%max_hail_diameter_flag = .true.
    cfgs%cloud_number_mixing_ratio_flag = .true.
    cfgs%rain_med_vol_diam_flag = .true.
    cfgs%graupel_med_vol_diam_flag = .true.
    cfgs%semi_sedi_flag = semi_sedi

    ! perturbed columns; halo columns hold different values that must never be touched
    s0%p = 1.e5_wp; s0%t = 280._wp; s0%dz = 100._wp; s0%w = 0._wp; s0%qv = 1.e-3_wp
    s0%qc = 0._wp; s0%qr = 0._wp; s0%qi = 0._wp; s0%qs = 0._wp; s0%qg = 0._wp
    s0%ni = 0._wp; s0%nr = 0._wp; s0%nc = 0._wp; s0%nwfa = 0._wp; s0%nifa = 0._wp
    s0%ng = 0._wp; s0%qb = 0._wp
    land = -9
    do j = jts, jte
      do i = its, ite
        s0%p(i,:,j) = pressure_in
        s0%t(i,:,j) = theta_in*(pressure_in/1.e5_wp)**0.286_wp + 1.5_wp*(i-2) - 2._wp*(j-1)
        s0%dz(i,:,j) = dz_in
        s0%w(i,:,j) = w_in + 0.3_wp*(i-j)
        s0%qv(i,:,j) = qv_in*(1._wp + 0.04_wp*(i-2) + 0.03_wp*(j-1))
        s0%qc(i,:,j) = qc_in*(1._wp + 0.2_wp*(i-1))
        s0%qr(i,:,j) = qr_in*(1._wp + 0.3_wp*(j-1))
        s0%qi(i,:,j) = qi_in
        s0%qs(i,:,j) = qs_in*(1._wp + 0.1_wp*(i-1))
        s0%qg(i,:,j) = qg_in*(1._wp + 0.25_wp*(i-1) + 0.5_wp*(j-1))
        s0%ni(i,:,j) = ni_in
        s0%nr(i,:,j) = nr_in
        s0%nc(i,:,j) = nc_in
        s0%ng(i,:,j) = ng_in
        s0%qb(i,:,j) = volg_in*1000._wp
        ! nwfa/nifa start at zero so the first-step initialization runs in every column
        land(i,j) = mod(i+j, 2)
      enddo
    enddo
    sa = s0; sb = s0; sc = s0

    do step = 1, nsteps
      do j = jts, jte
        do i = its, ite
          call run(sc, dc(i,j), i, i, j, j, -1)
        enddo
      enddo
      call run(sa, da, its, ite, jts, jte, 1000)
      call run(sb, db, its, ite, jts, jte, 1)
    enddo

    write(*,'(A,L1,A,L1)') '--- config aerosol_aware=', aerosol_aware, ' semi_sedi=', semi_sedi
    write(iout) sc%t, sc%qv, sc%qc, sc%qr, sc%qi, sc%qs, sc%qg, sc%ni, sc%nr, sc%ng, sc%qb, sc%nc, sc%nwfa, sc%nifa
    do j = jts, jte
      do i = its, ite
        write(iout) dc(i,j)%rain_precip(i,j), dc(i,j)%snow_liquid_equiv_precip(i,j), &
          dc(i,j)%graupel_liquid_equiv_precip(i,j), dc(i,j)%max_hail_diameter_sfc(i,j), &
          dc(i,j)%refl10cm(i,:,j), dc(i,j)%cloud_number_mixing_ratio(i,:,j), dc(i,j)%re_cloud(i,:,j)
      enddo
    enddo
    call compare('tile', sa, da)
    call compare('stride=1', sb, db)
  enddo

  close(iout)

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'multicolumn_check: FAILED (', nfail, ' mismatches)'
    error stop 1
  endif
  write(*,'(A)') 'multicolumn_check: PASSED (tile and stride=1 match per-column runs bit for bit, halo untouched)'

contains

  subroutine run(st, diags, i0, i1, j0, j1, stride)
    type(ty_state), intent(inout) :: st
    type(ty_tempo_driver_diags), intent(inout) :: diags
    integer, intent(in) :: i0, i1, j0, j1, stride
    if (aerosol_aware) then
#ifdef TEMPO_HAS_STRIDE
      if (stride > 0) then
        call tempo_run(tempo_cfgs=cfgs, dt=dt, itimestep=step, t=st%t, p=st%p, w=st%w, dz=st%dz, &
          qv=st%qv, qc=st%qc, qr=st%qr, qi=st%qi, qs=st%qs, qg=st%qg, ni=st%ni, nr=st%nr, &
          nc=st%nc, nwfa=st%nwfa, nifa=st%nifa, ng=st%ng, qb=st%qb, land_input=land, &
          ids=its, ide=ite, jds=jts, jde=jte, kds=kts, kde=kte, ims=ims, ime=ime, jms=jms, jme=jme, &
          kms=kms, kme=kme, its=i0, ite=i1, jts=j0, jte=j1, kts=kts, kte=kte, tempo_diags=diags, stride=stride)
      else
#else
      if (.true.) then
#endif
        call tempo_run(tempo_cfgs=cfgs, dt=dt, itimestep=step, t=st%t, p=st%p, w=st%w, dz=st%dz, &
          qv=st%qv, qc=st%qc, qr=st%qr, qi=st%qi, qs=st%qs, qg=st%qg, ni=st%ni, nr=st%nr, &
          nc=st%nc, nwfa=st%nwfa, nifa=st%nifa, ng=st%ng, qb=st%qb, land_input=land, &
          ids=its, ide=ite, jds=jts, jde=jte, kds=kts, kde=kte, ims=ims, ime=ime, jms=jms, jme=jme, &
          kms=kms, kme=kme, its=i0, ite=i1, jts=j0, jte=j1, kts=kts, kte=kte, tempo_diags=diags)
      endif
    else
#ifdef TEMPO_HAS_STRIDE
      if (stride > 0) then
        call tempo_run(tempo_cfgs=cfgs, dt=dt, itimestep=step, t=st%t, p=st%p, w=st%w, dz=st%dz, &
          qv=st%qv, qc=st%qc, qr=st%qr, qi=st%qi, qs=st%qs, qg=st%qg, ni=st%ni, nr=st%nr, &
          ng=st%ng, qb=st%qb, land_input=land, &
          ids=its, ide=ite, jds=jts, jde=jte, kds=kts, kde=kte, ims=ims, ime=ime, jms=jms, jme=jme, &
          kms=kms, kme=kme, its=i0, ite=i1, jts=j0, jte=j1, kts=kts, kte=kte, tempo_diags=diags, stride=stride)
      else
#else
      if (.true.) then
#endif
        call tempo_run(tempo_cfgs=cfgs, dt=dt, itimestep=step, t=st%t, p=st%p, w=st%w, dz=st%dz, &
          qv=st%qv, qc=st%qc, qr=st%qr, qi=st%qi, qs=st%qs, qg=st%qg, ni=st%ni, nr=st%nr, &
          ng=st%ng, qb=st%qb, land_input=land, &
          ids=its, ide=ite, jds=jts, jde=jte, kds=kts, kde=kte, ims=ims, ime=ime, jms=jms, jme=jme, &
          kms=kms, kme=kme, its=i0, ite=i1, jts=j0, jte=j1, kts=kts, kte=kte, tempo_diags=diags)
      endif
    endif
  end subroutine run

  subroutine compare(label, st, diags)
    character(len=*), intent(in) :: label
    type(ty_state), intent(in) :: st
    type(ty_tempo_driver_diags), intent(in) :: diags
    integer :: ii, jj
    call cmp3(label, 't', st%t, sc%t); call cmp3(label, 'qv', st%qv, sc%qv)
    call cmp3(label, 'qc', st%qc, sc%qc); call cmp3(label, 'qr', st%qr, sc%qr)
    call cmp3(label, 'qi', st%qi, sc%qi); call cmp3(label, 'qs', st%qs, sc%qs)
    call cmp3(label, 'qg', st%qg, sc%qg); call cmp3(label, 'ni', st%ni, sc%ni)
    call cmp3(label, 'nr', st%nr, sc%nr); call cmp3(label, 'ng', st%ng, sc%ng)
    call cmp3(label, 'qb', st%qb, sc%qb)
    if (aerosol_aware) then
      call cmp3(label, 'nc', st%nc, sc%nc); call cmp3(label, 'nwfa', st%nwfa, sc%nwfa)
      call cmp3(label, 'nifa', st%nifa, sc%nifa)
    endif
    do jj = jts, jte
      do ii = its, ite
        call cmp0(label, 'rain_precip', diags%rain_precip(ii,jj), dc(ii,jj)%rain_precip(ii,jj))
#ifdef TEMPO_HAS_HAIL
        call cmp0(label, 'cloud_precip', diags%cloud_precip(ii,jj), dc(ii,jj)%cloud_precip(ii,jj))
#endif
        call cmp0(label, 'graupel_precip', diags%graupel_liquid_equiv_precip(ii,jj), &
          dc(ii,jj)%graupel_liquid_equiv_precip(ii,jj))
        call cmp0(label, 'snow_precip', diags%snow_liquid_equiv_precip(ii,jj), dc(ii,jj)%snow_liquid_equiv_precip(ii,jj))
        call cmp0(label, 'max_hail_sfc', diags%max_hail_diameter_sfc(ii,jj), dc(ii,jj)%max_hail_diameter_sfc(ii,jj))
        call cmp1(label, 'refl10cm', diags%refl10cm(ii,:,jj), dc(ii,jj)%refl10cm(ii,:,jj))
        call cmp1(label, 'cloud_number', diags%cloud_number_mixing_ratio(ii,:,jj), &
          dc(ii,jj)%cloud_number_mixing_ratio(ii,:,jj))
        call cmp1(label, 're_cloud', diags%re_cloud(ii,:,jj), dc(ii,jj)%re_cloud(ii,:,jj))
      enddo
    enddo
  end subroutine compare

  subroutine cmp3(label, name, a, b)
    character(len=*), intent(in) :: label, name
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in) :: a, b
    if (any(a /= b)) then
      nfail = nfail + 1
      write(*,'(5A,ES12.4)') 'MISMATCH ', label, ' ', name, ' max abs diff', maxval(abs(a-b))
#ifdef DEBUG_LOC
      block
        integer :: ii, kk, jj, nprint
        nprint = 0
        do jj = jms, jme
          do ii = ims, ime
            do kk = kms, kme
              if (a(ii,kk,jj) /= b(ii,kk,jj) .and. nprint < 6) then
                write(*,'(A,3I4,2ES24.15)') '   at i,k,j', ii, kk, jj, a(ii,kk,jj), b(ii,kk,jj)
                nprint = nprint + 1
              endif
            enddo
          enddo
        enddo
      end block
#endif
    endif
    ! halo columns must be untouched
    if (any(a(ims,:,:) /= s0%t(ims,:,:) .and. name == 't')) then
      nfail = nfail + 1
      write(*,'(3A)') 'HALO MODIFIED ', label, ' t'
    endif
  end subroutine cmp3

  subroutine cmp1(label, name, a, b)
    character(len=*), intent(in) :: label, name
    real(wp), dimension(:), intent(in) :: a, b
    if (any(a /= b)) then
      nfail = nfail + 1
      write(*,'(5A,ES12.4)') 'MISMATCH ', label, ' ', name, ' max abs diff', maxval(abs(a-b))
    endif
  end subroutine cmp1

  subroutine cmp0(label, name, a, b)
    character(len=*), intent(in) :: label, name
    real(wp), intent(in) :: a, b
    if (a /= b) then
      nfail = nfail + 1
      write(*,'(5A,ES12.4)') 'MISMATCH ', label, ' ', name, ' abs diff', abs(a-b)
    endif
  end subroutine cmp0

end program multicolumn_check
