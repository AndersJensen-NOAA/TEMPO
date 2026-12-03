program options_check
  !! Differential test for comparing two builds (for example this branch and tempo_v3.3.0-rc.1):
  !! runs 19 combinations of tempo_init flags, tempo_cfgs diagnostics and optional tempo_run
  !! arguments (t or th/pii, aerosol- and hail-aware on/off, ML cloud number, BL and radiation
  !! tendencies, cloud fractions, land_input absent, first-step initialization, surface emissions,
  !! ...) on a 3 x 2 tile for 20 steps, and writes every prognostic and every allocated diagnostic
  !! to opts_state.bin. Build it against each library with the same compiler and flags, run both,
  !! and compare the two files with cmp. Optional arguments are passed as allocatables:
  !! unallocated means absent.
  use module_mp_tempo_params, only : wp
  use module_mp_tempo_cfgs, only : ty_tempo_cfgs
  use module_mp_tempo_driver, only : tempo_init, tempo_run, ty_tempo_driver_diags, &
    tempo_aerosol_surface_emissions
  implicit none

#ifndef DATAFILE
#define DATAFILE '../test/data/mpas_59lev_test.txt'
#endif

  integer, parameter :: nz = 59, nsteps = 20, ncfg = 19
  integer, parameter :: ims = 0, ime = 4, its = 1, ite = 3
  integer, parameter :: jms = 0, jme = 3, jts = 1, jte = 2
  integer, parameter :: kms = 1, kme = nz, kts = 1, kte = nz
  real(wp), parameter :: dt = 20._wp

  real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, qg_in, ni_in, nr_in, &
    nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, pressure_in, w_in, dz_in
  real(wp), allocatable, dimension(:,:,:) :: t, th, pii, p, w, dz, qv, qc, qr, qi, qs, qg, ni, nr, &
    nc, nwfa, nifa, ng, qb, qc_bl, qcfrac_bl, qcfrac, qifrac, thten_bl, qvten_bl, qcten_bl, qiten_bl, &
    thten_lwrad, thten_swrad
  real(wp), allocatable :: nwfa2d(:,:)
  integer, allocatable :: land(:,:)
  type(ty_tempo_cfgs) :: cfgs
  type(ty_tempo_driver_diags) :: diags
  integer :: io, iout, k, i, j, step, icfg
  logical :: aer, hail, hyper, melt, mlbl, mlnc, cond, diagaer, semi, usetheta, bltend, frac, &
    offmicro, useland, zeroinit, emis

  open(newunit=io, file=DATAFILE, status='old')
  read(io, *)
  do k = 1, nz
    read(io, *) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), qg_in(k), ni_in(k), &
      nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), theta_in(k), ng_in(k), volg_in(k), pressure_in(k), &
      w_in(k), dz_in(k)
  enddo
  close(io)

  open(newunit=iout, file='opts_state.bin', form='unformatted', access='stream', status='replace')
  do icfg = 1, ncfg
    ! defaults: aerosol- and hail-aware, all diagnostics on
    aer = .true.; hail = .true.; hyper = .true.; melt = .false.; mlbl = .false.; mlnc = .false.
    cond = .true.; diagaer = .false.; semi = .false.; usetheta = .false.; bltend = .false.
    frac = .false.; offmicro = .false.; useland = .true.; zeroinit = .false.; emis = .false.
    select case (icfg)
    case (1)
    case (2);  usetheta = .true.
    case (3);  aer = .false.; hyper = .false.
    case (4);  hail = .false.; hyper = .false.
    case (5);  mlnc = .true.; mlbl = .true.
    case (6);  mlbl = .true.
    case (7);  cond = .false.
    case (8);  diagaer = .true.
    case (9);  semi = .true.
    case (10); bltend = .true.; frac = .true.
    case (11); offmicro = .true.
    case (12); useland = .false.
    case (13); zeroinit = .true.
    case (14); emis = .true.
    case (15); melt = .true.
    case (17); aer = .false.; mlnc = .true.; mlbl = .true.
    case (18); aer = .false.; useland = .false.
    case (19); aer = .false.; mlbl = .true.; frac = .true.; useland = .false.; semi = .true.
    case (16); aer = .false.; hail = .false.; hyper = .false.; usetheta = .true.; frac = .true.; bltend = .true.
    end select

    cfgs = ty_tempo_cfgs()
    call tempo_init(aerosolaware_flag=aer, hailaware_flag=hail, hailhyperaware_flag=hyper, &
      refl10cm_from_melting_flag=melt, ml_for_bl_nc_flag=mlbl, ml_for_nc_flag=mlnc, &
      force_init_flag=.true., semi_sedi_flag=semi, cloud_condensation_flag=cond, &
      diagnostic_aerosols_flag=diagaer, tempo_cfgs=cfgs)
    cfgs%refl10cm_flag = .true.
    cfgs%re_cloud_flag = .true.; cfgs%re_ice_flag = .true.; cfgs%re_snow_flag = .true.
    cfgs%max_hail_diameter_flag = .true.
    cfgs%rain_med_vol_diam_flag = .true.; cfgs%graupel_med_vol_diam_flag = .true.
    cfgs%cloud_number_mixing_ratio_flag = .true.
    cfgs%turn_off_micro_flag = offmicro

    call setup()
    do step = 1, nsteps
      if (emis) call tempo_aerosol_surface_emissions(dt, nwfa, nwfa2d, ims, ime, jms, jme, kms, kme, &
        kts, its, ite, jts, jte)
      call tempo_run(tempo_cfgs=cfgs, dt=dt, itimestep=step, t=t, th=th, pii=pii, p=p, w=w, dz=dz, &
        qv=qv, qc=qc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, nc=nc, nwfa=nwfa, nifa=nifa, ng=ng, qb=qb, &
        qc_bl=qc_bl, qcfrac_bl=qcfrac_bl, qcfrac=qcfrac, qifrac=qifrac, thten_bl=thten_bl, &
        qvten_bl=qvten_bl, qcten_bl=qcten_bl, qiten_bl=qiten_bl, thten_lwrad=thten_lwrad, &
        thten_swrad=thten_swrad, land_input=land, &
        ids=its, ide=ite, jds=jts, jde=jte, kds=kts, kde=kte, ims=ims, ime=ime, jms=jms, jme=jme, &
        kms=kms, kme=kme, its=its, ite=ite, jts=jts, jte=jte, kts=kts, kte=kte, tempo_diags=diags)
    enddo
    call dump()
    write(*,'(A,I0,A)') 'config ', icfg, ' done'
  enddo
  close(iout)

contains

  subroutine alloc(a, v)
    real(wp), allocatable, intent(inout) :: a(:,:,:)
    real(wp), intent(in) :: v
    if (allocated(a)) deallocate(a)
    allocate(a(ims:ime, kms:kme, jms:jme)); a = v
  end subroutine

  subroutine setup()
    real(wp) :: tk(nz)
    integer :: kk
    ! deallocate everything optional, then allocate what this config passes
    if (allocated(t)) deallocate(t); if (allocated(th)) deallocate(th); if (allocated(pii)) deallocate(pii)
    if (allocated(nc)) deallocate(nc); if (allocated(nwfa)) deallocate(nwfa); if (allocated(nifa)) deallocate(nifa)
    if (allocated(ng)) deallocate(ng); if (allocated(qb)) deallocate(qb)
    if (allocated(qc_bl)) deallocate(qc_bl); if (allocated(qcfrac_bl)) deallocate(qcfrac_bl)
    if (allocated(qcfrac)) deallocate(qcfrac); if (allocated(qifrac)) deallocate(qifrac)
    if (allocated(thten_bl)) deallocate(thten_bl); if (allocated(qvten_bl)) deallocate(qvten_bl)
    if (allocated(qcten_bl)) deallocate(qcten_bl); if (allocated(qiten_bl)) deallocate(qiten_bl)
    if (allocated(thten_lwrad)) deallocate(thten_lwrad); if (allocated(thten_swrad)) deallocate(thten_swrad)
    if (allocated(land)) deallocate(land); if (allocated(nwfa2d)) deallocate(nwfa2d)
    call fresh_diags()

    call alloc(p, 1.e5_wp); call alloc(w, 0._wp); call alloc(dz, 100._wp); call alloc(qv, 1.e-3_wp)
    call alloc(qc, 0._wp); call alloc(qr, 0._wp); call alloc(qi, 0._wp); call alloc(qs, 0._wp)
    call alloc(qg, 0._wp); call alloc(ni, 0._wp); call alloc(nr, 0._wp)
    if (usetheta) then
      call alloc(th, 290._wp); call alloc(pii, 1._wp)
    else
      call alloc(t, 280._wp)
    endif
    if (aer) then
      call alloc(nc, 0._wp); call alloc(nwfa, 0._wp); call alloc(nifa, 0._wp)
    endif
    if (hail) then
      call alloc(ng, 0._wp); call alloc(qb, 0._wp)
    endif
    if (mlbl .or. mlnc) then
      call alloc(qc_bl, 0._wp); call alloc(qcfrac_bl, 0._wp)
    endif
    if (frac) then
      call alloc(qcfrac, 0._wp); call alloc(qifrac, 0._wp)
    endif
    if (bltend) then
      call alloc(thten_bl, 0._wp); call alloc(qvten_bl, 0._wp); call alloc(qcten_bl, 0._wp)
      call alloc(qiten_bl, 0._wp); call alloc(thten_lwrad, 0._wp); call alloc(thten_swrad, 0._wp)
    endif
    if (useland) then
      allocate(land(ims:ime, jms:jme)); land = -9
    endif
    if (emis) then
      allocate(nwfa2d(ims:ime, jms:jme)); nwfa2d = 0._wp
    endif

    do j = jts, jte
      do i = its, ite
        tk = theta_in*(pressure_in/1.e5_wp)**0.286_wp + 1.5_wp*(i-2) - 2._wp*(j-1)
        p(i,:,j) = pressure_in
        if (usetheta) then
          pii(i,:,j) = (pressure_in/1.e5_wp)**0.286_wp
          th(i,:,j) = tk/pii(i,:,j)
        else
          t(i,:,j) = tk
        endif
        dz(i,:,j) = dz_in
        w(i,:,j) = w_in + 0.3_wp*(i-j)
        qv(i,:,j) = qv_in*(1._wp + 0.04_wp*(i-2) + 0.03_wp*(j-1))
        qc(i,:,j) = qc_in*(1._wp + 0.2_wp*(i-1))
        qr(i,:,j) = qr_in*(1._wp + 0.3_wp*(j-1))
        qi(i,:,j) = qi_in
        qs(i,:,j) = qs_in*(1._wp + 0.1_wp*(i-1))
        qg(i,:,j) = qg_in*(1._wp + 0.25_wp*(i-1) + 0.5_wp*(j-1))
        ni(i,:,j) = ni_in
        nr(i,:,j) = nr_in
        if (aer) then
          if (zeroinit) then
            nc(i,:,j) = 0._wp
          else
            nc(i,:,j) = nc_in; nwfa(i,:,j) = nwfa_in*(1._wp + 0.1_wp*i); nifa(i,:,j) = nifa_in
          endif
        endif
        if (hail) then
          if (zeroinit) then
            ng(i,:,j) = 0._wp; qb(i,:,j) = 0._wp
          else
            ng(i,:,j) = ng_in; qb(i,:,j) = volg_in*1000._wp
          endif
        endif
        if (allocated(qc_bl)) then
          do kk = 1, nz
            qc_bl(i,kk,j) = merge(2.e-4_wp*(1._wp + 0.1_wp*i), 0._wp, kk > 5 .and. kk < 20)
            qcfrac_bl(i,kk,j) = merge(0.3_wp + 0.1_wp*j, 0._wp, kk > 5 .and. kk < 20)
          enddo
        endif
        if (bltend) then
          do kk = 1, nz
            thten_bl(i,kk,j) = 1.e-4_wp*sin(0.3_wp*kk + i)
            qvten_bl(i,kk,j) = 1.e-8_wp*cos(0.2_wp*kk + j)
            qcten_bl(i,kk,j) = 1.e-9_wp*sin(0.1_wp*kk)
            qiten_bl(i,kk,j) = 1.e-10_wp*cos(0.1_wp*kk)
            thten_lwrad(i,kk,j) = -2.e-5_wp
            thten_swrad(i,kk,j) = 1.e-5_wp*j
          enddo
        endif
        if (useland) land(i,j) = mod(i+j, 2)
        if (emis) nwfa2d(i,j) = 1.e6_wp*i
      enddo
    enddo
  end subroutine setup

  subroutine fresh_diags()
    type(ty_tempo_driver_diags) :: empty
    diags = empty
  end subroutine

  subroutine w3(a)
    real(wp), allocatable, intent(in) :: a(:,:,:)
    if (allocated(a)) write(iout) a
  end subroutine
  subroutine d2(a)
    real(wp), allocatable, intent(in) :: a(:,:)
    if (allocated(a)) write(iout) a
  end subroutine

  subroutine dump()
    write(iout) icfg
    call w3(t); call w3(th); call w3(qv); call w3(qc); call w3(qr); call w3(qi); call w3(qs); call w3(qg)
    call w3(ni); call w3(nr); call w3(nc); call w3(nwfa); call w3(nifa); call w3(ng); call w3(qb)
    call w3(qcfrac); call w3(qifrac)
    call d2(diags%rain_precip); call d2(diags%cloud_precip); call d2(diags%ice_liquid_equiv_precip)
    call d2(diags%snow_liquid_equiv_precip); call d2(diags%graupel_liquid_equiv_precip)
    call d2(diags%frozen_fraction); call d2(diags%frz_rain_precip)
    call d2(diags%max_hail_diameter_sfc); call d2(diags%max_hail_diameter_column)
    call w3(diags%refl10cm); call w3(diags%re_cloud); call w3(diags%re_ice); call w3(diags%re_snow)
    call w3(diags%rain_med_vol_diam); call w3(diags%graupel_med_vol_diam)
    call w3(diags%cloud_number_mixing_ratio)
  end subroutine
end program options_check
