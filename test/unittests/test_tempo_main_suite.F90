module test_tempo_main_suite
  !! unit test suite for module_mp_tempo_main
  use testdrive, only : new_unittest, unittest_type, error_type, check
  use module_mp_tempo_params, only : wp, sp, dp, r_c, t_nc, r_s, tc, t0, &  
    r_r, n0r_exp, crg, org2, org1, bm_r, am_r, cre, mu_r, mu_g, &
    idx_bg1, r_g, n0g_exp, cgg, ogg2, ogg1, bm_g, am_g, cge, r_i, nt_i, &
    av_r, fv_r, org3, melt_memory_area, &
    initialize_graupel_vars, initialize_parameters, initialize_bins_for_tables
  use module_mp_tempo_main, only : get_cloud_table_index, get_snow_table_index, &
    get_temperature_table_index, get_rain_table_index, get_graupel_table_index, &
    get_ice_table_index, partial_melting, bigg_enhancement_factor, enhance_bigg_freezing, ty_tend
  use module_mp_tempo_diags, only : freezing_rain
  implicit none
  private

  integer, parameter :: nz_melt = 6 !! levels in the partial melting test column

  public :: collect_tempo_main_suite

  contains

  ! collect all exported unit tests
  subroutine collect_tempo_main_suite(testsuite)
    ! collection of tests
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
      new_unittest("get_cloud_table_index(rc=1.2345e-4) returns index where rc is between r_c(index) and r_c(index+1)", &
        getCloudTableIndex_massIndexCorrect), &
      new_unittest("get_cloud_table_index(nc=54.321e6) returns index where nc is between t_nc(index-1) and t_nc(index)", &
        getCloudTableIndex_numberIndexCorrect), &
      new_unittest("get_snow_table_index(rs=2.3456e-4) returns index where rs is between r_s(index) and r_s(index+1)", &
        getSnowTableIndex_massIndexCorrect), &
      new_unittest("get_temperature_table_index(temp=-23.4) returns index where temp is between tc(index-1) and tc(index)", &
        getTemperatureTableIndex_IndexCorrect), &
      new_unittest("get_rain_table_index(rr=1.2345e-4) returns index where rr is between r_r(index) and r_r(index+1)", &
        getRainTableIndex_massIndexCorrect), &
      new_unittest("get_rain_table_index(mvd = 1.234e-3) returns index where mvd is between mvd(index) and mvd(index+1)", &
        getRainTableIndex_n0expIndexCorrectMvd), &
      new_unittest("get_graupel_table_index(rg=1.2345e-4) returns index where rg is between r_g(index) and r_g(index+1)", &
        getGraupelTableIndex_massIndexCorrect), &
      new_unittest("get_graupel_table_index(mvd = 5.6789e-3) returns index where mvd is between mvd(index) and mvd(index+1)", &
        getGraupelTableIndex_n0expIndexCorrectMvd), &
      new_unittest("get_ice_table_index(ri=1.2345e-6) returns index where ri is between r_i(index) and r_i(index+1)", &
        getIceTableIndex_massIndexCorrect), &
      new_unittest("get_ice_table_index(ni=100000.) returns index where ni is between nt_i(index) and nt_i(index+1)", &
        getIceTableIndex_numberIndexCorrect), &
      new_unittest("partial_melting returns the expected fractions below a melting layer", &
        partialMelting_fractionsCorrect), &
      new_unittest("partial_melting returns zero for rain without melting", &
        partialMelting_noMeltingIsZero), &
      new_unittest("partial_melting fades below where the ice disappears", &
        partialMelting_fadesBelowIce), &
      new_unittest("enhance_bigg_freezing returns the expected mass and number fractions frozen", &
        enhanceBiggFreezing_fractionsCorrect), &
      new_unittest("freezing_rain returns the FRAM rain-rate ice accretion", &
        freezingRain_iceAccretionCorrect) &
      ]

  end subroutine collect_tempo_main_suite


  subroutine freezingRain_iceAccretionCorrect(error)
    !! test freezing_rain at 6 mm/h for a 20 s time step: below -0.5 C the ice is 0.1395 P^-0.541
    !! times the liquid, with P in inches per hour (about 0.30), and there is none at -0.4 C
    type(error_type), allocatable, intent(out) :: error
    real(wp) :: frz_rain, frz_rain_ice, liquid, expected
    liquid = 6._wp*20._wp/3600._wp
    expected = 0.1395_wp*(6._wp/25.4_wp)**(-0.541_wp)*liquid
    call freezing_rain(temp=t0-2._wp, rain_precip=liquid, frz_rain=frz_rain, dt=20._wp, &
      frz_rain_ice=frz_rain_ice)
    write(*,*) 'frz_rain=', frz_rain, ' frz_rain_ice=', frz_rain_ice, ' expected=', expected
    call check(error, abs(frz_rain-liquid) < 1.e-6_wp*liquid)
    if (allocated(error)) return
    call check(error, abs(frz_rain_ice-expected) < 1.e-5_wp*expected)
    if (allocated(error)) return
    call check(error, abs(frz_rain_ice/liquid-0.305_wp) < 0.005_wp)
    if (allocated(error)) return
    call freezing_rain(temp=t0-0.4_wp, rain_precip=liquid, frz_rain=frz_rain, dt=20._wp, &
      frz_rain_ice=frz_rain_ice)
    call check(error, frz_rain == 0._wp .and. frz_rain_ice == 0._wp)
    if (allocated(error)) return
  end subroutine freezingRain_iceAccretionCorrect


  subroutine setup_tables()
    !! set the parameters and table bins these tests read, so the suite does not
    !! depend on another suite having run first (hail-aware, as in tempo_init)
    call initialize_graupel_vars(hail_flag=.true.)
    call initialize_parameters()
    call initialize_bins_for_tables()
  end subroutine setup_tables

  subroutine getCloudTableIndex_massIndexCorrect(error)
    !! test get_cloud_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_c, idx_n
    real(wp) :: mass, number
    call setup_tables()
    mass = 1.2345e-4
    number = 54.321e6
    call get_cloud_table_index(mass, number, idx_c, idx_n)
    write(*,*) 'idx_c=', idx_c, ' mass=', mass, ' r_c(idx_c)=', r_c(idx_c), &
      ' r_c(idx_c+1)=', r_c(idx_c+1)
    call check(error, (mass >= r_c(idx_c) .and. mass <= r_c(idx_c+1)))
    if (allocated(error)) return
  end subroutine getCloudTableIndex_massIndexCorrect


  subroutine getCloudTableIndex_numberIndexCorrect(error)
    !! test get_cloud_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_c, idx_n
    real(wp) :: mass, number
    call setup_tables()
    mass = 1.2345e-4
    number = 54.321e6
    call get_cloud_table_index(mass, number, idx_c, idx_n)
    write(*,*) 'idx_n=', idx_n, ' number=', number, ' t_nc(idx_n-1)=', t_nc(idx_n-1), &
      ' t_nc(idx_n)=', t_nc(idx_n)
    call check(error, (number >= t_nc(idx_n-1) .and. number <= t_nc(idx_n)))
    if (allocated(error)) return
  end subroutine getCloudTableIndex_numberIndexCorrect


  subroutine getSnowTableIndex_massIndexCorrect(error)
    !! test get_snow_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_s
    real(wp) :: mass
    call setup_tables()
    mass = 2.3456e-4
    call get_snow_table_index(mass, idx_s)
    write(*,*) 'idx_s=', idx_s, ' mass=', mass, ' r_s(idx_s)=', r_s(idx_s), &
      ' r_s(idx_s+1)=', r_s(idx_s+1)
    call check(error, (mass >= r_s(idx_s) .and. mass <= r_s(idx_s+1)))
    if (allocated(error)) return
  end subroutine getSnowTableIndex_massIndexCorrect


  subroutine getTemperatureTableIndex_IndexCorrect(error)
    !! test get_temperature_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_t
    real(wp) :: temp
    call setup_tables()
    temp = t0 - 23.4_wp
    call get_temperature_table_index(temp, idx_t)
    write(*,*) 'idx_t=', idx_t, ' temp=', temp-t0, ' tc(idx_t-1)=', tc(idx_t-1), &
      ' tc(idx_t)=', tc(idx_t)
    call check(error, (temp-t0 <= tc(idx_t-1) .and. temp-t0 >= tc(idx_t)))
    if (allocated(error)) return
  end subroutine getTemperatureTableIndex_IndexCorrect


  subroutine getRainTableIndex_massIndexCorrect(error)
    !! test get_rain_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_r, idx_r1
    real(wp) :: mass
    real(dp) :: ilam !! inverse slope, double precision as in the table index routines
    call setup_tables()
    mass = 1.2345e-4_wp
    ilam = 3.4567e8_wp
    call get_rain_table_index(mass, ilam, idx_r, idx_r1)
    write(*,*) 'idx_r=', idx_r, ' mass=', mass, ' r_r(idx_r)=', r_r(idx_r), &
      ' r_r(idx_r+1)=', r_r(idx_r+1)
    call check(error, (mass >= r_r(idx_r) .and. mass <= r_r(idx_r+1)))
    if (allocated(error)) return
  end subroutine getRainTableIndex_massIndexCorrect


  subroutine getRainTableIndex_n0expIndexCorrectMvd(error)
    !! test get_rain_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_r, idx_r1
    real(dp) :: ilam !! inverse slope, double precision as in the table index routines
    real(wp) :: mass, lam, mvd, lam_exp_lower, lam_exp_upper, &
      lam_lower, lam_upper, mvd_lower, mvd_upper
    call setup_tables()
    mass = 1.2345e-3_wp
    mvd = 1.234e-3_wp ! 1.234 mm
    lam = (3.0_wp + mu_r + 0.672_wp) / mvd
    ilam = 1._wp/lam
    call get_rain_table_index(mass, ilam, idx_r, idx_r1)
    lam_exp_upper = (n0r_exp(idx_r1)/(org1*mass/am_r))**(1._wp/cre(1))
    lam_exp_lower = (n0r_exp(idx_r1+1)/(org1*mass/am_r))**(1._wp/cre(1))
    lam_upper = lam_exp_upper / ((crg(3)*org2*org1)**bm_r)
    lam_lower = lam_exp_lower / ((crg(3)*org2*org1)**bm_r)
    mvd_upper = (3.0_wp + mu_r + 0.672_wp) / lam_upper
    mvd_lower = (3.0_wp + mu_r + 0.672_wp) / lam_lower
    write(*,*) 'idx_r1=', idx_r1, ' mvd=', mvd*1.e3_wp, ' mm', &
      ' mvd_lower=', mvd_lower*1.e3_wp, ' mm', ' mvd_upper=', mvd_upper*1.e3_wp, ' mm'
    call check(error, (mvd >= mvd_lower .and. mvd <= mvd_upper))
    if (allocated(error)) return
  end subroutine getRainTableIndex_n0expIndexCorrectMvd


  subroutine getGraupelTableIndex_massIndexCorrect(error)
    !! test get_graupel_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_g, idx_g1
    real(wp) :: mass
    real(dp) :: ilam !! inverse slope, double precision as in the table index routines
    integer :: idx
    call setup_tables()
    mass = 1.2345e-4_wp
    ilam = 3.4567e8_wp
    idx = idx_bg1
    call get_graupel_table_index(mass, ilam, idx, idx_g, idx_g1)
    write(*,*) 'idx_g=', idx_g, ' mass=', mass, ' r_g(idx_g)=', r_g(idx_g), &
      ' r_g(idx_g+1)=', r_g(idx_g+1)
    call check(error, (mass >= r_g(idx_g) .and. mass <= r_g(idx_g+1)))
    if (allocated(error)) return
  end subroutine getGraupelTableIndex_massIndexCorrect


  subroutine getGraupelTableIndex_n0expIndexCorrectMvd(error)
    !! test get_graupel_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_g, idx_g1
    integer :: idx
    real(dp) :: ilam !! inverse slope, double precision as in the table index routines
    real(wp) :: mass, lam, mvd, lam_exp_lower, lam_exp_upper, &
      lam_lower, lam_upper, mvd_lower, mvd_upper
    call setup_tables()
    mass = 1.2345e-3_wp
    mvd = 5.6789e-3_wp ! 5.6789 mm
    idx = idx_bg1
    lam = (3.0_wp + mu_g + 0.672_wp) / mvd
    ilam = 1._wp/lam
    call get_graupel_table_index(mass, ilam, idx, idx_g, idx_g1)
    lam_exp_upper = (n0g_exp(idx_g1)/(ogg1*mass/am_g(idx)))**(1._wp/cge(1,1))
    lam_exp_lower = (n0g_exp(idx_g1+1)/(ogg1*mass/am_g(idx)))**(1._wp/cge(1,1))
    lam_upper = lam_exp_upper / ((cgg(3,1)*ogg2*ogg1)**bm_g)
    lam_lower = lam_exp_lower / ((cgg(3,1)*ogg2*ogg1)**bm_g)
    mvd_upper = (3.0_wp + mu_g + 0.672_wp) / lam_upper
    mvd_lower = (3.0_wp + mu_g + 0.672_wp) / lam_lower
    write(*,*) 'idx_g1=', idx_g1, ' mvd=', mvd*1.e3_wp, ' mm', &
      ' mvd_lower=', mvd_lower*1.e3_wp, ' mm', ' mvd_upper=', mvd_upper*1.e3_wp, ' mm'
    call check(error, (mvd >= mvd_lower .and. mvd <= mvd_upper))
    if (allocated(error)) return
  end subroutine getGraupelTableIndex_n0expIndexCorrectMvd


  subroutine getIceTableIndex_massIndexCorrect(error)
    !! test get_ice_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_i, idx_i1
    real(wp) :: mass, number
    call setup_tables()
    mass = 1.2345e-6
    number = 100000. ! 100 / L
    call get_ice_table_index(mass, number, idx_i, idx_i1)
    write(*,*) 'idx_i=', idx_i, ' mass=', mass, ' r_i(idx_i)=', r_i(idx_i), &
      ' r_i(idx_i+1)=', r_i(idx_i+1)
    call check(error, (mass >= r_i(idx_i) .and. mass <= r_i(idx_i+1)))
    if (allocated(error)) return
  end subroutine getIceTableIndex_massIndexCorrect


  subroutine getIceTableIndex_numberIndexCorrect(error)
    !! test get_ice_table_index
    type(error_type), allocatable, intent(out) :: error
    integer :: idx_i, idx_i1
    real(wp) :: mass, number
    call setup_tables()
    mass = 1.2345e-6
    number = 100000. ! 100 / L
    call get_ice_table_index(mass, number, idx_i, idx_i1)
    write(*,*) 'idx_i1=', idx_i1, ' number=', number, ' nt_i(idx_i1)=', nt_i(idx_i1), &
      ' nt_i(idx_i1+1)=', nt_i(idx_i1+1)
    call check(error, (number >= nt_i(idx_i1) .and. number <= nt_i(idx_i1+1)))
    if (allocated(error)) return
  end subroutine getIceTableIndex_numberIndexCorrect

  subroutine partialMelting_fractionsCorrect(error)
    !! test partial_melting when half of the rain comes from ice melting at level 4 (+1 C) and the
    !! ice is still present at levels 3 and 4: the memory is kept in full, and below freezing
    type(error_type), allocatable, intent(out) :: error
    real(wp), dimension(nz_melt) :: recent_melt_fraction, expected
    real(wp), dimension(nz_melt) :: memory
    call setup_tables()
    call run_partial_melting(0.5_wp, .true., recent_melt_fraction, memory)
    expected = [0.5_wp, 0.5_wp, 0.5_wp, 0.5_wp, 0._wp, 0._wp]
    write(*,*) 'recent_melt_fraction=', recent_melt_fraction, ' expected=', expected
    call check(error, maxval(abs(recent_melt_fraction-expected)) < 1.e-5_wp)
    if (allocated(error)) return
  end subroutine partialMelting_fractionsCorrect


  subroutine partialMelting_fadesBelowIce(error)
    !! test partial_melting when the ice has disappeared at level 3 (+2 C): the memory fades there
    !! with the positive area of the layer, and is kept below freezing
    type(error_type), allocatable, intent(out) :: error
    real(wp), dimension(nz_melt) :: recent_melt_fraction, expected
    real(wp), dimension(nz_melt) :: memory
    call setup_tables()
    call run_partial_melting(0.5_wp, .false., recent_melt_fraction, memory)
    call check(error, memory(3) < 1._wp)
    if (allocated(error)) return
    expected = [0.5_wp*memory(3), 0.5_wp*memory(3), 0.5_wp*memory(3), 0.5_wp, 0._wp, 0._wp]
    write(*,*) 'recent_melt_fraction=', recent_melt_fraction, ' expected=', expected
    call check(error, maxval(abs(recent_melt_fraction-expected)) < 1.e-5_wp)
    if (allocated(error)) return
  end subroutine partialMelting_fadesBelowIce


  subroutine partialMelting_noMeltingIsZero(error)
    !! test partial_melting is zero for rain when no ice is melting
    type(error_type), allocatable, intent(out) :: error
    real(wp), dimension(nz_melt) :: recent_melt_fraction
    real(wp), dimension(nz_melt) :: memory
    call setup_tables()
    call run_partial_melting(0._wp, .true., recent_melt_fraction, memory)
    call check(error, all(recent_melt_fraction == 0._wp))
    if (allocated(error)) return
  end subroutine partialMelting_noMeltingIsZero


  subroutine enhanceBiggFreezing_fractionsCorrect(error)
    !! test enhance_bigg_freezing: no change without melting and the expected fractions frozen
    type(error_type), allocatable, intent(out) :: error
    real(wp), parameter :: rr = 2.e-4_wp, nr = 1.e3_wp, dt = 20._wp
    real(wp) :: factor
    real(dp) :: prg_rfz, pnr_rfz
    call setup_tables()
    call check(error, bigg_enhancement_factor(0._wp, dt) == 1._wp)
    if (allocated(error)) return
    factor = bigg_enhancement_factor(0.5505_wp, dt)
    prg_rfz = 0._dp
    pnr_rfz = 0._dp
    call enhance_bigg_freezing(factor, 1.e-13_dp, rr, nr, 1._wp/dt, prg_rfz, pnr_rfz)
    write(*,*) 'mass fraction frozen=', prg_rfz*dt/rr, ' number fraction frozen=', pnr_rfz*dt/nr
    call check(error, abs(prg_rfz*dt/rr - 0.0163_dp) < 1.e-3_dp)
    if (allocated(error)) return
    call check(error, abs(pnr_rfz*dt/nr - 0.00082_dp) < 1.e-4_dp)
    if (allocated(error)) return
  end subroutine enhanceBiggFreezing_fractionsCorrect


  subroutine run_partial_melting(rain_from_melting, ice_at_3, recent_melt_fraction, memory)
    !! run partial_melting for a column with rain at every level and snow, graupel, and hail
    !! melting at level 4 that together supply a fraction (rain_from_melting) of the rain
    real(wp), intent(in) :: rain_from_melting
    logical, intent(in) :: ice_at_3 !! snow, graupel, or hail is left at level 3 (above freezing)
    real(wp), dimension(nz_melt), intent(out) :: recent_melt_fraction
    real(wp), dimension(nz_melt), intent(out) :: memory !! memory of melting left after falling through each layer
    real(wp), dimension(nz_melt) :: temp, rhof, dz1d, rr
    real(dp), dimension(nz_melt) :: ilamr
    logical, dimension(nz_melt) :: l_qr, l_ice
    type(ty_tend) :: tend
    real(wp) :: vt, melt_rate
    real(dp) :: lamr

    temp = t0 + [-3._wp, -5._wp, 2._wp, 1._wp, -2._wp, -8._wp]
    rhof = 1._wp
    dz1d = 200._wp
    rr = 2.e-4_wp
    rr(5:6) = (1._wp-rain_from_melting)*rr(4)
    l_qr = .true.
    l_ice = .false.
    l_ice(4:) = .true.
    l_ice(3) = ice_at_3
    lamr = 4000._dp
    ilamr = 1._dp / lamr
    vt = av_r*crg(6)*org3 * lamr**cre(3) * (lamr+fv_r)**(-cre(6))
    memory = merge(exp(-9.81_wp*(temp-t0)**3/temp*dz1d/melt_memory_area), 1._wp, temp > t0)

    allocate(tend%prr_sml(nz_melt), source=0._dp)
    allocate(tend%prr_gml(nz_melt), source=0._dp)
    allocate(tend%prr_hml(nz_melt), source=0._dp)
    melt_rate = rain_from_melting*rr(4)*vt/dz1d(4)
    tend%prr_sml(4) = 0.5_dp*melt_rate
    tend%prr_gml(4) = 0.3_dp*melt_rate
    tend%prr_hml(4) = 0.2_dp*melt_rate

    call partial_melting(temp=temp, rhof=rhof, dz1d=dz1d, l_qr=l_qr, rr=rr, ilamr=ilamr, &
      l_ice=l_ice, tend=tend, recent_melt_fraction=recent_melt_fraction, dt=20._wp)
    deallocate(tend%prr_sml, tend%prr_gml, tend%prr_hml)
  end subroutine run_partial_melting

end module test_tempo_main_suite
