module test_tempo_main_suite
  !! unit test suite for module_mp_tempo_main
  use testdrive, only : new_unittest, unittest_type, error_type, check
  use module_mp_tempo_params, only : wp, sp, dp, r_c, t_nc, r_s, tc, t0, &  
    r_r, n0r_exp, crg, org2, org1, bm_r, am_r, cre, mu_r, mu_g, &
    idx_bg1, r_g, n0g_exp, cgg, ogg2, ogg1, bm_g, am_g, cge, r_i, nt_i, &
    initialize_graupel_vars, initialize_parameters, initialize_bins_for_tables
  use module_mp_tempo_main, only : get_cloud_table_index, get_snow_table_index, &
    get_temperature_table_index, get_rain_table_index, get_graupel_table_index, &
    get_ice_table_index, graupel_check_and_update
  implicit none
  private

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
      new_unittest("graupel_check_and_update perturbs the hail-aware graupel size distribution at fixed mass without changing the prognostic number", &
        graupelCheckAndUpdate_sppHailAware), &
      new_unittest("graupel_check_and_update perturbs the one-moment graupel intercept and returns the diagnosed number as ng_state", &
        graupelCheckAndUpdate_sppOneMoment) &
      ]

  end subroutine collect_tempo_main_suite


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

  subroutine graupelCheckAndUpdate_sppHailAware(error)
    !! a log10 intercept offset p at fixed mass scales the slope by 10**(p/(bm_g+1)) and the
    !! distribution number by 10**(p*bm_g/(bm_g+1)); the prognostic number ng1d and the
    !! returned ng_state are those without the offset; large offsets stay within the size limits
    use module_mp_tempo_params, only : d0r
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: nz = 3
    real(wp), parameter :: offset = 0.4_wp, rel_tol = 1.e-5_wp
    real(wp), dimension(nz) :: rho, qgten, ngten, qbten
    real(wp), dimension(nz) :: qg_a, ng1d_a, qb_a, rg_a, ng_a, rb_a, mvd_a, state_a
    real(wp), dimension(nz) :: qg_b, ng1d_b, qb_b, rg_b, ng_b, rb_b, mvd_b, state_b
    real(wp), dimension(nz) :: qg_in, ng1d_in, qb_in
    real(dp), dimension(nz) :: ilamg_a, ilamg_b
    logical, dimension(nz) :: l_qg
    integer, dimension(nz) :: idx
    real(wp) :: dt, odt, expected
    integer :: k

    call setup_tables()
    dt = 20._wp
    odt = 1._wp / dt
    rho = [1.1_wp, 0.9_wp, 0.6_wp]
    qg_in = [1.e-3_wp, 2.e-4_wp, 5.e-4_wp]   ! kg kg-1
    ng1d_in = [800._wp, 3000._wp, 300._wp]   ! kg-1
    qb_in = qg_in*1000._wp/500._wp           ! L kg-1, density 500 kg m-3
    qg_a = qg_in; ng1d_a = ng1d_in; qb_a = qb_in
    qg_b = qg_in; ng1d_b = ng1d_in; qb_b = qb_in

    ! without and with the offset
    qgten = 0._wp; ngten = 0._wp; qbten = 0._wp
    call graupel_check_and_update(rho, l_qg, qg_a, ng1d_a, qb_a, rg_a, ng_a, rb_a, idx, &
      qgten, ngten, qbten, ilamg_a, mvd_a, dt, odt, log10_n0_offset=0._wp, ng_state=state_a)
    qgten = 0._wp; ngten = 0._wp; qbten = 0._wp
    call graupel_check_and_update(rho, l_qg, qg_b, ng1d_b, qb_b, rg_b, ng_b, rb_b, idx, &
      qgten, ngten, qbten, ilamg_b, mvd_b, dt, odt, log10_n0_offset=offset, ng_state=state_b)

    do k = 1, nz
      write(*,'(A,I2,A,ES11.4,A,ES11.4,A,ES11.4,A,ES11.4)') ' level ', k, ' mvd (mm) = ', mvd_a(k)*1.e3_wp, &
        ' -> ', mvd_b(k)*1.e3_wp, '  ng (m-3) = ', ng_a(k), ' -> ', ng_b(k)
      ! prognostic variables and mass are unchanged
      call check(error, ng1d_b(k) == ng1d_a(k) .and. qg_b(k) == qg_a(k) .and. qb_b(k) == qb_a(k))
      if (allocated(error)) return
      call check(error, rg_b(k) == rg_a(k))
      if (allocated(error)) return
      ! ng_state is the unperturbed number
      call check(error, state_b(k) == ng_a(k) .and. state_a(k) == ng_a(k))
      if (allocated(error)) return
      ! slope and number follow the intercept at fixed mass
      expected = 10._wp**(offset/(bm_g+1._wp))
      call check(error, abs(real(ilamg_a(k)/ilamg_b(k), wp)/expected - 1._wp) < rel_tol)
      if (allocated(error)) return
      expected = 10._wp**(offset*bm_g/(bm_g+1._wp))
      call check(error, abs((ng_b(k)/ng_a(k))/expected - 1._wp) < rel_tol)
      if (allocated(error)) return
    enddo

    ! a large offset is limited to the graupel size limits
    qg_b = qg_in; ng1d_b = ng1d_in; qb_b = qb_in
    qgten = 0._wp; ngten = 0._wp; qbten = 0._wp
    call graupel_check_and_update(rho, l_qg, qg_b, ng1d_b, qb_b, rg_b, ng_b, rb_b, idx, &
      qgten, ngten, qbten, ilamg_b, mvd_b, dt, odt, log10_n0_offset=8._wp, ng_state=state_b)
    do k = 1, nz
      call check(error, mvd_b(k) >= d0r*(1._wp-rel_tol) .and. mvd_b(k) <= 25.4e-3_wp*(1._wp+rel_tol))
      if (allocated(error)) return
      call check(error, ng1d_b(k) == ng1d_a(k))
      if (allocated(error)) return
    enddo
  end subroutine graupelCheckAndUpdate_sppHailAware


  subroutine graupelCheckAndUpdate_sppOneMoment(error)
    !! for one-moment graupel the offset raises the diagnosed intercept, so the diagnosed
    !! number increases by 10**(p*bm_g/(bm_g+1)) (away from the intercept limits), and
    !! ng_state equals the diagnosed number
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: nz = 1
    real(wp), parameter :: offset = 0.3_wp, rel_tol = 1.e-5_wp
    real(wp), dimension(nz) :: rho, qg, qgten, ngten, qbten, rg, ng_a, ng_b, rb, mvd, state
    real(dp), dimension(nz) :: ilamg
    logical, dimension(nz) :: l_qg
    integer, dimension(nz) :: idx

    call setup_tables()
    rho = 1._wp
    qg = 1.e-4_wp
    qgten = 0._wp; ngten = 0._wp; qbten = 0._wp
    call graupel_check_and_update(rho, l_qg, qg, rg=rg, ng=ng_a, rb=rb, idx=idx, &
      qgten=qgten, ngten=ngten, qbten=qbten, ilamg=ilamg, mvd_g=mvd, dt=20._wp, odt=0.05_wp, &
      ng_state=state)
    call check(error, state(1) == ng_a(1))
    if (allocated(error)) return
    qg = 1.e-4_wp
    call graupel_check_and_update(rho, l_qg, qg, rg=rg, ng=ng_b, rb=rb, idx=idx, &
      qgten=qgten, ngten=ngten, qbten=qbten, ilamg=ilamg, mvd_g=mvd, dt=20._wp, odt=0.05_wp, &
      log10_n0_offset=offset, ng_state=state)
    call check(error, state(1) == ng_b(1))
    if (allocated(error)) return
    call check(error, abs((ng_b(1)/ng_a(1))/10._wp**(offset*bm_g/(bm_g+1._wp)) - 1._wp) < rel_tol)
    if (allocated(error)) return
  end subroutine graupelCheckAndUpdate_sppOneMoment

end module test_tempo_main_suite
