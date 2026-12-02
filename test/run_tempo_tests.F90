program run_tempo_tests
  !! runs tempo tests
  use tests, only : test_tempo_init, test_graupel_sedimentation, &
    test_snow_sedimentation, test_cloud_number_aerosolaware, &
    test_cloud_number_non_aerosolaware, test_cloud_number_ml, &
    test_ml_cloud_effective_radius, test_water_conservation, set_ncells, set_stride
  
  implicit none

  real, dimension(7) :: sedi_tests = &
    [1., 10., 20., 60., 120., 300., 600.]
  ! maximum |water created or destroyed| / precipitation over the column test;
  ! with sedimentation at the entry density |R/P| is round-off (below 1e-8)
  real, parameter :: water_tolerance = 1.e-6
  integer :: t, i, nargs, ncells, stride, count_start, count_rate
  character(len=32) :: arg

  ! benchmarking options (defaults reproduce the single-column tests):
  !   -c <n>  run every test on an n x n tile of identical columns
  !   -s <n>  tempo_run block size: 1 = one column per block, >= n = whole tile,
  !           <= 0 = build default (whole tile with OpenACC, one column otherwise)
  ! the wall-clock time of each test is printed to standard output
  ncells = 1
  stride = -1
  nargs = command_argument_count()
  i = 1
  do while (i <= nargs)
    call get_command_argument(i, arg)
    select case (trim(arg))
    case ('-c')
      i = i + 1
      call get_command_argument(i, arg)
      read(arg, *) ncells
    case ('-s')
      i = i + 1
      call get_command_argument(i, arg)
      read(arg, *) stride
    case default
      write(*,'(2A)') 'run_tempo_tests: unknown option ', trim(arg)
      error stop 1
    end select
    i = i + 1
  enddo
  call set_ncells(ncells)
  call set_stride(stride)
  write(*,'(A,I0,A,I0,A,I0)') 'run_tempo_tests: ', ncells, ' x ', ncells, ' columns, stride ', stride

  ! tempo init
  call test_tempo_init()
  
  ! ml cloud effective radius
  call system_clock(count_start, count_rate)
  call test_ml_cloud_effective_radius(dt=20.)
  call report_time('test_ml_cloud_effective_radius', 20., count_start, count_rate)
  
  ! test cloud number concentration
  call system_clock(count_start, count_rate)
  call test_cloud_number_aerosolaware(dt=20.)
  call report_time('test_cloud_number_aerosolaware', 20., count_start, count_rate)
  call system_clock(count_start, count_rate)
  call test_cloud_number_non_aerosolaware(dt=20.)
  call report_time('test_cloud_number_non_aerosolaware', 20., count_start, count_rate)
  call system_clock(count_start, count_rate)
  call test_cloud_number_ml(dt=20.)
  call report_time('test_cloud_number_ml', 20., count_start, count_rate)

  ! graupel sedimentation
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_graupel_sedimentation(dt=sedi_tests(t), semi_sedi=.false.)
    call report_time('test_graupel_sedimentation', sedi_tests(t), count_start, count_rate)
  enddo
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_graupel_sedimentation(dt=sedi_tests(t), semi_sedi=.true.)
    call report_time('test_graupel_sedimentation semi_sedi', sedi_tests(t), count_start, count_rate)
  enddo

  ! snow sedimentation
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_snow_sedimentation(dt=sedi_tests(t))
    call report_time('test_snow_sedimentation', sedi_tests(t), count_start, count_rate)
  enddo

  ! column water conservation including precipitation
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance)
    call report_time('test_water_conservation', sedi_tests(t), count_start, count_rate)
  enddo
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance)
    call report_time('test_water_conservation semi_sedi', sedi_tests(t), count_start, count_rate)
  enddo

  ! control: sedimentation only (no latent heating, so the density does not change)
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      micro_off=.true.)
    call report_time('test_water_conservation micro_off', sedi_tests(t), count_start, count_rate)
  enddo
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      micro_off=.true.)
    call report_time('test_water_conservation semi_sedi micro_off', sedi_tests(t), count_start, count_rate)
  enddo

  ! aerosol-aware: droplet activation, ice nucleation, and aerosol scavenging
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      aerosol_aware=.true.)
    call report_time('test_water_conservation aerosol_aware', sedi_tests(t), count_start, count_rate)
  enddo
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      aerosol_aware=.true.)
    call report_time('test_water_conservation semi_sedi aerosol_aware', sedi_tests(t), count_start, count_rate)
  enddo

  ! forced: water vapor added in ascent so cloud water and ice keep forming
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      forced=.true.)
    call report_time('test_water_conservation forced', sedi_tests(t), count_start, count_rate)
  enddo
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      forced=.true.)
    call report_time('test_water_conservation semi_sedi forced', sedi_tests(t), count_start, count_rate)
  enddo
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      aerosol_aware=.true., forced=.true.)
    call report_time('test_water_conservation aerosol_aware forced', sedi_tests(t), count_start, count_rate)
  enddo
  do t = 1, size(sedi_tests)
    call system_clock(count_start, count_rate)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      aerosol_aware=.true., forced=.true.)
    call report_time('test_water_conservation semi_sedi aerosol_aware forced', sedi_tests(t), count_start, count_rate)
  enddo

contains

  subroutine report_time(label, dt, count_start, count_rate)
    !! prints the wall-clock time of one test
    character(len=*), intent(in) :: label
    real, intent(in) :: dt
    integer, intent(in) :: count_start, count_rate
    integer :: count_end
    call system_clock(count_end)
    write(*,'(A,A,F6.0,A,F12.4,A)') label, ' dt =', dt, ' compute time: ', &
      real(count_end - count_start)/real(count_rate), ' s'
  end subroutine report_time

end program run_tempo_tests
