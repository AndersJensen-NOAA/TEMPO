module module_mp_tempo_main
  !! main tempo microphysics code
  use module_mp_tempo_cfgs, only : ty_tempo_cfgs
  use module_mp_tempo_params, only : wp, sp, dp, &
    min_qv, roverrv, rdry, rv_gas => rv, r1, r2, nt_c_max, nt_c_min, t0, nrhg, rho_g, cloud_fraction_rh, cloud_fraction_rh_pbl_water, &
    meters3_to_liters, eps, aero_max, nwfa_default, nifa_default, cf_low, xm0i, lsub, cloud_fraction_rhi, &
    nt_c_l, nt_c_o, rhi_subl_margin, rhi_ascent_margin, &
    ascent_lapse_zero, ascent_lapse_full, iwc_min_cloud, ascent_w_max, c_cube, oig1, cig, bigg_enh
  use module_mp_tempo_utils, only : get_nuc, get_constant_cloud_number, snow_moments, calc_rslf, calc_rsif
  use module_mp_tempo_diags, only : reflectivity_10cm, effective_radius, max_hail_diam, &
    freezing_rain
  use module_mp_tempo_aerosols, only : init_ice_friendly_aerosols, init_water_friendly_aerosols, &
    aerosol_collection_efficiency
  use module_mp_tempo_ml, only : tempo_ml_predict_cloud_number
  implicit none
  private

  public :: tempo_main, ty_tempo_main_diags, tempo_diagnose_refl_1d

  !! needed for effective radius calculations when using FV3 since advection
  !! happens between the effective radius calcuation and call to radiation
  public :: cloud_check_and_update, ice_check_and_update, snow_check_and_update

  
#ifdef unit_testing
  public :: get_cloud_table_index, get_snow_table_index, &
    get_temperature_table_index, get_rain_table_index, &
    get_graupel_table_index, get_ice_table_index, &
    partial_melting, bigg_enhancement_factor, enhance_bigg_freezing, ty_tend
#endif

  type :: ty_tempo_main_diags
    real(wp) :: rain_precip = 0._wp
    real(wp) :: cloud_precip = 0._wp
    real(wp) :: ice_liquid_equiv_precip = 0._wp
    real(wp) :: snow_liquid_equiv_precip = 0._wp
    real(wp) :: graupel_liquid_equiv_precip = 0._wp
    real(wp) :: hail_liquid_equiv_precip = 0._wp
    real(wp) :: frozen_fraction = 0._wp
    real(wp) :: frz_rain_precip = 0._wp
    real(wp) :: frz_rain_ice = 0._wp !! ice accreted by freezing rain on an elevated horizontal surface (mm)
    real(wp), dimension(:), allocatable :: rain_med_vol_diam
    real(wp), dimension(:), allocatable :: graupel_med_vol_diam
    real(wp), dimension(:), allocatable :: refl10cm
    real(wp), dimension(:), allocatable :: re_cloud
    real(wp), dimension(:), allocatable :: re_ice
    real(wp), dimension(:), allocatable :: re_snow
    real(wp), dimension(:), allocatable :: max_hail_diameter
    real(wp), dimension(:), allocatable :: cloud_number_mixing_ratio
  end type

  type :: ty_tend
    real(dp), pointer, contiguous, dimension(:) :: &
      prr_wau, pnr_wau, pnc_wau, prr_rcw, pnc_rcw, pnr_rcr, & ! warm rain
      prs_scw, pnc_scw, png_scw, pbg_scw, prg_gcw, pnc_gcw, pbg_gcw, & ! riming
      pri_ihm, pni_ihm, prs_ihm, prg_ihm, prg_scw, prh_hcw, pnc_hcw, & ! riming
      prr_rcs, pnr_rcs, prg_rcs, png_rcs, prs_rcs, pbg_rcs, & ! rain-snow
      prr_rcg, pnr_rcg, prg_rcg, png_rcg, pbg_rcg, & ! rain-graupel
      prh_rch, prr_rch, pnr_rch, & ! rain-hail      
      pri_inu, pni_inu, pri_iha, pni_iha, & ! ice nucleation
      pri_wfz, pni_wfz, & ! water freezing
      prg_rfz, png_rfz, pnr_rfz, pri_rfz, pni_rfz, pbg_rfz, & ! rain freezing
      prs_sde, pri_ide, pni_ide, prs_ide, prg_gde, png_gde, prh_hde, & ! depositional growth
      pni_iau, prs_iau, & ! ice-snow conversion
      prr_sml, prr_gml, pbg_sml, pbg_gml, pnr_sml, pnr_gml, prr_hml, pnr_hml, & ! melting
      prr_rci, pnr_rci, pri_rci, pni_rci, prg_rci, png_rci, pbg_rci, & ! rain-ice
      pni_sci, prs_sci, & ! snow-ice
      prw_vcd, pnc_wcd, prv_rev, pnr_rev, & ! condensation/evaporation
      pna_rca, pna_sca, pna_gca, pnd_rcd, pnd_scd, pnd_gcd, & ! aerosol
      prw_sgi, prw_sbl, prw_slw, prw_sge, pnc_sgs, pnc_sbl, & ! cloud fraction
      pra_sgi, pra_sbl, pra_slw, pra_sge, pra_ini, prw_ini, pni_ini, pni_ias, pni_isf, & ! cloud fraction
      pra_wcd, pra_ide, pra_ifs, pra_wsd, pra_iml, pra_wfz, & ! cloud fraction only
      prw_las, pra_las ! liquid growth in the assumed ascent
  end type

  interface get_cloud_number
    module procedure tempo_ml_predict_cloud_number
    module procedure get_constant_cloud_number
  end interface

  contains

  subroutine tempo_main(tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, hpbl1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags)
    !! tempo main

    type(ty_tend) :: tend
    type(ty_tempo_main_diags), intent(out) :: tempo_main_diags

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type (1 = land, otherwise ocean)

    ! additional optional arrays
    real(wp), dimension(:), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(:), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(:), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: thten_lwrad1d !! potential temperature tendency from longwave radiation scheme
    real(wp), dimension(:), intent(in), optional :: thten_swrad1d !! potential temperature tendency from shortwave radiation scheme
    real(wp), dimension(:), intent(in), optional :: hpbl1d !! boundary layer height \([m]\)
    
    real(wp), dimension(kts:kte) :: tten, qvten, qcten, qiten, qrten, qsten, &
      qgten, qbten, niten, nrten, ncten, ngten, qhten, nwfaten, nifaten, qcfracten, &
      qifracten !! tendencies

    logical, dimension(kts:kte) :: l_qc, l_qi, l_qr, l_qs, l_qg, l_qh !! hydrometeor existence logicals
    logical, dimension(kts:kte) :: l_pbl_cld !! the PBL scheme reports partial cloud (cloud fraction on)
    logical, dimension(kts:kte) :: l_pbl_liq !! l_pbl_cld warmer than 240 K: the PBL scheme's cloud is used as liquid
    logical, dimension(kts:kte) :: l_pbl_new !! l_pbl_liq with no cloud water: the PBL cloud is added
    logical, dimension(kts:kte) :: l_pbl_crh !! l_pbl_liq: the lower critical RH applies
    logical, dimension(kts:kte) :: l_pbl_src !! the subgrid PBL cloud fraction source is active this step
    real(wp), dimension(kts:kte) :: qca_src !! liquid cloud fraction when the subgrid PBL cloud fraction source acted
    integer, dimension(kts:kte) :: idx_bg !! graupel density index

    ! thermodynamic variables
    real(wp), dimension(kts:kte) :: temp, pres, qv !! thermodynamic variables
    real(wp), dimension(kts:kte) :: rho, rhof, rhof2 !! thermodynamic variables
    real(wp), dimension(kts:kte) :: rhon !! density after the tendencies, for thermo_vars only
    real(wp), dimension(kts:kte) :: qvs, qvsi, delqvs !! thermodynamic variables
    real(wp), dimension(kts:kte) :: satw, sati, ssatw, ssati !! thermodynamic variables
    real(wp), dimension(kts:kte) :: diffu, visco, vsc2, tcond, lvap, ocp, lvt2 !! thermodynamic variables
 
    real(wp), dimension(kts:kte) :: rc, ri, rr, rs, rg, rb, rh, qh1d !! local microphysical variables
    real(wp), dimension(kts:kte) :: ni, nr, nc, ng, nh, nwfa, nifa !! local microphysics variables
    real(wp), dimension(kts:kte), target :: qia1d, qca1d !! local cloud ice / liquid fraction
    real(wp), dimension(:), pointer :: qca_opt, qia_opt !! fraction arguments, disassociated (absent) when cloud fraction is off
    logical :: cf_on !! run prognostic cloud fraction scheme

    real(dp), dimension(kts:kte) :: ilamc, ilami, ilamr, ilamg, ilamh !! inverse lambda
    real(wp), dimension(kts:kte) :: mvd_r, mvd_c, mvd_g !! median volume diameter
    real(dp), dimension(kts:kte) :: smob, smo2, smo1, smo0, smoc, smoe, smof, smog, ns, smoz !! snow moments
    
    real(wp), dimension(kts:kte) :: xrx, xnx !! temporary arrays
    real(wp) :: cf_overhang !! ice cloud overhanging clear air below (PC2 eq. 14)
    real(wp), dimension(kts:kte) :: qia_start !! ice fraction before the fall-streak update
    real(wp), dimension(kts:kte) :: qca_chk, qia_chk, qa_chk0 !! fractions with this step's pending fall-streak and freeze/melt tendencies, for the mid-step checks
    real(wp), dimension(kts:kte) :: frac_before !! liquid fraction before sedimentation
    real(wp) :: frac_inc !! in-place cloud fraction increment
    real(wp), parameter :: fall_streak_shear = 1.5e-4_wp !! assumed wind shear for ice fall streaks \([s^{-1}]\) (PC2)
    real(wp), dimension(:), allocatable :: xncx, xngx, xqbx, ncsave !! temporary arrays

    real(wp), dimension(kts:kte+1) :: vtrr, vtnr, vtrs, vtri, vtni, vtrg, vtng, vtrc, vtnc, vtrh !! fallspeeds
    real(wp), dimension(kts:kte) :: vtboost !! snow fallspeed boost factor
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor

    real(dp), target, dimension(kts:kte, 106) :: tend_work !! array to store tendencies
    
    ! local variables
    real(wp) :: tempc, tc0, odt, sgs_nc, qc_tgt, qc_now, cf_tgt
    real(wp) :: cf_avail, cf_pos, cf_neg, cf_ratio !! limiter for the liquid cloud fraction sinks
    real(wp) :: subl_loss, qi_grid_after !! ice sublimation fraction update
    real(wp) :: frac_cd, frac_nc !! fractions that scale the condensation mass and number rates (cloud fraction on)
    real(wp), dimension(kts:kte) :: cf_rh, cf_rhi
    real(wp), dimension(kts:kte) :: inv_tau_i !! inverse phase relaxation time of the in-cloud ice \([s^{-1}]\)
    logical, dimension(kts:kte) :: l_mixed !! liquid and ice (or snow) at the start of the step
    real(wp), dimension(kts:kte) :: cf_rh_base !! cf_rh before the mixed-phase cap
    real(wp), dimension(kts:kte) :: cf_rh0 !! cf_rh before the lowering to the RH under PBL-scheme cloud
    real(wp) :: vap_max, rh_lim
    real(wp), dimension(kts:kte) :: ssati_dep !! ice supersaturation seen by deposition (minimum overlap with liquid)
    real(wp) :: ov_frac, ssatw_ov, ssati_rest
    real(wp), dimension(kts:kte) :: ascent_scale !! strength of the assumed ascent from the local lapse rate (0 to 1)
    real(wp) :: lapse
    real(wp) :: lapse_zero
    real(wp), dimension(kts:kte) :: t1_dep, zero_ssati !! thermodynamic factor of ice deposition at ice saturation
    integer :: k_lo, k_hi
    real(wp), dimension(kts:kte) :: hail_fraction
    real(wp), dimension(kts:kte) :: recent_melt_fraction !! fraction of rain from recently melted ice
    logical :: do_micro, supersaturated, above_cloud_fraction_rh, local_first_step
    integer :: k, nz

    ! --------------------------------------------------------------------------------------------
    local_first_step = .false.
    if (present(is_first_step)) local_first_step = is_first_step

    do_micro = .false.
    supersaturated = .false.
    above_cloud_fraction_rh = .false.
    cf_on = tempo_cfgs%cldfra_flag
    odt = 1._wp / dt

    nz = size(qv1d)

    ! map pointers to the contiguous stack workspace
    ! warm rain
    tend%prr_wau => tend_work(:, 1)
    tend%pnr_wau => tend_work(:, 2)
    tend%pnc_wau => tend_work(:, 3)
    tend%prr_rcw => tend_work(:, 4)
    tend%pnc_rcw => tend_work(:, 5)
    tend%pnr_rcr => tend_work(:, 6)

    ! riming
    tend%prs_scw => tend_work(:, 7)
    tend%pnc_scw => tend_work(:, 8)
    tend%png_scw => tend_work(:, 9)
    tend%pbg_scw => tend_work(:, 10)
    tend%prg_gcw => tend_work(:, 11)
    tend%pnc_gcw => tend_work(:, 12)
    tend%pbg_gcw => tend_work(:, 13)
    tend%pri_ihm => tend_work(:, 14)
    tend%pni_ihm => tend_work(:, 15)
    tend%prs_ihm => tend_work(:, 16)
    tend%prg_ihm => tend_work(:, 17)
    tend%prg_scw => tend_work(:, 18)

    ! rain-snow
    tend%prr_rcs => tend_work(:, 19)
    tend%pnr_rcs => tend_work(:, 20)
    tend%prg_rcs => tend_work(:, 21)
    tend%png_rcs => tend_work(:, 22)
    tend%prs_rcs => tend_work(:, 23)
    tend%pbg_rcs => tend_work(:, 24)

    ! rain-graupel
    tend%prr_rcg => tend_work(:, 25)
    tend%pnr_rcg => tend_work(:, 26)
    tend%prg_rcg => tend_work(:, 27)
    tend%png_rcg => tend_work(:, 28)
    tend%pbg_rcg => tend_work(:, 29)

    ! ice nucleation
    tend%pri_inu => tend_work(:, 30)
    tend%pni_inu => tend_work(:, 31)
    tend%pri_iha => tend_work(:, 32)
    tend%pni_iha => tend_work(:, 33)

    ! water freezing
    tend%pri_wfz => tend_work(:, 34)
    tend%pni_wfz => tend_work(:, 35)

    ! rain freezing
    tend%prg_rfz => tend_work(:, 36)
    tend%png_rfz => tend_work(:, 37)
    tend%pnr_rfz => tend_work(:, 38)
    tend%pri_rfz => tend_work(:, 39)
    tend%pni_rfz => tend_work(:, 40)
    tend%pbg_rfz => tend_work(:, 41)

    ! depositional growth
    tend%prs_sde => tend_work(:, 42)
    tend%pri_ide => tend_work(:, 43)
    tend%pni_ide => tend_work(:, 44)
    tend%prs_ide => tend_work(:, 45)
    tend%prg_gde => tend_work(:, 46)
    tend%png_gde => tend_work(:, 47)

    ! ice-snow conversion
    tend%pni_iau => tend_work(:, 48)
    tend%prs_iau => tend_work(:, 49)

    ! melting
    tend%prr_sml => tend_work(:, 50)
    tend%prr_gml => tend_work(:, 51)
    tend%pbg_sml => tend_work(:, 52)
    tend%pbg_gml => tend_work(:, 53)
    tend%pnr_sml => tend_work(:, 54)
    tend%pnr_gml => tend_work(:, 55)

    ! rain-ice
    tend%prr_rci => tend_work(:, 56)
    tend%pnr_rci => tend_work(:, 57)
    tend%pri_rci => tend_work(:, 58)
    tend%pni_rci => tend_work(:, 59)
    tend%prg_rci => tend_work(:, 60)
    tend%png_rci => tend_work(:, 61)
    tend%pbg_rci => tend_work(:, 62)

    ! snow-ice
    tend%pni_sci => tend_work(:, 63)
    tend%prs_sci => tend_work(:, 64)

    ! condensation/evaporation
    tend%prw_vcd => tend_work(:, 65)
    tend%pnc_wcd => tend_work(:, 66)
    tend%prv_rev => tend_work(:, 67)
    tend%pnr_rev => tend_work(:, 68)

    ! aerosol
    tend%pna_rca => tend_work(:, 69)
    tend%pna_sca => tend_work(:, 70)
    tend%pna_gca => tend_work(:, 71)
    tend%pnd_rcd => tend_work(:, 72)
    tend%pnd_scd => tend_work(:, 73)
    tend%pnd_gcd => tend_work(:, 74)

    ! hail
    tend%prr_hml => tend_work(:, 75)
    tend%pnr_hml => tend_work(:, 76)
    tend%prh_hcw => tend_work(:, 77)
    tend%pnc_hcw => tend_work(:, 78)
    tend%prh_rch => tend_work(:, 79)
    tend%prr_rch => tend_work(:, 80)
    tend%pnr_rch => tend_work(:, 81)
    tend%prh_hde => tend_work(:, 82)

    ! cloud fraction
    tend%prw_sgi => tend_work(:, 83)
    tend%pra_sgi => tend_work(:, 84)
    tend%prw_sbl => tend_work(:, 85)
    tend%pra_sbl => tend_work(:, 86)
    tend%prw_slw => tend_work(:, 87)
    tend%pra_slw => tend_work(:, 88)
    tend%prw_sge => tend_work(:, 89)
    tend%pra_sge => tend_work(:, 90)
    tend%pnc_sgs => tend_work(:, 91)
    tend%pra_ini => tend_work(:, 92)
    tend%prw_ini => tend_work(:, 93)
    tend%pnc_sbl => tend_work(:, 94)
    tend%pni_ini => tend_work(:, 95)

    ! cloud fraction only (rates; the in-place updates record their increment / dt)
    tend%pra_wcd => tend_work(:, 96)
    tend%pra_ide => tend_work(:, 97)
    tend%pra_ifs => tend_work(:, 98)
    tend%pra_wsd => tend_work(:, 99)
    tend%pra_iml => tend_work(:, 101)
    tend%pra_wfz => tend_work(:, 102)
    tend%pni_isf => tend_work(:, 103)
    tend%pni_ias => tend_work(:, 104)
    tend%prw_las => tend_work(:, 105)
    tend%pra_las => tend_work(:, 106)

    ! zero out all mp tendencies
    tend_work = 0._dp

    ! zero tendencies
    do k = 1, nz
      tten(k) = 0._wp
      qvten(k) = 0._wp
      qcten(k) = 0._wp
      qiten(k) = 0._wp
      qrten(k) = 0._wp
      qsten(k) = 0._wp
      qgten(k) = 0._wp
      qhten(k) = 0._wp
      ngten(k) = 0._wp
      qbten(k) = 0._wp
      niten(k) = 0._wp
      nrten(k) = 0._wp
      ncten(k) = 0._wp
      nwfaten(k) = 0._wp
      nifaten(k) = 0._wp
      qcfracten(k) = 0._wp
      qifracten(k) = 0._wp
      smo0(k) = 0._dp
      smo1(k) = 0._dp
      smo2(k) = 0._dp
      smob(k) = 0._dp
      smoc(k) = 0._dp
      smoe(k) = 0._dp
      smof(k) = 0._dp
      smog(k) = 0._dp
      smoz(k) = 0._dp
      ns(k) = 0._dp
      vtboost(k) = 1._wp
    enddo

    ! fallspeeds and sedimentation
    do k = 1, nz+1
      vtrr(k) = 0._wp
      vtnr(k) = 0._wp
      vtrs(k) = 0._wp
      vtri(k) = 0._wp
      vtni(k) = 0._wp
      vtrc(k) = 0._wp
      vtnc(k) = 0._wp
      vtrg(k) = 0._wp
      vtng(k) = 0._wp
      vtrh(k) = 0._wp
    enddo

    tempo_main_diags%rain_precip = 0._wp
    tempo_main_diags%cloud_precip = 0._wp
    tempo_main_diags%ice_liquid_equiv_precip = 0._wp
    tempo_main_diags%snow_liquid_equiv_precip = 0._wp
    tempo_main_diags%graupel_liquid_equiv_precip = 0._wp
    tempo_main_diags%hail_liquid_equiv_precip = 0._wp
    tempo_main_diags%frz_rain_precip = 0._wp
    tempo_main_diags%frz_rain_ice = 0._wp
  
    ! initialization -----------------------------------------------------------------------------
    do k = 1, nz
      temp(k) = t1d(k)
      qv(k) = max(min_qv, qv1d(k))
      pres(k) = p1d(k)
      rho(k) = roverrv*pres(k)/(rdry*temp(k)*(qv(k)+roverrv))
    enddo

    ! levels where the PBL scheme reports partial cloud (cloud fraction scheme only). Its cloud
    ! is used as liquid (subgrid PBL cloud, below)
    l_pbl_cld = .false.
    if (cf_on .and. present(qcfrac_bl1d)) l_pbl_cld = (qcfrac_bl1d > 0.05_wp)
    ! of those, the levels warmer than 240 K. The PBL cloud is added and topped up there, with
    ! or without ice, snow or rain
    l_pbl_liq = l_pbl_cld .and. (temp > 240._wp)
    ! of those, the levels where the PBL cloud is added: only where the grid box has no cloud
    ! water (rain may be present). Where TEMPO already has cloud water, PC2 evolves it
    l_pbl_new = l_pbl_liq .and. (qc1d <= r1)
    ! all of them get the lower critical RH, so that cloud added there stays in the PC2 window
    l_pbl_crh = l_pbl_liq

    ! critical RHs, set once for the time step from the state at its start
    call set_critical_rh(dz1d, temp, pres, qv, w1d, l_pbl_crh, cf_rh, cf_rhi, cf_rh0, hpbl1d, land1d)

    ! the assumed ascent stands for unresolved vertical motion, which static stability suppresses
    ! and deeper levels hide more of: it has full strength where the lapse rate (the larger of those to the
    ! levels below and above) is at least ascent_lapse_full and decreases linearly to none at a lapse
    ! rate that falls with level thickness, from ascent_lapse_zero for levels 100 m thick and
    ! thinner to 0 (isothermal) for thick levels (dz_ramp). So stable but thick levels keep some
    ! ascent, and isothermal layers and inversions (the stratosphere) have none. Set once for the
    ! time step from the state at its start, like the critical RHs. Where it is zero there is no
    ! subgrid liquid cloud: no PC2 initiation (liquid_cloud_fraction), and no PC2 window (cf_rh = 1:
    ! grid-mean condensation and evaporation as with the cloud fraction off), except where the
    ! PBL scheme has cloud
    ascent_scale = 1._wp
    l_mixed = .false.
    if (cf_on) then
    do k = 1, nz
      k_lo = max(k-1, 1)
      k_hi = min(k+1, nz)
      ascent_scale(k) = 1._wp
      if (k_hi > k_lo) then
        ! the larger of the lapse rates to the level below and to the level above, so that the
        ! top level of a well-mixed layer capped by an inversion (PBL cloud top) counts as unstable
        lapse = -huge(1._wp)
        if (k > 1) lapse = max(lapse, (temp(k-1) - temp(k)) / (0.5_wp*(dz1d(k-1) + dz1d(k))))
        if (k < nz) lapse = max(lapse, (temp(k) - temp(k+1)) / (0.5_wp*(dz1d(k) + dz1d(k+1))))
        lapse_zero = ascent_lapse_zero * (1._wp - dz_ramp(dz1d(k)))
        ascent_scale(k) = max(0._wp, min(1._wp, &
          (lapse - lapse_zero) / (ascent_lapse_full - lapse_zero)))
      endif
    enddo

    where (ascent_scale <= 0._wp .and. .not. l_pbl_crh)
      cf_rh = 1._wp
      cf_rh0 = 1._wp
    endwhere
    ! the same for ice: no ice PC2 window (in-cloud ice sublimates below ice saturation) and no
    ! subgrid nucleation or haze freezing (zero-width PDF): ice forms only where the grid mean
    ! reaches the original thresholds, as with the cloud fraction off
    where (ascent_scale <= 0._wp) cf_rhi = 1._wp

    ! mixed phase: where there is liquid and ice (or snow), deposition holds the vapor near ice
    ! saturation, which is below cloud_fraction_rh colder than about -13 C. The liquid window
    ! starts no higher than ice saturation there (qvsi/qvs), so that the liquid is removed
    ! gradually (erosion and deposition in the overlap) instead of by grid-mean evaporation in one
    ! step. Only where the window is open and there is liquid (PC2 initiation is unchanged). The
    ! cap follows the temperature through the step (mixed_phase_crh after each thermo_vars)
    l_mixed = (cf_rh < 1._wp) .and. (qc1d*rho > r1) .and. ((qi1d + qs1d)*rho > r1)
    endif
    cf_rh_base = cf_rh


    if (present(nwfa1d)) then
      if (local_first_step) then
        if (sum(nwfa1d) < eps) then
          call init_water_friendly_aerosols(dz1d, nwfa)
          do k = 1, nz
            nwfa1d(k) = max(nwfa_default, min(aero_max, nwfa(k) / rho(k)))
          enddo
        endif
      endif
    else
      call init_water_friendly_aerosols(dz1d, nwfa)
    endif
    
    if (present(nifa1d)) then
      if (local_first_step) then
        if (sum(nifa1d) < eps) then
          call init_ice_friendly_aerosols(dz1d, nifa)
          do k = 1, nz
            nifa1d(k) = max(nifa_default, min(aero_max, nifa(k) / rho(k)))
          enddo
        endif
      endif
    else  
      call init_ice_friendly_aerosols(dz1d, nifa)
    endif 

    call init_cloud_fraction(cf_on, qc1d, l_pbl_new, qca1d, qia1d, qcfrac1d, qifrac1d)
    ! the check routines set the fraction to 0 where there is no cloud and divide by it where
    ! there is, so with cloud fraction off they get no fraction at all (absent argument)
    nullify(qca_opt, qia_opt)
    if (cf_on) then
      qca_opt => qca1d
      qia_opt => qia1d
    endif
    l_pbl_src = .false.
    qca_src = 0._wp

    call aerosol_check_and_update(rho=rho, nwfa1d=nwfa1d, nifa1d=nifa1d, &
      nwfa=nwfa, nifa=nifa, nwfaten=nwfaten, nifaten=nifaten, dt=dt)

    call rain_check_and_update(rho, l_qr, qr1d, nr1d, rr, nr, qrten, nrten, ilamr, mvd_r, dt, odt)
  
    call ice_check_and_update(rho=rho, l_qi=l_qi, qifrac1d=qia_opt, qi1d=qi1d, ni1d=ni1d, &
      ri=ri, ni=ni, qiten=qiten, niten=niten, ilami=ilami, dt=dt, odt=odt)
  
    call snow_check_and_update(rho, l_qs, qs1d, rs, qsten, dt, odt)
    ! snow moments
    do k = 1, nz
      if (l_qs(k)) then
        tc0 = min(-0.1, temp(k)-t0)
        call snow_moments(rs=rs(k), tc=tc0, &
          smob=smob(k), smoc=smoc(k), ns=ns(k), &
          smo0=smo0(k), smo1=smo1(k), smo2=smo2(k), &
          smoe=smoe(k), smof=smof(k), smog=smog(k))
      endif 
    enddo

    ! set one-moment cloud number concentration
    if (.not. present(nc1d)) then
      if (tempo_cfgs%ml_for_nc_flag) then
        xrx = qc1d
        where(xrx <= 1.e-12_wp) xrx = 0._wp
        ! ml prediction
        call get_cloud_number(xrx, qr1d, qi1d, qs1d, pres, temp, w1d, xnx)
        nc = xnx * rho
      else
        ! single moment constant value
        if (present(land1d)) then
          call get_cloud_number(land=land1d, nc=nc)
        else
          nc = tempo_cfgs%get_nc_val(val_land=nt_c_l, val_ocean=nt_c_o)
        endif
      endif
      allocate(ncsave(nz), source=nc)
    endif

    call cloud_check_and_update(rho=rho, l_qc=l_qc, qc1d=qc1d, nc1d=nc1d, qcfrac1d=qca_opt, &
      ncsave=ncsave, rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, &
      dt=dt, odt=odt)

    ! init ng and qb
    if (local_first_step) then
      if (present(ng1d) .and. present(qb1d)) then
        if (sum(qg1d) > r1 .and. sum(ng1d) < eps .and. sum(qb1d) < eps) then
          call graupel_init(rho, qg1d, ng1d, qb1d)
        endif 
      endif
    endif 
    call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=qg1d, ng1d=ng1d, &
      qb1d=qb1d, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
      qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)

    call thermo_vars(qv, temp, pres, rho, rhof, rhof2, qvs, delqvs, qvsi, &
      satw, sati, ssatw, ssati, diffu, visco, vsc2, ocp, lvap, tcond, lvt2, &
      supersaturated, cf_rh, above_cloud_fraction_rh)
    call mixed_phase_crh(cf_on, l_mixed, cf_rh_base, qvs, qvsi, cf_rh)
    
    ! zero hail arrays and disable hail by default, then optionally compute
    qh1d = 0._wp
    hail_fraction = 0._wp
    l_qh = .false.

    if (tempo_cfgs%hailhyperaware_flag) then
      call compute_hail_fraction(l_qg, qg1d, mvd_g, idx_bg, qr1d, qc1d, temp, tcond, diffu, delqvs, qh1d, hail_fraction)
    endif

    call hail_check_and_update(rho, l_qh, qh1d, rh, nh, qhten, ilamh, dt, odt)

    do k = 1, nz
      if (l_qh(k)) then
        qg1d(k) = qg1d(k) - qh1d(k)
        if (present(ng1d) .and. present(qb1d)) then
          ng1d(k) = ng1d(k) - nh(k)/rho(k)
          qb1d(k) = qb1d(k) - qh1d(k)*meters3_to_liters/rho_g(nrhg)
        endif
        qgten(k) = 0._wp
        ngten(k) = 0._wp
        qbten(k) = 0._wp
      endif
    enddo

    ! if hail is split from graupel, rerun graupel checks
    if (any(l_qh)) then
      call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=qg1d, ng1d=ng1d, &
        qb1d=qb1d, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
        qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)
    endif

    ! re-zero tendencies after initial check zero tendencies
    do k = 1, nz
      qcten(k) = 0._wp
      qiten(k) = 0._wp
      qrten(k) = 0._wp
      qsten(k) = 0._wp
      qgten(k) = 0._wp
      qhten(k) = 0._wp
      ngten(k) = 0._wp
      qbten(k) = 0._wp
      niten(k) = 0._wp
      nrten(k) = 0._wp
      ncten(k) = 0._wp
    enddo

    ! check for hydrometeors or supersaturation --------------------------------------------------
    do_micro = any(l_qc) .or. any(l_qr) .or. any(l_qi) .or. any(l_qs) .or. any(l_qg) .or. any(l_qh)
    if (.not. do_micro .and. .not. supersaturated .and. .not. (cf_on .and. (above_cloud_fraction_rh .or. any(l_pbl_new)))) then
      if (cf_on) then
        if (present(qcfrac1d)) qcfrac1d = 0._wp
        if (present(qifrac1d)) qifrac1d = 0._wp
      endif
      return
    endif
    ! main microphysical processes ---------------------------------------------------------------
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call warm_rain(rhof, l_qc, rc, nc, ilamc, mvd_c, l_qr, rr, nr, mvd_r, tend, qca1d, odt)
    endif 
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call rain_snow_rain_graupel(temp, l_qr, rr, nr, ilamr, l_qs, rs, &
        l_qg, rg, ng, ilamg, idx_bg, l_qh, rh, ilamh, tend, odt)
    endif 
    ! partial melting: estimate the melting rates before the Bigg freezing of rain (in
    ! ice_nucleation), so that rain from recently melted ice can freeze more readily. The
    ! estimate lacks only the heat from rime collected above freezing (riming comes later);
    ! melting is called again below, after riming, and updates (overwrites) the rates
    recent_melt_fraction = 0._wp
    if (.not. tempo_cfgs%turn_off_micro_flag .and. bigg_enh > 0._wp .and. any(l_qr)) then
      call melting(rhof2, rho, temp, qvsi, tcond, diffu, vsc2, ssati, delqvs, &
        l_qs, rs, smof, smo0, smo1, l_qg, rg, ng, ilamg, idx_bg, l_qh, rh, nh, ilamh, &
        hail_fraction, tempo_cfgs%hailhyperaware_flag, tend, dt, odt)
      call partial_melting(temp, rhof, dz1d, l_qr, rr, ilamr, l_qs .or. l_qg .or. l_qh, tend, &
        recent_melt_fraction, dt)
    endif
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call ice_nucleation(temp=temp, rho=rho, w1d=w1d, qv=qv, qvsi=qvsi, ssati=ssati, ssatw=ssatw, &
        nwfa1d=nwfa1d, nifa1d=nifa1d, nwfa=nwfa, nifa=nifa, ni=ni, ns=ns, rc=rc, nc=nc, &
        qcfrac1d=qca1d, qifrac1d=qia1d, rr=rr, nr=nr, ilamr=ilamr, cldfra=cf_on, &
        l_qi=l_qi, cf_rhi=cf_rhi, tend=tend, dt=dt, odt=odt, recent_melt_fraction=recent_melt_fraction)
    endif 
    ! minimum overlap of liquid and ice cloud in the liquid cloud window (cf_rh < RHw < 1):
    ! the two fractions overlap only by max(0, Cl + Ci - 1). Ice inside the liquid sees water
    ! saturation; ice outside it sees the clear-air vapor, q_rest = (qv - Cl*qvs)/(1 - Cl).
    ! Deposition uses the ice-fraction-weighted mean of the two. Phased in with level thickness
    ! (dz_ramp): none at 100 m and thinner, where deposition sees the grid-mean vapor.
    ssati_dep = ssati
    if (cf_on) then
      do k = 1, nz
        if (l_qc(k) .and. qca1d(k) > 0._wp .and. satw(k) > cf_rh(k) .and. satw(k) < 1._wp) then
          ov_frac = min(1._wp, max(0._wp, qca1d(k) + qia1d(k) - 1._wp) / max(qia1d(k), cf_low))
          ssatw_ov = qvs(k)/qvsi(k) - 1._wp
          ssati_rest = ssati(k)
          if (qca1d(k) < 1._wp) ssati_rest = max(0._wp, qv(k) - qca1d(k)*qvs(k)) / (1._wp - qca1d(k)) / qvsi(k) - 1._wp
          ssati_dep(k) = ssati(k) + dz_ramp(dz1d(k)) * &
            (ov_frac*ssatw_ov + (1._wp - ov_frac)*ssati_rest - ssati(k))
        endif
      enddo
    endif
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call ice_processes(rhof, rhof2, rho, w1d, temp, cf_rhi, qv, qvsi, tcond, diffu, &
        vsc2, ssati_dep, l_qi, ri, ni, ilami, l_qs, rs, smoe, smof, smo1, rr, nr, &
        ilamr, mvd_r, l_qg, rg, ng, ilamg, idx_bg, l_qh, rh, nh, ilamh, qia1d, cf_on, tend, odt, ssati_grid=ssati)
    endif
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call riming(temp, rhof, rhof2, visco, vsc2, tcond, diffu, delqvs, l_qc, rc, nc, ilamc, mvd_c, l_qs, rs, &
        smo0, smob, smoc, smoe, vtboost, l_qg, rg, ng, ilamg, idx_bg, l_qh, rh, nh, ilamh, qca1d, tend, odt)
    endif 
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call melting(rhof2, rho, temp, qvsi, tcond, diffu, vsc2, ssati, delqvs, &
        l_qs, rs, smof, smo0, smo1, l_qg, rg, ng, ilamg, idx_bg, l_qh, rh, nh, ilamh, &
        hail_fraction, tempo_cfgs%hailhyperaware_flag, tend, dt, odt)
    endif
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      if (present(nwfa1d) .or. present(nifa1d)) then
        call aerosol_scavenging(temp, rho, rhof, visco, nwfa, nifa, l_qr, nr, ilamr, &
          mvd_r, l_qs, rs, smob, smoc, smoe, l_qg, rg, ng, ilamg, idx_bg, tend, odt)
      endif
    endif 

    ! check and sum tendencies -------------------------------------------------------------------
    ! rc and ri are in-cloud values; limit sinks by the grid-mean mass (fractions are 1 when cloud fraction is off)
    call check_over_depletion(rho=rho, temp=temp, qvsi=qvsi, qv=qv, l_qc=l_qc, rc=rc*qca1d, &
      l_qi=l_qi, ri=ri*qia1d, l_qr=l_qr, rr=rr, l_qs=l_qs, rs=rs, l_qg=l_qg, rg=rg, &
      l_qh=l_qh, rh=rh, idx=idx_bg, tend=tend, odt=odt)

    call sum_tendencies(rho, temp, idx_bg, lvap, ocp, tend, tten, qvten, qcten, &
      ncten, qiten, niten, qsten, qrten, nrten, qgten, ngten, qbten, qhten)

    ! rho stays the entry density for sedimentation; rhon is for fall speeds and ventilation
    ! update after tendencies applied ------------------------------------------------------------
    do k = 1, nz
      temp(k) = t1d(k) + tten(k)*dt
      tempc = temp(k) - t0
      qv(k) = max(min_qv, qv1d(k) + qvten(k)*dt)
      rhon(k) = roverrv*pres(k)/(rdry*temp(k)*(qv(k)+roverrv))
      nwfaten(k) = nwfaten(k) - (tend%pna_rca(k) + tend%pna_sca(k) + tend%pna_gca(k) + &
        tend%pni_iha(k)) / rho(k)
      nifaten(k) = nifaten(k) - (tend%pnd_rcd(k) + tend%pnd_scd(k) + tend%pnd_gcd(k) + tend%pni_inu(k)) / rho(k)
    enddo 
    
    ! only updates nwfa, nifa
    call aerosol_check_and_update(rho=rho, nwfa1d=nwfa1d, nifa1d=nifa1d, &
      nwfa=nwfa, nifa=nifa, nwfaten=nwfaten, nifaten=nifaten, dt=dt)

    ! send temporary arrays to avoid updates to 1d variables at this point
    xrx = qc1d
    if (present(nc1d)) then
      if (.not. allocated(xncx)) allocate(xncx(nz), source=0._wp)
      xncx = nc1d
    endif 
    call cloud_check_and_update(rho=rho, l_qc=l_qc, qc1d=xrx, nc1d=xncx, qcfrac1d=qca_opt, &
      ncsave=ncsave, rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, &
      dt=dt, odt=odt)

    xrx = qr1d
    xnx = nr1d
    call rain_check_and_update(rho, l_qr, xrx, xnx, rr, nr, qrten, nrten, ilamr, mvd_r, dt, odt)

    xrx = qi1d
    xnx = ni1d
    call ice_check_and_update(rho=rho, l_qi=l_qi, qifrac1d=qia_opt, qi1d=xrx, ni1d=xnx, &
      ri=ri, ni=ni, qiten=qiten, niten=niten, ilami=ilami, dt=dt, odt=odt)

    xrx = qs1d
    call snow_check_and_update(rho, l_qs, xrx, rs, qsten, dt, odt)
    ! snow moments
    do k = 1, nz
      smo0(k) = 0._dp
      smo1(k) = 0._dp
      smo2(k) = 0._dp
      smob(k) = 0._dp
      smoc(k) = 0._dp
      smoe(k) = 0._dp
      smof(k) = 0._dp
      smog(k) = 0._dp
      ns(k) = 0._dp
      if (l_qs(k)) then
        tc0 = min(-0.1, temp(k)-t0)
        call snow_moments(rs=rs(k), tc=tc0, &
          smob=smob(k), smoc=smoc(k), &
          smo2=smo2(k))
      endif 
    enddo

    xrx = qg1d
    if (present(ng1d) .and. present(qb1d)) then
      if (.not. allocated(xngx)) allocate(xngx(nz), source=0._wp)
      if (.not. allocated(xqbx)) allocate(xqbx(nz), source=0._wp)
      xngx = ng1d
      xqbx = qb1d
    endif 
    call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=xrx, ng1d=xngx, &
      qb1d=xqbx, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
      qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)

    xrx = qh1d
    call hail_check_and_update(rho, l_qh, xrx, rh, nh, qhten, ilamh, dt, odt)

    call thermo_vars(qv, temp, pres, rhon, rhof, rhof2, qvs, delqvs, qvsi, &
      satw, sati, ssatw, ssati, diffu, visco, vsc2, ocp, lvap, tcond, lvt2, &
      supersaturated, cf_rh, above_cloud_fraction_rh)
    call mixed_phase_crh(cf_on, l_mixed, cf_rh_base, qvs, qvsi, cf_rh)

    ! after update do cloud condensation / rain evaporation --------------------------------------
    ! cloud condensation
    if (.not. tempo_cfgs%turn_off_micro_flag .and. tempo_cfgs%cloud_condensation_flag) then
      call cloud_condensation(rho, temp, w1d, ssatw, lvap, tcond, diffu, lvt2, &
        nwfa1d, nwfa, ncsave, qv, qvs, l_qc, rc, nc, tend, dt, odt)

      do k = 1, nz
         ! with cloud fraction on, condensation/evaporation acts on the grid mean only outside
         ! cf_rh < RH < 1
         if (.not. cf_on .or. satw(k) <= cf_rh(k) .or. satw(k) >= 1.) then
          ! rc and nc are in-cloud, so the evaporation rates are scaled by the liquid fraction
          frac_cd = qca1d(k)
          frac_nc = qca1d(k)
          if (cf_on .and. tend%prw_vcd(k) > 0._dp) then
            ! condensation: a level supersaturated with respect to water condenses its whole
            ! excess as liquid, as with the cloud fraction off (at any temperature, with or
            ! without cloud ice; homogeneous freezing removes it below about 235 K). The level
            ! is then saturated throughout, so its liquid fraction becomes 1 and the activated
            ! droplets fill the whole level
            frac_cd = 1._wp
            frac_nc = 1._wp
          endif

          qvten(k) = qvten(k) - tend%prw_vcd(k)*frac_cd
          qcten(k) = qcten(k) + tend%prw_vcd(k)*frac_cd
          ncten(k) = ncten(k) + tend%pnc_wcd(k)*frac_nc
          nwfaten(k) = nwfaten(k) - tend%pnc_wcd(k)*frac_nc
          tten(k) = tten(k) + lvap(k)*ocp(k)*tend%prw_vcd(k)*frac_cd

          if (cf_on .and. tend%prw_vcd(k) > 0._dp) then
             tend%pra_wcd(k) = max(0._wp, 1._wp - (qca1d(k) + qcfracten(k)*dt))*odt
             qcfracten(k) = qcfracten(k) + tend%pra_wcd(k)
          elseif (rc(k) > r1) then
             ! evaporation (floored at zero: it can remove all the cloud water in one step)
             tend%pra_wcd(k) = (max(0._wp, 1.+tend%prw_vcd(k)*rho(k)*dt/rc(k))**0.5 - 1.) * odt * qca1d(k)
             qcfracten(k) = qcfracten(k) + tend%pra_wcd(k)
          endif
       endif
      enddo 

      xrx = qc1d
      if (present(nc1d)) then
        if (.not. allocated(xncx)) allocate(xncx(nz), source=0._wp)
        xncx = nc1d
      endif 
      call cloud_check_and_update(rho=rho, l_qc=l_qc, qc1d=xrx, nc1d=xncx, qcfrac1d=qca_opt, &
        ncsave=ncsave, rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, &
        dt=dt, odt=odt)

      do k = 1, nz
        qv(k) = max(min_qv, qv1d(k) + qvten(k)*dt)
        temp(k) = t1d(k) + tten(k)*dt
        rhon(k) = roverrv*pres(k)/(rdry*temp(k)*(qv(k)+roverrv))
      enddo 
      ! with cloud fraction on, thermo is updated after the cloud fraction step below
      if (.not. cf_on) then
        call thermo_vars(qv, temp, pres, rhon, rhof, rhof2, qvs, delqvs, qvsi, &
          satw, sati, ssatw, ssati, diffu, visco, vsc2, ocp, lvap, tcond, lvt2, &
          supersaturated, cf_rh, above_cloud_fraction_rh)
        call mixed_phase_crh(cf_on, l_mixed, cf_rh_base, qvs, qvsi, cf_rh)
      endif
    endif 

   ! cloud fraction
   if (cf_on) then
    zero_ssati = 0._wp
    call get_t1_subl(rho, temp, qvsi, tcond, diffu, zero_ssati, t1_dep)
    ! inverse phase relaxation time of the in-cloud ice (cloud ice deposition rate per unit
    ! supersaturation, as for the ice assumed ascent in ice_cloud_fraction)
    inv_tau_i = 0._wp
    do k = 1, nz
      if (l_qi(k)) inv_tau_i(k) = c_cube*t1_dep(k)*diffu(k)*oig1*cig(5)*ni(k)*real(ilami(k), kind=wp)
    enddo

    call ice_cloud_fraction(dz1d, temp, cf_rhi, l_qi, rho, qv, qvsi, qi1d, l_qs, qs1d, ssati, ssatw, qia1d, &
      qca1d, l_qc, qiten_bl1d, qiten, w1d, ocp, ascent_scale, ni1d, ni, ilami, diffu, t1_dep, tend, dt, odt)

    call liquid_cloud_fraction(cf_rh=cf_rh, temp=temp, pres=pres, dz1d=dz1d, l_qc=l_qc, l_qr=l_qr, rho=rho, qv=qv, &
      qvs=qvs, qc1d=qc1d, nc1d=nc1d, qcfrac1d=qca1d, w1d=w1d, lvap=lvap, ocp=ocp, &
      ssatw=ssatw, thten_swrad1d=thten_swrad1d, thten_lwrad1d=thten_lwrad1d, &
      qvten_bl1d=qvten_bl1d, qcten_bl1d=qcten_bl1d, thten_bl1d=thten_bl1d, nwfa=nwfa, qc_bl1d=qc_bl1d, qcfrac_bl1d=qcfrac_bl1d, ascent_scale=ascent_scale, cf_rh0=cf_rh0, &
      qvsi=qvsi, qifrac1d=qia1d, inv_tau_i=inv_tau_i, tend=tend, dt=dt, odt=odt)

    do k = 1, nz
      ! where the PBL scheme has cloud, its cloud is the initiation (subgrid PBL cloud source,
      ! below): no PC2 initiation from clear air there
      if (l_pbl_new(k) .and. .not. l_qc(k)) then
        tend%pra_sgi(k) = 0._dp
        tend%prw_sgi(k) = 0._dp
        tend%pnc_sgs(k) = 0._dp
      endif
      ! PC2 tendencies apply in the window cf_rh < RHw < 1; condensation (prw_sgi > 0) also
      ! below it, which is the liquid in ice cloud above the Korolev-Mazin threshold ascent
      ! (liquid_cloud_fraction; PC2 initiation only condenses in the window)
      if (satw(k) < 1. .and. (satw(k) > cf_rh(k) .or. tend%prw_sgi(k) > 0._dp)) then
        ! the liquid cloud fraction sinks are limited inside liquid_cloud_fraction by the cloud
        ! water at the start of the step; earlier tendencies may already have removed some or
        ! all of it, so scale the negative terms to the cloud water that remains
        cf_avail = max(0._wp, qc1d(k) + qcten(k)*dt)*odt
        cf_pos = max(0._dp, tend%prw_sgi(k)) + max(0._dp, tend%prw_slw(k)) + &
          max(0._dp, tend%prw_sbl(k)) + max(0._dp, tend%prw_sge(k)) + tend%prw_las(k)
        cf_neg = min(0._dp, tend%prw_sgi(k)) + min(0._dp, tend%prw_slw(k)) + &
          min(0._dp, tend%prw_sbl(k)) + min(0._dp, tend%prw_sge(k))
        if (-cf_neg > cf_avail + cf_pos) then
          cf_ratio = (cf_avail + cf_pos) / (-cf_neg)
          if (tend%prw_sgi(k) < 0._dp) tend%prw_sgi(k) = tend%prw_sgi(k)*cf_ratio
          if (tend%prw_slw(k) < 0._dp) tend%prw_slw(k) = tend%prw_slw(k)*cf_ratio
          if (tend%prw_sbl(k) < 0._dp) tend%prw_sbl(k) = tend%prw_sbl(k)*cf_ratio
          if (tend%prw_sge(k) < 0._dp) tend%prw_sge(k) = tend%prw_sge(k)*cf_ratio
        endif
        qvten(k) = qvten(k) - tend%prw_sgi(k) - tend%prw_slw(k) - tend%prw_sbl(k) - tend%prw_sge(k) - tend%prw_las(k)
        qcten(k) = qcten(k) + tend%prw_sgi(k) + tend%prw_slw(k) + tend%prw_sbl(k) + tend%prw_sge(k) + tend%prw_las(k)
        ncten(k) = ncten(k) + tend%pnc_sgs(k)
        nwfaten(k) = nwfaten(k) - tend%pnc_sgs(k)
        ! cloud fraction condensation rates are mixing ratio tendencies [kg kg-1 s-1]
        tten(k) = tten(k) + lvap(k)*ocp(k) * &
          (tend%prw_sge(k) + tend%prw_sgi(k) + tend%prw_slw(k) + tend%prw_sbl(k) + tend%prw_las(k))
        qcfracten(k) = qcfracten(k) + tend%pra_sgi(k) + tend%pra_slw(k) + tend%pra_sbl(k) + tend%pra_sge(k) + &
          tend%pra_las(k)
     endif
      tten(k) = tten(k) + lsub*ocp(k)*tend%prw_ini(k)

      if (qi1d(k) <= r1) then
        ! no ice at the start of the step: pra_ini is the fraction of the new ice. The ice checks
        ! since the microphysics already saw the new ice mass with no fraction and set the floor
        ! (cf_low), so the new fraction replaces it rather than adding to it
        if (tend%pra_ini(k) > 0._dp) qia1d(k) = min(real(tend%pra_ini(k), kind=wp)*dt, 1._wp)
      else
        qifracten(k) = qifracten(k) + tend%pra_ini(k)
      endif
        
      qvten(k) = qvten(k) - tend%prw_ini(k)
      qiten(k) = qiten(k) + tend%prw_ini(k)
      ! prw_ini is deposition onto existing ice and adds no crystals; where the ice fraction
      ! expands (pra_ini), the new cloudy area gets the existing in-cloud number concentration
      tend%pni_ini(k) = ni1d(k)/max(qia1d(k), cf_low) * tend%pra_ini(k)
      niten(k) = niten(k) + tend%pni_ini(k) + tend%pni_ias(k)

      if(ri(k) > r1) then
         ! autoconversion of ice to snow and of cloud water to rain does not change the cloud
         ! fractions (PC2, Wilson et al. 2008, Table II)
         ! only sublimation (pri_ide < 0) reduces the ice fraction (PC2, Wilson et al. 2008, Table II);
         ! deposition onto ice, snow deposition (prs_ide) and capture by snow (prs_sci) leave it unchanged
         ! sublimation: C_f -> C_f*(1 + dq_cf/q_cf)^(1/2) with grid-mean ice before the loss
         ! (PC2, Wilson et al. 2008, Table II). ri is in-cloud ice after this step's tendencies,
         ! so the grid-mean ice after the loss is ri*qia1d and before it ri*qia1d + loss
         subl_loss = max(0._dp, -tend%pri_ide(k))*dt
         if (subl_loss > 0._wp) then
           qi_grid_after = ri(k)*qia1d(k)
           tend%pra_ide(k) = (sqrt(qi_grid_after/(qi_grid_after + subl_loss)) - 1._wp) * odt * qia1d(k)
           qifracten(k) = qifracten(k) + tend%pra_ide(k)
           ! the crystals in the area lost to sublimation go with it (in-cloud number times the
           ! area lost), beyond those already removed with the sublimated mass (pni_ide)
           tend%pni_isf(k) = min(0._dp, ni1d(k)/max(qia1d(k), cf_low)*tend%pra_ide(k) - tend%pni_ide(k))
           niten(k) = niten(k) + tend%pni_isf(k)
         endif
      endif
      
      ! subgrid PBL cloud: where the PBL scheme has cloud (qcfrac_bl > 0.05) warmer than 240 K,
      ! its cloud water and cloud area are used in full as liquid. With TEMPO cloud fraction,
      ! MPAS passes MYNN-EDMF's mass-flux cloud only (bl_mynn_cloudpdf < 0), whose qc_bl is the
      ! plume's condensate (plume condensation makes liquid only) and is not split into liquid
      ! and ice. No ice is added: seeding ice into the ice-supersaturated air around the PBL
      ! scheme's cloud makes snow there.
      ! Where the grid box has no cloud water (l_pbl_new; ice, snow or rain may be present), it is
      ! a source: cloud water from vapor up to the PBL scheme's grid-mean cloud water (qc_bl,
      ! with the Gultepe and Isaac (2007) relation as a floor), with activated droplets, and
      ! cloud fraction up to qcfrac_bl. Once TEMPO has the cloud, PC2 evolves it, evaporation and
      ! erosion are the sinks, and the PBL scheme also tops it up (below).
      cf_tgt = 0._wp
      qc_tgt = 0._wp
      if (l_pbl_cld(k)) then
        cf_tgt = min(qcfrac_bl1d(k), 1._wp)
        qc_tgt = max(qc_bl1d(k), (min(qcfrac_bl1d(k), 1._wp)**(1./0.78))/5.57/1000.)
      endif
      ! the PBL-scheme cloud source and top-up may only bring the vapor down to cf_rh (at
      ! PBL-scheme cloud: at most cloud_fraction_rh and just below the start-of-step RH, so
      ! PBL-scheme cloud in air drier than cloud_fraction_rh is still added; the amount is
      ! capped by the PBL scheme's water). Where there is ice or snow, never below ice
      ! saturation (qvsi/qvs): otherwise, as the ice takes up the liquid every step, the source
      ! would refill it from the vapor until the air is dry. Never below zero (cf_rh is negative
      ! in very dry air). The latent heat raises qvs: qv - dq = rh_lim*(qvs + dqsdt*lvap/cp*dq)
      rh_lim = max(0._wp, cf_rh(k))
      if (temp(k) < t0 .and. (qi1d(k) + qs1d(k))*rho(k) > r1) rh_lim = max(rh_lim, qvsi(k)/qvs(k))
      vap_max = max(0._wp, qv1d(k) + qvten(k)*dt - rh_lim*qvs(k))*odt / &
        (1._wp + rh_lim*lvap(k)*qvs(k)/(rv_gas*temp(k)**2)*lvap(k)*ocp(k))
      if (l_pbl_new(k) .and. .not. l_qc(k) .and. satw(k) < 1._wp) then
        ! new cloud area: the PBL scheme's fraction beyond TEMPO's (fraction
        ! so far plus this step's tendencies)
        tend%pra_sbl(k) = max(0._wp, cf_tgt - (qca1d(k) + qcfracten(k)*dt))*odt
        if (tend%pra_sbl(k) > 0._dp) then
          ! the new area gets the PBL scheme's in-cloud water and activated droplets
          ! (no more than the PBL scheme's grid-mean water; droplets up to the activated
          ! in-cloud number over the PBL scheme's fraction, as a grid mean)
          qc_now = max(0._wp, qc1d(k) + qcten(k)*dt)
          tend%prw_sbl(k) = min(qc_tgt/cf_tgt*tend%pra_sbl(k), max(0._wp, qc_tgt - qc_now)*odt, vap_max)
          sgs_nc = max(nt_c_min, activate_cloud_number(temp(k), &
            w_act_subgrid(w1d(k), dz1d(k), ascent_scale(k), cf_tgt), nwfa(k)))
          if (present(nc1d)) tend%pnc_sbl(k) = max(0._wp, sgs_nc/rho(k)*cf_tgt - &
            (nc1d(k) + ncten(k)*dt))*odt
          qcten(k) = qcten(k) + tend%prw_sbl(k)
          qvten(k) = qvten(k) - tend%prw_sbl(k)
          ncten(k) = ncten(k) + tend%pnc_sbl(k)
          nwfaten(k) = nwfaten(k) - tend%pnc_sbl(k)
          tten(k) = tten(k) + lvap(k)*ocp(k) * tend%prw_sbl(k)
          l_pbl_src(k) = .true.
          qca_src(k) = qca1d(k)
          qcfracten(k) = qcfracten(k) + tend%pra_sbl(k)
        endif
      elseif (l_pbl_liq(k) .and. l_qc(k) .and. satw(k) < 1._wp) then
        ! top-up: where TEMPO already has cloud water and the air is subsaturated, the cloud
        ! water is topped up toward the PBL scheme's grid-mean cloud water (from vapor, with
        ! activated droplets) and the fraction toward the PBL scheme's, with or without rain
        qc_now = max(0._wp, qc1d(k) + qcten(k)*dt)
        tend%prw_sbl(k) = min(max(0._wp, qc_tgt - qc_now)*odt, vap_max)
        tend%pra_sbl(k) = max(0._wp, cf_tgt - (qca1d(k) + qcfracten(k)*dt))*odt
        if (tend%prw_sbl(k) > 0._dp) then
          ! droplets up to the activated number over the PBL scheme's fraction (grid mean)
          sgs_nc = max(nt_c_min, activate_cloud_number(temp(k), &
            w_act_subgrid(w1d(k), dz1d(k), ascent_scale(k), cf_tgt), nwfa(k)))
          if (present(nc1d)) tend%pnc_sbl(k) = max(0._wp, sgs_nc/rho(k)*cf_tgt - &
            (nc1d(k) + ncten(k)*dt))*odt
        endif
        qcten(k) = qcten(k) + tend%prw_sbl(k)
        qvten(k) = qvten(k) - tend%prw_sbl(k)
        ncten(k) = ncten(k) + tend%pnc_sbl(k)
        nwfaten(k) = nwfaten(k) - tend%pnc_sbl(k)
        tten(k) = tten(k) + lvap(k)*ocp(k) * tend%prw_sbl(k)
        qcfracten(k) = qcfracten(k) + tend%pra_sbl(k)
      endif

    enddo 

    xrx = qc1d
    if (present(nc1d)) then
      if (.not. allocated(xncx)) allocate(xncx(nz), source=0._wp)
      xncx = nc1d
    endif 
    call cloud_check_and_update(rho=rho, l_qc=l_qc, qc1d=xrx, nc1d=xncx, qcfrac1d=qca_opt, &
      rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, dt=dt, odt=odt)

    xrx = qi1d
    xnx = ni1d
    call ice_check_and_update(rho=rho, l_qi=l_qi, qifrac1d=qia_opt, qi1d=xrx, ni1d=xnx, &
      ri=ri, ni=ni, qiten=qiten, niten=niten, ilami=ilami, dt=dt, odt=odt)

    ! rho stays the entry density; rhon is the updated density for thermo_vars
    do k = 1, nz
      qv(k) = max(min_qv, qv1d(k) + qvten(k)*dt)
      temp(k) = t1d(k) + tten(k)*dt
      rhon(k) = roverrv*pres(k)/(rdry*temp(k)*(qv(k)+roverrv))
    enddo 
    
    call thermo_vars(qv, temp, pres, rhon, rhof, rhof2, qvs, delqvs, qvsi, &
    satw, sati, ssatw, ssati, diffu, visco, vsc2, ocp, lvap, tcond, lvt2, &
    supersaturated, cf_rh, above_cloud_fraction_rh)
    call mixed_phase_crh(cf_on, l_mixed, cf_rh_base, qvs, qvsi, cf_rh)
   endif ! cf_on

    ! rain evaporation
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call rain_evaporation(rho, temp, ssatw, lvap, tcond, diffu, vsc2, rhof2, &
        qv, qvs, l_qr, rr, nr, ilamr, tend, odt)

      do k = 1, nz
        qrten(k) = qrten(k) - tend%prv_rev(k)
        qvten(k) = qvten(k) + tend%prv_rev(k)
        nrten(k) = nrten(k) - tend%pnr_rev(k)
        nwfaten(k) = nwfaten(k) + tend%pnr_rev(k)
        tten(k) = tten(k) - lvap(k)*ocp(k)*tend%prv_rev(k)
      enddo

      xrx = qr1d
      xnx = nr1d
      call rain_check_and_update(rho, l_qr, xrx, xnx, rr, nr, qrten, nrten, ilamr, mvd_r, dt, odt)

      do k = 1, nz
        qv(k) = max(min_qv, qv1d(k) + qvten(k)*dt)
        temp(k) = t1d(k) + tten(k)*dt
        rhon(k) = roverrv*pres(k)/(rdry*temp(k)*(qv(k)+roverrv))
      enddo 
        
      call thermo_vars(qv, temp, pres, rhon, rhof, rhof2, qvs, delqvs, qvsi, &
        satw, sati, ssatw, ssati, diffu, visco, vsc2, ocp, lvap, tcond, lvt2, &
        supersaturated, cf_rh, above_cloud_fraction_rh)
      call mixed_phase_crh(cf_on, l_mixed, cf_rh_base, qvs, qvsi, cf_rh)
    endif 

    ! sedimentation ------------------------------------------------------------------------------
    
    ! rain
    ktop_sedi = 1
    substeps_sedi = 1
    semi_sedi_factor = 10._wp
    if (any(l_qr)) then
      call rain_fallspeed(rhof=rhof, l_qr=l_qr, rr=rr, ilamr=ilamr, dz1d=dz1d, &
        vt=vtrr, vtn=vtnr, substeps_sedi=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)

      if (tempo_cfgs%semi_sedi_flag) then
        substeps_sedi = max(int(substeps_sedi/semi_sedi_factor) + 1, 1)
        do n = 1, substeps_sedi
          call semilagrangian_sedimentation(dz1d=dz1d, rho=rho, xr=rr, xten=qrten, &
            vt=vtrr, steps=substeps_sedi, limit=r1, precip=tempo_main_diags%rain_precip, dt=dt, odt=odt)
          call semilagrangian_sedimentation(dz1d=dz1d, rho=rho, xr=nr, xten=nrten, &
            vt=vtnr, steps=substeps_sedi, limit=r2, dt=dt, odt=odt)
          vtrr = 0._wp
          vtnr = 0._wp
          xrx = qr1d
          xnx = nr1d
          call rain_check_and_update(rho, l_qr, xrx, xnx, rr, nr, qrten, nrten, ilamr, mvd_r, dt, odt) 
          call rain_fallspeed(rhof=rhof, l_qr=l_qr, rr=rr, ilamr=ilamr, dz1d=dz1d, &
            vt=vtrr, vtn=vtnr, dt=dt)
        enddo 
      else
        do n = 1, substeps_sedi
          call sedimentation(xr=rr, vt=vtrr, dz1d=dz1d, rho=rho, xten=qrten, limit=r1, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%rain_precip, dt=dt)
          call sedimentation(xr=nr, vt=vtnr, dz1d=dz1d, rho=rho, xten=nrten, limit=r2, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)
          ! vtrr = 0._wp
          ! vtnr = 0._wp
          ! xrx = qr1d
          ! xnx = nr1d
          ! call rain_check_and_update(rho, l_qr, xrx, xnx, rr, nr, qrten, nrten, ilamr, mvd_r, dt, odt)
          ! call rain_fallspeed(rhof=rhof, l_qr=l_qr, rr=rr, ilamr=ilamr, dz1d=dz1d, &
          !   vt=vtrr, vtn=vtnr, dt=dt)
        enddo
      endif 
    endif

    ! graupel
    ktop_sedi = 1
    substeps_sedi = 1
    semi_sedi_factor = 10._wp
    if (any(l_qg)) then
      call graupel_fallspeed(rhof=rhof, rho=rho, visco=visco, &
        l_qg=l_qg, rg=rg, rb=rb, qb1d=qb1d, idx=idx_bg, ilamg=ilamg, dz1d=dz1d, &
        vt=vtrg, vtn=vtng, substeps_sedi=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)

      if (tempo_cfgs%semi_sedi_flag) then 
        substeps_sedi = max(int(substeps_sedi/semi_sedi_factor) + 1, 1)
        do n = 1, substeps_sedi
          call semilagrangian_sedimentation(dz1d=dz1d, rho=rho, xr=rg, xten=qgten, &
            vt=vtrg, steps=substeps_sedi, limit=r1, precip=tempo_main_diags%graupel_liquid_equiv_precip, &
            dt=dt, odt=odt)
           call semilagrangian_sedimentation(dz1d=dz1d, rho=rho, xr=ng, xten=ngten, &
            vt=vtng, steps=substeps_sedi, limit=r2, dt=dt, odt=odt)
          call semilagrangian_sedimentation(dz1d=dz1d, rho=rho, xr=rb, xten=qbten, &
            vt=vtrg, steps=substeps_sedi, limit=meters3_to_liters*r1/rho_g(nrhg), dt=dt, odt=odt)
          vtrg = 0._wp
          vtng = 0._wp
          xrx = qg1d
          if (present(ng1d) .and. present(qb1d)) then
            if (.not. allocated(xngx)) allocate(xngx(nz), source=0._wp)
            if (.not. allocated(xqbx)) allocate(xqbx(nz), source=0._wp)
            xngx = ng1d
            xqbx = qb1d
          endif 
          call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=xrx, ng1d=xngx, &
            qb1d=xqbx, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
            qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)
          call graupel_fallspeed(rhof=rhof, rho=rho, visco=visco, &
            l_qg=l_qg, rg=rg, rb=rb, qb1d=qb1d, idx=idx_bg, ilamg=ilamg, dz1d=dz1d, &
            vt=vtrg, vtn=vtng, dt=dt)
        enddo 
      else
        do n = 1, substeps_sedi
          call sedimentation(xr=rg, vt=vtrg, dz1d=dz1d, rho=rho, xten=qgten, limit=r1, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%graupel_liquid_equiv_precip, dt=dt)
          call sedimentation(xr=ng, vt=vtng, dz1d=dz1d, rho=rho, xten=ngten, limit=r2, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)
          call sedimentation(xr=rb, vt=vtrg, dz1d=dz1d, rho=rho, xten=qbten, &
            limit=meters3_to_liters*r1/rho_g(nrhg), steps=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)
          ! vtrg = 0._wp
          ! vtng = 0._wp
          ! xrx = qg1d
          ! if (present(ng1d) .and. present(qb1d)) then
          !   if (.not. allocated(xngx)) allocate(xngx(nz), source=0._wp)
          !   if (.not. allocated(xqbx)) allocate(xqbx(nz), source=0._wp)
          !   xngx = ng1d
          !   xqbx = qb1d
          ! endif 
          ! call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=xrx, ng1d=xngx, &
          !   qb1d=xqbx, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
          !   qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)
          ! call graupel_fallspeed(rhof=rhof, rho=rho, visco=visco, &
          !   l_qg=l_qg, rg=rg, rb=rb, qb1d=qb1d, idx=idx_bg, ilamg=ilamg, dz1d=dz1d, &
          !   vt=vtrg, vtn=vtng, dt=dt)
        enddo
      endif 
    endif

    ! hail
    ktop_sedi = 1
    substeps_sedi = 1
    semi_sedi_factor = 10._wp
    if (any(l_qh)) then ! all false if qh1d not present
      call hail_fallspeed(rhof=rhof, rho=rho, visco=visco, &
      l_qh=l_qh, rh=rh, ilamh=ilamh, dz1d=dz1d, vt=vtrh, &
      substeps_sedi=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)

      if (tempo_cfgs%semi_sedi_flag) then
        substeps_sedi = max(int(substeps_sedi/semi_sedi_factor) + 1, 1)
        do n = 1, substeps_sedi
          call semilagrangian_sedimentation(dz1d=dz1d, rho=rho, xr=rh, xten=qhten, &
            vt=vtrh, steps=substeps_sedi, limit=r1, precip=tempo_main_diags%hail_liquid_equiv_precip, &
            dt=dt, odt=odt)
          vtrh = 0._wp
          xrx = qh1d
          call hail_check_and_update(rho, l_qh, xrx, rh, nh, qhten, ilamh, dt, odt)
          call hail_fallspeed(rhof=rhof, rho=rho, visco=visco, &
          l_qh=l_qh, rh=rh, ilamh=ilamh, dz1d=dz1d, vt=vtrh, dt=dt)
        enddo
      else
        do n = 1, substeps_sedi
          call sedimentation(xr=rh, vt=vtrh, dz1d=dz1d, rho=rho, xten=qhten, limit=r1, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%hail_liquid_equiv_precip, dt=dt)
          ! vtrh = 0._wp
          ! xrx = qh1d
          ! call hail_check_and_update(rho, l_qh, xrx, rh, nh, qhten, ilamh, dt, odt)
          ! call hail_fallspeed(rhof=rhof, rho=rho, visco=visco, &
          ! l_qh=l_qh, rh=rh, ilamh=ilamh, dz1d=dz1d, vt=vtrh, dt=dt)
        enddo
      endif
    endif

    ! snow
    ktop_sedi = 1
    substeps_sedi = 1
    if (any(l_qs)) then
      call snow_fallspeed(rhof=rhof, l_qs=l_qs, rs=rs, prr_sml=tend%prr_sml, smob=smob, smoc=smoc, &
        rr=rr, vtrr=vtrr, dz1d=dz1d, vt=vtrs, vtboost=vtboost, substeps_sedi=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)
      do n = 1, substeps_sedi
        call sedimentation(xr=rs, vt=vtrs, dz1d=dz1d, rho=rho, xten=qsten, limit=r1, &
        steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%snow_liquid_equiv_precip, dt=dt)
      enddo
    endif 

    ! ice
    ktop_sedi = 1
    substeps_sedi = 1
    if (any(l_qi)) then
      call ice_fallspeed(rhof, l_qi, ri, ilami, dz1d, vtri, vtni, qia1d, &
        substeps_sedi, ktop_sedi, dt=dt)
      do n = 1, substeps_sedi
        call sedimentation(xr=ri, vt=vtri, dz1d=dz1d, rho=rho, qifrac1d=qia_opt, xten=qiten, limit=r1, &
          steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%ice_liquid_equiv_precip, dt=dt)
        call sedimentation(xr=ni, vt=vtni, dz1d=dz1d, rho=rho, xten=niten, qifrac1d=qia_opt, limit=r2, &
          steps=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)
      enddo

      ! ice fraction from falling ice (PC2, Wilson et al. 2008, eq. 14 and Table II): the layer the
      ! ice falls from keeps its fraction (fall streaks); the layer below gains fraction where the
      ! falling ice overhangs clear air, O = max(C_f(k+1) - C_f(k), 0) + w_shear*dz/v, as
      ! dC_f(k) = min(O, 1 - C_f(k)) * min(v*dt/dz, 1), with v the fall speed of the ice above.
      ! Applied as a tendency (pra_ifs, in qifracten) with the final update
      if (cf_on) then
        qia_start = qia1d
        do k = 1, nz-1
          if (l_qi(k+1) .and. vtri(k+1) > eps) then
            cf_overhang = max(qia_start(k+1) - qia_start(k), 0._wp) + &
              fall_streak_shear*dz1d(k)/vtri(k+1)
            frac_inc = min(cf_overhang, 1._wp - qia_start(k)) * min(vtri(k+1)*dt/dz1d(k), 1._wp)
            tend%pra_ifs(k) = frac_inc*odt
            qifracten(k) = qifracten(k) + tend%pra_ifs(k)
          endif
        enddo
      endif
    endif

    ! cloud
    ktop_sedi = 1
    substeps_sedi = 1
    if (any(l_qc)) then
      call cloud_fallspeed(rhof, w1d, l_qc, rc, nc, ilamc, dz1d, vtrc, vtnc, ktop_sedi)
      ! with cloud fraction, rc and nc are in-cloud and can be much larger than the grid mean,
      ! so the droplets can fall more than a level per step: substeps as for rain and ice
      if (cf_on) then
        do k = 1, ktop_sedi
          if (vtrc(k) > eps) substeps_sedi = max(substeps_sedi, int(dt*vtrc(k)/dz1d(k) + 1._wp))
        enddo
        frac_before = qca1d
      endif
      do n = 1, substeps_sedi
        ! rc and nc are in-cloud: the fraction makes the fluxes grid-mean (as for ice)
        call sedimentation(xr=rc, vt=vtrc, dz1d=dz1d, rho=rho, qifrac1d=qca_opt, xten=qcten, limit=r1, &
          steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%cloud_precip, dt=dt)
        call sedimentation(xr=nc, vt=vtnc, dz1d=dz1d, rho=rho, xten=ncten, qifrac1d=qca_opt, limit=r2, &
          steps=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)
      enddo
      ! fraction updated in place only (see ice above), after the mass and number, which use the
      ! fraction at the start of the sedimentation
      if (cf_on) then
        do n = 1, substeps_sedi
          call sedimentation(xr=qca1d, vt=vtrc, dz1d=dz1d, rho=rho, limit=cf_low, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)
        enddo
      endif
      if (cf_on) tend%pra_wsd = (qca1d - frac_before)*odt
    endif 

    if (cf_on) then
      ! send temporary arrays to avoid updates to 1d variables at this point
      xrx = qc1d
      if (present(nc1d)) then
        if (.not. allocated(xncx)) allocate(xncx(nz), source=0._wp)
        xncx = nc1d
      endif 
      ! the checks see the fractions with this step's pending fall-streak tendency; only their
      ! own changes (limits) are applied to the fractions here
      call cloud_check_and_update(rho=rho, l_qc=l_qc, qcfrac1d=qca_opt, qc1d=xrx, nc1d=xncx, &
        rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, dt=dt, odt=odt)

      xrx = qi1d
      xnx = ni1d
      qia_chk = qia1d + real(tend%pra_ifs, kind=wp)*dt
      qa_chk0 = qia_chk
      call ice_check_and_update(rho=rho, l_qi=l_qi, qifrac1d=qia_chk, qi1d=xrx, ni1d=xnx, &
        ri=ri, ni=ni, qiten=qiten, niten=niten, ilami=ilami, dt=dt, odt=odt)
      qia1d = qia1d + (qia_chk - qa_chk0)
    endif
      
    ! after sedimentation freeze all cloud water below hgfrz temperature
    ! and melt all cloud ice above freezing
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call freeze_cloud_melt_ice(temp=temp, rho=rho, ocp=ocp, lvap=lvap, &
        qi1d=qi1d, ni1d=ni1d, qiten=qiten, niten=niten, qc1d=qc1d, nc1d=nc1d, &
        qcten=qcten, ncten=ncten, tten=tten, ncsave=ncsave, dt=dt, odt=odt, &
        qcfrac1d=qca1d, qifrac1d=qia1d + real(tend%pra_ifs, kind=wp)*dt, tend=tend)

      if (cf_on) then
        ! the fraction changes from freezing and melting (pra_wfz, pra_iml) are tendencies
        ! applied with the final update
        qcfracten = qcfracten + real(tend%pra_iml, kind=wp)
        qifracten = qifracten + real(tend%pra_wfz, kind=wp)

        xrx = qc1d
        if (present(nc1d)) then
          if (.not. allocated(xncx)) allocate(xncx(nz), source=0._wp)
          xncx = nc1d
        endif 
        qca_chk = qca1d + real(tend%pra_iml, kind=wp)*dt
        qa_chk0 = qca_chk
        call cloud_check_and_update(rho=rho, l_qc=l_qc, qc1d=xrx, nc1d=xncx, qcfrac1d=qca_chk, &
          rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, dt=dt, odt=odt)
        qca1d = qca1d + (qca_chk - qa_chk0)

        xrx = qi1d
        xnx = ni1d
        qia_chk = qia1d + real(tend%pra_ifs + tend%pra_wfz, kind=wp)*dt
        qa_chk0 = qia_chk
        call ice_check_and_update(rho=rho, l_qi=l_qi, qifrac1d=qia_chk, qi1d=xrx, ni1d=xnx, &
          ri=ri, ni=ni, qiten=qiten, niten=niten, ilami=ilami, dt=dt, odt=odt)
        qia1d = qia1d + (qia_chk - qa_chk0)
      endif
    endif 

    ! final update -------------------------------------------------------------------------------
    do k = 1, nz
      t1d(k)  = t1d(k) + tten(k)*dt
      qv1d(k) = max(min_qv, (qv1d(k) + qvten(k)*dt))
      rho(k) = roverrv*pres(k)/(rdry*temp(k)*(qv(k)+roverrv))
      if (present(nwfa1d)) then
        nwfa1d(k) = max(nwfa_default, min(aero_max, (nwfa1d(k)+nwfaten(k)*dt)))
      endif 
      if (present(nifa1d)) then
        nifa1d(k) = max(nifa_default, min(aero_max, (nifa1d(k)+nifaten(k)*dt)))
      endif

      if (cf_on) then
        if (l_pbl_src(k)) then
          ! subgrid PBL cloud fraction source: the fraction when the source acted plus this
          ! step's tendencies, not the Gultepe and Isaac estimate that the mid-step cloud check
          ! gives new cloud water (as for new ice, pra_ini)
          qca1d(k) = min(max(qca_src(k) + qcfracten(k)*dt, 0._wp), 1._wp)
        else
          qca1d(k) = qca1d(k) + qcfracten(k)*dt
        endif
        qia1d(k) = qia1d(k) + qifracten(k)*dt
      endif
   enddo

    if (cf_on) then
      xrx = qc1d
      if (present(nc1d)) then
         if (.not. allocated(xncx)) allocate(xncx(nz), source=0._wp)
         xncx = nc1d
      endif
      call cloud_check_and_update(rho=rho, l_qc=l_qc, qc1d=xrx, nc1d=xncx, qcfrac1d=qca_opt, &
        rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, dt=dt, odt=odt)
    
      xrx = qi1d
      xnx = ni1d
      call ice_check_and_update(rho=rho, l_qi=l_qi, qifrac1d=qia_opt, qi1d=xrx, ni1d=xnx, &
        ri=ri, ni=ni, qiten=qiten, niten=niten, ilami=ilami, dt=dt, odt=odt)
    endif

      
    ! tendencies are grid-mean: no fraction is passed, so the final check works with
    ! grid-mean mass and number
    call cloud_check_and_update(rho=rho, l_qc=l_qc, qc1d=qc1d, nc1d=nc1d, &
      ncsave=ncsave, rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, &
      dt=dt, odt=odt)
    
    if (cf_on .and. present(qcfrac1d)) then
      qcfrac1d = qca1d
      where(qc1d <= 1.e-12_wp) qcfrac1d = 0._wp
    endif

    call rain_check_and_update(rho, l_qr, qr1d, nr1d, rr, nr, qrten, nrten, ilamr, mvd_r, dt, odt) 

    call ice_check_and_update(rho=rho, l_qi=l_qi, qi1d=qi1d, ni1d=ni1d, &
      ri=ri, ni=ni, qiten=qiten, niten=niten, ilami=ilami, dt=dt, odt=odt)
    
    if (cf_on .and. present(qifrac1d)) then
      qifrac1d = qia1d
      where(qi1d <= 1.e-12_wp) qifrac1d = 0._wp
      ! an ice cloud has at least iwc_min_cloud of in-cloud ice; thinner ice (e.g. what is left
      ! after the ice has fallen out or turned into snow) covers only the part of the grid box it
      ! could fill at that content. The ice mass is unchanged.
      qifrac1d = min(qifrac1d, rho*qi1d/iwc_min_cloud)
    endif

    call snow_check_and_update(rho, l_qs, qs1d, rs, qsten, dt, odt)
    ! snow moments
    do k = 1, nz
      smo0(k) = 0._dp
      smo1(k) = 0._dp
      smo2(k) = 0._dp
      smob(k) = 0._dp
      smoc(k) = 0._dp
      smoe(k) = 0._dp
      smof(k) = 0._dp
      smog(k) = 0._dp
      smoz(k) = 0._dp
      ns(k) = 0._dp
      if (l_qs(k)) then
        tc0 = min(-0.1, temp(k)-t0)
        call snow_moments(rs=rs(k), tc=tc0, &
          smob=smob(k), smoc=smoc(k), &
          smo2=smo2(k), smoz=smoz(k))
      endif 
    enddo
  
    call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=qg1d, ng1d=ng1d, &
      qb1d=qb1d, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
      qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)

    call hail_check_and_update(rho, l_qh, qh1d, rh, nh, qhten, ilamh, dt, odt)
      
    ! diagnostic output --------------------------------------------------------------------------
    ! frozen fraction
    tempo_main_diags%frozen_fraction = &
      (tempo_main_diags%ice_liquid_equiv_precip + tempo_main_diags%snow_liquid_equiv_precip + &
      tempo_main_diags%graupel_liquid_equiv_precip + tempo_main_diags%hail_liquid_equiv_precip) / &
      (tempo_main_diags%ice_liquid_equiv_precip + tempo_main_diags%snow_liquid_equiv_precip + &
      tempo_main_diags%graupel_liquid_equiv_precip + tempo_main_diags%hail_liquid_equiv_precip + &
      tempo_main_diags%rain_precip + r1)

    ! combine graupel and hail precipitation
    tempo_main_diags%graupel_liquid_equiv_precip = tempo_main_diags%graupel_liquid_equiv_precip + &
      tempo_main_diags%hail_liquid_equiv_precip

    ! freezing rain
    call freezing_rain(temp=temp(1), rain_precip=tempo_main_diags%rain_precip, &
      cloud_precip=tempo_main_diags%cloud_precip, &
      frz_rain=tempo_main_diags%frz_rain_precip, dt=dt, frz_rain_ice=tempo_main_diags%frz_rain_ice)

    if (tempo_cfgs%cloud_number_mixing_ratio_flag) then
      allocate(tempo_main_diags%cloud_number_mixing_ratio(nz), source=nc/rho)
    endif 

    ! median volume diameter of rain and graupel
    if (tempo_cfgs%rain_med_vol_diam_flag) then
      allocate(tempo_main_diags%rain_med_vol_diam(nz), source=0._wp)
      tempo_main_diags%rain_med_vol_diam = mvd_r
    endif 
    if (tempo_cfgs%graupel_med_vol_diam_flag) then
      allocate(tempo_main_diags%graupel_med_vol_diam(nz), source=0._wp)
      tempo_main_diags%graupel_med_vol_diam = mvd_g
    endif

    ! 10-cm reflectivity
    if (tempo_cfgs%refl10cm_flag) then
      allocate(tempo_main_diags%refl10cm(nz), source=-35._wp)
      call reflectivity_10cm(tempo_cfgs%refl10cm_from_melting_flag, &
        temp, l_qr, rr, nr, ilamr, &
        l_qs, rs, smoc, smob, smoz, l_qg, rg, ng, idx_bg, ilamg, l_qh, nh, ilamh, &
        tempo_main_diags%refl10cm)
    endif

    ! Combine graupel and hail for hail-size diagnostic
    do k = 1, nz
      if (l_qh(k)) then
        qg1d(k) = qg1d(k) + qh1d(k)
        if (present(ng1d) .and. present(qb1d)) then
          if (ngten(k) >= 0._wp) ng1d(k) = ng1d(k) + nh(k)/rho(k)
          qb1d(k) = qb1d(k) + qh1d(k)*meters3_to_liters/rho_g(nrhg)
        endif
      endif
    enddo

    ! zero out graupel tendencies to recalculate rg, ng, and idx
    ! for the max hail diameter calculation
    ! if outputing these graupel tendencies, do it before this block
    qgten = 0._wp
    ngten = 0._wp
    qbten = 0._wp
    call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=qg1d, ng1d=ng1d, &
      qb1d=qb1d, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
      qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)

    ! max hail diameter
    if (tempo_cfgs%max_hail_diameter_flag) then
      allocate(tempo_main_diags%max_hail_diameter(nz), source=0._wp)
      call max_hail_diam(rho=rho, rg=rg, ng=ng, ilamg=ilamg, idx=idx_bg, &
        max_hail_diameter=tempo_main_diags%max_hail_diameter)
    endif
    
    ! effective radii
    if ((tempo_cfgs%re_cloud_flag) .and. (tempo_cfgs%re_ice_flag) .and. (tempo_cfgs%re_snow_flag)) then
      allocate(tempo_main_diags%re_cloud(nz), source=0._wp)
      allocate(tempo_main_diags%re_ice(nz), source=0._wp)
      allocate(tempo_main_diags%re_snow(nz), source=0._wp)

      ! this next code block optionally adds pbl clouds to resolved clouds 
      ! for the effective radius calculation
      ! thus qc -> qc + qc_bl, a new value of nc is predicted with ML, 
      ! and then ilamc is updated along with rc and nc before re is calculated
      ! please output any cloud diagnostics before this calculation
      ! because rc, nc, ilamc, and mvd_c will include contributions from 
      ! resolved and explicit clouds and qcten and ncten are zeroed
      ! (not used with the prognostic cloud fraction scheme)
      if (.not. cf_on .and. tempo_cfgs%ml_for_bl_nc_flag .and. present(qc_bl1d) .and. present(qcfrac_bl1d)) then
        xrx = qc1d
        if (.not. allocated(xncx)) allocate(xncx(nz), source=0._wp)
        if (present(nc1d)) then
          xncx = nc1d
        elseif (allocated(ncsave)) then
          xncx = ncsave / rho
        else
          xncx = nc / rho
        endif
        do k = 1, nz
          if ((xrx(k) <= r1) .and. & 
            (qc_bl1d(k) > 1.e-9_wp) .and. (qcfrac_bl1d(k) > 0._wp)) then
            xrx(k) = xrx(k) + qc_bl1d(k) / qcfrac_bl1d(k) ! use in-cloud PBL mass
          endif 
        enddo 
        where(xrx <= 1.e-12_wp) xrx = 0._wp
        ! ml prediction
        call get_cloud_number(xrx, qr1d, qi1d, qs1d, pres, temp, w1d, xncx)
      
        ! xrx and xncx have been updated to include pbl contribution -> update ilamc and nc 
        ! for effective radius calculation
        qcten = 0._wp
        ncten = 0._wp
        call cloud_check_and_update(rho=rho, l_qc=l_qc, qc1d=xrx, nc1d=xncx, &
          rc=rc, nc=nc, qcten=qcten, ncten=ncten, ilamc=ilamc, mvd_c=mvd_c, &
          dt=dt, odt=odt)
      endif
      call effective_radius(temp, l_qc, nc, ilamc, l_qi, ilami, l_qs, rs, &
        tempo_main_diags%re_cloud, tempo_main_diags%re_ice, tempo_main_diags%re_snow)
    endif
  end subroutine tempo_main


  subroutine cloud_fraction_check(qcfrac, qc)

    real(wp), intent(inout) :: qcfrac
    real(wp), intent(in) :: qc

    ! estimate from Gultepe and Isaac, 2007    
    if (qc > r1 .and. qcfrac <= cf_low) then
      qcfrac = max(qcfrac, (5.57_wp*(1000._wp*qc)**(0.78_wp)))
    endif 
    qcfrac = max(min(qcfrac, 1._wp), cf_low)
  end subroutine cloud_fraction_check


  subroutine compute_hail_fraction(l_qg, qg1d, mvd_g, idx_bg, qr1d, qc1d, temp, tcond, diffu, delqvs, qh1d, hail_fraction)
    !! compute hail fraction and hail mass from graupel mass and density
    use module_mp_tempo_params, only : eps, t0, lvap0, rho_g

    real(wp), dimension(:), intent(in) :: qg1d, mvd_g, qr1d, qc1d, temp, tcond, diffu, delqvs
    integer, dimension(:), intent(in) :: idx_bg
    logical, dimension(:), intent(in) :: l_qg
    real(wp), dimension(:), intent(out) :: qh1d, hail_fraction

    integer :: k, nz
    real(wp) :: tempc, melt_prefactor, rho_g_val

    nz = size(qg1d)
    do k = 1, nz
      hail_fraction(k) = 0._wp
      qh1d(k) = 0._wp
      tempc = temp(k) - t0
      melt_prefactor = tempc*tcond(k) - lvap0*diffu(k)*delqvs(k)
      rho_g_val = rho_g(idx_bg(k))

      if (l_qg(k)) then
        if (rho_g_val >= 350._wp .and. qg1d(k) > 1.e-6_wp) then
          ! set hail fraction to slightly affect melting
          if (mvd_g(k) > 2.e-3_wp .and. tempc <= 0._wp) hail_fraction(k) = 0.1_wp

          ! main if loop for qg1d > 0.5 g/kg
          if (qg1d(k) > 5.e-4_wp) then
            hail_fraction(k) = max(min(exp(12._wp*(rho_g_val/1070._wp) - 9.9_wp) + 0.1_wp, 1._wp), 0.1_wp)

            ! size boost for hail fraction
            if (mvd_g(k) > 2.e-3_wp) hail_fraction(k) = hail_fraction(k) + (mvd_g(k)*1000._wp - 2._wp)*0.1_wp
            hail_fraction(k) = max(min(hail_fraction(k), 0.5_wp), 0.2_wp)

            ! increase hail fraction if liquid is present
            if (qr1d(k)+qc1d(k) > 1.e-3_wp) then
              if (qg1d(k) > 1.e-3 .and. rho_g_val > 599._wp) hail_fraction(k) = hail_fraction(k) + 0.2_wp
            else
              ! if not enough liquid present, limit hail fraction for high mass mxing ratios (assume a lot of small graupel/hail)
               if (rho_g_val < 599._wp .and. qg1d(k) > 5.e-3_wp) then
                 hail_fraction(k) = min(hail_fraction(k), min(0.001_wp/qg1d(k),1._wp) * 0.5_wp)
               endif
            endif
            qh1d(k) = hail_fraction(k) * qg1d(k)

            ! melting
            if (rho_g_val >= 749._wp .and. melt_prefactor > eps .and. tempc > 0._wp) then
              if (mvd_g(k) > 2.e-3_wp) then
                hail_fraction(k) = hail_fraction(k) + &
                  (1._wp - max(min((1._wp / (1._wp + exp(temp(k)-t0-5._wp))), 1._wp), 0._wp))
                hail_fraction(k) = min(hail_fraction(k), 0.8_wp + (mvd_g(k)*1000._wp - 6._wp)*0.1_wp)
                hail_fraction(k) = max(min(hail_fraction(k), 0.8_wp), 0._wp)
              else
                hail_fraction(k) = 0._wp
              endif
              qh1d(k) = hail_fraction(k) * qg1d(k)
            endif
          endif
        endif
      endif
    enddo
  end subroutine compute_hail_fraction


  subroutine aerosol_check_and_update(rho, nwfa1d, nifa1d, nwfa, nifa, nwfaten, nifaten, dt)
    !! sets aerosol number concentrations and checks bounds
    use module_mp_tempo_params, only : nwfa_default, aero_max, nifa_default

    real(wp), intent(in) :: dt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: nwfa, nifa, nwfaten, nifaten
    real(wp), dimension(:), intent(inout), optional :: nwfa1d, nifa1d
    integer :: k, nz

    nz = size(rho)
    do k = 1, nz
      if (present(nwfa1d)) then
        nwfa(k) = (nwfa1d(k)+nwfaten(k)*dt)*rho(k)
      endif 
      if (present(nifa1d)) then
        nifa(k) = (nifa1d(k)+nifaten(k)*dt)*rho(k)
      endif
      nwfa(k) = max(nwfa_default*rho(k), min(aero_max*rho(k), nwfa(k)))
      nifa(k) = max(nifa_default*rho(k), min(aero_max*rho(k), nifa(k)))
    enddo 
  end subroutine aerosol_check_and_update


  subroutine cloud_check_and_update(rho, l_qc, qc1d, nc1d, ncsave, rc, nc, qcfrac1d, &
    qcten, ncten, ilamc, mvd_c, dt, odt)
    !! computes cloud water contents, ilamc, and mvd_c and checks bounds
    use module_mp_tempo_params, only : r1, nt_c_max, nt_c_min, nu_c_scale, &
      am_r, bm_r, cce, ccg, d0c, d0r, ocg1, ocg2, obmr, nt_c_l, d0r, nt_c_l

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qc1d, qcten, ncten, rc, nc
    real(wp), dimension(:), intent(out) :: mvd_c
    real(dp), dimension(:), intent(out) :: ilamc
    real(wp), dimension(:), intent(inout), optional :: nc1d, ncsave, qcfrac1d
    logical, dimension(:), intent(inout) :: l_qc
    integer :: k, nz, nu_c
    real(dp) :: lamc, xdc
    logical :: hit_limit

    nz = size(qc1d)
    do k = 1, nz
      hit_limit = .false.
      if (qc1d(k)+qcten(k)*dt > r1) then
        l_qc(k) = .true.
        ! update mass
        rc(k) = (qc1d(k)+qcten(k)*dt)*rho(k)
        qc1d(k) = qc1d(k)+qcten(k)*dt
        
        if (present(qcfrac1d)) then
          call cloud_fraction_check(qcfrac1d(k), rc(k)/rho(k))
          rc(k) = rc(k) / qcfrac1d(k)
        endif

        ! update number
        if (present(nc1d)) then
          nc(k) = max(nt_c_min, (nc1d(k)+ncten(k)*dt)*rho(k))
          if (present(qcfrac1d)) then
            nc(k) = nc(k) / qcfrac1d(k)
          endif
          ! number check
          if (nc(k) <= nt_c_min) then
            hit_limit = .true.
            nc(k) = nt_c_min
          endif 
          if (nc(k) > nt_c_max) then
            hit_limit = .true.
            nc(k) = nt_c_max
          endif 
        
          ! size check
          nu_c = get_nuc(nc(k))
          lamc = (nc(k)*am_r*ccg(2,nu_c)*ocg1(nu_c)/rc(k))**obmr
          xdc = (bm_r + nu_c + 1._dp) / lamc
          if (xdc < d0c) then
            lamc = cce(2,nu_c)/d0c
            hit_limit = .true.
          elseif (xdc > d0r*2._dp) then
            lamc = cce(2,nu_c)/(d0r*2._dp)
            hit_limit = .true.
          endif
          ! update number to be consistent with lamc
          nc(k) = ccg(1,nu_c)*ocg2(nu_c)*rc(k) / am_r*lamc**bm_r

          if (hit_limit) then
            if (present(qcfrac1d)) then
              ncten(k) = (nc(k)*qcfrac1d(k)/rho(k) - nc1d(k)) * odt
            else
              ncten(k) = (nc(k)/rho(k) - nc1d(k)) * odt
            endif
          endif
          nc1d(k) = max(nt_c_min/rho(k), &
            min(real(ccg(1,nu_c)*ocg2(nu_c)*qc1d(k)/am_r*lamc**bm_r, kind=wp), nt_c_max/rho(k)))
        else
          if (present(ncsave)) then
            nc(k) = ncsave(k)
          else
            nc(k) = nt_c_l
          endif
        endif
        nu_c = get_nuc(nc(k))
        lamc = (nc(k)*am_r*ccg(2,nu_c)*ocg1(nu_c)/rc(k))**obmr
        ilamc(k) = 1._dp / lamc
        mvd_c(k) = max(min(real((3.0_wp + nu_c + 0.672_wp) * ilamc(k), kind=wp), d0r), d0c)
      else
        l_qc(k) = .false.
        rc(k) = r1
        nc(k) = nt_c_min
        mvd_c(k) = d0c
        ilamc(k) = 0._dp
        qcten(k) = -qc1d(k) * odt
        qc1d(k) = 0.0_wp
        if (present(qcfrac1d)) qcfrac1d(k) = 0._wp
        if (present(nc1d)) then
          ncten(k) = -nc1d(k) * odt
          nc1d(k) = 0.0_wp
        endif 
      endif
    enddo
  end subroutine cloud_check_and_update


  subroutine rain_check_and_update(rho, l_qr, qr1d, nr1d, rr, nr, &
      qrten, nrten, ilamr, mvd_r, dt, odt)
    !! computes rain water contents, ilamr, and mvd_r and checks bounds
    use module_mp_tempo_params, only : r1, r2, mu_r, crg, &
      am_r, bm_r, obmr, d0r, d0r_max, org2, org3, rho_g

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qr1d, nr1d, qrten, nrten, rr, nr
    real(wp), dimension(:), intent(out) :: mvd_r
    real(dp), dimension(:), intent(out) :: ilamr
    logical, dimension(:), intent(inout) :: l_qr
    integer :: k, nz
    real(dp) :: lamr
    logical :: hit_limit

    nz = size(qr1d)
    do k = 1, nz
      hit_limit = .false.
      if (qr1d(k)+qrten(k)*dt > r1) then
        l_qr(k) = .true.
        ! update mass
        rr(k) = (qr1d(k)+qrten(k)*dt)*rho(k)
        qr1d(k) = qr1d(k)+qrten(k)*dt

        ! update number
        nr(k) = max(r2, (nr1d(k)+nrten(k)*dt)*rho(k))

        ! number check
        if (nr(k) <= r2) then
          hit_limit = .true.
          mvd_r(k) = 1.0e-3_wp
          lamr = (3.0_dp + mu_r + 0.672_dp) / mvd_r(k)
          nr(k) = crg(2)*org3*rr(k)*lamr**bm_r / am_r
        endif
        
        ! size check
        lamr = (am_r*crg(3)*org2*nr(k)/rr(k))**obmr
        mvd_r(k) = (3.0_wp + mu_r + 0.672_wp) / lamr
        if (mvd_r(k) > d0r_max) then
          hit_limit = .true.
          mvd_r(k) = d0r_max
          lamr = (3.0_dp + mu_r + 0.672_dp) / mvd_r(k)
          nr(k) = crg(2)*org3*rr(k)*lamr**bm_r / am_r
        elseif (mvd_r(k) < d0r*0.75_wp) then
          hit_limit = .true.
          mvd_r(k) = d0r*0.75_wp
          lamr = (3.0_dp + mu_r + 0.672_dp) / mvd_r(k)
          nr(k) = crg(2)*org3*rr(k)*lamr**bm_r / am_r
        endif
        ! update number to be consistent with lamc
        if (hit_limit) nrten(k) = (nr(k)/rho(k) - nr1d(k))*odt
        nr1d(k) = crg(2)*org3*qr1d(k)*lamr**bm_r / am_r
        ilamr(k) = 1._dp / lamr
      else
        l_qr(k) = .false.
        rr(k) = r1
        nr(k) = r2
        mvd_r(k) = d0r
        ilamr(k) = 0._dp
        qrten(k) = -qr1d(k) * odt
        nrten(k) = -nr1d(k) * odt
        qr1d(k) = 0.0_wp
        nr1d(k) = 0.0_wp
      endif
    enddo
  end subroutine rain_check_and_update


 subroutine ice_check_and_update(rho, l_qi, qifrac1d, qi1d, ni1d, ri, ni, &
      qiten, niten, ilami, dt, odt)
    !! computes ice contents, ilami and checks bounds
    use module_mp_tempo_params, only : max_ni, r1, r2, cie, cig, &
      mu_i, am_i, bm_i, oig1, oig2, obmi , d0s

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qi1d, ni1d, qiten, niten, ri, ni
    real(wp), dimension(:), intent(inout), optional :: qifrac1d
    real(dp), dimension(:), intent(out) :: ilami
    logical, dimension(:), intent(inout) :: l_qi
    integer :: k, nz
    real(dp) :: lami, xdi
    logical :: hit_limit

    nz = size(qi1d)
    do k = 1, nz 
      hit_limit = .false.
      if (qi1d(k)+qiten(k)*dt > r1) then
        l_qi(k) = .true.
        !update mass
        ri(k) = (qi1d(k)+qiten(k)*dt)*rho(k)

        if (present(qifrac1d)) then
          call cloud_fraction_check(qifrac1d(k), ri(k)/rho(k))
          ri(k) = ri(k) / qifrac1d(k)
        endif

        qi1d(k) = qi1d(k)+qiten(k)*dt

        !update number
        ni(k) = max(r2, (ni1d(k)+niten(k)*dt)*rho(k))
        if (present(qifrac1d)) then
          ni(k) = ni(k) / qifrac1d(k)
        endif
        ! check number
        if (ni(k) <= r2) then
          hit_limit = .true.
          lami = cie(2)/5.e-6_dp
          ni(k) = min(max_ni, real(cig(1)*oig2*ri(k)/am_i*lami**bm_i, kind=wp))
        endif

        ! check size
        lami = (am_i*cig(2)*oig1*ni(k)/ri(k))**obmi
        xdi = (bm_i + mu_i + 1._dp) / lami
        if (xdi < 5.e-6_dp) then
          hit_limit = .true.
          lami = cie(2)/5.e-6_dp
          ni(k) = min(max_ni, real(cig(1)*oig2*ri(k)/am_i*lami**bm_i, kind=wp))
        elseif (xdi > d0s) then
          hit_limit = .true.
          lami = cie(2)/d0s
          ni(k) = cig(1)*oig2*ri(k)/am_i*lami**bm_i
        endif

        if (hit_limit) then
          if (present(qifrac1d)) then
            niten(k) = (qifrac1d(k)*ni(k)/rho(k) - ni1d(k))*odt
          else
            niten(k) = (ni(k)/rho(k) - ni1d(k))*odt
          endif
        endif
        ni1d(k) = max(r2/rho(k), &
          min(real(cig(1)*oig2*qi1d(k)/am_i*lami**bm_i, kind=wp), max_ni/rho(k)))
        ilami(k) = 1._dp / lami
      else
        l_qi(k) = .false.
        ri(k) = r1
        ni(k) = r2
        ilami(k) = 0._dp
        qiten(k) = -qi1d(k) * odt
        niten(k) = -ni1d(k) * odt
        if (present(qifrac1d)) qifrac1d(k) = 0._wp
        qi1d(k) = 0.0_wp
        ni1d(k) = 0.0_wp
      endif
    enddo
  end subroutine ice_check_and_update


  subroutine snow_check_and_update(rho, l_qs, qs1d, rs, qsten, dt, odt)
    !! computes snow mass
    use module_mp_tempo_params, only : max_ni, r1, r2

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qs1d, rs, qsten
    logical, dimension(:), intent(inout) :: l_qs
    integer :: k, nz

    nz = size(qs1d)
    do k = 1, nz
      if (qs1d(k)+qsten(k)*dt > r1) then
        l_qs(k) = .true.
        ! update mass
        rs(k) = (qs1d(k)+qsten(k)*dt)*rho(k)
        qs1d(k) = qs1d(k)+qsten(k)*dt
      else
        l_qs(k) = .false.
        rs(k) = r1
        qsten(k) = -qs1d(k) * odt
        qs1d(k) = 0.0_wp
      endif
    enddo 
  end subroutine snow_check_and_update


  subroutine graupel_check_and_update(rho, l_qg, qg1d, ng1d, qb1d, rg, ng, rb, &
      idx, qgten, ngten, qbten, ilamg, mvd_g, dt, odt)
    !! computes graupel contents, ilamg, and mvd_g and checks bounds
    use module_mp_tempo_params, only : r1, r2, nrhg, rho_g, mu_g, &
      am_g, bm_g, ogg3, cgg, ogg2, obmg, d0r, idx_bg1, gonv_max, &
      gonv_min, oge1, ogg1, d0g, meters3_to_liters

    real(wp), intent(in) :: dt, odt    
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qg1d, qgten, rg, ng, rb, ngten, qbten
    real(wp), dimension(:), intent(inout), optional :: ng1d, qb1d
    real(dp), dimension(:), intent(out) :: ilamg
    real(wp), dimension(:), intent(out) :: mvd_g
    logical, dimension(:), intent(inout) :: l_qg
    integer, dimension(:), intent(inout) :: idx
    integer :: k, nz
    real(dp) :: lamg, ygra1, zans1, n0_exp, lam_exp
    logical :: hit_limit

    nz = size(qg1d)
    do k = 1, nz
      hit_limit = .false.
      if (qg1d(k)+qgten(k)*dt > r1) then
        l_qg(k) = .true.
        !update mass
        rg(k) = (qg1d(k)+qgten(k)*dt)*rho(k)
        qg1d(k) = qg1d(k)+qgten(k)*dt

        !update number and density
        if (present(ng1d) .and. present(qb1d)) then
          ng(k) = max(r2, (ng1d(k)+ngten(k)*dt)*rho(k))
          ! qb1d is L/kg and rb is L/m^3
          rb(k) = min(max(rg(k)*meters3_to_liters/rho_g(nrhg), &
            (qb1d(k)+qbten(k)*dt)*rho(k)), rg(k)*meters3_to_liters/rho_g(1))
          idx(k) = max(1, min(nint(10._wp*rg(k)/rb(k))+1, nrhg))

          ! check number
          if (ng(k) <= r2) then
            hit_limit = .true.
            mvd_g(k) = 1.5e-3_wp
            lamg = (3.0_dp + mu_g + 0.672_dp) / mvd_g(k)
            ng(k) = cgg(2,1)*ogg3*rg(k)*lamg**bm_g / am_g(idx(k))
          endif

          ! check size
          lamg = (am_g(idx(k))*cgg(3,1)*ogg2*ng(k)/rg(k))**obmg
          mvd_g(k) = (3.0_wp + mu_g + 0.672_wp) / lamg
          if (mvd_g(k) > 25.4e-3_wp) then
            hit_limit = .true.
            mvd_g(k) = 25.4e-3_wp
            lamg = (3.0_dp + mu_g + 0.672_dp) / mvd_g(k)
            ng(k) = cgg(2,1)*ogg3*rg(k)*lamg**bm_g / am_g(idx(k))
          elseif (mvd_g(k) < d0r) then
            hit_limit = .true.
            mvd_g(k) = d0r
            lamg = (3.0_dp + mu_g + 0.672_dp) / mvd_g(k)
            ng(k) = cgg(2,1)*ogg3*rg(k)*lamg**bm_g / am_g(idx(k))
          endif

          if (hit_limit) ngten(k) = (ng(k)/rho(k) - ng1d(k)) * odt
          ng1d(k) = cgg(2,1)*ogg3*qg1d(k)*lamg**bm_g / am_g(idx(k))
          qb1d(k) = min(max(qg1d(k)*meters3_to_liters/rho_g(nrhg), &
            qb1d(k)+qbten(k)*dt), meters3_to_liters*qg1d(k)/rho_g(1))
          idx(k) = max(1, min(nint(10._wp*qg1d(k)/qb1d(k))+1, nrhg))
        else
          idx(k) = idx_bg1
          ygra1 = log10(max(1.e-9_dp, real(rg(k), kind=dp)))
          zans1 = 3.4_dp + 2._dp/7._dp*(ygra1+8._dp)
          n0_exp = max(gonv_min, min(10._dp**(zans1), gonv_max))
          lam_exp = (n0_exp*am_g(idx(k))*cgg(1,1)/rg(k))**oge1
          lamg = lam_exp * (cgg(3,1)*ogg2*ogg1)**obmg
          ng(k) = cgg(2,1)*ogg3*rg(k)*lamg**bm_g / am_g(idx(k))
          rb(k) = meters3_to_liters*rg(k)/rho_g(idx(k))
        endif
        ilamg(k) = 1._dp / lamg
        mvd_g(k) = (3.0_wp + mu_g + 0.672_wp) * ilamg(k)
      else
        l_qg(k) = .false.
        rg(k) = r1
        ng(k) = r2
        mvd_g(k) = d0g
        ilamg(k) = 0._dp
        idx(k) = idx_bg1
        rb(k) = meters3_to_liters*r1/rho_g(idx(k))
        qgten(k) = -qg1d(k) * odt
        qg1d(k) = 0.0_wp
        if (present(ng1d) .and. present(qb1d)) then
          ngten(k) = -ng1d(k) * odt
          qbten(k) = -qb1d(k) * odt
          ng1d(k) = 0.0_wp
          qb1d(k) = 0.0_wp
        endif 
      endif
    enddo 
  end subroutine graupel_check_and_update


  subroutine hail_check_and_update(rho, l_qh, qh1d, rh, nh, qhten, ilamh, dt, odt)
    !! computes hail contents and ilamh
    use module_mp_tempo_params, only : r1, r2, nrhg, am_g, cgg, cge, gonv_min, gonv_max, &
         am_g, nrhg, cgg, oge1, ogg1, ogg2, obmg, bm_g, ogg3

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qh1d, rh, nh, qhten
    real(dp), dimension(:), intent(out) :: ilamh
    logical, dimension(:), intent(inout) :: l_qh
    real(dp) :: lamh, ygra1, zans1, n0_exp, lam_exp, n0_h
    integer :: k, nz

    nz = size(qh1d)
    do k = 1, nz
      if (qh1d(k)+qhten(k)*dt > r1) then
        l_qh(k) = .true.
        ! update mass
        rh(k) = (qh1d(k)+qhten(k)*dt)*rho(k)

        !! [Intercept parameter from Jensen el al. (2023)](https://doi.org/10.1175/MWR-D-21-0319.1)
        ygra1 = log10(max(1.e-9_dp, real(rh(k), kind=dp)))
        zans1 = 3._dp + 2._dp/7._dp*(ygra1+8._dp)
        n0_exp = max(gonv_min, min(10._dp**(zans1), gonv_max))
        lam_exp = (n0_exp*am_g(nrhg)*cgg(1,1)/rh(k))**oge1
        lamh = lam_exp * (cgg(3,1)*ogg2*ogg1)**obmg
        ilamh(k) =  1._dp / lamh
        nh(k) = cgg(2,1)*ogg3*rh(k)*lamh**bm_g / am_g(nrhg)
        qh1d(k) = qh1d(k)+qhten(k)*dt
      else
        l_qh(k) = .false.
        rh(k) = r1
        nh(k) = r2
        ilamh(k) = 0._dp
        qhten(k) = -qh1d(k) * odt
        qh1d(k) = 0.0_wp
      endif
    enddo
  end subroutine hail_check_and_update


  subroutine graupel_init(rho, qg1d, ng1d, qb1d)
    !! initializes graupel number and volume if both are zero
    !! and hail-aware = true
    use module_mp_tempo_params, only : r1, meters3_to_liters, &
      idx_bg1, am_g, bm_g, mu_g, ogg3, cgg

    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(in) :: qg1d
    real(wp), dimension(:), intent(inout) :: ng1d, qb1d
    integer :: k, nz, idx
    real(dp) :: lamg
    real(wp) :: mvd_g, rg, ng, rb

    nz = size(rho)
    do k = 1, nz
      if (qg1d(k) > r1) then
        rg = qg1d(k)*rho(k)
        rb = rg*meters3_to_liters/rho_g(idx_bg1)
        idx = max(1, min(nint(10._wp*rg/rb)+1, nrhg))
        mvd_g = 5.e-3_wp
        lamg = (3.0_dp + mu_g + 0.672_dp) / mvd_g
        ng = cgg(2,1)*ogg3*rg*lamg**bm_g / am_g(idx)
        ng1d(k) = ng/rho(k)
        qb1d(k) = rb/rho(k)
      endif
    enddo 
  end subroutine graupel_init


  subroutine thermo_vars(qv, temp, pres, rho, rhof, rhof2, qvs, delqvs, qvsi, &
    satw, sati, ssatw, ssati, diffu, visco, vsc2, ocp, lvap, tcond, lvt2, &
    supersaturated, cf_rh, above_cloud_fraction_rh)
    !! computes thermodynamic variables
    use module_mp_tempo_params, only : t0, rho_not, eps, cp, lvap0, orv

    real(wp), dimension(:), intent(in) :: qv, temp, pres, rho, cf_rh
    real(wp), dimension(:), intent(out) :: rhof, rhof2, qvs, &
      delqvs, qvsi, satw, sati, ssatw, ssati, diffu, visco, vsc2, &
      ocp, lvap, tcond, lvt2
    logical, intent(inout) :: supersaturated, above_cloud_fraction_rh
    integer :: k, nz
    real(wp) :: tempc, otemp

    nz = size(temp)
    supersaturated = .false.
    do k = 1, nz
      otemp = 1._wp / temp(k)
      tempc = temp(k) - t0
      rhof(k) = sqrt(rho_not/rho(k))
      rhof2(k) = sqrt(rhof(k))
      qvs(k) = calc_rslf(pres(k), temp(k))
      ! vapor density deficit relative to water saturation at 0 C \([kg\, m^{-3}]\), used with
      ! lvap0*diffu in the heat balance of a melting (or wet-growing) surface at 0 C
      delqvs(k) = rho(k) * max(0._wp, calc_rslf(pres(k), t0)-qv(k))
      if (tempc <= 0._wp) then
        qvsi(k) = calc_rsif(pres(k), temp(k))
      else
        qvsi(k) = qvs(k)
      endif
      satw(k) = qv(k)/qvs(k)
      sati(k) = qv(k)/qvsi(k)
      ssatw(k) = satw(k) - 1._wp
      ssati(k) = sati(k) - 1._wp
      if (abs(ssatw(k)) < eps) ssatw(k) = 0._wp
      if (abs(ssati(k)) < eps) ssati(k) = 0._wp
      if (ssati(k) > 0._wp) supersaturated = .true.
      if (satw(k) > cf_rh(k)) above_cloud_fraction_rh = .true.
      diffu(k) = 2.11e-5_wp*(temp(k)/t0)**1.94_wp * (101325._wp/pres(k))
      if (tempc >= 0._wp) then
        visco(k) = (1.718_wp+0.0049_wp*tempc)*1.0e-5_wp
      else
        visco(k) = (1.718_wp+0.0049_wp*tempc-1.2e-5_wp*tempc*tempc)*1.0e-5_wp
      endif
      ocp(k) = 1._wp/(cp*(1._wp+0.887_wp*qv(k)))
      vsc2(k) = sqrt(rho(k)/visco(k))
      lvap(k) = lvap0 + (2106.0_wp - 4218.0_wp)*tempc
      tcond(k) = (5.69_wp + 0.0168_wp*tempc)*1.0e-5_wp * 418.936_wp
      lvt2(k) = lvap(k)*lvap(k)*ocp(k)*orv*otemp*otemp
    enddo
  end subroutine thermo_vars


  subroutine check_over_depletion(rho, temp, qvsi, qv, l_qc, rc, l_qi, ri, &
    l_qr, rr, l_qs, rs, l_qg, rg, l_qh, rh, idx, tend, odt)
    !! check to ensure that loss terms don't over-deplete a category and
    !! adjusts tendencies if needed
    !!
    !! when a mass rate is scaled, the number (and graupel volume) rates computed from it
    !! are scaled by the same ratio, so the size of what is transferred is unchanged
    use module_mp_tempo_params, only : eps, rho_i, t0, meters3_to_liters

    real(wp), intent(in) :: odt
    type(ty_tend), intent(inout) :: tend
    logical, dimension(:), intent(in) :: l_qc, l_qi, l_qr, l_qs, l_qg, l_qh
    real(wp), dimension(:), intent(in) :: rho, temp, qvsi, qv, rc, ri, rr, rs, rg, rh
    integer, dimension(:), intent(in) :: idx !! graupel density index
    real(wp) :: sump, rate_max, ratio
    real(dp) :: rate_before
    integer :: k, nz

    nz = size(qv)
    do k = 1, nz
      ! losses to vapor include, deposition nucleation; ice, snow, and graupel
      ! depositional growth; Koop nucleation
      sump = tend%pri_inu(k) + tend%pri_ide(k) + tend%prs_ide(k) + &
        tend%prs_sde(k) + tend%prg_gde(k) + tend%pri_iha(k) + tend%prh_hde(k)
      rate_max = (qv(k)-qvsi(k))*rho(k)*odt*0.999_wp
      if ((sump > eps .and. sump > rate_max) .or. &
        (sump < -eps .and. sump < rate_max)) then
        ! a net exchange in the opposite direction to the available vapor is stopped, not reversed
        ratio = max(0._wp, rate_max/sump)
        tend%pri_inu(k) = tend%pri_inu(k) * ratio
        tend%pri_ide(k) = tend%pri_ide(k) * ratio
        tend%pni_ide(k) = tend%pni_ide(k) * ratio ! scales with pri_ide
        tend%prs_ide(k) = tend%prs_ide(k) * ratio
        tend%prs_sde(k) = tend%prs_sde(k) * ratio
        tend%prg_gde(k) = tend%prg_gde(k) * ratio
        tend%pri_iha(k) = tend%pri_iha(k) * ratio
        tend%prh_hde(k) = tend%prh_hde(k) * ratio
        tend%pni_inu(k) = tend%pni_inu(k) * ratio ! scales with pri_inu
        tend%pni_iha(k) = tend%pni_iha(k) * ratio ! scales with pri_iha
        tend%png_gde(k) = tend%png_gde(k) * ratio ! scales with prg_gde
      endif

      ! losses to cloud water include conversion to rain;
      ! freezing; collection by rain, snow, and graupel.
      sump = -tend%prr_wau(k) - tend%pri_wfz(k) - tend%prr_rcw(k) - &
        tend%prs_scw(k) - tend%prg_scw(k) - tend%prg_gcw(k) - tend%prh_hcw(k)
      rate_max = -rc(k)*odt
      if (l_qc(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend%prr_wau(k) = tend%prr_wau(k) * ratio
          tend%pri_wfz(k) = tend%pri_wfz(k) * ratio
          tend%prr_rcw(k) = tend%prr_rcw(k) * ratio
          tend%prs_scw(k) = tend%prs_scw(k) * ratio
          tend%prg_scw(k) = tend%prg_scw(k) * ratio
          tend%prg_gcw(k) = tend%prg_gcw(k) * ratio
          tend%pbg_scw(k) = tend%pbg_scw(k) * ratio
          tend%pbg_gcw(k) = tend%pbg_gcw(k) * ratio
          tend%prh_hcw(k) = tend%prh_hcw(k) * ratio
          ! number rates scale with their mass rates
          tend%pnc_wau(k) = tend%pnc_wau(k) * ratio
          tend%pnr_wau(k) = tend%pnr_wau(k) * ratio
          tend%pnc_rcw(k) = tend%pnc_rcw(k) * ratio
          tend%pni_wfz(k) = tend%pni_wfz(k) * ratio
          tend%pnc_scw(k) = tend%pnc_scw(k) * ratio
          tend%png_scw(k) = tend%png_scw(k) * ratio
          tend%pnc_gcw(k) = tend%pnc_gcw(k) * ratio
          tend%pnc_hcw(k) = tend%pnc_hcw(k) * ratio
          ! rime splintering is proportional to graupel riming (prg_gcw)
          tend%prs_ihm(k) = tend%prs_ihm(k) * ratio
          tend%prg_ihm(k) = tend%prg_ihm(k) * ratio
        endif
      endif 

      ! losses to cloud ice include sublimation; conversion to snow;
      ! collection by snow and rain
      sump = tend%pri_ide(k) - tend%prs_iau(k) - tend%prs_sci(k) - tend%pri_rci(k)
      rate_max = -ri(k)*odt
      if (l_qi(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend%pri_ide(k) = tend%pri_ide(k) * ratio
          tend%prs_iau(k) = tend%prs_iau(k) * ratio
          tend%prs_sci(k) = tend%prs_sci(k) * ratio
          tend%pri_rci(k) = tend%pri_rci(k) * ratio
          tend%pni_ide(k) = tend%pni_ide(k) * ratio ! scales with pri_ide
          tend%pni_iau(k) = tend%pni_iau(k) * ratio
          tend%pni_sci(k) = tend%pni_sci(k) * ratio
          tend%pni_rci(k) = tend%pni_rci(k) * ratio
        endif
      endif 

      ! losses to rain include freezing; collection by ice, snow, and graupel
      ! resulting in freezing
      sump = -tend%prg_rfz(k) - tend%pri_rfz(k) - tend%prr_rci(k) + &
        tend%prr_rcs(k) + tend%prr_rcg(k) + tend%prr_rch(k)
      rate_max = -rr(k)*odt
      if (l_qr(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend%prg_rfz(k) = tend%prg_rfz(k) * ratio
          tend%pbg_rfz(k) = tend%pbg_rfz(k) * ratio ! scales with prg_rfz
          tend%pri_rfz(k) = tend%pri_rfz(k) * ratio
          tend%prr_rci(k) = tend%prr_rci(k) * ratio
          tend%prr_rcs(k) = tend%prr_rcs(k) * ratio
          tend%prr_rcg(k) = tend%prr_rcg(k) * ratio
          tend%prr_rch(k) = tend%prr_rch(k) * ratio
          tend%pnr_rfz(k) = tend%pnr_rfz(k) * ratio
          tend%pni_rfz(k) = tend%pni_rfz(k) * ratio
          tend%png_rfz(k) = tend%png_rfz(k) * ratio
          tend%pnr_rci(k) = tend%pnr_rci(k) * ratio
          tend%png_rci(k) = tend%png_rci(k) * ratio
          tend%pnr_rcs(k) = tend%pnr_rcs(k) * ratio
          tend%png_rcs(k) = tend%png_rcs(k) * ratio
          tend%pnr_rcg(k) = tend%pnr_rcg(k) * ratio
          tend%pnr_rch(k) = tend%pnr_rch(k) * ratio
        endif
      endif

      ! Limit snow and graupel sources if rain was limited in the previous step
      if (temp(k) < t0) then
        if (tend%prs_rcs(k) > -tend%prr_rcs(k)) tend%prs_rcs(k) = -tend%prr_rcs(k)
        if (tend%prg_rcg(k) > -tend%prr_rcg(k)) tend%prg_rcg(k) = -tend%prr_rcg(k)
      endif

      ! losses to snow include sublimation; melting; collection by rain; 
      ! rime splintering
      sump = tend%prs_sde(k) - tend%prs_ihm(k) - tend%prr_sml(k) + &
        tend%prs_rcs(k)
      rate_max = -rs(k)*odt
      if (l_qs(k)) then 
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend%prs_sde(k) = tend%prs_sde(k) * ratio
          tend%prs_ihm(k) = tend%prs_ihm(k) * ratio
          tend%prr_sml(k) = tend%prr_sml(k) * ratio
          tend%prs_rcs(k) = tend%prs_rcs(k) * ratio
          tend%pnr_sml(k) = tend%pnr_sml(k) * ratio ! scales with prr_sml
        endif
      endif

      ! losses to graupel include sublimation; melting; rime splintering; 
      ! collection by rain
      sump = tend%prg_gde(k) - tend%prg_ihm(k) - tend%prr_gml(k) + tend%prg_rcg(k)
      rate_max = -rg(k)*odt
      if (l_qg(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend%prg_gde(k) = tend%prg_gde(k) * ratio
          tend%prg_ihm(k) = tend%prg_ihm(k) * ratio
          tend%prr_gml(k) = tend%prr_gml(k) * ratio
          tend%prg_rcg(k) = tend%prg_rcg(k) * ratio
          tend%pnr_gml(k) = tend%pnr_gml(k) * ratio ! scales with prr_gml (also the graupel number lost)
          tend%pbg_gml(k) = tend%pbg_gml(k) * ratio ! scales with prr_gml
          tend%png_gde(k) = tend%png_gde(k) * ratio ! scales with prg_gde
          tend%png_rcg(k) = tend%png_rcg(k) * ratio ! scales with prg_rcg (graupel loss above freezing)
        endif
      endif

      ! losses to hail include sublimation; melting
      sump = tend%prh_hde(k) - tend%prr_hml(k)
      rate_max = -rh(k)*odt
      if (l_qh(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend%prr_hml(k) = tend%prr_hml(k) * ratio
          tend%prh_hde(k) = tend%prh_hde(k) * ratio
          tend%pnr_hml(k) = tend%pnr_hml(k) * ratio ! scales with prr_hml
        endif
      endif

      ! updates after adjustments
      ! reset sum of rime splintering
      rate_before = tend%pri_ihm(k)
      tend%pri_ihm(k) = tend%prs_ihm(k) + tend%prg_ihm(k)
      ! splinter number follows splinter mass
      if (rate_before > 0._dp) tend%pni_ihm(k) = tend%pni_ihm(k) * (tend%pri_ihm(k) / rate_before)

      ! reset total rain-graupel collection amount if reduced
      rate_before = tend%prr_rcg(k)
      ratio = min(abs(tend%prr_rcg(k)), abs(tend%prg_rcg(k)))
      tend%prr_rcg(k) = ratio * sign(1.0_dp, tend%prr_rcg(k))
      tend%prg_rcg(k) = -tend%prr_rcg(k)
      if (abs(rate_before) > 0._dp) then
        tend%pnr_rcg(k) = tend%pnr_rcg(k) * (tend%prr_rcg(k) / rate_before)
        ! above freezing, graupel number lost follows graupel mass lost
        tend%png_rcg(k) = tend%png_rcg(k) * (tend%prr_rcg(k) / rate_before)
      endif
      ! graupel volume is recomputed from the final prg_rcg
      ! volume change: below freezing graupel gains frozen drops at the maximum graupel density;
      ! above freezing graupel loses mass at its own density
      if (temp(k) < t0) then
        tend%pbg_rcg(k) = meters3_to_liters*tend%prg_rcg(k)/rho_g(nrhg)
      else
        tend%pbg_rcg(k) = meters3_to_liters*tend%prg_rcg(k)/rho_g(idx(k))
      endif

      tend%prg_rci(k) = tend%pri_rci(k) + tend%prr_rci(k)
      tend%pbg_rci(k) = meters3_to_liters * tend%prg_rci(k) / rho_g(nrhg)

      ! reset total rain-snow collection amount if reduced
      if (temp(k) >= t0) then
        ratio = min(abs(tend%prr_rcs(k)), abs(tend%prs_rcs(k)))
        tend%prr_rcs(k) = ratio * sign(1.0_dp, tend%prr_rcs(k))
        tend%prs_rcs(k) = -tend%prr_rcs(k)
      else
        tend%prg_rcs(k) = -(tend%prr_rcs(k) + tend%prs_rcs(k))
        tend%pbg_rcs(k) = meters3_to_liters * tend%prg_rcs(k) / rho_g(nrhg)
      endif

      ! update to rain-hail (pnr_rch was scaled with prr_rch in the rain block)
      ratio = min(abs(tend%prr_rch(k)), abs(tend%prh_rch(k)))
      tend%prr_rch(k) = ratio * sign(1.0_dp, tend%prr_rch(k))
      tend%prh_rch(k) = ratio * sign(1.0_dp, tend%prh_rch(k))
    enddo
  end subroutine check_over_depletion


  subroutine sum_tendencies(rho, temp, idx, lvap, ocp, tend, tten, qvten, qcten, &
    ncten, qiten, niten, qsten, qrten, nrten, qgten, ngten, qbten, qhten)
    !! sums tendencies for each hydrometeor category and temperature and moisture
    use module_mp_tempo_params, only : lsub, rho_g, t0, lfus, meters3_to_liters

    type(ty_tend), intent(in) :: tend
    real(wp), dimension(:), intent(in) :: rho, temp, lvap, ocp
    integer, dimension(:), intent(in) :: idx
    real(wp), dimension(:), intent(inout) :: qvten, qcten, ncten, qiten, niten, &
      qsten, qrten, nrten, qgten, ngten, qbten, tten, qhten
    real(wp) :: orho, lfus2,  massg_sources, volg_sources, dens_weight, final_weight, &
      frozen_terms, riming_terms, dens_pm, rho_scw, rho_gcw, rho_src
    real(wp), parameter :: p_mean = 5._wp   ! power-mean exponent for density weighting
    integer :: k, nz

    nz = size(temp)
    do k = 1, nz
      orho = 1./rho(k)
      lfus2 = lsub - lvap(k)

      qvten(k) = qvten(k) + (-tend%pri_inu(k) - tend%pri_iha(k) - tend%pri_ide(k) - &
        tend%prs_ide(k) - tend%prs_sde(k) - tend%prg_gde(k) - tend%prh_hde(k)) * orho

      qcten(k) = qcten(k) + (-tend%prr_wau(k) - tend%pri_wfz(k) - tend%prr_rcw(k) - &
        tend%prs_scw(k) - tend%prg_scw(k) - tend%prg_gcw(k) - tend%prh_hcw(k)) * orho

      ncten(k) = ncten(k) + (-tend%pnc_wau(k) - tend%pnc_rcw(k) - tend%pni_wfz(k) - &
        tend%pnc_scw(k) - tend%pnc_gcw(k) - tend%pnc_hcw(k)) * orho

      qiten(k) = qiten(k) + (tend%pri_inu(k) + tend%pri_iha(k) + tend%pri_ihm(k) + &
        tend%pri_wfz(k) + tend%pri_rfz(k) + tend%pri_ide(k) - tend%prs_iau(k) - &
        tend%prs_sci(k) - tend%pri_rci(k)) * orho

      niten(k) = niten(k) + (tend%pni_inu(k) + tend%pni_iha(k) + tend%pni_ihm(k) + &
        tend%pni_wfz(k) + tend%pni_rfz(k) + tend%pni_ide(k) - tend%pni_iau(k) - &
        tend%pni_sci(k) - tend%pni_rci(k)) * orho

      qrten(k) = qrten(k) + (tend%prr_wau(k) + tend%prr_rcw(k) + tend%prr_sml(k) + &
        tend%prr_gml(k) + tend%prr_rcs(k) + tend%prr_rcg(k) + tend%prr_rch(k) - tend%prg_rfz(k) - &
        tend%pri_rfz(k) - tend%prr_rci(k) + tend%prr_hml(k)) * orho

      nrten(k) = nrten(k) + (tend%pnr_wau(k) + tend%pnr_sml(k) + tend%pnr_gml(k) + tend%pnr_hml(k) - &
        (tend%pnr_rfz(k) + tend%pnr_rcr(k) + tend%pnr_rcg(k) + tend%pnr_rch(k) + tend%pnr_rcs(k) + &
        tend%pnr_rci(k) + tend%pni_rfz(k))) * orho

      qsten(k) = qsten(k) + (tend%prs_iau(k) + tend%prs_sde(k) + tend%prs_sci(k) + &
        tend%prs_scw(k) + tend%prs_rcs(k) + tend%prs_ide(k) - tend%prs_ihm(k) - &
        tend%prr_sml(k)) * orho

      qgten(k) = qgten(k) + (tend%prg_scw(k) + tend%prg_rfz(k) + tend%prg_gde(k) + &
        tend%prg_rcg(k) + tend%prg_gcw(k) + tend%prg_rci(k) + tend%prg_rcs(k) - &
        tend%prg_ihm(k) - tend%prr_gml(k)) * orho

      ngten(k) = ngten(k) + (tend%png_scw(k) + tend%png_rfz(k) - tend%png_rcg(k) + &
        tend%png_rci(k) + tend%png_rcs(k) + tend%png_gde(k) - tend%pnr_gml(k)) * orho

      ! use a density weighting for the volume tendency that will
      ! increase density if a large fraction of frozen drops are being added to graupel.
      ! the target density is a mass-weighted power mean of the source densities;
      ! p_mean = 1 recovers the arithmetic mean, larger p weights the dense sources more
      volg_sources = tend%pbg_scw(k) + tend%pbg_gcw(k) + &
        tend%pbg_rfz(k) + tend%pbg_rcg(k) + tend%pbg_rci(k) + tend%pbg_rcs(k)
      final_weight = 1._wp

      if (temp(k) < t0) then
        frozen_terms = tend%prg_rfz(k) + tend%prg_rcg(k) + tend%prg_rci(k) + tend%prg_rcs(k)
        riming_terms = tend%prg_scw(k) + tend%prg_gcw(k)
        massg_sources = frozen_terms + riming_terms

        if (frozen_terms > r1 .and. massg_sources > r1) then
          ! frozen drops are assumed to have the maximum graupel density
          dens_pm = (frozen_terms / massg_sources) * rho_g(nrhg)**p_mean

          if (tend%pbg_scw(k) > eps) then
            rho_scw = meters3_to_liters * tend%prg_scw(k) / tend%pbg_scw(k)
            dens_pm = dens_pm + (tend%prg_scw(k) / massg_sources) * rho_scw**p_mean
          endif
          if (tend%pbg_gcw(k) > eps) then
            rho_gcw = meters3_to_liters * tend%prg_gcw(k) / tend%pbg_gcw(k)
            dens_pm = dens_pm + (tend%prg_gcw(k) / massg_sources) * rho_gcw**p_mean
          endif

          if (dens_pm > r1 .and. volg_sources > r1) then
            dens_weight = dens_pm**(1._wp / p_mean)
            rho_src = meters3_to_liters * massg_sources / volg_sources
            ! the target density can't exceed the maximum graupel density
            dens_weight = min(dens_weight, rho_g(nrhg))
            final_weight = max(0._wp, min(1._wp, rho_src / dens_weight))
          endif
        endif
      endif
      qbten(k) = qbten(k) + (volg_sources * final_weight + tend%pbg_sml(k) - &
        tend%pbg_gml(k) + meters3_to_liters * (tend%prg_gde(k) - tend%prg_ihm(k)) / rho_g(1)) * orho
      
      qhten(k) = qhten(k) + &
        (tend%prh_rch(k) + tend%prh_hcw(k) + tend%prh_hde(k) - tend%prr_hml(k)) * orho

      if (temp(k) < t0) then
        tten(k) = tten(k) + &
          (lsub*ocp(k)*(tend%pri_inu(k) + tend%pri_ide(k) + &
          tend%prs_ide(k) + tend%prs_sde(k) + tend%prg_gde(k) + tend%prh_hde(k) + tend%pri_iha(k)) + &
          lfus2*ocp(k)*(tend%pri_wfz(k) + tend%pri_rfz(k) + tend%prg_rfz(k) + &
          tend%prs_scw(k) + tend%prg_scw(k) + tend%prg_gcw(k) + tend%prh_hcw(k) - tend%prr_rcs(k) + &
          tend%prr_rci(k) - tend%prr_rcg(k) - tend%prr_rch(k)))*orho
      else
        tten(k) = tten(k) + &
          (lfus*ocp(k)*(-tend%prr_sml(k) - tend%prr_gml(k) - tend%prr_hml(k) - &
          tend%prr_rcg(k) - tend%prr_rcs(k)) + &
          lsub*ocp(k)*(tend%prs_sde(k) + tend%prg_gde(k) + tend%prh_hde(k)))*orho
      endif
    enddo
  end subroutine sum_tendencies


  subroutine sedimentation(xr, vt, dz1d, rho, xten, limit, steps, ktop_sedi, qifrac1d, precip, dt)
    !! computes sedimentation fluxes, adds fluxes to tendencies, and updates hydrometeor
    !! mass (and number and volume)
    use module_mp_tempo_params, only : low_limit_mass_for_precip, cf_low

    real(wp), intent(in) :: dt
    integer, intent(in) :: steps
    integer, intent(in), optional :: ktop_sedi
    real(wp), dimension(:), intent(inout) :: xr
    real(wp), dimension(:), intent(inout), optional :: xten !! absent: update xr only (cloud fraction)
    real(wp), dimension(:), intent(in) :: dz1d, rho
    real(wp), dimension(:), intent(in) :: vt
    real(wp), dimension(:), intent(in), optional :: qifrac1d
    real(wp), intent(in) :: limit
    real(wp), intent(inout), optional :: precip
    real(wp) :: odz, orho
    real(wp), allocatable, dimension(:) :: sed_r
    integer :: k, nz, ktop

    nz = size(xr)
    allocate(sed_r(nz), source=0._wp)
    ktop = nz-1
    if (present(ktop_sedi)) ktop = ktop_sedi

    do k = nz, 1, -1
      sed_r(k) = vt(k)*xr(k)
      if (present(qifrac1d)) sed_r(k) = vt(k)*xr(k) * qifrac1d(k)
    enddo
    k = nz
    odz = 1._wp/dz1d(k)
    orho = 1._wp/rho(k)
    if (present(xten)) xten(k) = xten(k) - sed_r(k)*odz*(1._wp/real(steps, kind=wp))*orho
    ! with a fraction, xr is in-cloud and the fluxes are grid-mean: the in-cloud change is the
    ! grid-mean change over the fraction (otherwise later substeps remove too much)
    if (present(qifrac1d)) then
      xr(k) = max(limit, xr(k) - sed_r(k)*odz*dt*(1._wp/real(steps, kind=wp)) / max(qifrac1d(k), cf_low))
    else
      xr(k) = max(limit, xr(k) - sed_r(k)*odz*dt*(1._wp/real(steps, kind=wp)))
    endif

    do k = ktop, 1, -1
      odz = 1._wp/dz1d(k)
      orho = 1._wp/rho(k)
      if (present(xten)) xten(k) = xten(k) + (sed_r(k+1)-sed_r(k))*odz*(1._wp/real(steps, kind=wp))*orho
      if (present(qifrac1d)) then
        xr(k) = max(limit, xr(k) + (sed_r(k+1)-sed_r(k))*odz*dt*(1._wp/real(steps, kind=wp)) &
          / max(qifrac1d(k), cf_low))
      else
        xr(k) = max(limit, xr(k) + (sed_r(k+1)-sed_r(k))*odz*dt*(1._wp/real(steps, kind=wp)))
      endif
    enddo

    if (present(precip)) then 
      if (xr(1) > low_limit_mass_for_precip) then
        precip = precip + sed_r(1)*dt*(1._wp/real(steps, kind=wp))
      endif 
    endif 
  end subroutine sedimentation


  subroutine semilagrangian_sedimentation(dz1d, rho, xr, xten, vt, steps, limit, precip, dt, odt)
    !! semi-lagrangian sedimentation scheme from 
    !! [Juang and Hong (2010)](https://doi.org/10.1175/2009MWR3109.1)
    !!
    !! original author: hann-ming henry juang <henry.juang@noaa.gov>
    !! original implemented by: song-you hong

    real(wp), intent(in) :: dt, odt
    integer, intent(in) :: steps
    real(wp), intent(in) :: limit
    real(wp), dimension(:), intent(in) :: dz1d, rho
    real(wp), dimension(:), intent(inout) :: xr, xten
    real(wp), dimension(:), intent(in) :: vt
    real(wp) :: fa1, fa2, con1, decfl, dip, dim, tl, th, tl2, th2, qqd, qqh, qql, zsum, qsum, &
      orho, dql, dqh
    real(wp), dimension(:), allocatable :: zi, wi, za, dza, qa, qmi, qpi, net_flx, precip_flx, rr_save
    real(wp), intent(inout), optional :: precip
    integer :: k, nz, kk, kb, kt, m

    nz = size(dz1d)
    allocate(zi(nz+1), source=0._wp)
    allocate(wi(nz+1), source=0._wp)
    allocate(dza(nz+1), source=0._wp)
    allocate(za(nz+2), source=0._wp)
    allocate(qa(nz+1), source=0._wp)
    allocate(qmi(nz+1), source=0._wp)
    allocate(qpi(nz+1), source=0._wp)
    allocate(net_flx(nz), source=0._wp)
    allocate(precip_flx(nz), source=0._wp)
    allocate(rr_save(nz), source=xr)

    zi(1) = 0._wp ! zi(1) needs to be zero so zero out explicitly
    do k = 1, nz
      zi(k+1) = zi(k) + dz1d(k)
    enddo
    
    ! 3rd order interpolation to get wi
    fa1 = 9._wp/16._wp
    fa2 = 1._wp/16._wp
    wi(1) = vt(1)
    wi(2) = 0.5_wp*(vt(2)+vt(1))
    do k = 3, nz-1
      wi(k) = fa1*(vt(k)+vt(k-1))-fa2*(vt(k+1)+vt(k-2))
    enddo
    wi(nz) = 0.5_wp*(vt(nz)+vt(nz-1))
    wi(nz+1) = vt(nz)

    do k = 2, nz
      if(vt(k) == 0._wp) wi(k) = vt(k-1)
    enddo

    ! diffusivity of wi
    ! con1 should be > 0 and < 1
    con1 = 0.05_wp
    do k = nz, 1, -1
      decfl = (wi(k+1)-wi(k))*dt*(1._wp/real(steps, kind=wp))/dz1d(k)
      if(decfl > con1) then
        wi(k) = wi(k+1) - con1*dz1d(k)*odt*real(steps, kind=wp)
      endif
    enddo

    ! compute arrival point
    do k = 1, nz+1
      za(k) = zi(k) - wi(k)*dt*(1._wp/real(steps, kind=wp))
    enddo
    za(nz+2) = zi(nz+1)
    do k = 1, nz+1
      dza(k) = za(k+1)-za(k)
    enddo

  ! computer deformation at arrival point
    do k = 1, nz
      qa(k) = xr(k)*dz1d(k)/dza(k)
    enddo
    qa(nz+1) = 0._wp

    ! estimate values at arrival cell interface with monotone
    do k = 2, nz
      dip=(qa(k+1)-qa(k))/(dza(k+1)+dza(k))
      dim=(qa(k)-qa(k-1))/(dza(k-1)+dza(k))
      if(dip*dim <= 0._wp) then
        qmi(k)=qa(k)
        qpi(k)=qa(k)
      else
        qpi(k)=qa(k)+0.5_wp*(dip+dim)*dza(k)
        qmi(k)=2._wp*qa(k)-qpi(k)
        if(qpi(k) < 0._wp .or. qmi(k) < 0._wp) then
          qpi(k) = qa(k)
          qmi(k) = qa(k)
        endif
      endif
    enddo
    qpi(1) = qa(1)
    qmi(1) = qa(1)
    qmi(nz+1) = qa(nz+1)
    qpi(nz+1) = qa(nz+1)

    ! interpolation to regular point
    kb = 1
    kt = 1
    intp : do k = 1, nz
      kb = max(kb-1,1)
      kt = max(kt-1,1)
      ! find kb and kt
      if(zi(k) >= za(nz+1)) then
        exit intp
      else
        find_kb : do kk = kb, nz
          if(zi(k) <= za(kk+1)) then
            kb = kk
            exit find_kb
          else
            cycle find_kb
          endif
        enddo find_kb
        find_kt : do kk = kt, nz+2
          if(zi(k+1) <= za(kk)) then
            kt = kk
            exit find_kt
          else  
            cycle find_kt
          endif
        enddo find_kt
        kt = kt - 1
        
        ! compute q with piecewise constant method
        if(kt == kb) then
          tl = (zi(k)-za(kb))/dza(kb)
          th = (zi(k+1)-za(kb))/dza(kb)
          tl2 = tl*tl
          th2 = th*th
          qqd = 0.5_wp*(qpi(kb)-qmi(kb))
          qqh = qqd*th2+qmi(kb)*th
          qql = qqd*tl2+qmi(kb)*tl
          xr(k) = (qqh-qql)/(th-tl)
        elseif(kt > kb) then
          tl = (zi(k)-za(kb))/dza(kb)
          tl2 = tl*tl
          qqd = 0.5_wp*(qpi(kb)-qmi(kb))
          qql = qqd*tl2+qmi(kb)*tl
          dql = qa(kb)-qql
          zsum = (1._wp-tl)*dza(kb)
          qsum = dql*dza(kb)
          if(kt-kb > 1) then
            do m = kb+1, kt-1
              zsum = zsum + dza(m)
              qsum = qsum + qa(m) * dza(m)
            enddo
          endif
          th = (zi(k+1)-za(kt))/dza(kt)
          th2 = th*th
          qqd = 0.5_wp*(qpi(kt)-qmi(kt))
          dqh = qqd*th2+qmi(kt)*th
          zsum = zsum + th*dza(kt)
          qsum = qsum + dqh*dza(kt)
          xr(k) = qsum/zsum
        endif
      endif
      orho = 1._wp / rho(k)
      xr(k) = max(xr(k), limit)
      xten(k) = xten(k) + (xr(k) - rr_save(k)) * &
        orho*odt
    enddo intp

    precip_loop: do k = 1, nz
      if(za(k) < 0._wp .and. za(k+1) <= 0.0_wp) then
        if (present(precip)) precip = precip + qa(k)*dza(k)
        net_flx(k) =  qa(k)*dza(k)
      elseif (za(k) < 0._wp .and. za(k+1) > 0._wp) then
        th = (0._wp-za(k))/dza(k)
        th2 = th*th
        qqd = 0.5_wp*(qpi(k)-qmi(k))
        qqh = qqd*th2+qmi(k)*th
        if (present(precip)) precip = precip + qqh*dza(k)
        net_flx(k) = qqh*dza(k)
        exit precip_loop
      endif
    enddo precip_loop

    ! calculating precipitation fluxes
    do k = nz, 1, -1
      if(k == nz) then
        precip_flx(k) = net_flx(k)
      else
        precip_flx(k) = precip_flx(k+1) + net_flx(k)
      end if
    enddo
  end subroutine semilagrangian_sedimentation


  subroutine rain_fallspeed(rhof, l_qr, rr, ilamr, dz1d, vt, vtn, substeps_sedi, ktop_sedi, dt)
    !! calculates mass and number weighted fall speeds for rain
    !! and optionally the substepping required and the top k-level of sedimentation
    use module_mp_tempo_params, only : crg, av_r, org3, fv_r, cre

    real(wp), intent(in) :: dt
    real(wp), dimension(:), intent(in) :: rhof, dz1d, rr
    real(dp), dimension(:), intent(in) :: ilamr
    logical, dimension(:), intent(in) :: l_qr
    real(wp), dimension(:), intent(inout) :: vt, vtn
    integer, intent(out), optional :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt
    real(dp) :: lamr
    integer :: k, nz

    nz = size(l_qr)
    if (present(ktop_sedi)) ktop_sedi = 1
    if (present(substeps_sedi)) substeps_sedi = 1
    do k = nz, 1, -1
      if (rr(k) > r1) then
        lamr = 1._dp / ilamr(k)
        vt(k) = rhof(k)*av_r*crg(6)*org3 * lamr**cre(3) *((lamr+fv_r)**(-cre(6)))
        vtn(k) = rhof(k)*av_r*crg(7)/crg(12) * lamr**cre(12)*((lamr+fv_r)**(-cre(7)))
      else
        vt(k) = vt(k+1)
        vtn(k) = vtn(k+1)
      endif
      if (max(vt(k), vtn(k)) > 1.e-3_wp) then
        if (present(ktop_sedi)) ktop_sedi = max(ktop_sedi, k)
        dz_by_vt = dz1d(k) / (max(vt(k), vtn(k)))
        if (present(substeps_sedi)) then
          substeps_sedi = max(substeps_sedi, int(dt/dz_by_vt + 1._wp))
        endif 
      endif
    enddo
    if (present(ktop_sedi)) then
      if (ktop_sedi == nz) ktop_sedi = nz-1 
    endif 
  end subroutine rain_fallspeed


  subroutine hail_fallspeed(rhof, rho, visco, l_qh, rh, ilamh, &
      dz1d, vt, substeps_sedi, ktop_sedi, dt)
    !! calculates mass weighted fall speeds for hail
    !! and optionally the substepping required and the top k-level of sedimentation
    use module_mp_tempo_params, only : nrhg, av_g, bv_g, cgg, t0, ogg2, ogg3

    real(wp), intent(in) :: dt
    real(wp), dimension(:), intent(in) :: rhof, rho, visco, dz1d, rh
    real(dp), dimension(:), intent(in) :: ilamh
    logical, dimension(:), intent(in) :: l_qh
    real(wp), dimension(:), intent(inout) :: vt
    integer, intent(out), optional :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt, vth
    integer :: k, nz

    nz = size(l_qh)
    if (present(ktop_sedi)) ktop_sedi = 1
    if (present(substeps_sedi)) substeps_sedi = 1
    do k = nz, 1, -1
      if (rh(k) > r1) then
        vth = rhof(k)*av_g(nrhg)*cgg(6,nrhg)*ogg3 * ilamh(k)**bv_g(nrhg)
        vt(k) = vth
      else
        vt(k) = vt(k+1)
      endif

      if (vt(k) > 1.e-3_wp) then
        if (present(ktop_sedi)) ktop_sedi = max(ktop_sedi, k)
        dz_by_vt = dz1d(k) / vt(k)
        if (present(substeps_sedi)) then
          substeps_sedi = max(substeps_sedi, int(dt/dz_by_vt + 1._wp))
        endif
      endif
    enddo
    if (present(ktop_sedi)) then
      if (ktop_sedi == nz) ktop_sedi = nz-1
    endif
  end subroutine hail_fallspeed


  subroutine graupel_fallspeed(rhof, rho, visco, l_qg, rg, rb, qb1d, idx, ilamg, &
      dz1d, vt, vtn, substeps_sedi, ktop_sedi, dt)
    !! calculates mass and number weighted fall speeds for graupel
    !! and optionally the substepping required and the top k-level of sedimentation
    use module_mp_tempo_params, only : nrhg, rho_g, av_g_old, bv_g_old, &
      cgg, t0, mu_g, ogg2, ogg3, a_coeff, b_coeff, meters3_to_liters, earth_gravity, rho_not

    real(wp), intent(in) :: dt    
    real(wp), dimension(:), intent(in) :: rhof, rho, visco, dz1d, rg, rb
    real(wp), dimension(:), intent(in), optional :: qb1d
    real(dp), dimension(:), intent(in) :: ilamg
    logical, dimension(:), intent(in) :: l_qg
    integer, dimension(:), intent(in) :: idx
    real(wp), dimension(:), intent(inout) :: vt, vtn
    integer, intent(out), optional :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt, dens_g, afall, bfall
    integer :: k, nz

    nz = size(l_qg)
    if (present(ktop_sedi)) ktop_sedi = 1
    if (present(substeps_sedi)) substeps_sedi = 1
    do k = nz, 1, -1
      if (rg(k) > r1) then
        if (present(qb1d)) then
          dens_g = max(rho_g(1), min(meters3_to_liters*rg(k)/rb(k), rho_g(nrhg)))
          ! afall = a_coeff*((4._wp*dens_g*earth_gravity)/(3._wp*rho(k)))**b_coeff
          ! afall = afall * visco(k)**(1._wp-2._wp*b_coeff)
          afall = (4._wp*dens_g*earth_gravity/(3._wp*0.504843467198652_wp*rho_not))**b_coeff
          bfall = 3._wp*b_coeff - 1._wp
        else
          afall = av_g_old
          bfall = bv_g_old
        endif
        vt(k) = rhof(k)*afall*cgg(6,idx(k))*ogg3 * ilamg(k)**bfall
        ! idea: if (temp(k) > t0) vt(k) = max(vt(k), vtrr(k))

        if (mu_g == 0) then
          vtn(k) = rhof(k)*afall*cgg(7,idx(k))/cgg(12,idx(k)) * ilamg(k)**bfall
        else
          vtn(k) = rhof(k)*afall*cgg(8,idx(k))*ogg2 * ilamg(k)**bfall
        endif
      else
        vt(k) = vt(k+1)
        vtn(k) = vtn(k+1)
      endif
      if (vt(k) > 1.e-3_wp) then
        if (present(ktop_sedi)) ktop_sedi = max(ktop_sedi, k)
        dz_by_vt = dz1d(k) / vt(k)
        if (present(substeps_sedi)) then
          substeps_sedi = max(substeps_sedi, int(dt/dz_by_vt + 1._wp))
        endif 
      endif
    enddo
    if (present(ktop_sedi)) then
      if (ktop_sedi == nz) ktop_sedi = nz-1 
    endif 
  end subroutine graupel_fallspeed


  subroutine snow_fallspeed(rhof, l_qs, rs, prr_sml, smob, smoc, &
      rr, vtrr, dz1d, vt, vtboost, substeps_sedi, ktop_sedi, dt)
    !! calcules mass weighted fall speeds for snow
    !! and optionally the substepping required and the top k-level of sedimentation
    use module_mp_tempo_params, only : lam0, lam1, fv_s, kap0, kap1, mu_s, &
      cse, csg, av_s

    real(wp), intent(in) :: dt
    real(wp), dimension(:), intent(in) :: rhof, dz1d, rs, rr, vtboost
    real(wp), dimension(:), intent(in) :: vtrr
    logical, dimension(:), intent(in) :: l_qs
    real(wp), dimension(:), intent(inout) :: vt
    real(dp), dimension(:), intent(in) :: smob, smoc, prr_sml
    integer, intent(out), optional :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt, vts, sr
    real(dp) :: xds, mrat, ils1, ils2, t1_vts, t2_vts, t3_vts, t4_vts
    integer :: k, nz

    nz = size(l_qs)
    if (present(ktop_sedi)) ktop_sedi = 1
    if (present(substeps_sedi)) substeps_sedi = 1
    do k = nz, 1, -1
      if (rs(k) > r1) then
        xds = smoc(k) / smob(k)
        mrat = 1._dp/xds
        ils1 = 1._dp/(mrat*lam0 + fv_s)
        ils2 = 1._dp/(mrat*lam1 + fv_s)
        t1_vts = kap0*csg(4)*ils1**cse(4)
        t2_vts = kap1*mrat**mu_s*csg(10)*ils2**cse(10)
        ils1 = 1._dp/(mrat*lam0)
        ils2 = 1._dp/(mrat*lam1)
        t3_vts = kap0*csg(1)*ils1**cse(1)
        t4_vts = kap1*mrat**mu_s*csg(7)*ils2**cse(7)
        vts = rhof(k)*av_s * (t1_vts+t2_vts)/(t3_vts+t4_vts)

        if (prr_sml(k) > 0._dp) then
          sr = rs(k)/(rs(k)+rr(k))
          vt(k) = vts*sr + (1._wp-sr)*vtrr(k)
        else
          vt(k) = vts*vtboost(k)
        endif
      else
        vt(k) = vt(k+1)
      endif
      if (vt(k) > 1.e-3_wp) then
        if (present(ktop_sedi)) ktop_sedi = max(ktop_sedi, k)
        dz_by_vt = dz1d(k) / vt(k)
        if (present(substeps_sedi)) then
          substeps_sedi = max(substeps_sedi, int(dt/dz_by_vt + 1._wp))
        endif 
      endif
    enddo
    if (present(ktop_sedi)) then
      if (ktop_sedi == nz) ktop_sedi = nz-1
    endif 
  end subroutine snow_fallspeed


  subroutine ice_fallspeed(rhof, l_qi, ri, ilami, dz1d, vt, vtn, qia1d, &
    substeps_sedi, ktop_sedi, dt)
    !! calculates mass and number weighted fall speeds for ice
    !! and the substepping required and the top k-level of sedimentation
    use module_mp_tempo_params, only : av_i, cig, oig2, bv_i

    real(wp), intent(in) :: dt    
    real(wp), dimension(:), intent(in) :: rhof, dz1d, ri, qia1d
    real(dp), dimension(:), intent(in) :: ilami
    logical, dimension(:), intent(in) :: l_qi
    real(wp), dimension(:), intent(inout) :: vt, vtn
    integer, intent(out) :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt
    integer :: k, nz

    nz = size(l_qi)
    ktop_sedi = 1
    substeps_sedi = 1
    do k = nz, 1, -1
      if (ri(k)*qia1d(k) > r1) then
        vt(k) = rhof(k)*av_i*cig(3)*oig2 * ilami(k)**bv_i
        vtn(k) = rhof(k)*av_i*cig(6)/cig(7) * ilami(k)**bv_i
      else
        vt(k) = vt(k+1)
        vtn(k) = vtn(k+1)
      endif
      if (vt(k) > 1.e-3_wp) then
        ktop_sedi = max(ktop_sedi, k)
        dz_by_vt = dz1d(k) / vt(k)
        substeps_sedi = max(substeps_sedi, int(dt/dz_by_vt + 1._wp))
      endif
    enddo
    if (ktop_sedi == nz) ktop_sedi = nz-1 
  end subroutine ice_fallspeed


  subroutine cloud_fallspeed(rhof, w1d, l_qc, rc, nc, ilamc, dz1d, vt, vtn, &
    ktop_sedi)
    !! calculates mass and number weighted fall speeds for cloud
    !! and the top k-level of sedimentation
    use module_mp_tempo_params, only : av_c, ccg, ocg1, ocg2, bv_c, r2

    real(wp), dimension(:), intent(in) :: rhof, w1d, dz1d, rc, nc
    real(dp), dimension(:), intent(in) :: ilamc
    logical, dimension(:), intent(in) :: l_qc
    real(wp), dimension(:), intent(inout) :: vt, vtn
    integer, intent(out) :: ktop_sedi
    real(wp) :: hgt
    integer :: k, nz, nu_c

    nz = size(l_qc)
    ktop_sedi = 1

    ! clouds/fog settle below 500 m agl
    hgt = 0._wp
    hgt_loop : do k = 1, nz-1
      if (rc(k) > r2) ktop_sedi = k
      hgt = hgt + dz1d(k)
      if (hgt > 500._wp) exit hgt_loop
    enddo hgt_loop

    do k = ktop_sedi, 1, -1
      if (rc(k) > r1 .and. w1d(k) < 0.1_wp) then
        nu_c = get_nuc(nc(k))
        vt(k) = rhof(k)*av_c*ccg(5,nu_c)*ocg2(nu_c) * ilamc(k)**bv_c
        vtn(k) = rhof(k)*av_c*ccg(4,nu_c)*ocg1(nu_c) * ilamc(k)**bv_c
      endif 
    enddo
  end subroutine cloud_fallspeed


  subroutine cloud_condensation(rho, temp, w1d, ssatw, lvap, tcond, diffu, lvt2, &
    nwfa1d, nwfa, ncsave, qv, qvs, l_qc, rc, nc, tend, dt, odt)
    !! cloud condensation and evaporation
    use module_mp_tempo_params, only : eps, r1, t0, orv, pi, rho_w, nbc, &
      tnc_wev, nt_c_min, nt_c_l

    real(wp), intent(in) :: dt, odt
    type(ty_tend), intent(inout) :: tend
    real(wp), dimension(:), intent(in) :: rho, temp, w1d, ssatw, lvap, tcond, diffu, lvt2, &
      nwfa, qv, qvs, rc, nc
    real(wp), dimension(:), intent(in), optional :: nwfa1d, ncsave
    logical, dimension(:), intent(in) :: l_qc
    real(wp) :: clap, fcd, dfcd, xrc, xnc, orho, tempc, otemp, &
      rvs, rvs_p, rvs_pp, gamsc, alphsc, xsat, t1_evap
    real(dp) :: dc_star
    integer :: k, nz, n, idx_d, idx_n, idx_c

    nz = size(qv)
    do k = 1, nz
      if (abs(ssatw(k)) < eps) cycle ! RH = 100%
      if (.not. l_qc(k) .and. ssatw(k) <= 0._wp) cycle ! clear and subsaturated

      orho = 1._wp/rho(k)
      clap = (qv(k)-qvs(k))/(1._wp + lvt2(k)*qvs(k))
      do n = 1, 3
        fcd = qvs(k)*exp(lvt2(k)*clap) - qv(k) + clap
        dfcd = qvs(k)*lvt2(k)*exp(lvt2(k)*clap) + 1._wp
        clap = clap - fcd/dfcd
      enddo
      xrc = rc(k) + clap*rho(k)
      xnc = 0._wp

      if (xrc > r1) then
        ! mass tendency
        tend%prw_vcd(k) = clap*odt

        if (clap > eps) then ! condensation
          if (present(nwfa1d)) then
            xnc = max(nt_c_min, activate_cloud_number(temp(k), w1d(k), nwfa(k)))
          elseif (present(ncsave)) then
            xnc = ncsave(k)
          else
            xnc = nt_c_l
          endif
          tend%pnc_wcd(k) = 0.5_wp*(xnc-nc(k) + abs(xnc-nc(k)))*odt*orho
        elseif (l_qc(k) .and. ssatw(k) < -1.e-6_wp .and. clap < -eps) then ! evaporation
          tempc = temp(k) - t0
          otemp = 1._wp/temp(k)
          rvs = rho(k)*qvs(k)
          rvs_p = rvs*otemp*(lvap(k)*otemp*orv - 1._wp)
          rvs_pp = rvs * (otemp*(lvap(k)*otemp*orv - 1._wp) * &
            otemp*(lvap(k)*otemp*orv - 1._wp) + &
            (-2._wp*lvap(k)*otemp*otemp*otemp*orv) + otemp*otemp)
          gamsc = lvap(k)*diffu(k)/tcond(k) * rvs_p
          alphsc = 0.5_wp*(gamsc/(1._wp+gamsc))*(gamsc/(1._wp+gamsc)) * &
            rvs_pp/rvs_p * rvs/rvs_p
          alphsc = max(1.e-9_wp, alphsc)
          xsat = ssatw(k)
          if (abs(xsat) < 1.e-9_wp) xsat = 0._wp
          t1_evap = 2._wp*pi*(1.0_wp - alphsc*xsat + 2._wp*alphsc*alphsc*xsat*xsat - &
            5._wp*alphsc*alphsc*alphsc*xsat*xsat*xsat) / (1._wp+gamsc)

          dc_star = sqrt(-2._dp*dt * t1_evap/(2._dp*pi) * &
            4._dp*diffu(k)*ssatw(k)*rvs/rho_w)
          idx_d = max(1, min(int(1.e6_wp*dc_star), nbc))
          call get_cloud_table_index(rc(k), nc(k), idx_c, idx_n)

          tend%prw_vcd(k) = max(real(-rc(k)*0.99_wp*orho*odt, kind=dp), &
            tend%prw_vcd(k))
          tend%pnc_wcd(k) = max(real(-nc(k)*0.99_wp*orho*odt, kind=dp), &
            -tnc_wev(idx_d, idx_c, idx_n)*orho*odt)
        endif 
      else
        tend%prw_vcd(k) = -rc(k)*orho*odt
        tend%pnc_wcd(k) = -nc(k)*orho*odt
      endif 
    enddo 
  end subroutine cloud_condensation


  subroutine rain_evaporation(rho, temp, ssatw, lvap, tcond, diffu, &
    vsc2, rhof2, qv, qvs, l_qr, rr, nr, ilamr, tend, odt)
    !! rain evaporation that includes reduction in the evaporation rate
    !! in the presence of melting graupel
    use module_mp_tempo_params, only : eps, r1, t0, orv, pi, rho_w, &
      org2, cre, t1_qr_ev, t2_qr_ev, fv_r

    real(wp), intent(in) :: odt
    type(ty_tend), intent(inout) :: tend
    real(wp), dimension(:), intent(in) :: rho, temp, ssatw, lvap, tcond, diffu, vsc2, rhof2, &
      qv, qvs, rr, nr
    logical, dimension(:), intent(in) :: l_qr
    real(dp), dimension(:), intent(in) :: ilamr
    real(wp) :: orho, tempc, otemp, &
      rvs, rvs_p, rvs_pp, gamsc, alphsc, xsat, t1_evap, rate_max, eva_factor
    real(dp) :: lamr, n0_r
    integer :: k, nz

    nz = size(qv)
    do k = 1, nz
      if(l_qr(k)) then
        if ((ssatw(k) < -eps) .and. tend%prw_vcd(k) <= 0._dp) then
          orho = 1._wp/rho(k)
          tempc = temp(k) - t0
          otemp = 1._wp/temp(k)
          rvs = rho(k)*qvs(k)
          rvs_p = rvs*otemp*(lvap(k)*otemp*orv - 1._wp)
          rvs_pp = rvs * (otemp*(lvap(k)*otemp*orv - 1._wp) * &
            otemp*(lvap(k)*otemp*orv - 1._wp) + &
            (-2._wp*lvap(k)*otemp*otemp*otemp*orv) + otemp*otemp)
          gamsc = lvap(k)*diffu(k)/tcond(k) * rvs_p
          alphsc = 0.5_wp*(gamsc/(1._wp+gamsc))*(gamsc/(1._wp+gamsc)) * &
            rvs_pp/rvs_p * rvs/rvs_p
          alphsc = max(1.e-9_wp, alphsc)
          xsat = min(-1.e-9_wp, ssatw(k))
          t1_evap = 2._wp*pi*(1.0_wp - alphsc*xsat + 2._wp*alphsc*alphsc*xsat*xsat - &
            5._wp*alphsc*alphsc*alphsc*xsat*xsat*xsat) / (1._wp+gamsc)

          !> @note
          !> rain evaporation rapidly eliminates near zero values when low humidity (<95%)
          !> @endnotes
          if (qv(k)/qvs(k) < 0.95_wp .and. rr(k)*orho <= 1.e-8_wp) then
            tend%prv_rev(k) = rr(k)*orho*odt
          else
            lamr = 1._dp/ilamr(k)
            n0_r = nr(k)*org2*lamr**cre(2)
            tend%prv_rev(k) = t1_evap*diffu(k)*(-ssatw(k))*n0_r*rvs * &
              (t1_qr_ev*ilamr(k)**cre(10) + t2_qr_ev*vsc2(k)*rhof2(k)* &
              ((lamr+0.5*fv_r)**(-cre(11))))
            rate_max = min((rr(k)*orho*odt), &
              (qvs(k)-qv(k))*odt)
            tend%prv_rev(k) = min(real(rate_max, kind=dp), tend%prv_rev(k)*orho)
            if (tend%prr_gml(k) > 0._dp) then
              eva_factor = min(1._wp, 0.01_wp+(0.99_wp-0.01_wp)*(tempc/20._wp))
              tend%prv_rev(k) = tend%prv_rev(k)*eva_factor
            endif
          endif
          tend%pnr_rev(k) = min(real(nr(k)*0.99*orho*odt, kind=dp),  &
              tend%prv_rev(k) * nr(k)/rr(k))
         endif  
        endif 
    enddo 
  end subroutine rain_evaporation


  subroutine ice_cloud_fraction(dz1d, temp, cf_rhi, l_qi, rho, qv, qvsi, qi1d, l_qs, qs1d, ssati, ssatw, qifrac1d, &
      qcfrac1d, l_qc, qiten_bl1d, qiten, w1d, ocp, ascent_scale, ni1d, ni, ilami, diffu, t1_dep, tend, dt, odt)
    use module_mp_tempo_params, only : rv, eps, lsub, demott_nuc_ssati, demott_nuc_tempc, ascent_min_qfz, c_cube, oig1, cig, ascent_w_max, ascent_new_ice_frac, &
      max_ni

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: dz1d, temp, rho, qv, qvsi, ssati, ssatw, qi1d, qs1d, qifrac1d, &
      qcfrac1d, w1d, ocp, qiten_bl1d, qiten, cf_rhi, ascent_scale, ni1d, ni, diffu, t1_dep
    real(dp), dimension(:), intent(in) :: ilami
    logical, dimension(:), intent(in) :: l_qi, l_qs, l_qc
    type(ty_tend), intent(inout) :: tend
    real(wp) :: ice_only
    real(wp) :: orho, omega, dqsdti, al, bs, sd, qi_mean, qtot_mean, ls_cond, &
      term1, term2, gterm, qifrac_, qi_, ssati_total, w_tmp, dep_rate, frac_rate, dep_max, rhi_dep, &
      inv_tau, dep_old
    integer :: k, nz

    nz = size(rho)
    do k = 1, nz
      if (qi1d(k) <= r1) then

          
        if (tend%pri_rfz(k)*dt > r1) then
          tend%pra_ini(k) = 1._dp*odt
        elseif (tend%pri_wfz(k)*dt > r1 .and. qcfrac1d(k) > cf_low) then
          tend%pra_ini(k) = max(qcfrac1d(k), cf_low)*odt
        else
          ! new ice from vapor forms by nucleation, so it covers the part of the grid box where the
          ! local RHi exceeds the nucleation threshold RH_nuc = 1 + demott_nuc_ssati. With a top-hat
          ! PDF of half-width w = 1 - cf_rhi (as used for liquid initiation in liquid_cloud_fraction),
          ! C = (RHi + w - RH_nuc)/(2w), limited to [cf_low, 1]. At or above the original
          ! nucleation thresholds (grid-mean RHi >= RH_nuc, or water saturation below
          ! demott_nuc_tempc) the whole grid box nucleates (as in ice_nucleation): C = 1
          if (qiten(k)*dt > r1) then
            if (ssati(k) >= demott_nuc_ssati .or. (ssatw(k) > eps .and. temp(k)-t0 < demott_nuc_tempc) &
              .or. cf_rhi(k) >= 1._wp) then
              tend%pra_ini(k) = 1._wp*odt
            else
              tend%pra_ini(k) = max(cf_low, min( &
                (ssati(k) + 1._wp + (1._wp-cf_rhi(k)) - (1._wp + demott_nuc_ssati)) / (2._wp*(1._wp-cf_rhi(k))), &
                1._wp))*odt
            endif
          endif
       endif
    endif

    ! large-scale growth of existing ice (or of new ice in ascent), with an assumed minimum ascent
    if ((qi1d(k) + qs1d(k) > 1.e-9 .and. dz1d(k) > 100.) .or. (w1d(k) > 0.001 .and. qi1d(k) <= r1)) then       
       ! large-scale ice growth also below the homogeneous freezing temperature (cirrus)
       if (temp(k) < 268.15) then
          orho = 1._wp / rho(k)
          omega = 0._wp
          
          if (dz1d(k) <= 500.) then
             w_tmp = max(0.2 - 0.19 * (10**(-0.0056969*(dz1d(k)-100.))), 0.01)             
          else
             w_tmp = 0.2
          endif
          ! the profile above is for an assumed ascent of 0.2 m/s; scale it to ascent_w_max
          if (ascent_w_max /= 0.2_wp) then
             w_tmp = w_tmp * ascent_w_max/0.2_wp
          endif
          ! weaker in stable layers, and none for a trace of ice (in-cloud ice + snow below
          ! ascent_min_qfz), which it would otherwise turn into a full cloud
          w_tmp = w_tmp * ascent_scale(k)
          if ((qi1d(k)+qs1d(k))/max(qifrac1d(k), cf_low) < ascent_min_qfz) w_tmp = 0._wp
          w_tmp = max(w1d(k), w_tmp)
          
          omega = -9.8_wp * w_tmp * rho(k)
          
 
          dqsdti = lsub * qvsi(k) / (rv*temp(k)**2)
          al = 1._wp / (1._wp + dqsdti*lsub*ocp(k))
          bs = al * (1._wp-cf_rhi(k)) * qvsi(k)
          sd = al*(qvsi(k)-qv(k))
          qtot_mean = qv(k) + qi1d(k)
          qi_mean = al*(qtot_mean-qvsi(k))
          ls_cond = -al * dqsdti * (omega*orho*ocp(k))
          ssati_total = (qv(k)) / qvsi(k)          

          ! deposition stops just above the RHi where ice in cloud may sublimate
          ! (cf_rhi + rhi_subl_margin, in ice_processes), so the two never act in the same step
          rhi_dep = cf_rhi(k) + rhi_ascent_margin
          ! the ice fraction keeps growing while the forcing acts, also above ice saturation
          ! (the gterm uses |sd|, the distance from ice saturation)
          if (ssati_total > rhi_dep) then
             qi_ = qi1d(k)
             ! (the saturation deficit test is relative to saturation, so the assumed ascent
             ! stops at the same RHi at all temperatures)
             if ((abs(sd) > 1.e-2_wp*qvsi(k)) .and. qi_ > r1) then
                qifrac_ = qifrac1d(k)
                term1 = ((1._wp-qifrac_)**2*qifrac_**2/qi_) + (qifrac_**2*(1._wp-qifrac_)**2/abs(sd))
                term2 = (1._wp-qifrac_)**2 + qifrac_**2
                gterm = 0.5_wp*term1/term2
                
                ! large-scale forcing. Minimum overlap of liquid and ice: they overlap only by
                ! max(0, Cl + Ci - 1), and in the overlap the ascent's vapor goes to the liquid
                ! (liquid_cloud_fraction), whose phase relaxation is much faster, so only the
                ! ice outside the liquid grows here. Phased in with level thickness (dz_ramp):
                ! none at 100 m and thinner, where all of the ice grows
                ice_only = 1._wp
                if (l_qc(k) .and. qifrac_ > 0._wp) ice_only = 1._wp - dz_ramp(dz1d(k)) * &
                  (1._wp - max(0._wp, qifrac_ - max(0._wp, qcfrac1d(k) + qifrac_ - 1._wp)) / qifrac_)
                dep_rate = max(ice_only*qifrac_*ls_cond, 0._wp)
                frac_rate = max(ice_only*gterm*ls_cond, 0._wp)
                ! the gate above requires qv > rhi_dep*qvsi; within the step, deposition may
                ! only bring vapor down to that threshold (otherwise, at long time steps, it can
                ! remove more vapor than exists and the qv floor in the final update creates water).
                ! The latent heat of the deposit raises qvsi, so the limit solves
                ! qv - dq = rhi_dep*(qvsi + dqsdti*lsub/cp*dq)
                dep_max = max(0._wp, (qv(k) - rhi_dep*qvsi(k))*odt - real(tend%prw_ini(k), kind=wp)) / &
                  (1._wp + rhi_dep*dqsdti*lsub*ocp(k))
                if (dep_rate > dep_max) then
                  frac_rate = frac_rate * dep_max/dep_rate
                  dep_rate = dep_max
                endif
                ! the existing crystals can only take up vapor at their diffusional growth rate:
                ! the excess relaxes with the phase relaxation time 1/inv_tau of the in-cloud
                ! crystals (the cloud ice deposition rate per unit supersaturation in
                ! ice_processes) times the ice fraction. The rest of the deposit forms new crystals
                ! (pni_ias) with the mass of a newly nucleated crystal (xm0i), standing in for
                ! nucleation in the unresolved ascent, so the assumed ascent adds ice as small
                ! crystals instead of growing a few crystals to large sizes. Only the share
                ! ascent_new_ice_frac of the excess forms new crystals; the rest grows the existing ones
                inv_tau = qifrac_*c_cube*t1_dep(k)*diffu(k)*oig1*cig(5)*ni(k)*real(ilami(k), kind=wp)
                dep_old = dep_max*(1._wp - exp(-inv_tau*dt))
                if (dep_rate > dep_old) then
                  tend%pni_ias(k) = min(ascent_new_ice_frac*(dep_rate - dep_old)/(2._wp*xm0i), &
                    max(0._wp, max_ni*qifrac_/rho(k) - ni1d(k))*odt)
                endif
                tend%pra_ini(k) = tend%pra_ini(k) + frac_rate
                ! above ice saturation (ssati >= 0) the assumed ascent only expands the ice
                ! fraction: deposition onto the ice is done in ice_processes (grid supersaturation),
                ! so it is not added here, and no new crystals form (pni_ias)
                if (ssati(k) < 0._wp) then
                  tend%prw_ini(k) = tend%prw_ini(k) + dep_rate
                else
                  tend%pni_ias(k) = 0._dp
                endif

             endif
          endif

       endif
    endif
    enddo 
  end subroutine ice_cloud_fraction


  subroutine mixed_phase_crh(cf_on, l_mixed, cf_rh_base, qvs, qvsi, cf_rh)
    !! mixed-phase cap on the liquid critical RH: where there is liquid and ice (l_mixed), no
    !! higher than ice saturation at the current temperature, qvsi/qvs (1 at 0 C and warmer).
    !! cf_rh0 (the vapor limit of the liquid assumed ascent and the PBL-scheme source and
    !! top-up) is not capped: those do not draw the vapor down toward ice saturation
    logical, intent(in) :: cf_on
    logical, dimension(:), intent(in) :: l_mixed
    real(wp), dimension(:), intent(in) :: cf_rh_base, qvs, qvsi
    real(wp), dimension(:), intent(inout) :: cf_rh
    if (.not. cf_on) return
    where (l_mixed) cf_rh = min(cf_rh_base, qvsi/qvs)
  end subroutine mixed_phase_crh


  pure function dz_ramp(dz) result(f)
    !! weight for level thickness: 0 at dz = 100 m and below, rising smoothly to 1 (0.73 at
    !! 200 m, 0.93 at 300 m, 0.995 at 500 m). It is the shape of the assumed-ascent profile of
    !! ice_cloud_fraction, made continuous at 100 m
    real(wp), intent(in) :: dz
    real(wp) :: f
    f = max(0._wp, 1._wp - 10._wp**(-0.0056969_wp*(dz - 100._wp)))
  end function dz_ramp


  pure function w_act_subgrid(w1d, dz, ascent_scale, cf) result(w_act)
    !! updraft speed for droplet activation in subgrid (partial) liquid cloud: the ascent (the
    !! resolved w or the assumed ascent, whichever is larger) is concentrated in the cloudy part
    !! of the grid box, so the in-cloud updraft is the ascent divided by the liquid fraction cf.
    !! At least 0.1 m/s (as for activation in subgrid cloud before)
    use module_mp_tempo_params, only : cf_low, ascent_w_max
    real(wp), intent(in) :: w1d, dz, ascent_scale, cf
    real(wp) :: w_act
    w_act = max(0.1_wp, max(w1d, ascent_w_max*dz_ramp(dz)*ascent_scale) / max(cf, cf_low))
  end function w_act_subgrid


  subroutine init_cloud_fraction(cf_on, qc1d, l_pbl_cld, qca1d, qia1d, qcfrac1d, qifrac1d)
    !! local liquid (qca1d) and ice (qia1d) cloud fractions at the start of the step
    !!
    !! cloud fraction off: both are 1 everywhere and stay 1, so in-cloud amounts equal
    !! grid-mean amounts
    !! cloud fraction on: they start from the model's fractions (qcfrac1d, qifrac1d). When
    !! those are all zero (first step, or a restart without them), they are set to 1 and
    !! cloud_fraction_check works out the fraction from the cloud water or ice later, except
    !! where the PBL cloud is added (l_pbl_new: the PBL scheme reports partial cloud and the grid
    !! box has no cloud water): the subgrid PBL cloud source sets the fraction
    !! there, starting from clear
    logical, intent(in) :: cf_on
    real(wp), dimension(:), intent(in) :: qc1d
    logical, dimension(:), intent(in) :: l_pbl_cld
    real(wp), dimension(:), intent(out) :: qca1d, qia1d
    real(wp), dimension(:), intent(inout), optional :: qcfrac1d, qifrac1d

    qca1d = 1._wp
    qia1d = 1._wp
    if (.not. cf_on) return

    if (present(qcfrac1d) .and. present(qifrac1d)) then
      if (sum(qcfrac1d) < eps) then
        qcfrac1d = 1._wp
        where (l_pbl_cld .and. qc1d <= r1) qcfrac1d = 0._wp
      endif
      if (sum(qifrac1d) < eps) qifrac1d = 1._wp
    endif
    if (present(qcfrac1d)) qca1d = qcfrac1d
    if (present(qifrac1d)) qia1d = qifrac1d
  end subroutine init_cloud_fraction


  subroutine set_critical_rh(dz1d, temp, pres, qv, w1d, l_pbl_cld, cf_rh, cf_rhi, cf_rh0, hpbl1d, land1d)
    !! critical relative humidities for the liquid (cf_rh) and ice (cf_rhi) cloud fractions
    !!
    !! liquid, by level (hgt is the height of the top of the level above the surface):
    !!   over ocean:                              cloud_fraction_rh_pbl_water
    !!   inside the boundary layer (hgt < hpbl), over land: cloud_fraction_rh_pbl_water,
    !!     lowered toward cloud_fraction_rh in resolved ascent (upslope flow over terrain,
    !!     low-level convergence) by w/ascent_w_max (none at rest, all at ascent_w_max and faster)
    !!   above it, over land:                     cloud_fraction_rh
    !!     (no raise for stability or cold: the assumed ascent is scaled by stability
    !!     (ascent_scale), ice competes for the vapor through deposition with minimum overlap,
    !!     and where the stability shuts it off (isothermal layers, inversions, the stratosphere)
    !!     cf_rh is 1, closing the PC2 window; no PC2 initiation there or below the homogeneous
    !!     freezing temperature hgfrz)
    !!   where the PBL scheme has cloud:          at most cloud_fraction_rh, and at most just
    !!     below (by 0.01) the RH at the start of the time step, so that the PBL cloud sits
    !!     inside the PC2 window (erosion thins it, longwave cooling grows it) instead of grid-mean
    !!     evaporation removing it at once and the PBL scheme adding it again on alternate steps
    !! the critical RHs are set once per time step (from the state at its start) and are not
    !! changed during it, so every process in the step sees the same values
    !! without hpbl1d, every level counts as above the boundary layer; without land1d, the
    !! column is land (as in get_constant_cloud_number)
    !!
    !! ice: cloud_fraction_rhi at all levels
    !! both are 1 where the stability shuts off the assumed ascent (set in the caller)
    real(wp), dimension(:), intent(in) :: dz1d, temp, pres, qv, w1d
    logical, dimension(:), intent(in) :: l_pbl_cld
    real(wp), dimension(:), intent(out) :: cf_rh, cf_rhi
    real(wp), dimension(:), intent(out) :: cf_rh0 !! cf_rh without the lowering to the RH at the start of the step
    real(wp), dimension(:), intent(in), optional :: hpbl1d
    integer, intent(in), optional :: land1d
    real(wp) :: hgt, hgt_pbl
    logical :: is_ocean
    integer :: k, nz

    hgt_pbl = 0._wp
    if (present(hpbl1d)) hgt_pbl = hpbl1d(1)
    is_ocean = .false.
    if (present(land1d)) is_ocean = (land1d /= 1)

    nz = size(dz1d)
    hgt = 0.
    do k = 1, nz
      hgt = hgt + dz1d(k)

      cf_rhi(k) = cloud_fraction_rhi

      if (is_ocean) then
        cf_rh(k) = cloud_fraction_rh_pbl_water
      elseif (hgt < hgt_pbl) then
        ! boundary layer over land: lowered toward cloud_fraction_rh in resolved ascent (upslope
        ! flow over terrain, low-level convergence), by w/ascent_w_max (none at rest or in
        ! descent, all of it at ascent_w_max and faster)
        cf_rh(k) = cloud_fraction_rh_pbl_water - max(0._wp, min(1._wp, w1d(k)/ascent_w_max)) &
          * (cloud_fraction_rh_pbl_water - cloud_fraction_rh)
      else
        cf_rh(k) = cloud_fraction_rh
      endif
    enddo

    do k = 1, nz
      ! cf_rh0: the critical RH without the lowering to just below the RH at the start of the step
      ! (at most cloud_fraction_rh under PBL-scheme cloud). It limits the vapor the liquid assumed
      ! ascent may take, so that it does not dry the air below it (cf_rh itself can fall to the RH
      ! of very dry air, or below zero). The PBL-scheme cloud source and top-up use cf_rh instead
      ! (floored at zero), so that PBL-scheme cloud in air drier than cloud_fraction_rh is added
      cf_rh0(k) = cf_rh(k)
      if (l_pbl_cld(k)) cf_rh0(k) = min(cf_rh(k), cloud_fraction_rh)
      if (l_pbl_cld(k)) cf_rh(k) = min(cf_rh(k), cloud_fraction_rh, qv(k)/calc_rslf(pres(k), temp(k)) - 0.01_wp)
    enddo
  end subroutine set_critical_rh


  subroutine liquid_cloud_fraction(cf_rh, temp, pres, dz1d, l_qc, l_qr, rho, qv, qvs, qc1d, nc1d, qcfrac1d, &
      w1d, lvap, ocp, ssatw, thten_swrad1d, thten_lwrad1d, qvten_bl1d, qcten_bl1d, &
      thten_bl1d, nwfa, qc_bl1d, qcfrac_bl1d, ascent_scale, cf_rh0, qvsi, qifrac1d, inv_tau_i, tend, dt, odt)
    use module_mp_tempo_params, only : rv, eps, nt_c_min, cf_low, ascent_w_max, ascent_min_qfz, hgfrz, t0

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: cf_rh
    real(wp), dimension(:), intent(in) :: temp, pres, rho, qv, qvs, qc1d, qcfrac1d, &
      w1d, lvap, ocp, ssatw, nwfa, thten_swrad1d, thten_lwrad1d, qvten_bl1d, qcten_bl1d, &
      thten_bl1d, dz1d, qc_bl1d, qcfrac_bl1d, ascent_scale, cf_rh0
    real(wp), dimension(:), intent(in) :: qvsi !! saturation mixing ratio over ice
    real(wp), dimension(:), intent(in) :: qifrac1d !! ice cloud fraction
    real(wp), dimension(:), intent(in) :: inv_tau_i !! inverse phase relaxation time of the in-cloud ice
    real(wp), dimension(:), intent(in), optional :: nc1d
    logical, dimension(:), intent(in) :: l_qc, l_qr
    type(ty_tend), intent(inout) :: tend
    real(wp) :: orho, omega, dqsdt, al, bs, sd, qc_mean, qc_ini, qtot_mean, ls_cond, &
      term1, term2, gterm, theta_to_temp, xnc, qcfrac_, cond_max, w_tmp, uptake
    integer :: k, nz

    nz = size(rho)
    do k = 1, nz
      theta_to_temp = (pres(k)/100000._wp)**0.286_wp
      orho = 1._wp / rho(k)
      omega = -9.8_wp * w1d(k) * rho(k)
      dqsdt = lvap(k) * qvs(k) / (rv*temp(k)**2)
      al = 1._wp / (1._wp + dqsdt*lvap(k)*ocp(k))
      bs = al * (1._wp-cf_rh(k)) * qvs(k)
      sd = al * (qvs(k)-qv(k))
      qtot_mean = qv(k) + qc1d(k)
      qc_mean = al * (qtot_mean-qvs(k))
      ls_cond = -al * dqsdt * (omega*orho*ocp(k))
        
      ! initialization of cloud water and cloud fraction (with or without rain)
      ! tendencies are grid-mean
      if (.not. l_qc(k)) then

         ! no initiation where the stability shuts off the assumed ascent (isothermal layers,
         ! inversions, the stratosphere), or below the homogeneous freezing temperature, where
         ! all liquid freezes
         if (ssatw(k) > (cf_rh(k)-1._wp) .and. ssatw(k) < 0._wp .and. ascent_scale(k) > 0._wp &
           .and. temp(k) > hgfrz) then
            ! from the vapor only: cloud water still present here (l_qc false) is being removed
            ! by this step's tendencies. qc_ini <= bs keeps the new fraction <= 1
            qc_ini = min(al * (qv(k)-qvs(k)), bs)
            tend%pra_sgi(k) = tend%pra_sgi(k) + 0.5_dp/bs*(bs+qc_ini) * odt
            tend%prw_sgi(k) = tend%prw_sgi(k) + tend%pra_sgi(k)*0.5_dp*(bs+qc_ini) ! kg/kg/s

            if ((qc1d(k) + tend%prw_sgi(k)*dt)*rho(k) <= r1) then
              tend%pra_sgi(k) = 0._dp
              tend%prw_sgi(k) = 0._dp
            endif
            if ((qcfrac1d(k) + tend%pra_sgi(k)*dt) < 0.05) then
              tend%pra_sgi(k) = 0._dp
              tend%prw_sgi(k) = 0._dp
            endif
          if (tend%prw_sgi(k)*dt*rho(k) > r1) then
            ! grid-mean droplets: the new area times the activated (in-cloud) number
            ! (activated at the in-cloud updraft of the new fraction)
            xnc = tend%pra_sgi(k)*dt*max(nt_c_min, activate_cloud_number(temp(k), &
              w_act_subgrid(w1d(k), dz1d(k), ascent_scale(k), real(qcfrac1d(k) + tend%pra_sgi(k)*dt, kind=wp)), nwfa(k)))
            if (present(nc1d)) then
              tend%pnc_sgs(k) = 0.5_wp*(xnc/rho(k)-nc1d(k) + abs(xnc/rho(k)-nc1d(k)))*odt
            endif 
          endif 

        endif    

        ! liquid in ice cloud (Korolev and Mazin, 2003): in the ascent (the larger of the resolved
        ! and the assumed ascent, as for the liquid assumed ascent below), cooling produces
        ! condensate at ls_cond, and at water saturation the in-cloud ice takes up vapor at
        ! inv_tau_i*(qvs - qvsi). Where the ascent produces more than the ice can take up,
        ! liquid forms in the ice cloud: the surplus condenses over the share of the ice cloud
        ! it accounts for. The vapor may only be brought down to ice saturation (the latent heat
        ! raises qvs, as in the other vapor limits). PC2 evolves the liquid from the next step
        if (tend%prw_sgi(k) <= 0._dp .and. inv_tau_i(k) > 0._wp .and. qifrac1d(k) > 0._wp .and. &
          temp(k) > hgfrz .and. temp(k) < t0 .and. ssatw(k) < 0._wp .and. ascent_scale(k) > 0._wp) then
          w_tmp = max(w1d(k), ascent_w_max * dz_ramp(dz1d(k)) * ascent_scale(k))
          ls_cond = al*dqsdt*9.8_wp*w_tmp*ocp(k)
          uptake = inv_tau_i(k)*(qvs(k) - qvsi(k))
          if (ls_cond > uptake) then
            tend%prw_sgi(k) = qifrac1d(k)*(ls_cond - uptake)
            tend%pra_sgi(k) = qifrac1d(k)*(1._wp - uptake/ls_cond)*odt
            cond_max = max(0._wp, (qv(k) - qvsi(k))*odt - real(tend%prw_ini(k), kind=wp)) / &
              (1._wp + qvsi(k)/qvs(k)*dqsdt*lvap(k)*ocp(k))
            if (tend%prw_sgi(k) > cond_max) tend%prw_sgi(k) = cond_max
            if ((qc1d(k) + tend%prw_sgi(k)*dt)*rho(k) <= r1 .or. &
              (qcfrac1d(k) + tend%pra_sgi(k)*dt) < 0.05) then
              tend%pra_sgi(k) = 0._dp
              tend%prw_sgi(k) = 0._dp
            endif
            if (tend%prw_sgi(k)*dt*rho(k) > r1) then
              ! grid-mean droplets: the new area times the activated (in-cloud) number
            ! (activated at the in-cloud updraft of the new fraction)
            xnc = tend%pra_sgi(k)*dt*max(nt_c_min, activate_cloud_number(temp(k), &
              w_act_subgrid(w1d(k), dz1d(k), ascent_scale(k), real(qcfrac1d(k) + tend%pra_sgi(k)*dt, kind=wp)), nwfa(k)))
              if (present(nc1d)) then
                tend%pnc_sgs(k) = 0.5_wp*(xnc/rho(k)-nc1d(k) + abs(xnc/rho(k)-nc1d(k)))*odt
              endif
            endif
          endif
        endif
      else 
        if ((abs(sd) > 1.e-6_wp) .and. qc1d(k) > r1) then
          qcfrac_ = qcfrac1d(k)
          term1 = ((1._wp-qcfrac_)**2*qcfrac_**2/qc1d(k)) + (qcfrac_**2*(1._wp-qcfrac_)**2/sd)
          term2 = (1._wp-qcfrac_)**2 + qcfrac_**2
          gterm = 0.5_wp*term1/term2

          ! radiation
          if (ssatw(k) > (cf_rh(k)-1._wp) .and. ssatw(k) < 0._wp) then          
             tend%pra_slw(k) = -gterm*al*dqsdT*thten_lwrad1d(k) * theta_to_temp
             tend%prw_slw(k) = -qcfrac_*al*dqsdT*thten_lwrad1d(k) * theta_to_temp       
          endif
          
          ! large-scale growth of the existing liquid in the assumed ascent (PC2 homogeneous
          ! forcing, Wilson et al. 2008): dqc = C*ls_cond, dC = G*ls_cond, ls_cond = al*(dqs/dT)*g*w/cp.
          ! The ascent is as for the ice (ice_cloud_fraction): a minimum ascent of ascent_w_max times
          ! dz_ramp (none for levels 100 m thick and thinner, phased in above), weaker in stable
          ! layers (ascent_scale),
          ! none for a trace of cloud water (in-cloud below ascent_min_qfz), and the resolved w where
          ! larger (at all thicknesses). All of the liquid area grows: where liquid and ice overlap,
          ! the ascent's vapor goes to the liquid (see ice_cloud_fraction for the ice).
          ! A source only. Condensation may only bring the vapor down to cf_rh0 (cf_rh without the
          ! lowering under PBL-scheme cloud; after this step's deposition in the assumed ascent);
          ! its latent heat raises qvs: qv - dq = cf_rh0*(qvs + dqsdt*lvap/cp*dq)
          if (ssatw(k) > (cf_rh(k)-1._wp) .and. ssatw(k) < 0._wp) then
            w_tmp = ascent_w_max * dz_ramp(dz1d(k)) * ascent_scale(k)
            if (qc1d(k)/max(qcfrac_, cf_low) < ascent_min_qfz) w_tmp = 0._wp
            w_tmp = max(w1d(k), w_tmp)
            ls_cond = al * dqsdt * 9.8_wp * w_tmp * ocp(k)
            tend%prw_las(k) = max(qcfrac_*ls_cond, 0._wp)
            tend%pra_las(k) = max(gterm*ls_cond, 0._wp)
            cond_max = max(0._wp, (qv(k) - cf_rh0(k)*qvs(k))*odt - real(tend%prw_ini(k), kind=wp)) / &
              (1._wp + cf_rh0(k)*dqsdt*lvap(k)*ocp(k))
            if (tend%prw_las(k) > cond_max) then
              tend%pra_las(k) = tend%pra_las(k) * cond_max/tend%prw_las(k)
              tend%prw_las(k) = cond_max
            endif
            tend%pra_las(k) = min(tend%pra_las(k), (1._wp - qcfrac_)*odt)
          endif

          ! droplets where the liquid grows (radiative cooling, PBL-scheme cloud, the assumed
          ! ascent, in which air entering the cloud activates): the liquid fraction after the
          ! growth gets at least the activated in-cloud number (grid mean: fraction times the
          ! number activated at the in-cloud updraft). The new area of the assumed-ascent growth
          ! gets at least the existing in-cloud number
          if (present(nc1d)) then
            if ((max(0._dp, tend%prw_slw(k)) + max(0._dp, tend%prw_sbl(k)) + tend%prw_las(k))*dt > r1) then
              xnc = (qcfrac_ + tend%pra_las(k)*dt)*max(nt_c_min, activate_cloud_number(temp(k), &
                w_act_subgrid(w1d(k), dz1d(k), ascent_scale(k), qcfrac_), nwfa(k)))
              tend%pnc_sgs(k) = max(0._wp, xnc/rho(k) - nc1d(k))*odt
            endif
            tend%pnc_sgs(k) = max(real(tend%pnc_sgs(k), kind=wp), nc1d(k)/max(qcfrac_, cf_low)*tend%pra_las(k))
          endif

          ! erosion (Morcrette 2012)
          if (ssatw(k) > (cf_rh(k)-1._wp) .and. ssatw(k) < 0._wp) then
             ! Morcrette (2012) eq. 10 gives the size of the erosion sink, alpha*K*C(1-C)*(qs-qv) > 0
             ! in subsaturated air (alpha = 1/3, K = 3e-4 s-1); prw_sge is the signed cloud water tendency
             tend%prw_sge(k) = -0.3333_wp * 3.e-4_wp * qcfrac1d(k) * (1._wp - qcfrac1d(k))*(qvs(k)-qv(k))
             tend%pra_sge(k) = min(0._dp, (-gterm * qc_mean) / (qc1d(k) - qcfrac1d(k)*qc_mean) * tend%prw_sge(k))
          endif

          if (present(nc1d)) then
            if (qc1d(k) > r1) then
              tend%pnc_sgs(k) = tend%pnc_sgs(k) + (tend%prw_sge(k) * nc1d(k)/qc1d(k))
              if ((tend%prw_slw(k) + tend%prw_sbl(k)) < 0.) then
                tend%pnc_sgs(k) = tend%pnc_sgs(k) + ((tend%prw_slw(k)+tend%prw_sbl(k)) * nc1d(k)/qc1d(k))
              endif 
            endif 
          endif 

          if (qcfrac_ + tend%pra_sge(k)*dt < 0.05) then
            tend%pra_sge(k) = -qcfrac1d(k)*odt
            tend%prw_sge(k) = -qc1d(k)*odt
            tend%prw_sbl(k) = 0.
            tend%pra_sbl(k) = 0.
            tend%pra_sgi(k) = 0.
            tend%prw_sgi(k) = 0.
            tend%prw_slw(k) = 0.
            tend%pra_slw(k) = 0.
            tend%prw_las(k) = 0.
            tend%pra_las(k) = 0.
            if (present(nc1d)) tend%pnc_sgs(k) = -nc1d(k)*odt
          endif

          if ((qc1d(k) + tend%prw_sge(k)*dt) <= r1) then
            tend%pra_sge(k) = -qcfrac1d(k)*odt
            tend%prw_sge(k) = -qc1d(k)*odt
            tend%prw_sbl(k) = 0.
            tend%pra_sbl(k) = 0.
            tend%pra_sgi(k) = 0.
            tend%prw_sgi(k) = 0.
            tend%prw_slw(k) = 0.
            tend%pra_slw(k) = 0.
            tend%prw_las(k) = 0.
            tend%pra_las(k) = 0.
            if (present(nc1d)) tend%pnc_sgs(k) = -nc1d(k)*odt
         endif

       endif
      endif 
    enddo 
  end subroutine liquid_cloud_fraction


  subroutine freeze_cloud_melt_ice(temp, rho, ocp, lvap, qi1d, ni1d, qiten, niten, &
    qc1d, nc1d, qcten, ncten, tten, ncsave, dt, odt, qcfrac1d, qifrac1d, tend)
    ! freezes all cloud water and melts all cloud ice instantly given the temperature
    use module_mp_tempo_params, only : t0, lfus, lsub, hgfrz, nt_c_l

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: temp, rho, ocp, lvap, qi1d, ni1d, qc1d
    real(wp), dimension(:), intent(inout) :: qiten, niten, qcten, ncten, tten
    real(wp), dimension(:), intent(in) :: qcfrac1d, qifrac1d !! fractions (with pending fall streaks)
    real(wp), dimension(:), intent(in), optional :: nc1d, ncsave
    type(ty_tend), intent(inout) :: tend
    real(wp) :: xri, xrc, lfus2, xnc
    integer :: k, nz

    nz = size(temp)
    do k = 1, nz
      ! instantly melt all cloud ice
      xri = max(0._wp, qi1d(k)+qiten(k)*dt)
      if ((temp(k) > t0) .and. (xri > 0._wp)) then
        qcten(k) = qcten(k) + xri*odt
        ncten(k) = ncten(k) + ni1d(k)*odt
        ! the melted ice keeps its area as liquid: C_l -> max(C_l, C_i) (tendency, applied by the caller)
        tend%pra_iml(k) = max(0._wp, qifrac1d(k) - qcfrac1d(k))*odt
        qiten(k) = qiten(k) - xri*odt
        niten(k) = -ni1d(k)*odt
        tten(k) = tten(k) - lfus*ocp(k)*xri*odt
      endif
      ! instantly freeze all cloud water
      xrc = max(0._wp, qc1d(k)+qcten(k)*dt)
      if ((temp(k) < hgfrz) .and. (xrc > 0._wp)) then
        lfus2 = lsub - lvap(k)
        if (present(nc1d)) then
          xnc = nc1d(k) + ncten(k)*dt
        elseif (present(ncsave)) then
          xnc = ncsave(k)/rho(k) + ncten(k)*dt
        else
          xnc = nt_c_l/rho(k) + ncten(k)*dt
        endif
        qiten(k) = qiten(k) + xrc*odt
        niten(k) = niten(k) + xnc*odt
        ! the frozen liquid keeps its area as ice: C_i -> max(C_l, C_i) (tendency, applied by the caller)
        tend%pra_wfz(k) = max(0._wp, qcfrac1d(k) - qifrac1d(k))*odt
        qcten(k) = qcten(k) - xrc*odt
        ncten(k) = ncten(k) - xnc*odt
        tten(k) = tten(k) + lfus2*ocp(k)*xrc*odt
      endif
    enddo
  end subroutine freeze_cloud_melt_ice


  function koop_nucleation(temp, ssatw, naero, dt) result(nuc)
    !! aqueous solution freezing of water from 
    !! [Koop et al. (2000)](https://doi.org/10.1038/35020537)
    !! newer research suggests that the freezing rate should be lower 
    !! than original paper, so J_rate is reduced by two orders of magnitude
    use module_mp_tempo_params, only : r_uni, ar_volume

    real(wp), intent(in) :: temp, ssatw, naero, dt
    real(wp) :: xni, mu_diff, a_w_i, delta_aw, log_j_rate, j_rate, prob_h
    real(wp) :: nuc

    xni = 0.0_wp

    mu_diff = 210368._wp + (131.438_wp*temp) - &
      (3.32373e6_wp/temp) - (41729.1_wp*log(temp))
    a_w_i = exp(mu_diff/(r_uni*temp))
    delta_aw = ssatw + 1._wp - a_w_i

    log_j_rate = -906.7_wp + (8502._wp*delta_aw) - &
      (26924._wp*delta_aw*delta_aw) + (29180._wp*delta_aw*delta_aw*delta_aw)
    log_j_rate = min(20._wp, log_j_rate)
    j_rate = 10._wp**log_j_rate ! cm-3 s-1
    prob_h = min(1._wp-exp(-j_rate*ar_volume*dt), 1._wp)
    if (prob_h > 0._wp) then
      xni = min(prob_h*naero, 1000.e3_wp)
    endif
    nuc = max(0._wp, xni)
  end function koop_nucleation


  function activate_cloud_number(temp, w1d, nwfa, land) result(activ)
    !! calculations numer of cloud droplets activated
    use module_mp_tempo_params, only : ta_na, ntb_arc, ta_ww, ntb_arw, &
      ta_tk, ntb_art, tnccn_act

    real(wp), intent(in) :: temp, w1d, nwfa
    integer, intent(in), optional :: land
    real(wp) :: n_local, w_local
    real(wp) :: a, b, c, d, t, u, x1, x2, y1, y2, nx, wy, fraction
    real(wp) :: lower_lim_nuc_frac
    integer :: i, j, k, l, m, n
    real(wp) :: activ

    ! index for number of aerosols
    n_local = nwfa * 1.e-6_wp
    if (n_local >= ta_na(ntb_arc)) then
      n_local = ta_na(ntb_arc) - 1.0_wp
    elseif (n_local <= ta_na(1)) then
      n_local = ta_na(1) + 1.0_wp
    endif
    nindex: do n = 2, ntb_arc
      if (n_local >= ta_na(n-1) .and. n_local < ta_na(n)) exit nindex
    enddo nindex
    i = n
    x1 = log(ta_na(i-1))
    x2 = log(ta_na(i))

    ! index for vertical velocity
    w_local = w1d
    if (w_local >= ta_ww(ntb_arw)) then
        w_local = ta_ww(ntb_arw) - 1.0_wp
    elseif (w_local <= ta_ww(1)) then
        w_local = ta_ww(1) + 0.001_wp
    endif
    windex: do n = 2, ntb_arw
      if (w_local >= ta_ww(n-1) .and. w_local < ta_ww(n)) exit windex
    enddo windex
    j = n
    y1 = log(ta_ww(j-1))
    y2 = log(ta_ww(j))

    k = max(1, min(nint((temp - ta_tk(1))*0.1_wp) + 1, ntb_art))

    ! the next two values are indexes of mean aerosol radius and
    ! hygroscopicity and are currently constant 
    !> @todo
    !> separation tiny size sulfates from larger sea salts
    !> @endtodo
    l = 3
    m = 2

    !> @note
    !> there is a lower limit set for activation over water to improve cloud coverage
    !> @endnote
    lower_lim_nuc_frac = 0.
    if (present(land)) then
      if (land == 1) then ! land
        lower_lim_nuc_frac = 0.
      elseif (land == 0) then ! not land (water/ice)
        lower_lim_nuc_frac = 0.15
      else
        lower_lim_nuc_frac = 0.15 ! catch-all for anything else
      endif
    endif
    
    a = tnccn_act(i-1,j-1,k,l,m)
    b = tnccn_act(i,j-1,k,l,m)
    c = tnccn_act(i,j,k,l,m)
    d = tnccn_act(i-1,j,k,l,m)
    nx = log(n_local)
    wy = log(w_local)
    t = (nx-x1)/(x2-x1)
    u = (wy-y1)/(y2-y1)

    fraction = (1.0_wp-t)*(1.0_wp-u)*a + t*(1.0_wp-u)*b + t*u*c + (1.0_wp-t)*u*d
    fraction = max(fraction, lower_lim_nuc_frac)

    activ = nwfa*fraction
  end function activate_cloud_number


  subroutine warm_rain(rhof, l_qc, rc, nc, ilamc, mvd_c, l_qr, rr, nr, mvd_r, tend, qcfrac1d, odt)
    !! computes warm-rain process rates -- condensation/evaporation happen later
    use module_mp_tempo_params, only : d0r, d0c, r1, nbr, t_efrw, &
      t1_qr_qc, mu_r, am_r, ccg, obmr, ocg2, dr, org2, cre, fv_r, &
      autocon_nr_factor, nu_c_ac_max, cf_low

    real(wp), intent(in) :: odt
    real(wp), dimension(:), intent(in) :: rhof, mvd_r, mvd_c, rr, nr, rc, nc, qcfrac1d
    real(dp), dimension(:), intent(in) :: ilamc
    logical, dimension(:), intent(in) :: l_qc, l_qr
    type(ty_tend), intent(inout) :: tend

    real(dp) :: lamr, lamc, n0_r
    real(wp) :: ef_rr, dc_g, dc_b, xdc, zeta1, zeta, taud, tau, ef_rw, nu_ac
    integer :: k, nz, nu_c, idx

    nz = size(l_qc)
    !> @note
    !> rain self-collection is from
    !> [Seifert and Beheng (2001)](https://doi.org/10.1016/S0169-8095(01)00126-0)
    !> and drop break-up follows
    !> [Verlinde and Cotton (1993)](https://doi.org/10.1175/1520-0493(1993)121<2776:FMOONC>2.0.CO;2)
    do k = 1, nz
      if (l_qr(k)) then
        if (mvd_r(k) > d0r) then
          ef_rr = max(-0.1_wp, 1.0_wp - exp(2300.0_wp*(mvd_r(k)-1950.0e-6_wp)))
          tend%pnr_rcr(k) = ef_rr * 2.0_wp*nr(k)*rr(k)
        endif
      endif

      !>
      !> autoconversion follows 
      !> [Berry and Reinhardt (1974)](https://doi.org/10.1175/1520-0469(1974)031<1814:AAOCDG>2.0.CO;2)
      !> with characteristic diameters correctly computed from gamma distribution of cloud droplets
      if (l_qc(k)) then
        if (rc(k)*qcfrac1d(k) > 0.01e-3_wp) then
          nu_c = get_nuc(nc(k))
          lamc = 1._dp / ilamc(k)       
          xdc = max(d0c*1.e6_wp, ((rc(k)/(am_r*nc(k)))**obmr) * 1.e6_wp)
          dc_g = ((ccg(3,nu_c)*ocg2(nu_c))**obmr / lamc) * 1.e6_wp
          ! subgrid (partial) liquid cloud, formed and grown mostly by condensation in slow
          ! ascent, has narrower droplet spectra: for autoconversion only, the shape parameter is
          ! nu_c/C (at most nu_c_ac_max). At the same mean-volume diameter the gamma distribution's
          ! dc_g scales with ((nu+6)(nu+5)(nu+4)/((nu+3)(nu+2)(nu+1)))^(1/3)
          nu_ac = min(nu_c_ac_max, real(nu_c, kind=wp)/max(qcfrac1d(k), cf_low))
          if (nu_ac > real(nu_c, kind=wp)) then
            dc_g = dc_g * ((nu_ac+6._wp)*(nu_ac+5._wp)*(nu_ac+4._wp)/((nu_ac+3._wp)*(nu_ac+2._wp)*(nu_ac+1._wp)) / &
              ((nu_c+6._wp)*(nu_c+5._wp)*(nu_c+4._wp)/((nu_c+3._wp)*(nu_c+2._wp)*(nu_c+1._wp))))**(1._wp/3._wp)
            dc_g = max(dc_g, xdc) ! dc_b below needs dc_g >= xdc
          endif
          dc_b = (xdc*xdc*xdc*dc_g*dc_g*dc_g - xdc*xdc*xdc*xdc*xdc*xdc) &
              **(1._wp/6._wp)
          zeta1 = 0.5_wp*((6.25e-6_wp*xdc*dc_b*dc_b*dc_b - 0.4_wp) &
              + abs(6.25e-6_wp*xdc*dc_b*dc_b*dc_b - 0.4_wp))
          zeta = 0.027_wp*rc(k)*zeta1
          taud = 0.5_wp*((0.5_wp*dc_b - 7.5_wp) + abs(0.5_wp*dc_b - 7.5_wp)) + r1
          tau = 3.72_wp/(rc(k)*taud)
          tend%prr_wau(k) = zeta/tau
          tend%prr_wau(k) = min(real(rc(k)*odt, kind=dp), &
               tend%prr_wau(k))
          ! new rain drops per in-cloud autoconverted mass (as without cloud fraction); the
          ! grid-mean rate is scaled by the liquid fraction below, like the mass
          tend%pnr_wau(k) = tend%prr_wau(k) / (am_r*nu_c*autocon_nr_factor*d0r*d0r*d0r)
          tend%pnc_wau(k) = min(real(nc(k)*odt, kind=dp), &
            tend%prr_wau(k) / (am_r*mvd_c(k)*mvd_c(k)*mvd_c(k)))
          
          tend%prr_wau(k) = tend%prr_wau(k) * qcfrac1d(k)
          tend%pnr_wau(k) = tend%pnr_wau(k) * qcfrac1d(k)
          tend%pnc_wau(k) = tend%pnc_wau(k) * qcfrac1d(k)
        endif
      endif

      !>
      !> rain collecting cloud water - assumes dc << dr and vtc \(\approx 0\)
      !> @endnote
      if (l_qr(k) .and. l_qc(k)) then
        if (mvd_r(k) > d0r .and. mvd_c(k) > d0c) then
          lamr = (3.0_dp + mu_r + 0.672_dp) / mvd_r(k)
          idx = 1 + int(nbr*log(real(mvd_r(k)/dr(1), kind=dp)) / &
            log(real(dr(nbr)/dr(1), kind=dp)))
          idx = min(idx, nbr)
          ef_rw = t_efrw(idx, int(mvd_c(k)*1.e6_wp))
          n0_r = nr(k)*org2*lamr**cre(2)
          tend%prr_rcw(k) = rhof(k)*t1_qr_qc*ef_rw*rc(k)*n0_r * &
            ((lamr+fv_r)**(-cre(9))) * qcfrac1d(k)
          tend%prr_rcw(k) = min(real(rc(k)*odt, kind=dp), tend%prr_rcw(k))
          tend%pnc_rcw(k) = rhof(k)*t1_qr_qc*ef_rw*nc(k)*n0_r * &
            ((lamr+fv_r)**(-cre(9))) * qcfrac1d(k)
          tend%pnc_rcw(k) = min(real(nc(k)*odt, kind=dp), tend%pnc_rcw(k))
        endif
      endif 
    enddo
  end subroutine warm_rain


  subroutine riming(temp, rhof, rhof2, visco, vsc2, tcond, diffu, delqvs, l_qc, rc, nc, ilamc, mvd_c, &
    l_qs, rs, smo0, smob, smoc, smoe, vtboost, l_qg, rg, ng, ilamg, idx, l_qh, rh, nh, ilamh, qcfrac1d, tend, odt)
    !! snow and graupel riming
    use module_mp_tempo_params, only : d0c, d0s, nbs, ds, t_efsw, t1_qs_qc, &
      r_g, bm_g, mu_g, av_g, cgg, ogg3, bv_g, rho_w, t0, d0g, pi, cge, ogg2, &
      rime_threshold, rime_conversion, av_s, bv_s, rho_s, xm0i, eps, fv_s, &
      meters3_to_liters, rho_g, nrhg, t1_qg_me, c_cube, olfus, sc3, lvap0

    real(wp), intent(in) :: odt    
    type(ty_tend), intent(inout) :: tend
    real(wp), dimension(:), intent(in) :: rhof, visco, temp, rc, nc, rs, rg, ng, rh, nh, qcfrac1d
    real(wp), dimension(:), intent(in) :: rhof2, vsc2, tcond, diffu, delqvs
    real(wp), dimension(:), intent(in) :: mvd_c
    real(dp), dimension(:), intent(in) :: smo0, smob, smoc, smoe, ilamg, ilamc, ilamh
    logical, dimension(:), intent(in) :: l_qc, l_qs, l_qg, l_qh
    integer, dimension(:), intent(in) :: idx
    real(wp), dimension(:), intent(out) :: vtboost

    real(dp) :: xds, xdg, n0_g, lamc, xdh, n0_h, prg_wet
    real(wp) :: ef_sw, vtg, stoke_g, const_ri, tempc, rime_dens, ef_gw, ef_hw
    real(wp) :: t1_qg_qc, r_frac, g_frac, vts, tf, snow_dens_frac, t1_qh_qc, t2_qg_me
    integer :: k, nz, idxs, nu_c

    nz = size(l_qc)
    do k = 1, nz
      tempc = temp(k) - t0
      vtboost(k) = 1._wp
      if (l_qc(k) .and. l_qs(k)) then
        nu_c = get_nuc(nc(k))
        lamc = 1._dp / ilamc(k)
        xds = smoc(k) / smob(k)
        if ((mvd_c(k) > d0c) .and. (xds > d0s)) then
          !> @note
          !> snow collecting cloud water - assume dc << ds and vtc \(\approx 0\)
          idxs = 1 + int(nbs*log(real(xds/ds(1), kind=dp)) / log(real(ds(nbs)/ds(1), kind=dp)))
          idxs = min(idxs, nbs)
          ef_sw = t_efsw(idxs, int(mvd_c(k)*1.e6_wp))
          tend%prs_scw(k) = rhof(k)*t1_qs_qc*ef_sw*rc(k)*smoe(k) * qcfrac1d(k)
          tend%prs_scw(k) = min(real(rc(k)*odt, kind=dp), tend%prs_scw(k))
          tend%pnc_scw(k) = rhof(k)*t1_qs_qc*ef_sw*nc(k)*smoe(k) * qcfrac1d(k)
          tend%pnc_scw(k) = min(real(nc(k)*odt, kind=dp), tend%pnc_scw(k))

          !>
          !> at temperatures below melting, if the riming rate is greater than the depositional
          !> growth rate for snow by a factor rime_threshold, convert a portion of rimed snow
          !> to graupel
          if (temp(k) < t0) then
            if (tend%prs_scw(k) > rime_threshold*tend%prs_sde(k) .and. &
              tend%prs_sde(k) > eps) then
              r_frac = min(30.0_dp, tend%prs_scw(k)/tend%prs_sde(k))
              g_frac = min(rime_conversion, 0.15_wp + (r_frac-2._wp)*.028_wp)
              vtboost(k) = min(1.5_wp, 1.1_wp + (r_frac-2.)*.014_wp)
              tend%prg_scw(k) = g_frac*tend%prs_scw(k)
              tend%png_scw(k) = tend%prg_scw(k)*smo0(k)/rs(k)
              vts = av_s*xds**bv_s * exp(-fv_s*xds)
              const_ri = -1._wp*(mvd_c(k)*0.5e6_wp)*vts/min(-0.1_wp,tempc)
              rime_dens = rime_density(const_ri)
              if(rime_dens < 150._wp) then
                g_frac = 0._wp
                tend%prg_scw(k) = 0._dp
                tend%png_scw(k) = 0._dp
              endif
              snow_dens_frac = min(1._wp, max(0._wp, real(rs(k)*odt / &
                (rs(k)*odt + tend%prg_scw(k)), kind=wp)))
              tend%pbg_scw(k) = meters3_to_liters*tend%prg_scw(k) / &
                (rho_s * snow_dens_frac + rime_dens * (1._wp-snow_dens_frac))
              ! tend%pbg_scw(k) = meters3_to_liters*tend%prg_scw(k) / &
              !  (0.5_wp*(rho_s+rime_dens))
              tend%prs_scw(k) = (1._wp - g_frac)*tend%prs_scw(k)
            endif
          endif 
        endif
      endif

      !>
      !> hail collecting cloud water - assume dc << dh and vtc \(\approx 0\)
      if (l_qh(k) .and. l_qc(k)) then
        if (rh(k) >= r_g(1) .and. mvd_c(k) > d0c) then
          xdh = (bm_g + mu_g + 1._wp) * ilamh(k)
          if (xdh > d0g) then
            ef_hw = 0.95_wp
            t1_qh_qc = pi*.25_wp*av_g(nrhg) * cgg(9,nrhg)
            n0_h = nh(k)/ilamh(k)
            ! rc and nc are in-cloud: the liquid fraction makes the rates grid-mean (as for snow and graupel)
            tend%prh_hcw(k) = rhof(k)*t1_qh_qc*ef_hw*rc(k)*n0_h *ilamh(k)**cge(9,nrhg) * qcfrac1d(k)
            tend%pnc_hcw(k) = rhof(k)*t1_qh_qc*ef_hw*nc(k)*n0_h *ilamh(k)**cge(9,nrhg) * qcfrac1d(k)
            tend%pnc_hcw(k) = min(real(nc(k)*odt, kind=dp), tend%pnc_hcw(k))
          endif
        endif
      endif

      if (l_qc(k) .and. l_qg(k)) then
        !>
        !> graupel collecting cloud water - assume dc << dg and vtc \(\approx 0\)
        if (rg(k) >= r_g(1) .and. mvd_c(k) > d0c) then
          xdg = (bm_g + mu_g + 1._wp) * ilamg(k)
          vtg = rhof(k)*av_g(idx(k))*cgg(6,idx(k))*ogg3 * ilamg(k)**bv_g(idx(k))
          stoke_g = mvd_c(k)*mvd_c(k)*vtg*rho_w/(9._wp*visco(k)*xdg)
          !>
          !> rime density from the impact parameter Ri (see rime_density)
          const_ri = -1._wp*(mvd_c(k)*0.5e6_wp)*vtg/min(-0.1_wp, tempc)
          rime_dens = rime_density(const_ri)
          if (xdg > d0g) then
            if (stoke_g >= 0.4_wp .and. stoke_g <= 10._wp) then
              ef_gw = 0.55_wp*log10(2.51_wp*stoke_g)
            elseif (stoke_g < 0.4_wp) then
              ef_gw = 0.0_wp
            elseif (stoke_g > 10._wp) then
              ef_gw = 0.77_wp
            endif
            !>
            !> hail size increases below the melting level so the collection efficiency
            !> is reduced (proxy for shedding of collected cloud water)
            if (temp(k) > t0) ef_gw = ef_gw * min(max(10.0_wp**(-0.33_wp*(temp(k)-t0)), 0.1_wp), 1._wp)
            t1_qg_qc = pi*.25_wp*av_g(idx(k)) * cgg(9,idx(k))
            n0_g = ng(k)*ogg2*(1._wp/ilamg(k))**cge(2,1)
            tend%prg_gcw(k) = rhof(k)*t1_qg_qc*ef_gw*rc(k)* &
              n0_g*ilamg(k)**cge(9,idx(k)) * qcfrac1d(k)
            tend%pnc_gcw(k) = rhof(k)*t1_qg_qc*ef_gw*nc(k)* &
              n0_g*ilamg(k)**cge(9,idx(k)) * qcfrac1d(k)
            tend%pnc_gcw(k) = min(real(nc(k)*odt, kind=dp), tend%pnc_gcw(k))

            !>
            !> wet growth: if graupel collects liquid (cloud water plus rain) faster than
            !> the latent heat of freezing can be removed by conduction and evaporation
            !> from a surface at 0 C (Schumann-Ludlam limit; e.g. Lin et al. 1983, Musil 1970),
            !> the surface is wet and the collected water freezes as dense ice, so set the
            !> rime density to the maximum graupel density (800 \(kg\, m^{-3}\)).
            !> The heat-removal term is the graupel melting rate with the sign reversed,
            !> reduced by the heat needed to warm the collected water to 0 C.
            if (temp(k) < t0 .and. tend%prg_gcw(k) > 0._dp) then
              t2_qg_me = pi*4._wp*c_cube*olfus * 0.28_wp*sc3*sqrt(av_g(idx(k))) * cgg(11,idx(k))
              prg_wet = -(tempc*tcond(k) - lvap0*diffu(k)*delqvs(k)) * n0_g * &
                (t1_qg_me*ilamg(k)**cge(10,1) + t2_qg_me*rhof2(k)*vsc2(k)*ilamg(k)**cge(11,idx(k))) / &
                max(0.1_wp, 1._wp + 4218._wp*olfus*tempc)
              if (tend%prg_gcw(k) + max(0._dp, tend%prg_rcg(k)) > prg_wet) rime_dens = rho_g(nrhg)
            endif
            if (temp(k) < t0) tend%pbg_gcw(k) = meters3_to_liters*tend%prg_gcw(k)/rime_dens

            if (temp(k) < t0) then
              !>
              !> rime splintering is from
              !> [Hallet and Mossop (1974)](https://doi.org/10.1038/249026a0)
              !> @endnote
              if (tend%prg_gcw(k) > eps .and. tempc > -8._wp) then
                tf = 0._wp
                if (tempc >= -5._wp .and. tempc < -3._wp) then
                  tf = 0.5_wp*(-3.0_wp - tempc)
                elseif (tempc > -8._wp .and. tempc < -5._wp) then
                  tf = 0.33333333_wp*(8._wp + tempc)
                endif
                tend%pni_ihm(k) = 3.5e8_wp*tf*tend%prg_gcw(k)
                tend%pri_ihm(k) = xm0i*tend%pni_ihm(k)
                tend%prs_ihm(k) = tend%prs_scw(k)/(tend%prs_scw(k)+tend%prg_gcw(k)) * &
                  tend%pri_ihm(k)
                tend%prg_ihm(k) = tend%prg_gcw(k)/(tend%prs_scw(k)+tend%prg_gcw(k)) * &
                  tend%pri_ihm(k)
              endif
            endif
          endif 
        endif
      endif 
    end do 
  end subroutine riming


  elemental function rime_density(ri) result(rho_rime)
    !! rime density \([kg\, m^{-3}]\) from the impact parameter
    !! \(Ri = -r_d V / T\) (\(r_d\) in \(\mu m\), \(V\) in \(m\, s^{-1}\), \(T\) in C)
    !!
    !! for \(Ri \le 8\) the fit of
    !! [Cober and List (1993)](https://doi.org/10.1175/1520-0469(1993)050<1591:MOTHAM>2.0.CO;2)
    !! is used; it peaks near 640 \(kg\, m^{-3}\) and is not valid beyond its data. For
    !! \(8 < Ri < 12\), density increases linearly from 611 \(kg\, m^{-3}\) to the maximum
    !! graupel density, rho_g(nrhg) = 800 \(kg\, m^{-3}\), as deposits approach wet growth,
    !! and stays at 800 \(kg\, m^{-3}\) for \(Ri \ge 12\). This follows the treatment in the
    !! P3 microphysics code
    !! ([P3-microphysics/P3-microphysics](https://github.com/P3-microphysics/P3-microphysics),
    !! src/microphy_p3.f90, v5.6.4), which instead ramps to 900 \(kg\, m^{-3}\)
    use module_mp_tempo_params, only : rho_g, nrhg

    real(wp), intent(in) :: ri
    real(wp) :: rho_rime, x, rho_quad
    real(wp), parameter :: ri_quad = 8._wp !! upper limit of the Cober and List (1993) fit
    real(wp), parameter :: ri_max = 12._wp !! Ri at which rime density reaches the maximum graupel density

    x = max(0.1_wp, min(ri, ri_quad))
    rho_quad = (0.051_wp + 0.114_wp*x - 0.0055_wp*x*x)*1000._wp
    if (ri <= ri_quad) then
      rho_rime = rho_quad
    else
      x = min(ri, ri_max)
      rho_rime = rho_quad + (rho_g(nrhg) - rho_quad) * (x - ri_quad) / (ri_max - ri_quad)
    endif
  end function rime_density


  subroutine get_snow_table_index(rs, idx_s)
    !! get snow table index from snow mass
    use module_mp_tempo_params, only : ntb_s, nis2

    real(wp), intent(in) :: rs
    integer :: nis, nn, n
    integer, intent(out) :: idx_s

    nis = nint(log10(rs))
    do_loop_rs: do nn = nis-1, nis+1
      n = nn
      if ((rs/10._wp**nn) >= 1._wp .and. (rs/10._wp**nn) < 10._wp) exit do_loop_rs
    enddo do_loop_rs
    idx_s = int(rs/10._wp**n) + 10*(n-nis2) - (n-nis2)
    idx_s = max(1, min(idx_s, ntb_s))
  end subroutine get_snow_table_index


  subroutine get_temperature_table_index(tempk, idx_t)
    !! get temperature table index
    use module_mp_tempo_params, only : t0, ntb_t
    
    real(wp), intent(in) :: tempk
    real(wp) :: tempc
    integer, intent(out) :: idx_t

    tempc = tempk - t0
    idx_t = int((tempc-2.5_wp)/5._wp) - 1
    idx_t = max(1, -idx_t)
    idx_t = min(idx_t, ntb_t)
  end subroutine get_temperature_table_index


  subroutine get_rain_table_index(rr, ilamr, idx_r, idx_r1)
    !! get rain table indices from rain mass and lambda
    use module_mp_tempo_params, only : nir2, nir3, ntb_r, ntb_r1, &
      org2, org1, bm_r, am_r, crg, cre

    real(wp), intent(in) :: rr
    real(dp), intent(in) :: ilamr
    real(dp) :: lamr, lam_exp, n0_exp
    integer :: nir, nn, n
    integer, intent(out) :: idx_r, idx_r1

    nir = nint(log10(rr))
    do_loop_rr: do nn = nir-1, nir+1
      n = nn
      if ((rr/10._wp**nn) >= 1._wp .and. (rr/10._wp**nn) < 10._wp) exit do_loop_rr
    enddo do_loop_rr
    idx_r = int(rr/10._wp**n) + 10*(n-nir2) - (n-nir2)
    idx_r = max(1, min(idx_r, ntb_r))

    lamr = 1./ilamr
    lam_exp = lamr * (crg(3)*org2*org1)**bm_r
    n0_exp = org1*rr/am_r * lam_exp**cre(1)
    nir = nint(log10(real(n0_exp, kind=dp)))
    do_loop_nr: do nn = nir-1, nir+1
      n = nn
      if ((n0_exp/10._wp**nn) >= 1._wp .and. (n0_exp/10._wp**nn) < 10._wp) exit do_loop_nr
    enddo do_loop_nr
    idx_r1 = int(n0_exp/10._wp**n) + 10*(n-nir3) - (n-nir3)
    idx_r1 = max(1, min(idx_r1, ntb_r1))
  end subroutine get_rain_table_index


  subroutine get_graupel_table_index(rg, ilamg, idx, idx_g, idx_g1)
    !! get graupel table indices from graupel mass, lambda, and density index
    use module_mp_tempo_params, only : nig2, ntb_g, ntb_g1, ogg2, ogg1, &
      bm_g, cgg, ogg1, am_g, cge, nig3

    real(wp), intent(in) :: rg
    real(dp), intent(in) :: ilamg
    integer, intent(in) :: idx
    real(dp) :: lamg, lam_exp, n0_exp
    integer :: nig, nn, n
    integer, intent(out) :: idx_g, idx_g1

    nig = nint(log10(rg))
    do_loop_rg: do nn = nig-1, nig+1
      n = nn
      if ( (rg/10._wp**nn) >= 1._wp .and. (rg/10._wp**nn).lt.10._wp) exit do_loop_rg
    enddo do_loop_rg
    idx_g = int(rg/10._wp**n) + 10*(n-nig2) - (n-nig2)
    idx_g = max(1, min(idx_g, ntb_g))

    lamg = 1./ilamg
    lam_exp = lamg * (cgg(3,1)*ogg2*ogg1)**bm_g
    n0_exp = ogg1*rg/am_g(idx) * lam_exp**cge(1,1)
    nig = nint(log10(real(n0_exp, kind=dp)))
    do_loop_ng: do nn = nig-1, nig+1
      n = nn
      if ( (n0_exp/10._wp**nn) >= 1._wp .and. (n0_exp/10._wp**nn) < 10._wp) exit do_loop_ng
    enddo do_loop_ng
    idx_g1 = int(n0_exp/10._wp**n) + 10*(n-nig3) - (n-nig3)
    idx_g1 = max(1, min(idx_g1, ntb_g1))
  end subroutine get_graupel_table_index


  subroutine get_cloud_table_index(rc, nc, idx_c, idx_n)
    !! get cloud table index from mass and number
    use module_mp_tempo_params, only : nbc, ntb_c, r_c, nic2, t_nc, nic1

    real(wp), intent(in) :: rc, nc
    integer, intent(out) :: idx_c, idx_n
    integer :: nic, nn, n

    nic = nint(log10(rc))
    do_loop_rc: do nn = nic-1, nic+1
      n = nn
      if ( (rc/10._wp**nn) >= 1._wp .and. (rc/10._wp**nn) < 10._wp) exit do_loop_rc
    enddo do_loop_rc
    idx_c = int(rc/10._wp**n) + 10*(n-nic2) - (n-nic2)
    idx_c = max(1, min(idx_c, ntb_c))
          
    idx_n = nint(1._wp + real(nbc, kind=wp) * log(real(nc/t_nc(1), kind=dp)) / nic1)
    idx_n = max(1, min(idx_n, nbc))
  end subroutine get_cloud_table_index


  subroutine get_ice_table_index(ri, ni, idx_i, idx_i1)
    !! get ice table index from mass and number
    use module_mp_tempo_params, only : ntb_i, ntb_i1, nii2, nii3

    real(wp), intent(in) :: ri, ni
    integer, intent(out) :: idx_i, idx_i1
    integer :: nii, nn, n

    nii = nint(log10(ri))
    do_loop_ri: do nn = nii-1, nii+1
      n = nn
      if ( (ri/10._wp**nn) >= 1._wp .and. (ri/10._wp**nn) < 10._wp) exit do_loop_ri
    enddo do_loop_ri
    idx_i = int(ri/10._wp**n) + 10*(n-nii2) - (n-nii2)
    idx_i = max(1, min(idx_i, ntb_i))
  
    nii = nint(log10(ni))
    do_loop_ni: do nn = nii-1, nii+1
      n = nn
      if ( (ni/10._wp**nn) >= 1._wp .and. (ni/10._wp**nn) < 10._wp) exit do_loop_ni
    enddo do_loop_ni
    idx_i1 = int(ni/10._wp**n) + 10*(n-nii3) - (n-nii3)
    idx_i1 = max(1, min(idx_i1, ntb_i1))
  end subroutine get_ice_table_index


  subroutine rain_snow_rain_graupel(temp, l_qr, rr, nr, ilamr, l_qs, rs, &
    l_qg, rg, ng, ilamg, idx, l_qh, rh, ilamh, tend, odt)
    !! calculates rain-snow and rain-graupel collection
    use module_mp_tempo_params, only : t0, r_r, r_s, r_g, rho_i, rho_g, meters3_to_liters, &
      tmr_racs2, tcr_sacr2, tmr_racs1, tcr_sacr1, tms_sacr1, tcs_racs1, &
      tnr_sacr1, tnr_sacr2, tnr_racs1, tnr_racs2, &
      tcr_gacr, tmr_racg, tcg_racg, tnr_gacr, tnr_racg, nrhg

    real(wp), intent(in) :: odt    
    type(ty_tend), intent(inout) :: tend
    real(wp), dimension(:), intent(in) :: temp, rr, rs, rg, nr, ng, rh
    real(dp), dimension(:), intent(in) :: ilamr, ilamg, ilamh
    logical, dimension(:), intent(in) :: l_qr, l_qs, l_qg, l_qh
    integer, dimension(:), intent(in) :: idx
    integer :: k, nz, idx_r, idx_r1, idx_s, idx_t, &
      idx_g, idx_g1, idx_h, idx_h1

    nz = size(l_qg)
    do k = 1, nz
      if (l_qr(k) .and. l_qs(k)) then
        if (rr(k) >= r_r(1) .and. rs(k) >= r_s(1)) then
          call get_temperature_table_index(temp(k), idx_t)
          call get_rain_table_index(rr(k), ilamr(k), idx_r, idx_r1)
          call get_snow_table_index(rs(k), idx_s)
          if (temp(k) < t0) then
            tend%prr_rcs(k) = -(tmr_racs2(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr2(idx_s,idx_t,idx_r1,idx_r) &
              + tmr_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr1(idx_s,idx_t,idx_r1,idx_r))
            tend%prs_rcs(k) = tmr_racs2(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr2(idx_s,idx_t,idx_r1,idx_r) &
              - tcs_racs1(idx_s,idx_t,idx_r1,idx_r) &
              - tms_sacr1(idx_s,idx_t,idx_r1,idx_r)
            tend%prg_rcs(k) = tmr_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr1(idx_s,idx_t,idx_r1,idx_r) &
              + tcs_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tms_sacr1(idx_s,idx_t,idx_r1,idx_r)
            tend%prr_rcs(k) = max(real(-rr(k)*odt, kind=dp), tend%prr_rcs(k))
            tend%prs_rcs(k) = max(real(-rs(k)*odt, kind=dp), tend%prs_rcs(k))
            tend%prg_rcs(k) = min(real((rr(k)+rs(k))*odt, kind=dp), &
              tend%prg_rcs(k))
            tend%pnr_rcs(k) = tnr_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tnr_racs2(idx_s,idx_t,idx_r1,idx_r) &
              + tnr_sacr1(idx_s,idx_t,idx_r1,idx_r) &
              + tnr_sacr2(idx_s,idx_t,idx_r1,idx_r)
            tend%pnr_rcs(k) = min(real(nr(k)*odt, kind=dp), tend%pnr_rcs(k))
            tend%png_rcs(k) = tnr_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tnr_sacr1(idx_s,idx_t,idx_r1,idx_r)
            tend%png_rcs(k) = min(real(nr(k)*odt, kind=dp), tend%png_rcs(k))
            tend%pbg_rcs(k) = meters3_to_liters*tend%prg_rcs(k)/rho_g(nrhg)
          else
            tend%prs_rcs(k) = -tcs_racs1(idx_s,idx_t,idx_r1,idx_r) &
              - tms_sacr1(idx_s,idx_t,idx_r1,idx_r) &
              + tmr_racs2(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr2(idx_s,idx_t,idx_r1,idx_r)
            tend%prs_rcs(k) = max(real(-rs(k)*odt, kind=dp), tend%prs_rcs(k))
            tend%prr_rcs(k) = -tend%prs_rcs(k)
          endif
        endif
      endif 

      if (l_qr(k) .and. l_qg(k)) then
        if (rr(k) >= r_r(1) .and. rg(k) >= r_g(1)) then
          call get_temperature_table_index(temp(k), idx_t)        
          call get_rain_table_index(rr(k), ilamr(k), idx_r, idx_r1)
          call get_graupel_table_index(rg(k), ilamg(k), idx(k), idx_g, idx_g1)
          if (temp(k) < t0) then
            tend%prg_rcg(k) = tmr_racg(idx_g1,idx_g,idx(k),idx_r1,idx_r) &
              + tcr_gacr(idx_g1,idx_g,idx(k),idx_r1,idx_r)
            tend%prg_rcg(k) = min(real(rr(k)*odt, kind=dp), tend%prg_rcg(k))
            tend%prr_rcg(k) = -tend%prg_rcg(k)
            tend%pnr_rcg(k) = tnr_racg(idx_g1,idx_g,idx(k),idx_r1,idx_r) &
              + tnr_gacr(idx_g1,idx_g,idx(k),idx_r1,idx_r)
            tend%pnr_rcg(k) = min(real(nr(k)*odt, kind=dp), tend%pnr_rcg(k))
            tend%pbg_rcg(k) = meters3_to_liters*tend%prg_rcg(k)/rho_g(nrhg)
          else
            tend%prr_rcg(k) = tcg_racg(idx_g1,idx_g,idx(k),idx_r1,idx_r)
            tend%prr_rcg(k) = min(real(rg(k)*odt, kind=dp), tend%prr_rcg(k))
            tend%prg_rcg(k) = -tend%prr_rcg(k)
            tend%png_rcg(k) = tnr_racg(idx_g1,idx_g,idx(k),idx_r1,idx_r)
            tend%png_rcg(k) = min(real(ng(k)*odt, kind=dp), tend%png_rcg(k))
            tend%pbg_rcg(k) = meters3_to_liters*tend%prg_rcg(k)/rho_g(idx(k))
            !> @note
            !> adds explicit rain drop break-up due to collisions with graupel
            !> at temperatures above melting
            !> @endnote
            tend%pnr_rcg(k) = -1.5_wp*tnr_gacr(idx_g1,idx_g,idx(k),idx_r1,idx_r)
          endif
        endif
      endif

      ! rain collecting hail
      if (l_qh(k) .and. l_qr(k)) then
        if (rh(k) >= r_g(1)) then
          if (temp(k) < t0) then
            call get_temperature_table_index(temp(k), idx_t)
            call get_rain_table_index(rr(k), ilamr(k), idx_r, idx_r1)
            call get_graupel_table_index(rh(k), ilamh(k), nrhg, idx_h, idx_h1)
            tend%prh_rch(k) = tmr_racg(idx_h1,idx_h,nrhg,idx_r1,idx_r)  &
              + tcr_gacr(idx_h1,idx_h,nrhg,idx_r1,idx_r)
            tend%prh_rch(k) = min(real(rr(k)*odt, kind=dp), tend%prh_rch(k))
            tend%prr_rch(k) = -tend%prh_rch(k)
            tend%pnr_rch(k) = tnr_racg(idx_h1,idx_h,nrhg,idx_r1,idx_r)  &
              + tnr_gacr(idx_h1,idx_h,nrhg,idx_r1,idx_r)
            tend%pnr_rch(k) = min(real(nr(k)*odt, kind=dp), tend%pnr_rch(k))
          endif
        endif
      endif
    enddo
  end subroutine rain_snow_rain_graupel


  subroutine partial_melting(temp, rhof, dz1d, l_qr, rr, ilamr, l_ice, tend, recent_melt_fraction, dt)
    !! partial melting diagnostic: fraction of rain (0-1) from snow, graupel, and hail that are
    !! still partially melted
    !!
    !! rain from the melting rates at every level is added to the rain falling in from above and is
    !! diluted by rain from other processes. the memory of melting is kept in full while snow,
    !! graupel, or hail is still present (l_ice). TEMPO moves melted mass to rain at once, so the
    !! particles are still partially melted for some distance below where the ice disappears: there,
    !! above freezing, the memory fades with the positive area that rain falls through, weighted
    !! by (T-T0)^2 so that it fades much faster in warm layers: g (T-T0)^3/T dz summed over the
    !! layers. below freezing it is kept. there are no assumptions about the temperature profile,
    !! i.e., any number of melting layers at any height
    use module_mp_tempo_params, only : t0, bigg_enh, melt_memory_area

    real(wp), intent(in) :: dt
    type(ty_tend), intent(in) :: tend
    logical, dimension(:), intent(in) :: l_qr
    logical, dimension(:), intent(in) :: l_ice !! snow, graupel, or hail present
    real(wp), dimension(:), intent(in) :: temp, rhof, dz1d, rr
    real(dp), dimension(:), intent(in) :: ilamr
    real(wp), dimension(:), intent(out) :: recent_melt_fraction
    real(wp), dimension(size(temp)+1) :: vtr, vtnr
    real(wp) :: melt_flux, melt_flux_above, rain_flux, rain_flux_above, total_flux, memory
    integer :: k, nz

    nz = size(temp)
    recent_melt_fraction = 0._wp
    if (bigg_enh <= 0._wp .or. .not. any(l_qr)) return

    vtr = 0._wp
    vtnr = 0._wp
    call rain_fallspeed(rhof=rhof, l_qr=l_qr, rr=rr, ilamr=ilamr, dz1d=dz1d, vt=vtr, vtn=vtnr, dt=dt)

    rain_flux_above = 0._wp
    melt_flux_above = 0._wp
    do k = nz, 1, -1
      melt_flux = (tend%prr_sml(k) + tend%prr_gml(k) + tend%prr_hml(k)) * dz1d(k)
      rain_flux = 0._wp
      if (l_qr(k)) rain_flux = rr(k)*vtr(k)

      memory = 1._wp
      if (temp(k) > t0 .and. .not. l_ice(k)) then
        memory = exp(-9.81_wp*(temp(k)-t0)**3/temp(k)*dz1d(k)/melt_memory_area)
      endif

      ! rain that melts in this layer spends half as long in it, on average. The rain flux is
      ! carried down the column (rain_flux_above is the total flux leaving the layer above), so
      ! rain that melted and fell out of a layer within the same timestep is not mistaken for
      ! rain from other processes; the local flux dilutes the fraction only where it is larger
      total_flux = max(rain_flux_above+melt_flux, rain_flux)
      if (total_flux > 0._wp) then
        recent_melt_fraction(k) = min(1._wp, (melt_flux_above*memory + melt_flux*sqrt(memory)) / total_flux)
      endif
      rain_flux_above = total_flux
      melt_flux_above = recent_melt_fraction(k)*total_flux
    enddo
  end subroutine partial_melting


  function bigg_enhancement_factor(recent_melt_fraction, dt) result(factor)
    !! enhancement factor for Bigg freezing of rain from recently melted ice (1 = no enhancement)
    !!
    !! the freezing table gives the amount frozen per timestep, and scaling by the timestep
    !! makes the enhanced freezing rate independent of the timestep
    use module_mp_tempo_params, only : bigg_enh, bigg_enh_timestep

    real(wp), intent(in) :: recent_melt_fraction, dt
    real(wp) :: factor

    factor = 1._wp + bigg_enh*recent_melt_fraction*(dt/bigg_enh_timestep)
  end function bigg_enhancement_factor


  subroutine enhance_bigg_freezing(factor, qrfz, rr, nr, odt, prg_rfz, pnr_rfz)
    !! adds enhanced freezing to the mass and number rates for rain freezing into graupel
    !!
    !! multiplying the rates by the factor would freeze too much rain in one timestep because
    !! large drops freeze first and the remaining drops are smaller. the fractions frozen are
    !! integrals over the rain size distribution as the drops become smaller
    use module_mp_tempo_params, only : crg, org2, org3

    real(wp), intent(in) :: factor, rr, nr, odt
    real(dp), intent(in) :: qrfz !! rain mass frozen per timestep without enhancement \([kg\, m^{-3}]\)
    real(dp), intent(inout) :: prg_rfz, pnr_rfz
    real(dp) :: x, mass_moment, number_moment

    mass_moment = crg(4)*org3
    number_moment = crg(3)*org2
    x = 1._dp + (1._dp - number_moment/mass_moment)*(factor-1._wp)*qrfz/rr
    prg_rfz = prg_rfz + rr*odt*(1._dp - x**(-mass_moment/(mass_moment-number_moment)))
    pnr_rfz = pnr_rfz + nr*odt*(1._dp - x**(-number_moment/(mass_moment-number_moment)))
  end subroutine enhance_bigg_freezing


  subroutine ice_nucleation(temp, rho, w1d, qv, qvsi, ssati, ssatw, &
      nwfa1d, nifa1d, nwfa, nifa, ni, ns, rc, nc, qcfrac1d, qifrac1d, rr, nr, ilamr, cldfra, &
      l_qi, cf_rhi, tend, dt, odt, recent_melt_fraction)
    !! ice nulceation
    use module_mp_tempo_params, only : r_r, r_c, hgfrz, rho_i, xm0i, &
      tpg_qrfz, tpi_qrfz, tni_qrfz, tnr_qrfz, tpi_qcfz, tni_qcfz, &
      demott_nuc_ssati, eps, icenuc_max, tno, ato, max_ni, meters3_to_liters, &
      demott_nuc_tempc

    real(wp), intent(in) :: dt, odt
    type(ty_tend), intent(inout) :: tend
    real(wp), dimension(:), intent(in) :: qv, temp, rho, qvsi, rr, nr, rc, nc, w1d, &
      ssati, ssatw, ni, nwfa, nifa, qifrac1d, qcfrac1d
    real(dp), dimension(:), intent(in) :: ilamr, ns
    real(wp), dimension(:), intent(in), optional :: nwfa1d, nifa1d
    logical, intent(in) :: cldfra !! prognostic cloud fraction on
    logical, dimension(:), intent(in) :: l_qi !! cloud ice present
    real(wp), dimension(:), intent(in) :: cf_rhi !! critical relative humidity for ice cloud fraction
    real(wp), dimension(:), intent(in), optional :: recent_melt_fraction !! fraction of rain from recently melted ice
    integer, parameter :: idx_in_melt = 28 !! index from nt_in for 1 ice nucleus \(L^{-1}\) (enhanced freezing)
    real(wp) :: bigg_factor
    real(wp) :: rate_max, tempc, xni, xnc, rime_autoconv_ratio, ssati_nuc, ssatw_nuc, new_ice_frac
    real(wp) :: w_pdf, rhi_hi, hom_frac, rhi_loc, ssatw_loc
    integer :: k, nz, idx_in, idx_r, idx_r1, idx_tc, idx_c, idx_n

    nz = size(qv)
    do k = 1, nz
      if (temp(k) < t0) then
        tempc = temp(k) - t0
        idx_tc = max(1, min(nint(-tempc), 45))
        rate_max = (qv(k)-qvsi(k))*rho(k)*odt*0.999_wp
        if (present(nifa1d)) then
          xni = demott_nucleation(tempc, rho(k), nifa(k))
        else  
          xni = 1._wp * 1000._wp ! 1 / Liter
        endif 
        call get_in_table_index(xni, idx_in)

        !> @note
        !> freezing of water drops into either cloud ice or graupel is from 
        !> [Bigg (1953)](https://doi.org/10.1002/qj.49707934207)
        if (rr(k) > r_r(1)) then
          call get_rain_table_index(rr(k), ilamr(k), idx_r, idx_r1)
          tend%prg_rfz(k) = tpg_qrfz(idx_r,idx_r1,idx_tc,idx_in)*odt
          tend%pri_rfz(k) = tpi_qrfz(idx_r,idx_r1,idx_tc,idx_in)*odt
          tend%pni_rfz(k) = tni_qrfz(idx_r,idx_r1,idx_tc,idx_in)*odt
          tend%pnr_rfz(k) = tnr_qrfz(idx_r,idx_r1,idx_tc,idx_in)*odt
          tend%prg_rfz(k) = min(real(rr(k)*odt, kind=dp), tend%prg_rfz(k))
          tend%pnr_rfz(k) = min(real(nr(k)*odt, kind=dp), tend%pnr_rfz(k))
          ! enhanced freezing into graupel of rain from recently melted ice (partial melting)
          if (present(recent_melt_fraction)) then
            bigg_factor = bigg_enhancement_factor(recent_melt_fraction(k), dt)
            if (bigg_factor > 1._wp) then
              call enhance_bigg_freezing(bigg_factor, tpg_qrfz(idx_r,idx_r1,idx_tc,idx_in_melt), &
                rr(k), nr(k), odt, tend%prg_rfz(k), tend%pnr_rfz(k))
              tend%prg_rfz(k) = min(real(rr(k)*odt, kind=dp), tend%prg_rfz(k))
              tend%pnr_rfz(k) = min(real(nr(k)*odt, kind=dp), tend%pnr_rfz(k))
            endif
          endif
          tend%png_rfz(k) = tend%pnr_rfz(k)
          ! reduce the number of available drops that can freeze as a function 
          ! of the ratio of the collection rate to the cloud-water autoconversion rate
          if (tend%prr_wau(k) < eps) then
            if (tend%prh_rch(k)+tend%prg_rcg(k)+tend%prg_rcs(k) > eps) then
              tend%png_rfz(k) = 0.1_wp * tend%pnr_rfz(k)
            endif
          else
            rime_autoconv_ratio = (tend%prh_rch(k)+tend%prg_rcg(k)+tend%prg_rcs(k)) / tend%prr_wau(k)
            rime_autoconv_ratio = max(min(rime_autoconv_ratio, 1.), 0.)
            tend%png_rfz(k) = tend%pnr_rfz(k) * max(10.**(-2._wp*rime_autoconv_ratio), 0.1_wp)
          endif
        elseif (rr(k) > r1 .and. temp(k) < hgfrz) then
          tend%pri_rfz(k) = rr(k)*odt
          tend%pni_rfz(k) = nr(k)*odt
        endif
        tend%pbg_rfz(k) = meters3_to_liters*tend%prg_rfz(k)/rho_g(nrhg)
            
        if (rc(k) > r_c(1)) then
          call get_cloud_table_index(rc(k), nc(k), idx_c, idx_n)
          tend%pri_wfz(k) = tpi_qcfz(idx_c,idx_n,idx_tc,idx_in)*odt
          tend%pri_wfz(k) = min(real(rc(k)*odt, kind=dp), tend%pri_wfz(k))
          tend%pni_wfz(k) = tni_qcfz(idx_c,idx_n,idx_tc,idx_in)*odt
          tend%pni_wfz(k) = min(real(nc(k)*odt, kind=dp), &
            tend%pri_wfz(k)/(2.0_dp*xm0i), tend%pni_wfz(k))
        elseif (rc(k) > r1 .and. temp(k) < hgfrz) then
          tend%pri_wfz(k) = rc(k)*odt
          tend%pni_wfz(k) = nc(k)*odt
        endif

        !>
        !> deposition nucleation from dust is from
        !> [DeMott et al. (2010)](https://doi.org/10.1073/pnas.0910818107)
        if (cldfra) then
          ! cloud-fraction adjusted thresholds for deposition nucleation
          ssati_nuc = demott_nuc_ssati - (1._wp-cloud_fraction_rhi)
          ssatw_nuc = cloud_fraction_rh - 1._wp
        else
          ssati_nuc = demott_nuc_ssati
          ssatw_nuc = eps
        endif
        if ((ssati(k) >= ssati_nuc) .or. (ssatw(k) > ssatw_nuc .and. tempc < demott_nuc_tempc)) then
          if (present(nifa1d)) then
            xnc = demott_nucleation(tempc, rho(k), nifa(k))
          else
            xnc = min(icenuc_max, tno*exp(ato*(t0-temp(k))))
          endif

          xni = ni(k) + (tend%pni_rfz(k)+tend%pni_wfz(k))*dt
          tend%pni_inu(k) = 0.5_wp*(xnc-xni + abs(xnc-xni))*odt
          ! nucleation is never negative (no nucleation where the grid mean is below ice saturation)
          tend%pri_inu(k) = max(0._dp, min(real(rate_max, kind=dp), xm0i*tend%pni_inu(k)))
          tend%pni_inu(k) = tend%pri_inu(k)/xm0i
          ! with cloud fraction on and ice present, ni is the in-cloud number: the nucleation tops
          ! it up to xnc within the ice fraction, so the grid-mean rates are scaled by the fraction
          if (cldfra .and. l_qi(k)) then
            tend%pni_inu(k) = tend%pni_inu(k) * qifrac1d(k)
            tend%pri_inu(k) = tend%pri_inu(k) * qifrac1d(k)
          endif
        endif
        !>
        !> freezing of aqueous aerosols is based on [Koop et al. (2000)](https://doi.org/10.1038/35020537)
        xni = ns(k)+ni(k) + (tend%pni_rfz(k)+tend%pni_wfz(k)+tend%pni_inu(k))*dt
        if (present(nwfa1d)) then
          if (cldfra .and. .not. l_qi(k) .and. ssati(k) < 0.4_wp .and. cf_rhi(k) < 1._wp) then
            ! with cloud fraction on, no ice in the grid box and the grid mean below the original
            ! threshold (RHi 1.4), homogeneous freezing happens in the moist part of the top-hat
            ! PDF (half-width w = 1 - cf_rhi) where the local RHi exceeds 1.4: it uses the mean
            ! local supersaturation of that part (converted to water supersaturation) and is
            ! scaled by that part's fraction of the grid box. At or above the threshold it is
            ! the original grid-mean freezing (below)
            w_pdf = 1._wp - cf_rhi(k)
            rhi_hi = ssati(k) + 1._wp + w_pdf
            if ((xni <= max_ni) .and. (temp(k) < 238._wp) .and. (rhi_hi > 1.4_wp)) then
              hom_frac = min((rhi_hi - 1.4_wp)/(2._wp*w_pdf), 1._wp)
              rhi_loc = 0.5_wp*(max(1.4_wp, ssati(k) + 1._wp - w_pdf) + rhi_hi)
              ssatw_loc = rhi_loc*(ssatw(k) + 1._wp)/(ssati(k) + 1._wp) - 1._wp
              xnc = koop_nucleation(temp(k), ssatw_loc, nwfa(k), dt)
              tend%pni_iha(k) = xnc*odt*hom_frac
              tend%pri_iha(k) = min(real(rate_max, kind=dp), xm0i*0.1_wp*tend%pni_iha(k))
              tend%pni_iha(k) = tend%pri_iha(k)/(xm0i*0.1_wp)
            endif
          elseif ((xni <= max_ni) .and.(temp(k) < 238._wp) .and. (ssati(k) >= 0.4_wp)) then
            xnc = koop_nucleation(temp(k), ssatw(k), nwfa(k), dt)
            tend%pni_iha(k) = xnc*odt
            tend%pri_iha(k) = min(real(rate_max, kind=dp), xm0i*0.1_wp*tend%pni_iha(k))
            tend%pni_iha(k) = tend%pri_iha(k)/(xm0i*0.1_wp)
          endif
        endif 
        ! with cloud fraction on, new ice in a grid box without ice only covers the fraction set
        ! in ice_cloud_fraction (top-hat PDF above the nucleation threshold); nucleation gives a
        ! number per volume, so the grid-mean number and mass are scaled by that fraction and the
        ! in-cloud number equals the nucleated number
        ! At or above the original thresholds (grid-mean RHi >= 1 + demott_nuc_ssati, or water
        ! saturation below demott_nuc_tempc) the whole grid box nucleates, as with the cloud
        ! fraction off
        if (cldfra .and. .not. l_qi(k) .and. cf_rhi(k) < 1._wp .and. .not. (ssati(k) >= demott_nuc_ssati .or. &
          (ssatw(k) > eps .and. tempc < demott_nuc_tempc))) then
          new_ice_frac = max(cf_low, min((ssati(k) + 1._wp + (1._wp-cf_rhi(k)) - &
            (1._wp + demott_nuc_ssati)) / (2._wp*(1._wp-cf_rhi(k))), 1._wp))
          tend%pni_inu(k) = tend%pni_inu(k) * new_ice_frac
          tend%pri_inu(k) = tend%pri_inu(k) * new_ice_frac
        endif
        tend%pri_wfz(k) = tend%pri_wfz(k) * qcfrac1d(k)
        tend%pni_wfz(k) = tend%pni_wfz(k) * qcfrac1d(k)
      endif 
    enddo 
  end subroutine ice_nucleation


  function demott_nucleation(tempc, rho, nifa) result(nuc)
    !! DeMott nucleation
    use module_mp_tempo_params, only : rho_not0

    real(wp), intent(in) :: tempc, rho, nifa
    real(wp) :: xni, nifa_cc
    real(wp) :: nuc

    xni = 0._wp
    nifa_cc = max(0.5_wp, nifa*rho_not0*1.e-6_wp/rho)
    xni = (5.94e-5_wp*(-tempc)**3.33_wp) * (nifa_cc**((-0.0264_wp*(tempc))+0.0033_wp))
    xni = xni*rho/rho_not0 * 1000._wp
    nuc = max(0._wp, xni)
  end function demott_nucleation


  subroutine get_in_table_index(xni, idx_in)
    !! get ice nuclei table index
    use module_mp_tempo_params, only : ntb_in, nt_in, niin2

    real(wp), intent(in) :: xni
    integer, intent(out) :: idx_in
    integer :: niin, nn, n

    if (xni >  nt_in(1)) then
        niin = nint(log10(xni))
        do_loop_xni: do nn = niin-1, niin+1
          n = nn
          if ( (xni/10._wp**nn) >= 1._wp .and. (xni/10._wp**nn) < 10._wp) exit do_loop_xni
        enddo do_loop_xni
        idx_in = int(xni/10._wp**n) + 10*(n-niin2) - (n-niin2)
        idx_in = max(1, min(idx_in, ntb_in))
    else
        idx_in = 1
    endif
  end subroutine get_in_table_index


  subroutine get_t1_subl(rho, temp, qvsi, tcond, diffu, ssati, t1_subl)
    !! calculations thermodynamic term used in depositional growth and melting
    use module_mp_tempo_params, only : t0, bm_i, mu_i, lsub, orv, &
      pi, c_sqrd, c_cube, d0s, ntb_i, r_s, ef_si, r_r, fv_r, ef_ri, &
      rho_i, eps, rho_w, rho_g

    real(wp), dimension(:), intent(in) :: rho, temp, qvsi, tcond, diffu, ssati
    real(wp) :: otemp, rvs, rvs_p, rvs_pp, gamsc, alphsc, xsat
    real(wp), dimension(:), intent(out) :: t1_subl
    integer :: k, nz

    nz = size(rho)
    do k = 1, nz
      otemp = 1._wp/temp(k)
      rvs = rho(k)*qvsi(k)
      rvs_p = rvs*otemp*(lsub*otemp*orv - 1._wp)
      rvs_pp = rvs * (otemp*(lsub*otemp*orv - 1._wp) * otemp*(lsub*otemp*orv - 1._wp) + &
        (-2.*lsub*otemp*otemp*otemp*orv) + otemp*otemp)
      gamsc = lsub*diffu(k)/tcond(k) * rvs_p
      alphsc = 0.5_wp*(gamsc/(1._wp+gamsc))*(gamsc/(1._wp+gamsc)) * &
        rvs_pp/rvs_p * rvs/rvs_p
      alphsc = max(1.e-9_wp, alphsc)
      xsat = ssati(k)
      if (abs(xsat) < 1.e-9_wp) xsat = 0._wp
      t1_subl(k) = 4._wp*pi*(1._wp - alphsc*xsat + 2._wp*alphsc*alphsc*xsat*xsat - &
        5._wp*alphsc*alphsc*alphsc*xsat*xsat*xsat) / (1._wp+gamsc)
    end do  
  end subroutine get_t1_subl


  subroutine ice_processes(rhof, rhof2, rho, w1d, temp, cf_rhi, qv, qvsi, tcond, diffu, &
    vsc2, ssati, l_qi, ri, ni, ilami, l_qs, rs, smoe, smof, smo1, rr, nr, ilamr, &
    mvd_r, l_qg, rg, ng, ilamg, idx, l_qh, rh, nh, ilamh, qifrac1d, cldfra, tend, odt, ssati_grid)
    !! ice processes including cloud ice depositional growth, conversion of cloud ice
    !! to snow, snow collecting cloud ice, rain collecting cloud ice, snow depositional growth, 
    !! and graupel sublimation
    use module_mp_tempo_params, only : t0, d0i, bm_i, mu_i, am_i, &
      c_sqrd, c_cube, oig1, cig, d0s, ntb_i, tpi_ide, tps_iaus, tni_iaus, &
      obmi, r_s, ef_si, t1_qs_qi, r_r, org2, cre, t1_qr_qi, t2_qr_qi, &
      fv_r, ef_ri, rho_i, t1_qs_sd, t2_qs_sd, eps, t1_qg_sd, &
      sc3, ogg2, cge, cgg, av_g, rho_w, rho_g, nrhg, obmg, d0g, am_g, mu_g

    real(wp), intent(in) :: odt    
    type(ty_tend), intent(inout) :: tend
    logical, dimension(:), intent(in) :: l_qi, l_qs, l_qg, l_qh
    real(wp), dimension(:), intent(in) :: rhof, rhof2, rho, w1d, ri, ni, rs, rr, nr, &
      temp, qv, qvsi, tcond, diffu, ssati, vsc2, mvd_r, rg, ng, rh, nh, qifrac1d, cf_rhi
    logical, intent(in) :: cldfra !! prognostic cloud fraction on
    real(dp), dimension(:), intent(in) :: ilami, smoe, smof, smo1, ilamr, ilamg, ilamh
    integer, dimension(:), intent(in) :: idx
    real(wp) :: xdi, xmi, oxmi, c_snow, rate_max, otemp, rvs, t2_qg_sd, rime_autoconv_ratio
    real(dp) :: lamr, n0_r, n0_g, n0_h
    integer :: k, nz, idx_i, idx_i1
    real(wp), dimension(:), allocatable :: t1_subl
    real(wp), dimension(:), intent(in), optional :: ssati_grid !! grid-mean ice supersaturation (snow, graupel, hail)
    real(wp), dimension(:), allocatable :: ssg, t1g

    nz = size(l_qi)
    allocate(t1_subl(nz), source=0._wp)
    call get_t1_subl(rho, temp, qvsi, tcond, diffu, ssati, t1_subl)
    ! snow, graupel and hail have no cloud fraction: spread over the grid box, they see the
    ! grid-mean vapor (the area-weighted mean of water saturation in the liquid and the
    ! clear-air vapor outside it)
    allocate(ssg(nz), source=ssati)
    if (present(ssati_grid)) ssg = ssati_grid
    allocate(t1g(nz), source=0._wp)
    call get_t1_subl(rho, temp, qvsi, tcond, diffu, ssg, t1g)

    do k = 1, nz
      otemp = 1._wp/temp(k)
      rvs = rho(k)*qvsi(k)
      rate_max = (qv(k)-qvsi(k))*rho(k)*odt*0.999_wp

      if (temp(k) < t0) then
        if (l_qi(k)) then
          call get_ice_table_index(ri(k), ni(k), idx_i, idx_i1)
          xdi = max(real(d0i, kind=dp), (bm_i + mu_i + 1.) * ilami(k))
          xmi = am_i*xdi**bm_i
          oxmi = 1._wp/xmi
          tend%pri_ide(k) = c_cube*t1_subl(k)*diffu(k)*ssati(k)*rvs &
               *oig1*cig(5)*ni(k)*ilami(k)
          
          if (cldfra .and. ssati(k) >= cf_rhi(k)-1._wp+rhi_subl_margin) then
             tend%pri_ide(k) = max(tend%pri_ide(k), 0._dp)
          endif
          
          ! sublimation (here and for snow, graupel and hail) is limited by the grid-mean vapor
          ! deficit to ice saturation. With cloud fraction, ssati (minimum overlap) can be negative
          ! while the grid mean is ice supersaturated (rate_max > 0); the limit must then not turn
          ! sublimation into deposition of the grid-mean vapor excess (min(rate_max, 0))
          if (tend%pri_ide(k) < 0._dp) then
            tend%pri_ide(k) = max(real(-ri(k)*odt, kind=dp), tend%pri_ide(k), real(min(rate_max, 0._wp), kind=dp))
            tend%pni_ide(k) = tend%pri_ide(k)*oxmi
            tend%pni_ide(k) = max(real(-ni(k)*odt, kind=dp), tend%pni_ide(k))
          else
            ! deposition is limited by the vapor excess over ice saturation; when sublimation is
            ! blocked by the cloud fraction guard above in subsaturated air, rate_max < 0 and the
            ! limit must not turn the blocked (zero) rate into sublimation to ice saturation
            ! (without cloud fraction the original TEMPO limit is kept)
            if (cldfra) then
              tend%pri_ide(k) = max(0._dp, min(tend%pri_ide(k), real(rate_max, kind=dp)))
            else
              tend%pri_ide(k) = min(tend%pri_ide(k), real(rate_max, kind=dp))
            endif
            tend%prs_ide(k) = (1.0_dp-tpi_ide(idx_i,idx_i1))*tend%pri_ide(k)
            tend%pri_ide(k) = tpi_ide(idx_i,idx_i1)*tend%pri_ide(k)
          endif
          ! in-cloud rates to grid means (the ice fraction); ice-to-snow conversion and the
          ! share of deposition that goes to snow act at any ice fraction
          tend%pri_ide(k) = tend%pri_ide(k) * qifrac1d(k)
          tend%pni_ide(k) = tend%pni_ide(k) * qifrac1d(k)
          tend%prs_ide(k) = tend%prs_ide(k) * qifrac1d(k)
          
          ! conversion of cloud ice to snow
          if ((idx_i == ntb_i) .or. (xdi >  5.0_wp*d0s)) then
             tend%prs_iau(k) = ri(k)*.99_wp*odt * qifrac1d(k)
             tend%pni_iau(k) = ni(k)*.95_wp*odt * qifrac1d(k)
          elseif (xdi < 0.1_wp*d0s) then
            tend%prs_iau(k) = 0._dp
            tend%pni_iau(k) = 0._dp
          else
            tend%prs_iau(k) = tps_iaus(idx_i,idx_i1)*odt * qifrac1d(k)
            tend%prs_iau(k) = min(real(ri(k)*.99_wp*odt, kind=dp), tend%prs_iau(k))
            tend%pni_iau(k) = tni_iaus(idx_i,idx_i1)*odt * qifrac1d(k)
            tend%pni_iau(k) = min(real(ni(k)*.95_wp*odt, kind=dp), tend%pni_iau(k))
          endif

          ! snow collecting cloud ice assumes di << ds and vti ~ 0
          xdi = max(real(d0i, kind=dp), (bm_i + mu_i + 1.) * ilami(k))
          xmi = am_i*xdi**bm_i
          oxmi = 1./xmi
          if (rs(k) >= r_s(1)) then
            tend%prs_sci(k) = t1_qs_qi*rhof(k)*ef_si*ri(k)*smoe(k) * qifrac1d(k)
            tend%pni_sci(k) = tend%prs_sci(k) * oxmi
          endif

          ! rain collecting cloud ice assumes di << dr and vti= ~ 0
          ! with cloud fraction on, only where the ice cloud nearly fills the grid box
          if (rr(k) >= r_r(1) .and. mvd_r(k) > 4._wp*xdi .and. &
            (.not. cldfra .or. qifrac1d(k) > 0.95_wp)) then
            lamr = 1._wp/ilamr(k)
            n0_r = nr(k)*org2*lamr**cre(2)
            tend%pri_rci(k) = rhof(k)*t1_qr_qi*ef_ri*ri(k)*n0_r * &
              ((lamr+fv_r)**(-cre(9))) * qifrac1d(k)
            tend%pnr_rci(k) = rhof(k)*t1_qr_qi*ef_ri*ni(k)*n0_r * &
              ((lamr+fv_r)**(-cre(9))) * qifrac1d(k)
            tend%pnr_rci(k) = min(real(nr(k)*odt, kind=dp), tend%pnr_rci(k))
            tend%png_rci(k) = tend%pnr_rci(k)
            ! reduce the number of available drops that can freeze as a function 
            ! of the ratio of the collection rate to the cloud-water autoconversion rate
            if (tend%prr_wau(k) < eps) then
              if (tend%prh_rch(k)+tend%prg_rcg(k)+tend%prg_rcs(k) > eps) then
                tend%png_rci(k) = 0.1_wp * tend%pnr_rci(k)
              endif
            else
              rime_autoconv_ratio = (tend%prh_rch(k)+tend%prg_rcg(k)+tend%prg_rcs(k)) / tend%prr_wau(k)
              rime_autoconv_ratio = max(min(rime_autoconv_ratio, 1.), 0.)
              tend%png_rci(k) = tend%pnr_rci(k) * max(10.**(-2._wp*rime_autoconv_ratio), 0.1_wp)
            endif
            tend%pni_rci(k) = tend%pri_rci(k) * oxmi
            tend%prr_rci(k) = rhof(k)*t2_qr_qi*ef_ri*ni(k)*n0_r * &
              ((lamr+fv_r)**(-cre(8))) * qifrac1d(k)
            tend%prr_rci(k) = min(real(rr(k)*odt, kind=dp), tend%prr_rci(k))
            tend%prg_rci(k) = tend%pri_rci(k) + tend%prr_rci(k)
            tend%pbg_rci(k) = meters3_to_liters * tend%prg_rci(k)/rho_g(nrhg)
          endif
        endif

        if (l_qs(k)) then
          c_snow = c_sqrd + (temp(k)-t0+1.5_wp)*(c_cube-c_sqrd)/(-30._wp+1.5_wp)
          c_snow = max(c_sqrd, min(c_snow, c_cube))
          tend%prs_sde(k) = c_snow*t1g(k)*diffu(k)*ssg(k)*rvs * (t1_qs_sd*smo1(k) + &
            t2_qs_sd*rhof2(k)*vsc2(k)*smof(k))
          if (tend%prs_sde(k) < 0._dp) then
            tend%prs_sde(k) = max(real(-rs(k)*odt, kind=dp), &
              tend%prs_sde(k), real(min(rate_max, 0._wp), kind=dp))
          else
            tend%prs_sde(k) = min(tend%prs_sde(k), real(rate_max, kind=dp))
          endif

        endif
       
        if (l_qg(k)) then
          if (ssg(k) < -eps) then
            n0_g = ng(k)*ogg2*(1._wp/ilamg(k))**cge(2,1)
            t2_qg_sd = 0.28_wp*sc3*sqrt(av_g(idx(k))) * cgg(11,idx(k))
            tend%prg_gde(k) = c_cube*t1g(k)*diffu(k)*ssg(k)*rvs &
                * n0_g * (t1_qg_sd*ilamg(k)**cge(10,1) &
                + t2_qg_sd*vsc2(k)*rhof2(k)*ilamg(k)**cge(11,idx(k)))
            if (tend%prg_gde(k) < 0._wp) then
                tend%prg_gde(k) = max(real(-rg(k)*odt, kind=dp), &
                  tend%prg_gde(k), real(min(rate_max, 0._wp), kind=dp))
                tend%png_gde(k) = tend%prg_gde(k) * ng(k)/rg(k)
            else
                tend%prg_gde(k) = min(tend%prg_gde(k), real(rate_max, kind=dp))
            endif
          endif 
        endif
        if (l_qh(k)) then
          if (ssg(k) < -eps) then
            t2_qg_sd = 0.28_wp*sc3*sqrt(av_g(nrhg)) * cgg(11,nrhg)
            n0_h = nh(k)/ilamh(k)             
            tend%prh_hde(k) = c_cube*t1g(k)*diffu(k)*ssg(k)*rvs &
              * n0_h * (t1_qg_sd*ilamh(k)**cge(10,1) &
              + t2_qg_sd*vsc2(k)*rhof2(k)*ilamh(k)**cge(11,nrhg))
            if (tend%prh_hde(k) < 0._wp) then
              tend%prh_hde(k) = max(real(-rh(k)*odt, kind=dp), &
                tend%prh_hde(k), real(min(rate_max, 0._wp), kind=dp))
            else
              tend%prh_hde(k) = min(tend%prh_hde(k), real(rate_max, kind=dp))
            endif
          endif
        endif
      endif 
    enddo
  end subroutine ice_processes


  subroutine melting(rhof2, rho, temp, qvsi, tcond, diffu, vsc2, ssati, &
    delqvs, l_qs, rs, smof, smo0, smo1, l_qg, rg, ng, ilamg, idx, &
    l_qh, rh, nh, ilamh, hail_fraction, hail_fraction_flag, tend, dt, odt)
    !! melting of snow and graupel  
    use module_mp_tempo_params, only : t0, bm_i, mu_i, pi, c_sqrd, c_cube, d0s, &
      ntb_i, r_s, ef_si, r_r, fv_r, ef_ri, rho_i, t1_qs_sd, t2_qs_sd, eps, &
      t1_qg_sd, sc3, ogg2, cge, cgg, av_g, t1_qs_me, t2_qs_me, lvap0, olfus, &
      t1_qg_me, rho_w, rho_g, meters3_to_liters, timestep_conversion_rime_to_rain, nrhg

    real(wp), intent(in) :: dt, odt
    type(ty_tend), intent(inout) :: tend
    logical, dimension(:), intent(in) :: l_qs, l_qg, l_qh
    real(wp), dimension(:), intent(in) :: rhof2, rho, rs, &
      temp, qvsi, tcond, diffu, ssati, delqvs, vsc2, rg, ng, rh, nh, hail_fraction
    real(dp), dimension(:), intent(in) :: smof, smo0, smo1, ilamg, ilamh
    integer, dimension(:), intent(in) :: idx
    logical, intent(in) :: hail_fraction_flag
    real(wp) :: tempc, otemp, rvs, melt_f, t2_qg_me, t2_qg_sd, t2_qh_me, &
      melt_constant_1, melt_constant_2
    real(dp) :: n0_g, n0_melt, lamg, n0_h
    integer :: k, nz
    real(wp), dimension(:), allocatable :: t1_subl

    nz = size(l_qs)
    allocate(t1_subl(nz), source=0._wp)
    call get_t1_subl(rho, temp, qvsi, tcond, diffu, ssati, t1_subl)

    do k = 1, nz
      otemp = 1._wp/temp(k)
      tempc = temp(k) - t0
      rvs = rho(k)*qvsi(k)

      if (temp(k) > t0) then
        if(l_qs(k)) then  
          tend%prr_sml(k) = (tempc*tcond(k)-lvap0*diffu(k)*delqvs(k)) * &
            (t1_qs_me*smo1(k) + t2_qs_me*rhof2(k)*vsc2(k)*smof(k))

          if (tend%prr_sml(k) > 0._dp) then
            tend%prr_sml(k) = tend%prr_sml(k) + 4218._wp*olfus*tempc * &
              (tend%prr_rcs(k)+tend%prs_scw(k))
            tend%prr_sml(k) = min(real(rs(k)*odt, kind=dp), &
              max(0._dp, tend%prr_sml(k)))
            tend%pnr_sml(k) = smo0(k)/rs(k)*tend%prr_sml(k) * 10.0_wp**(-0.25_wp*tempc) 
            tend%pnr_sml(k) = min(real(smo0(k)*odt, kind=dp), tend%pnr_sml(k))
          else
            tend%prr_sml(k) = 0._dp
            tend%pnr_sml(k) = 0._dp
            if (ssati(k) < 0._wp) then
              tend%prs_sde(k) = c_sqrd*t1_subl(k)*diffu(k)*ssati(k)*rvs * &
                (t1_qs_sd*smo1(k) + t2_qs_sd*rhof2(k)*vsc2(k)*smof(k))
              tend%prs_sde(k) = max(real(-rs(k)*odt, kind=dp), tend%prs_sde(k))
            endif
          endif
        endif 

        if (l_qg(k)) then
          n0_g = ng(k)*ogg2*(1._wp/ilamg(k))**cge(2,1)
          n0_melt = ng(k)*ogg2*(1._dp/ilamg(k))**cge(2,1)
          if ((rg(k)*ng(k)) < 1.e-4_wp) then
            lamg = 1./ilamg(k)
            n0_melt = (1.e-4_wp/rg(k))*ogg2*lamg**cge(2,1)
          endif
          t2_qg_me = pi*4._wp * c_cube*olfus * &
            0.28_wp*sc3*sqrt(av_g(idx(k))) * cgg(11,idx(k))
          tend%prr_gml(k) = (tempc*tcond(k)-lvap0*diffu(k)*delqvs(k)) * &
            n0_melt*(t1_qg_me*ilamg(k)**cge(10,1) + &
            t2_qg_me*rhof2(k)*vsc2(k)*ilamg(k)**cge(11,idx(k)))
          tend%prr_gml(k) = min(real(rg(k)*odt, kind=dp), max(0._dp, tend%prr_gml(k)))
          if (tend%prr_gml(k) > 0._dp) then
            melt_f = max(0.05_wp, min(real(tend%prr_gml(k)*dt/rg(k), kind=wp),1._wp))
            ! 1000 is density water, 50 is lower limit (max ice density is 800)
            tend%pbg_gml(k) = meters3_to_liters*tend%prr_gml(k) / &
              max(min(melt_f*rho_g(idx(k)), rho_g(nrhg)), rho_g(1))

            ! use a logistic function here to better represent 
            ! expected change in number concentration from melting
            ! this matches the original functional form when hail_fraction = 0
            melt_constant_1 = max(min(5._wp*(hail_fraction(k)/0.25_wp)**.33_wp, 5._wp), 0._wp)
            if (.not. hail_fraction_flag) melt_constant_1 = 0._wp
            melt_constant_2 = (1._wp + exp(-1.215_wp * melt_constant_1)) / &
              (1._wp + exp(1.215_wp*(temp(k)-t0-melt_constant_1)))
            tend%pnr_gml(k) = tend%prr_gml(k)*ng(k)/rg(k) * max(min(melt_constant_2, 1._wp), 0._wp)
          else
            tend%prr_gml(k) = 0._dp
            tend%pnr_gml(k) = 0._dp
            tend%pbg_gml(k) = 0._dp
            if (ssati(k) < 0._wp) then
              t2_qg_sd = 0.28_wp*sc3*sqrt(av_g(idx(k))) * cgg(11,idx(k))
              tend%prg_gde(k) = c_cube*t1_subl(k)*diffu(k)*ssati(k)*rvs * n0_g * &
                (t1_qg_sd*ilamg(k)**cge(10,1) + &
                t2_qg_sd*vsc2(k)*rhof2(k)*ilamg(k)**cge(11,idx(k)))
              tend%prg_gde(k) = max(real(-rg(k)*odt, kind=dp), tend%prg_gde(k))
              tend%png_gde(k) = tend%prg_gde(k) * ng(k)/rg(k)
            endif 
          endif 
        endif 
        !> @note
        !> if snow and graupel collected cloud water at temperatures above melting
        !> and if the timestep is too long, the melting process should have converted
        !> everything to rain
        !> 
        !> credit to Bjorn-Egil Nygaard for this find
        if (dt > timestep_conversion_rime_to_rain) then
          tend%prr_rcw(k) = tend%prr_rcw(k)+tend%prs_scw(k)+tend%prg_gcw(k)
          tend%prs_scw(k) = 0._dp
          tend%prg_gcw(k) = 0._dp
        endif

        if (l_qh(k)) then
          t2_qh_me = pi*4._wp*c_cube*olfus*0.28_wp*sc3*sqrt(av_g(nrhg))*cgg(11,nrhg)
          n0_h = nh(k) / ilamh(k)
          tend%prr_hml(k) = (tempc*tcond(k)-lvap0*diffu(k)*delqvs(k)) * &
            n0_h*(t1_qg_me*ilamh(k)**cge(10,1) + &
            t2_qh_me*rhof2(k)*vsc2(k)*ilamh(k)**cge(11,nrhg))
          tend%prr_hml(k) = min(real(rh(k)*odt, kind=dp), max(0._dp, tend%prr_hml(k)))
          if (tend%prr_hml(k) > 0._dp) then
            tend%pnr_hml(k) = tend%prr_hml(k)*nh(k)/rh(k)
          else
            tend%prr_hml(k) = 0._dp
            tend%pnr_hml(k) = 0._dp
          endif
        endif
      endif
    enddo
  end subroutine melting


  subroutine aerosol_scavenging(temp, rho, rhof, visco, nwfa, nifa, &
    l_qr, nr, ilamr, mvd_r, l_qs, rs, smob, smoc, smoe, &
    l_qg, rg, ng, ilamg, idx, tend, odt)
    !! scavenging of aerosols by rain, snow, and graupel
    use module_mp_tempo_params, only : d0r, t1_qr_qc, fv_r, cre, &
      org2, r_s, t1_qs_qc, r_g, bm_g, mu_g, av_g, cge, cgg, pi, ogg2

    real(wp), intent(in) :: odt    
    real(wp), dimension(:), intent(in) :: temp, rho,rhof, visco, nr, mvd_r, &
      nwfa, nifa, rs, rg, ng
    real(dp), dimension(:), intent(in) :: smob, smoc, smoe, ilamg, ilamr
    integer, dimension(:), intent(in) :: idx
    logical, dimension(:), intent(in) :: l_qr, l_qs, l_qg
    type(ty_tend), intent(inout) :: tend
    real(wp) :: ef_ra, ef_sa, ef_ga, t1_qg_qc 
    real(dp) :: n0_r, xds, xdg, n0_g, lamr
    real(wp), parameter :: wf_aerosol_size = 0.04e-6_wp
    real(wp), parameter :: if_aerosol_size = 0.8e-6_wp
    integer :: k, nz

    nz = size(l_qr)
    do k = 1, nz
      if (l_qr(k) .and. mvd_r(k).gt. d0r) then
        ef_ra = aerosol_collection_efficiency(real(mvd_r(k), kind=dp), &
          wf_aerosol_size, visco(k), rho(k), temp(k), 'r')
        lamr = 1._dp/ilamr(k)
        n0_r = nr(k)*org2*lamr**cre(2)
        tend%pna_rca(k) = rhof(k)*t1_qr_qc*ef_ra*nwfa(k)*n0_r * &
          ((lamr+fv_r)**(-cre(9)))
        tend%pna_rca(k) = min(real(nwfa(k)*odt, kind=dp), &
          tend%pna_rca(k))
        ef_ra = aerosol_collection_efficiency(real(mvd_r(k), kind=dp), &
          if_aerosol_size, visco(k), rho(k), temp(k), 'r')
        tend%pnd_rcd(k) = rhof(k)*t1_qr_qc*ef_ra*nifa(k)*n0_r * &
          ((lamr+fv_r)**(-cre(9)))
        tend%pnd_rcd(k) = min(real(nifa(k)*odt, kind=dp), &
          tend%pnd_rcd(k))
      endif

      if (l_qs(k) .and. rs(k) > r_s(1)) then
        xds = smoc(k) / smob(k)
        ef_sa = aerosol_collection_efficiency(xds,wf_aerosol_size, &
          visco(k), rho(k), temp(k), 's')
        tend%pna_sca(k) = rhof(k)*t1_qs_qc*ef_sa*nwfa(k)*smoe(k)
        tend%pna_sca(k) = min(real(nwfa(k)*odt, kind=dp), &
          tend%pna_sca(k))
        ef_sa = aerosol_collection_efficiency(xds, if_aerosol_size, &
          visco(k), rho(k), temp(k), 's')
        tend%pnd_scd(k) = rhof(k)*t1_qs_qc*ef_sa*nifa(k)*smoe(k)
        tend%pnd_scd(k) = min(real(nifa(k)*odt, kind=dp), &
          tend%pnd_scd(k))
      endif

      if (l_qg(k) .and. rg(k) > r_g(1)) then
        xdg = (bm_g + mu_g + 1._dp) * ilamg(k)
        ef_ga = aerosol_collection_efficiency(xdg, wf_aerosol_size, &
          visco(k), rho(k), temp(k), 'g')
        t1_qg_qc = pi*.25_wp*av_g(idx(k)) * cgg(9,idx(k))
        n0_g = ng(k)*ogg2*(1._wp/ilamg(k))**cge(2,1)
        tend%pna_gca(k) = rhof(k)*t1_qg_qc*ef_ga*nwfa(k)*n0_g * &
          ilamg(k)**cge(9,idx(k))
        tend%pna_gca(k) = min(real(nwfa(k)*odt, kind=dp), &
          tend%pna_gca(k))
        ef_ga = aerosol_collection_efficiency(xdg, if_aerosol_size, &
          visco(k), rho(k), temp(k), 'g')
        tend%pnd_gcd(k) = rhof(k)*t1_qg_qc*ef_ga*nifa(k)*n0_g * &
          ilamg(k)**cge(9,idx(k))
        tend%pnd_gcd(k) = min(real(nifa(k)*odt, kind=dp), &
          tend%pnd_gcd(k))
      endif
    enddo
  end subroutine aerosol_scavenging


  subroutine tempo_diagnose_refl_1d(tempo_cfgs, qv_in, qc_in, qr_in, qs_in, qg_in, nr_in, t_in, p_in, dbz, &
      ng_in, qb_in, is_first_step)
    !! Column 10-cm reflectivity using the same end-of-step diagnostic as tempo_main.
    !! Includes the graupel/hail split when hailhyperaware_flag is set.
    !! Input profiles are not modified and no microphysical tendency is applied.
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    real(wp), dimension(:), intent(in) :: qv_in, qc_in, qr_in, qs_in, qg_in, nr_in, t_in, p_in
    real(wp), dimension(:), intent(out) :: dbz
    real(wp), dimension(:), intent(in), optional :: ng_in, qb_in
    logical, intent(in), optional :: is_first_step

    integer :: k, nz
    real(wp), parameter :: dt = 1._wp, odt = 1._wp
    real(wp) :: tc0
    logical :: hail_aware, supersaturated
    ! thermo_vars arguments used only by the prognostic cloud fraction (not needed here)
    real(wp), dimension(size(qv_in)) :: cf_rh
    logical :: above_cloud_fraction_rh
    real(wp), dimension(size(qv_in)) :: qv, temp, pres, rho, qc1d, &
      qr1d, qs1d, qg1d, nr1d, ng1d, qb1d, qh1d, hail_fraction, &
      qrten, qsten, qgten, nrten, ngten, qbten, qhten, &
      rr, rs, rg, rb, rh, nr, ng, nh, mvd_r, mvd_g, &
      rhof, rhof2, qvs, delqvs, qvsi, satw, sati, ssatw, ssati, &
      diffu, visco, vsc2, ocp, lvap, tcond, lvt2
    real(dp), dimension(size(qv_in)) :: ilamr, ilamg, ilamh, smob, smoc, smo2, smoz
    logical, dimension(size(qv_in)) :: l_qr, l_qs, l_qg, l_qh
    integer, dimension(size(qv_in)) :: idx_bg

    nz = size(qv_in)
    hail_aware = present(ng_in) .and. present(qb_in)

    qc1d = qc_in
    qr1d = qr_in
    qs1d = qs_in
    qg1d = qg_in
    nr1d = nr_in
    ng1d = 0._wp
    qb1d = 0._wp
    if (hail_aware) then
      ng1d = ng_in
      qb1d = qb_in
    endif
    qrten = 0._wp
    qsten = 0._wp
    qgten = 0._wp
    nrten = 0._wp
    ngten = 0._wp
    qbten = 0._wp
    qhten = 0._wp
    smob = 0._dp
    smoc = 0._dp
    smo2 = 0._dp
    smoz = 0._dp
    idx_bg = 1

    do k = 1, nz
      temp(k) = t_in(k)
      qv(k) = max(min_qv, qv_in(k))
      pres(k) = p_in(k)
      rho(k) = roverrv*pres(k)/(rdry*temp(k)*(qv(k)+roverrv))
    enddo

    call rain_check_and_update(rho, l_qr, qr1d, nr1d, rr, nr, qrten, nrten, ilamr, mvd_r, dt, odt)

    call snow_check_and_update(rho, l_qs, qs1d, rs, qsten, dt, odt)
    do k = 1, nz
      if (l_qs(k)) then
        tc0 = min(-0.1, temp(k)-t0)
        call snow_moments(rs=rs(k), tc=tc0, &
          smob=smob(k), smoc=smoc(k), smo2=smo2(k), smoz=smoz(k))
      endif
    enddo

    ! same first-step graupel number/volume initialization as tempo_main
    if (hail_aware .and. present(is_first_step)) then
      if (is_first_step) then
        if (sum(qg1d) > r1 .and. sum(ng1d) < eps .and. sum(qb1d) < eps) then
          call graupel_init(rho, qg1d, ng1d, qb1d)
        endif
      endif
    endif

    if (hail_aware) then
      call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=qg1d, ng1d=ng1d, &
        qb1d=qb1d, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
        qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)
    else
      call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=qg1d, &
        rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
        qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)
    endif

    ! split hail from graupel as at the start of tempo_main
    qh1d = 0._wp
    l_qh = .false.
    if (tempo_cfgs%hailhyperaware_flag) then
      cf_rh = 1._wp; above_cloud_fraction_rh = .false.
      call thermo_vars(qv, temp, pres, rho, rhof, rhof2, qvs, delqvs, qvsi, &
        satw, sati, ssatw, ssati, diffu, visco, vsc2, ocp, lvap, tcond, lvt2, &
        supersaturated, cf_rh, above_cloud_fraction_rh)
      call compute_hail_fraction(l_qg, qg1d, mvd_g, idx_bg, qr1d, qc1d, temp, &
        tcond, diffu, delqvs, qh1d, hail_fraction)
    endif

    call hail_check_and_update(rho, l_qh, qh1d, rh, nh, qhten, ilamh, dt, odt)

    if (any(l_qh)) then
      do k = 1, nz
        if (l_qh(k)) then
          qg1d(k) = qg1d(k) - qh1d(k)
          if (hail_aware) then
            ng1d(k) = ng1d(k) - nh(k)/rho(k)
            qb1d(k) = qb1d(k) - qh1d(k)*meters3_to_liters/rho_g(nrhg)
          endif
          qgten(k) = 0._wp
          ngten(k) = 0._wp
          qbten(k) = 0._wp
        endif
      enddo
      if (hail_aware) then
        call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=qg1d, ng1d=ng1d, &
          qb1d=qb1d, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
          qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)
      else
        call graupel_check_and_update(rho=rho, l_qg=l_qg, qg1d=qg1d, &
          rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
          qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)
      endif
    endif

    dbz = -35._wp
    call reflectivity_10cm(tempo_cfgs%refl10cm_from_melting_flag, &
      temp, l_qr, rr, nr, ilamr, &
      l_qs, rs, smoc, smob, smoz, l_qg, rg, ng, idx_bg, ilamg, l_qh, nh, ilamh, &
      dbz)
  end subroutine tempo_diagnose_refl_1d

end module module_mp_tempo_main
