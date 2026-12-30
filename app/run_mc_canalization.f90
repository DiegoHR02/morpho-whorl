! ==============================================================================
! Program: run_mc_canalization
! Purpose: Study 3 (+ Study 2 Silene coeli-rosa check) — Focused Metropolis MC
!          sweep quantifying developmental noise buffering (mechanical
!          canalization): Shannon entropy H(M), merosity variance Var(M),
!          modal probability P_max, divergence dispersion SD(dtheta_23), and
!          aestivation polymorphism (EIEIA quincuncial vs. EIEI vs. others)
!          across noise levels beta_mc in [1e2, 1e4] around the 4 <-> 5
!          boundary, comparing uncoupled Kitazawa & Fujimoto (2015, 2020)
!          against 3D morphoelastic contact (closed bud vs. open petal).
!
! Exports:
!   1. data/study3_mc_canalization.csv  (alpha=2.0 map across 4<->5 & bud zone)
!   2. data/study3_mc_silene_poly.csv   (Silene coeli-rosa alpha=3.0 + alpha=0.5)
! ==============================================================================
program run_mc_canalization
  use omp_lib,         only: omp_get_wtime, omp_get_max_threads
  use mod_kinds,       only: wp, i32, i64, output_unit
  use mod_params,      only: sim_params_t
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl
  implicit none (type, external)

  real(wp) :: t0, t1
  character(len=32) :: arg1

  t0 = omp_get_wtime()
  arg1 = ''
  if (command_argument_count() >= 1_i32) call get_command_argument(1_i32, arg1)
  write (output_unit, '(a,i0,a)') &
    '=== LAUNCHING STUDY 3: MC ENTROPY & AESTIVATION CANALIZATION (', &
    omp_get_max_threads(), ' OpenMP threads) ==='

  if (trim(arg1) /= '--part-b') call run_boundary_canalization_map()
  call run_silene_and_polymorphism_map()

  t1 = omp_get_wtime()
  write (output_unit, '(a,f6.2,a)') '=== STUDY 3 COMPLETED IN ', t1 - t0, ' s ==='

contains

  pure subroutine init_mc_params(p, R0, V_tau, alpha, lam_ini, lam_g, &
                                 a0, b0, t0, r_core, bg, kc, couple_ini, beta_mc, sig_t)
    type(sim_params_t), intent(out) :: p
    real(wp),           intent(in)  :: R0, V_tau, alpha, lam_ini, lam_g
    real(wp),           intent(in)  :: a0, b0, t0, r_core, bg, kc, beta_mc, sig_t
    logical,            intent(in)  :: couple_ini

    p%phyllo%R0            = R0
    p%phyllo%V_tau         = V_tau
    p%phyllo%lambda_ini    = lam_ini
    p%phyllo%lambda_g      = lam_g
    p%phyllo%alpha         = alpha
    p%phyllo%max_primordia = 12_i32
    p%phyllo%angle_samples = 720_i32
    p%phyllo%sym_break_eps = 1.0e-10_wp

    p%shell%a0           = a0
    p%shell%b0           = b0
    p%shell%t0           = t0
    p%shell%nu           = 0.3_wp
    p%shell%kappa_x0_bar = 0.80_wp
    p%shell%kappa_y0_bar = 1.00_wp
    p%shell%psi0         = 0.20_wp
    p%shell%r_core       = r_core
    p%shell%tau_g        = 1.5_wp
    p%shell%phi0         = 0.30_wp
    p%shell%beta_g_max   = bg
    p%shell%n_axial      = 4_i32

    p%contact%k_contact  = kc
    p%contact%gamma_exp  = 3.0_wp
    p%contact%couple_ini = couple_ini

    p%integ%mode             = 'mc'
    p%integ%beta_mc          = beta_mc
    p%integ%sigma_r          = 0.05_wp
    p%integ%sigma_theta      = sig_t
    p%integ%deterministic_mc = .false.
  end subroutine init_mc_params

  ! ----------------------------------------------------------------------------
  ! Compute exact entropy H(M), variance Var(M), modal P_max, aestivation
  ! statistics, and angular SD over an ensemble of N_REPS MC realizations.
  ! ----------------------------------------------------------------------------
  pure subroutine summarize_ensemble(m_arr, quinc_arr, cont_arr, eiei_arr, &
                                     dth23_arr, spread_arr, ec_arr,        &
                                     H_nats, H_bits, var_all, var_whorl,   &
                                     mean_M_whorl, p_max, mode_M,          &
                                     p0, p2, p3, p4, p5, p6p,              &
                                     p_quinc_all, p_quinc_m5, p_eiei_m4, p_cont, &
                                     mean_dth23, sd_dth23, mean_spread, mean_ec)
    integer(i32), intent(in)  :: m_arr(:)
    logical,      intent(in)  :: quinc_arr(:), cont_arr(:), eiei_arr(:)
    real(wp),     intent(in)  :: dth23_arr(:), spread_arr(:), ec_arr(:)
    real(wp),     intent(out) :: H_nats, H_bits, var_all, var_whorl, mean_M_whorl, p_max
    integer(i32), intent(out) :: mode_M
    real(wp),     intent(out) :: p0, p2, p3, p4, p5, p6p
    real(wp),     intent(out) :: p_quinc_all, p_quinc_m5, p_eiei_m4, p_cont
    real(wp),     intent(out) :: mean_dth23, sd_dth23, mean_spread, mean_ec

    integer(i32) :: n, i, m, cnt(0:12), n_wh, n_m5, n_m4
    real(wp) :: inv_n, pk, mu_all, ss_all, ss_wh, ss_dth

    n     = size(m_arr)
    inv_n = 1.0_wp / real(n, wp)
    cnt   = 0_i32
    do i = 1_i32, n
      m = min(12_i32, max(0_i32, m_arr(i)))
      cnt(m) = cnt(m) + 1_i32
    end do

    H_nats = 0.0_wp
    p_max  = 0.0_wp
    mode_M = 0_i32
    do m = 0_i32, 12_i32
      if (cnt(m) > 0_i32) then
        pk = real(cnt(m), wp) * inv_n
        H_nats = H_nats - pk * log(pk)
        if (pk > p_max) then
          p_max  = pk
          mode_M = m
        end if
      end if
    end do
    H_bits = H_nats / log(2.0_wp)

    p0  = real(cnt(0), wp) * inv_n
    p2  = real(cnt(2), wp) * inv_n
    p3  = real(cnt(3), wp) * inv_n
    p4  = real(cnt(4), wp) * inv_n
    p5  = real(cnt(5), wp) * inv_n
    p6p = real(sum(cnt(6:12)), wp) * inv_n

    mu_all = real(sum(m_arr), wp) * inv_n
    ss_all = 0.0_wp
    do i = 1_i32, n
      ss_all = ss_all + (real(m_arr(i), wp) - mu_all)**2
    end do
    var_all = ss_all * inv_n

    n_wh = count(m_arr > 0_i32)
    if (n_wh > 0_i32) then
      mean_M_whorl = real(sum(m_arr, mask=(m_arr > 0_i32)), wp) / real(n_wh, wp)
      ss_wh = 0.0_wp
      do i = 1_i32, n
        if (m_arr(i) > 0_i32) ss_wh = ss_wh + (real(m_arr(i), wp) - mean_M_whorl)**2
      end do
      var_whorl = ss_wh / real(n_wh, wp)
    else
      mean_M_whorl = 0.0_wp
      var_whorl    = 0.0_wp
    end if

    n_m5 = cnt(5)
    n_m4 = cnt(4)
    p_quinc_all = real(count(quinc_arr), wp) * inv_n
    p_quinc_m5  = merge(real(count(quinc_arr), wp) / real(max(1_i32, n_m5), wp), 0.0_wp, n_m5 > 0_i32)
    p_eiei_m4   = merge(real(count(eiei_arr), wp)  / real(max(1_i32, n_m4), wp), 0.0_wp, n_m4 > 0_i32)
    p_cont      = real(count(cont_arr), wp) * inv_n

    mean_dth23 = sum(dth23_arr) * inv_n
    ss_dth     = 0.0_wp
    do i = 1_i32, n
      ss_dth = ss_dth + (dth23_arr(i) - mean_dth23)**2
    end do
    sd_dth23    = sqrt(ss_dth * inv_n)
    mean_spread = sum(spread_arr) * inv_n
    mean_ec     = sum(ec_arr) * inv_n
  end subroutine summarize_ensemble

  ! ----------------------------------------------------------------------------
  ! Part A: 11 R0/(V*tau) x 5 beta_mc x 5 regimes x 40 MC replicates = 11,000 runs
  ! ----------------------------------------------------------------------------
  subroutine run_boundary_canalization_map()
    integer(i32), parameter :: N_RAT  = 11_i32
    integer(i32), parameter :: N_BETA = 5_i32
    integer(i32), parameter :: N_REG  = 5_i32
    integer(i32), parameter :: N_REPS = 40_i32

    real(wp), parameter :: RAT_LIST(N_RAT) = &
      [1.80_wp, 2.20_wp, 2.45_wp, 2.55_wp, 2.75_wp, 3.33_wp, 4.20_wp, 5.50_wp, 7.30_wp, 9.50_wp, 11.50_wp]
    real(wp), parameter :: BETA_LIST(N_BETA) = [1.0e2_wp, 3.0e2_wp, 1.0e3_wp, 3.0e3_wp, 1.0e4_wp]
    character(len=16), parameter :: REG_NAME(N_REG) = &
      ['Ctrl_kc0        ', 'Bud_kc50_cpl    ', 'Bud_kc200_cpl   ', 'Open_kc200_cpl  ', 'Bud_kc200_post  ']
    real(wp), parameter :: REG_KC(N_REG) = [0.0_wp, 50.0_wp, 200.0_wp, 200.0_wp, 200.0_wp]
    real(wp), parameter :: REG_BG(N_REG) = [0.2_wp,  0.2_wp,   0.2_wp,   2.5_wp,   0.2_wp]
    logical,  parameter :: REG_CI(N_REG) = [.false., .true., .true., .true., .false.]

    integer(i32), allocatable :: m_out(:,:,:,:)
    logical,      allocatable :: q_out(:,:,:,:), c_out(:,:,:,:), e4_out(:,:,:,:)
    real(wp),     allocatable :: dth_out(:,:,:,:), spr_out(:,:,:,:), ec_out(:,:,:,:)
    integer(i32) :: n_tot, idx, irg, ib, ir, irep, u, ios, mode_M
    real(wp) :: t0, t1, H_n, H_b, va, vw, mw, pm, p0, p2, p3, p4, p5, p6p
    real(wp) :: pqa, pq5, pe4, pc, mdth, sdth, mspr, mec
    character(len=256) :: errmsg

    allocate(m_out(N_REPS, N_RAT, N_BETA, N_REG),  q_out(N_REPS, N_RAT, N_BETA, N_REG),  &
             c_out(N_REPS, N_RAT, N_BETA, N_REG),  e4_out(N_REPS, N_RAT, N_BETA, N_REG), &
             dth_out(N_REPS, N_RAT, N_BETA, N_REG), spr_out(N_REPS, N_RAT, N_BETA, N_REG), &
             ec_out(N_REPS, N_RAT, N_BETA, N_REG))

    t0    = omp_get_wtime()
    n_tot = N_REG * N_BETA * N_RAT * N_REPS

    !$omp parallel do default(none) &
    !$omp   shared(m_out, q_out, c_out, e4_out, dth_out, spr_out, ec_out, n_tot) &
    !$omp   private(idx, irg, ib, ir, irep) schedule(dynamic, 8)
    do idx = 1_i32, n_tot
      block
        type(sim_params_t) :: p
        type(sim_result_t) :: res
        type(whorl_diag_t) :: diag
        integer(i32) :: rem
        integer(i64) :: seed_val

        rem  = idx - 1_i32
        irg  = rem / (N_BETA * N_RAT * N_REPS) + 1_i32
        rem  = mod(rem, N_BETA * N_RAT * N_REPS)
        ib   = rem / (N_RAT * N_REPS) + 1_i32
        rem  = mod(rem, N_RAT * N_REPS)
        ir   = rem / N_REPS + 1_i32
        irep = mod(rem, N_REPS) + 1_i32

        call init_mc_params(p, 20.0_wp, 20.0_wp / RAT_LIST(ir), 2.0_wp, 10.0_wp, 10.0_wp, &
                            60.0_wp, 20.0_wp, 2.0_wp, 8.0_wp,                             &
                            REG_BG(irg), REG_KC(irg), REG_CI(irg), BETA_LIST(ib), 0.05_wp)
        seed_val = 20260601_i64 + int(irg,i64)*1000003_i64 + int(ib,i64)*10007_i64 + &
                   int(ir,i64)*313_i64 + int(irep,i64)*19_i64
        call run_simulation(p, res, seed_override=seed_val)
        call analyze_whorl(p, res, diag)

        m_out(irep, ir, ib, irg)   = diag%merosity
        q_out(irep, ir, ib, irg)   = diag%is_quincuncial
        c_out(irep, ir, ib, irg)   = diag%is_contort
        e4_out(irep, ir, ib, irg)  = (diag%merosity == 4_i32 .and. &
                                      diag%n_external == 2_i32 .and. diag%n_internal == 2_i32)
        dth_out(irep, ir, ib, irg) = diag%dtheta_23_deg
        spr_out(irep, ir, ib, irg) = diag%whorl_radial_spread
        ec_out(irep, ir, ib, irg)  = diag%e_contact_max
      end block
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()

    open (newunit=u, file='data/study3_mc_canalization.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write study3_mc_canalization.csv'

    write (u, '(a)') 'regime,k_contact,beta_g_max,couple_ini,beta_mc,R0_over_Vtau,n_reps,' // &
                     'H_nats,H_bits,var_M_all,var_M_whorl,mean_M_whorl,P_max,mode_M,' //     &
                     'P_M0,P_M2,P_M3,P_M4,P_M5,P_M6plus,' //                                 &
                     'P_quinc_all,P_quinc_given_M5,P_EIEI_given_M4,P_contort,' //            &
                     'mean_dth23_deg,sd_dth23_deg,mean_whorl_spread,mean_Ec_max'

    write (output_unit, '(a,i0,a,f6.2,a)') &
      '--- PART A: BOUNDARY CANALIZATION MAP (', n_tot, ' MC runs in ', t1 - t0, ' s) ---'

    do ib = 1_i32, N_BETA
      do ir = 1_i32, N_RAT
        do irg = 1_i32, N_REG
          call summarize_ensemble(m_out(:,ir,ib,irg), q_out(:,ir,ib,irg), c_out(:,ir,ib,irg), &
                                  e4_out(:,ir,ib,irg), dth_out(:,ir,ib,irg), spr_out(:,ir,ib,irg), &
                                  ec_out(:,ir,ib,irg), H_n, H_b, va, vw, mw, pm, mode_M,      &
                                  p0, p2, p3, p4, p5, p6p, pqa, pq5, pe4, pc, mdth, sdth, mspr, mec)

          write (u, '(a,a,f6.1,a,f5.2,a,l1,a,es10.2,a,f6.2,a,i0,6(a,es13.5),a,i0,14(a,es13.5))') &
            trim(REG_NAME(irg)), ',', REG_KC(irg), ',', REG_BG(irg), ',', REG_CI(irg), ',', &
            BETA_LIST(ib), ',', RAT_LIST(ir), ',', N_REPS, ',', H_n, ',', H_b, ',', va, ',', &
            vw, ',', mw, ',', pm, ',', mode_M, ',', p0, ',', p2, ',', p3, ',', p4, ',', p5, &
            ',', p6p, ',', pqa, ',', pq5, ',', pe4, ',', pc, ',', mdth, ',', sdth, ',', mspr, ',', mec
        end do
      end do
    end do
    close (u)
    write (output_unit, '(a)') 'Wrote: data/study3_mc_canalization.csv'
  end subroutine run_boundary_canalization_map

  ! ----------------------------------------------------------------------------
  ! Part B: Silene coeli-rosa empirical calibration (alpha=3.0, R0=30, lam=20)
  !         and alpha=0.5 polymorphism zone across beta_mc in [1e2, 1e4].
  ! ----------------------------------------------------------------------------
  subroutine run_silene_and_polymorphism_map()
    integer(i32), parameter :: N_SCEN = 2_i32
    integer(i32), parameter :: N_BETA = 5_i32
    integer(i32), parameter :: N_REG  = 4_i32
    integer(i32), parameter :: N_REPS = 40_i32

    real(wp), parameter :: BETA_LIST(N_BETA) = [1.0e2_wp, 3.0e2_wp, 1.0e3_wp, 3.0e3_wp, 1.0e4_wp]
    character(len=16), parameter :: SCEN_NAME(N_SCEN) = ['Silene_a3.0     ', 'Polymorph_a0.5  ']
    character(len=16), parameter :: REG_NAME(N_REG)   = &
      ['Ctrl_kc0        ', 'Bud_kc50_cpl    ', 'Bud_kc200_cpl   ', 'Open_kc200_cpl  ']
    real(wp), parameter :: REG_KC(N_REG) = [0.0_wp, 50.0_wp, 200.0_wp, 200.0_wp]
    real(wp), parameter :: REG_BG(N_REG) = [0.2_wp,  0.2_wp,   0.2_wp,   2.5_wp]
    logical,  parameter :: REG_CI(N_REG) = [.false., .true., .true., .true.]

    integer(i32) :: m_out(N_REPS, N_BETA, N_REG, N_SCEN)
    logical      :: q_out(N_REPS, N_BETA, N_REG, N_SCEN), c_out(N_REPS, N_BETA, N_REG, N_SCEN)
    logical      :: e4_out(N_REPS, N_BETA, N_REG, N_SCEN)
    real(wp)     :: dth_out(N_REPS, N_BETA, N_REG, N_SCEN), spr_out(N_REPS, N_BETA, N_REG, N_SCEN)
    real(wp)     :: ec_out(N_REPS, N_BETA, N_REG, N_SCEN)
    integer(i32) :: n_tot, idx, isc, irg, ib, irep, u, ios, mode_M
    real(wp) :: t0, t1, H_n, H_b, va, vw, mw, pm, p0, p2, p3, p4, p5, p6p
    real(wp) :: pqa, pq5, pe4, pc, mdth, sdth, mspr, mec
    character(len=256) :: errmsg

    t0    = omp_get_wtime()
    n_tot = N_SCEN * N_REG * N_BETA * N_REPS

    !$omp parallel do default(none) &
    !$omp   shared(m_out, q_out, c_out, e4_out, dth_out, spr_out, ec_out, n_tot) &
    !$omp   private(idx, isc, irg, ib, irep) schedule(dynamic, 4)
    do idx = 1_i32, n_tot
      block
        type(sim_params_t) :: p
        type(sim_result_t) :: res
        type(whorl_diag_t) :: diag
        integer(i32) :: rem
        integer(i64) :: seed_val

        rem  = idx - 1_i32
        isc  = rem / (N_REG * N_BETA * N_REPS) + 1_i32
        rem  = mod(rem, N_REG * N_BETA * N_REPS)
        irg  = rem / (N_BETA * N_REPS) + 1_i32
        rem  = mod(rem, N_BETA * N_REPS)
        ib   = rem / N_REPS + 1_i32
        irep = mod(rem, N_REPS) + 1_i32

        if (isc == 1_i32) then
          ! Silene coeli-rosa (Kitazawa 2015 Fig. 4: R0=30, V*tau=12, alpha=3.0, lam=20)
          ! Scaled 1.5x petal geometry (a0=90, b0=30, t0=3.0, r_core=12.0) preserving exact b0/R0=1
          call init_mc_params(p, 30.0_wp, 12.0_wp, 3.0_wp, 20.0_wp, 20.0_wp, &
                              90.0_wp, 30.0_wp, 3.0_wp, 12.0_wp,            &
                              REG_BG(irg), REG_KC(irg), REG_CI(irg), BETA_LIST(ib), 0.15_wp)
        else
          ! Polymorphic high-crowding alpha=0.5, R0/(V*tau)=7.30 (M=8 vs M=4 vs M=5 zone)
          call init_mc_params(p, 20.0_wp, 20.0_wp/7.30_wp, 0.5_wp, 10.0_wp, 10.0_wp, &
                              60.0_wp, 20.0_wp, 2.0_wp, 8.0_wp,                      &
                              REG_BG(irg), REG_KC(irg), REG_CI(irg), BETA_LIST(ib), 0.05_wp)
        end if

        seed_val = 20260701_i64 + int(isc,i64)*2000003_i64 + int(irg,i64)*10007_i64 + &
                   int(ib,i64)*313_i64 + int(irep,i64)*29_i64
        call run_simulation(p, res, seed_override=seed_val)
        call analyze_whorl(p, res, diag)

        m_out(irep, ib, irg, isc)   = diag%merosity
        q_out(irep, ib, irg, isc)   = diag%is_quincuncial
        c_out(irep, ib, irg, isc)   = diag%is_contort
        e4_out(irep, ib, irg, isc)  = (diag%merosity == 4_i32 .and. &
                                       diag%n_external == 2_i32 .and. diag%n_internal == 2_i32)
        dth_out(irep, ib, irg, isc) = diag%dtheta_23_deg
        spr_out(irep, ib, irg, isc) = diag%whorl_radial_spread
        ec_out(irep, ib, irg, isc)  = diag%e_contact_max
      end block
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()

    open (newunit=u, file='data/study3_mc_silene_poly.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write study3_mc_silene_poly.csv'

    write (u, '(a)') 'scenario,regime,k_contact,beta_g_max,couple_ini,beta_mc,n_reps,' // &
                     'H_nats,H_bits,var_M_all,var_M_whorl,mean_M_whorl,P_max,mode_M,' // &
                     'P_M0,P_M2,P_M3,P_M4,P_M5,P_M6plus,' //                             &
                     'P_quinc_all,P_quinc_given_M5,P_EIEI_given_M4,P_contort,' //        &
                     'mean_dth23_deg,sd_dth23_deg,mean_whorl_spread,mean_Ec_max'

    write (output_unit, '(a,i0,a,f6.2,a)') &
      '--- PART B: SILENE & POLYMORPHISM MAP (', n_tot, ' MC runs in ', t1 - t0, ' s) ---'

    do isc = 1_i32, N_SCEN
      do ib = 1_i32, N_BETA
        do irg = 1_i32, N_REG
          call summarize_ensemble(m_out(:,ib,irg,isc), q_out(:,ib,irg,isc), c_out(:,ib,irg,isc), &
                                  e4_out(:,ib,irg,isc), dth_out(:,ib,irg,isc), spr_out(:,ib,irg,isc), &
                                  ec_out(:,ib,irg,isc), H_n, H_b, va, vw, mw, pm, mode_M,        &
                                  p0, p2, p3, p4, p5, p6p, pqa, pq5, pe4, pc, mdth, sdth, mspr, mec)

          write (u, '(a,a,a,a,f6.1,a,f5.2,a,l1,a,es10.2,a,i0,6(a,es13.5),a,i0,14(a,es13.5))') &
            trim(SCEN_NAME(isc)), ',', trim(REG_NAME(irg)), ',', REG_KC(irg), ',', &
            REG_BG(irg), ',', REG_CI(irg), ',', BETA_LIST(ib), ',', N_REPS, ',',   &
            H_n, ',', H_b, ',', va, ',', vw, ',', mw, ',', pm, ',', mode_M, ',',   &
            p0, ',', p2, ',', p3, ',', p4, ',', p5, ',', p6p, ',', pqa, ',', pq5,  &
            ',', pe4, ',', pc, ',', mdth, ',', sdth, ',', mspr, ',', mec
        end do
      end do
    end do
    close (u)
    write (output_unit, '(a)') 'Wrote: data/study3_mc_silene_poly.csv'
  end subroutine run_silene_and_polymorphism_map

end program run_mc_canalization
