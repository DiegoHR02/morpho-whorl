! ==============================================================================
! Program: run_sensitivity_suite
! Purpose: Referee-grade numerical convergence, physical invariance, and
!          stochastic Metropolis MC phase-transition suite.
!
! Exports 5 clean, pure-data CSV files:
!   1. data/sens_convergence.csv       — (n_axial x steps_per_plasto) convergence
!   2. data/sens_gamma_hertz.csv       — gamma=2.5 (Hertzian) vs gamma=3.0 (cubic)
!   3. data/sens_psi0.csv              — basal tilt angle psi0 in [0.10, 0.35] rad
!   4. data/sens_mc_fvk_transect.csv   — 27-pt x 30-rep MC curve across beta_g*
!   5. data/sens_mc_temperature.csv    — thermal noise beta_mc in [1e2, 1e5]
! ==============================================================================
program run_sensitivity_suite
  use omp_lib,         only: omp_get_wtime, omp_get_max_threads
  use mod_kinds,       only: wp, i32, i64, output_unit
  use mod_params,      only: sim_params_t
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl
  implicit none (type, external)

  real(wp) :: t_all0, t_all1

  t_all0 = omp_get_wtime()
  write (output_unit, '(a,i0,a)') &
    '=== LAUNCHING SENSITIVITY & INVARIANCE SUITE (', omp_get_max_threads(), ' OpenMP threads) ==='

  call run_convergence_audit()
  call run_gamma_hertz_audit()
  call run_psi0_audit()
  call run_mc_fvk_transect()
  call run_mc_temperature_audit()

  t_all1 = omp_get_wtime()
  write (output_unit, '(a,f7.2,a)') '=== ALL 5 SENSITIVITY AUDITS COMPLETED IN ', t_all1 - t_all0, ' s ==='

contains

  pure subroutine init_v2_base(p, r0_over_vt, alpha, beta_g, k_c, couple_ini)
    type(sim_params_t), intent(out) :: p
    real(wp),           intent(in)  :: r0_over_vt, alpha, beta_g, k_c
    logical,            intent(in)  :: couple_ini

    p%phyllo%R0            = 20.0_wp
    p%phyllo%V_tau         = 20.0_wp / r0_over_vt
    p%phyllo%lambda_ini    = 10.0_wp
    p%phyllo%lambda_g      = 10.0_wp
    p%phyllo%alpha         = alpha
    p%phyllo%max_primordia = 12_i32
    p%phyllo%angle_samples = 720_i32
    p%phyllo%sym_break_eps = 1.0e-10_wp

    p%shell%a0           = 60.0_wp
    p%shell%b0           = 20.0_wp
    p%shell%t0           = 2.0_wp
    p%shell%nu           = 0.3_wp
    p%shell%kappa_x0_bar = 0.80_wp
    p%shell%kappa_y0_bar = 1.00_wp
    p%shell%psi0         = 0.20_wp
    p%shell%r_core       = 8.0_wp
    p%shell%tau_g        = 1.5_wp
    p%shell%phi0         = 0.30_wp
    p%shell%beta_g_max   = beta_g
    p%shell%n_axial      = 4_i32

    p%contact%k_contact  = k_c
    p%contact%gamma_exp  = 3.0_wp
    p%contact%couple_ini = couple_ini

    p%integ%mode             = 'rk4'
    p%integ%steps_per_plasto = 80_i32
    p%integ%mu_r             = 1.0_wp
    p%integ%mu_theta         = 1.0_wp
    p%integ%beta_mc          = 1.0e4_wp
    p%integ%sigma_r          = 0.05_wp
    p%integ%sigma_theta      = 0.05_wp
    p%integ%deterministic_mc = .false.
  end subroutine init_v2_base

  ! ----------------------------------------------------------------------------
  ! Audit 1: Numerical convergence across n_axial in {4, 6, 8} and
  !          steps_per_plasto in {40, 80, 160} on 61-pt R0/(V*tau) transects.
  ! ----------------------------------------------------------------------------
  subroutine run_convergence_audit()
    integer(i32), parameter :: N_RAT = 61_i32
    integer(i32), parameter :: N_CFG = 9_i32
    integer(i32), parameter :: AX_LIST(N_CFG) = [4, 4, 4, 6, 6, 6, 8, 8, 8]
    integer(i32), parameter :: ST_LIST(N_CFG) = [40, 80, 160, 40, 80, 160, 40, 80, 160]
    real(wp),     parameter :: BG_LIST(2)     = [0.20_wp, 2.50_wp]

    real(wp)     :: ratios(N_RAT)
    integer(i32) :: M_grid(N_RAT, N_CFG, 2)
    real(wp)     :: B5_grid(N_RAT, N_CFG, 2), dth_grid(N_RAT, N_CFG, 2), ec_grid(N_RAT, N_CFG, 2)
    integer(i32) :: ir, ic, ib, idx, n_tot, u, ios, n_match, m2, m4, m5
    real(wp)     :: frac, max_db5, max_ddth, max_dec, t0, t1
    character(len=256) :: errmsg

    t0 = omp_get_wtime()
    do ir = 1_i32, N_RAT
      frac = real(ir - 1_i32, wp) / real(N_RAT - 1_i32, wp)
      ratios(ir) = 1.0_wp * (12.0_wp ** frac)
    end do

    n_tot = N_RAT * N_CFG * 2_i32
    !$omp parallel do default(none) shared(ratios, M_grid, B5_grid, dth_grid, ec_grid, n_tot) &
    !$omp   private(idx, ib, ic, ir) schedule(dynamic, 4)
    do idx = 1_i32, n_tot
      block
        type(sim_params_t) :: p
        type(sim_result_t) :: res
        type(whorl_diag_t) :: diag
        integer(i32) :: rem

        rem = idx - 1_i32
        ib  = rem / (N_CFG * N_RAT) + 1_i32
        rem = mod(rem, N_CFG * N_RAT)
        ic  = rem / N_RAT + 1_i32
        ir  = mod(rem, N_RAT) + 1_i32

        call init_v2_base(p, ratios(ir), 2.0_wp, BG_LIST(ib), 200.0_wp, .true.)
        p%shell%n_axial          = AX_LIST(ic)
        p%integ%steps_per_plasto = ST_LIST(ic)
        call run_simulation(p, res)
        call analyze_whorl(p, res, diag)

        M_grid(ir, ic, ib)   = diag%merosity
        B5_grid(ir, ic, ib)  = diag%b5_tot
        dth_grid(ir, ic, ib) = diag%dtheta_23_deg
        ec_grid(ir, ic, ib)  = diag%e_contact_max
      end block
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()

    open (newunit=u, file='data/sens_convergence.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write sens_convergence.csv'
    write (u, '(a)') 'regime,beta_g_max,n_axial,steps_per_plasto,M2_cnt,M4_cnt,M5_cnt,' // &
                     'match_vs_finest_pct,max_abs_dB5,max_abs_ddth23_deg,max_rel_dEc'

    write (output_unit, '(a,f6.2,a)') '--- [1] CONVERGENCE AUDIT (', t1 - t0, ' s) ---'
    do ib = 1_i32, 2_i32
      do ic = 1_i32, N_CFG
        n_match  = count(M_grid(:, ic, ib) == M_grid(:, N_CFG, ib))
        m2       = count(M_grid(:, ic, ib) == 2_i32)
        m4       = count(M_grid(:, ic, ib) == 4_i32)
        m5       = count(M_grid(:, ic, ib) == 5_i32)
        max_db5  = maxval(abs(B5_grid(:, ic, ib) - B5_grid(:, N_CFG, ib)))
        max_ddth = maxval(abs(dth_grid(:, ic, ib) - dth_grid(:, N_CFG, ib)))
        max_dec  = maxval(abs(ec_grid(:, ic, ib) - ec_grid(:, N_CFG, ib))) / &
                   max(1.0e-12_wp, maxval(ec_grid(:, N_CFG, ib)))

        write (u, '(a,a,f6.2,a,i0,a,i0,3(a,i0),a,f7.2,3(a,es13.5))') &
          merge('Bud ', 'Open', ib == 1_i32), ',', BG_LIST(ib), ',', AX_LIST(ic), ',', ST_LIST(ic), &
          ',', m2, ',', m4, ',', m5, ',', 100.0_wp * real(n_match, wp) / real(N_RAT, wp), &
          ',', max_db5, ',', max_ddth, ',', max_dec

        if (ic == 2_i32 .or. ic == 5_i32 .or. ic == 8_i32 .or. ic == 9_i32) then
          write (output_unit, '(a,a,i0,a,i3,a,i2,a,i2,a,f6.1,a,es9.2,a,f5.2,a)') &
            '  ', merge('Bud ', 'Open', ib == 1_i32), AX_LIST(ic), 'x', ST_LIST(ic), &
            ': M4=', m4, ', M5=', m5, ' | match=', 100.0_wp*real(n_match,wp)/real(N_RAT,wp), &
            '% | max|dB5|=', max_db5, ', max|ddth|=', max_ddth, ' deg'
        end if
      end do
    end do
    close (u)
  end subroutine run_convergence_audit

  ! ----------------------------------------------------------------------------
  ! Audit 2: Contact-law invariance — Hertzian gamma = 2.5 vs C^2 cubic gamma = 3.0
  !          across beta_g_max in [0, 3] (31 pts) x 61 R0/(V*tau) at alpha = 2.0.
  ! ----------------------------------------------------------------------------
  subroutine run_gamma_hertz_audit()
    integer(i32), parameter :: N_RAT = 61_i32, N_BG = 31_i32
    real(wp),     parameter :: GAM_LIST(2) = [3.0_wp, 2.5_wp]
    logical,      parameter :: CI_LIST(2)  = [.false., .true.]
    real(wp)     :: ratios(N_RAT), bgs(N_BG)
    integer(i32) :: M_res(N_RAT, N_BG, 4)
    real(wp)     :: B5c_res(N_RAT, N_BG, 4), Ec_res(N_RAT, N_BG, 4)
    integer(i32) :: ir, ib, ic, idx, n_tot, u, ios, m2, m4, m5
    real(wp)     :: frac, t0, t1
    character(len=256) :: errmsg

    t0 = omp_get_wtime()
    do ir = 1_i32, N_RAT
      frac = real(ir - 1_i32, wp) / real(N_RAT - 1_i32, wp)
      ratios(ir) = 1.0_wp * (12.0_wp ** frac)
    end do
    do ib = 1_i32, N_BG
      bgs(ib) = 3.0_wp * real(ib - 1_i32, wp) / real(N_BG - 1_i32, wp)
    end do

    n_tot = N_RAT * N_BG * 4_i32
    !$omp parallel do default(none) shared(ratios, bgs, M_res, B5c_res, Ec_res, n_tot) &
    !$omp   private(idx, ic, ib, ir) schedule(dynamic, 16)
    do idx = 1_i32, n_tot
      block
        type(sim_params_t) :: p
        type(sim_result_t) :: res
        type(whorl_diag_t) :: diag
        integer(i32) :: rem, ig, ici

        rem = idx - 1_i32
        ic  = rem / (N_BG * N_RAT) + 1_i32
        rem = mod(rem, N_BG * N_RAT)
        ib  = rem / N_RAT + 1_i32
        ir  = mod(rem, N_RAT) + 1_i32

        ig  = mod(ic - 1_i32, 2_i32) + 1_i32
        ici = (ic - 1_i32) / 2_i32 + 1_i32

        call init_v2_base(p, ratios(ir), 2.0_wp, bgs(ib), 200.0_wp, CI_LIST(ici))
        p%contact%gamma_exp = GAM_LIST(ig)
        call run_simulation(p, res)
        call analyze_whorl(p, res, diag)

        M_res(ir, ib, ic)   = diag%merosity
        B5c_res(ir, ib, ic) = diag%b5_c
        Ec_res(ir, ib, ic)  = diag%e_contact_max
      end block
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()

    open (newunit=u, file='data/sens_gamma_hertz.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write sens_gamma_hertz.csv'
    write (u, '(a)') 'couple_ini,gamma_exp,beta_g_max,M2_cnt,M4_cnt,M5_cnt,max_Ec,max_abs_B5c'

    write (output_unit, '(a,f6.2,a)') '--- [2] HERTZIAN gamma=2.5 vs CUBIC gamma=3.0 (', t1 - t0, ' s) ---'
    do ic = 1_i32, 4_i32
      block
        integer(i32) :: ig, ici
        ig  = mod(ic - 1_i32, 2_i32) + 1_i32
        ici = (ic - 1_i32) / 2_i32 + 1_i32
        do ib = 1_i32, N_BG
          m2 = count(M_res(:, ib, ic) == 2_i32)
          m4 = count(M_res(:, ib, ic) == 4_i32)
          m5 = count(M_res(:, ib, ic) == 5_i32)
          write (u, '(l1,a,f4.1,a,f6.2,3(a,i0),2(a,es13.5))') &
            CI_LIST(ici), ',', GAM_LIST(ig), ',', bgs(ib), ',', m2, ',', m4, ',', m5, &
            ',', maxval(Ec_res(:, ib, ic)), ',', maxval(abs(B5c_res(:, ib, ic)))
        end do
        write (output_unit, '(a,l1,a,f3.1,a,i2,a,i2,a,i2,a,i2,a,i2,a,i2)') &
          '  cpl_ini=', CI_LIST(ici), ', gamma=', GAM_LIST(ig), &
          ' | Bud(0.2): M2=', count(M_res(:,3,ic)==2), ', M4=', count(M_res(:,3,ic)==4), &
          ', M5=', count(M_res(:,3,ic)==5), &
          ' -> Open(2.5): M2=', count(M_res(:,26,ic)==2), ', M4=', count(M_res(:,26,ic)==4), &
          ', M5=', count(M_res(:,26,ic)==5)
      end block
    end do
    close (u)
  end subroutine run_gamma_hertz_audit

  ! ----------------------------------------------------------------------------
  ! Audit 3: Basal tilt angle psi0 in {0.10, 0.15, 0.20, 0.25, 0.30, 0.35} rad
  !          across 61-pt R0/(V*tau) transect (alpha=2.0, kc=200, Bud vs Open).
  ! ----------------------------------------------------------------------------
  subroutine run_psi0_audit()
    integer(i32), parameter :: N_RAT = 61_i32, N_PSI = 6_i32
    real(wp),     parameter :: PSI_LIST(N_PSI) = [0.10_wp, 0.15_wp, 0.20_wp, 0.25_wp, 0.30_wp, 0.35_wp]
    real(wp),     parameter :: BG_LIST(2)      = [0.20_wp, 2.50_wp]
    logical,      parameter :: CI_LIST(2)      = [.false., .true.]
    real(wp)     :: ratios(N_RAT)
    integer(i32) :: M_res(N_RAT, N_PSI, 4)
    real(wp)     :: Ec_res(N_RAT, N_PSI, 4), B5c_res(N_RAT, N_PSI, 4)
    integer(i32) :: ir, ip, ic, idx, n_tot, u, ios, m2, m4, m5
    real(wp)     :: frac, t0, t1
    character(len=256) :: errmsg

    t0 = omp_get_wtime()
    do ir = 1_i32, N_RAT
      frac = real(ir - 1_i32, wp) / real(N_RAT - 1_i32, wp)
      ratios(ir) = 1.0_wp * (12.0_wp ** frac)
    end do

    n_tot = N_RAT * N_PSI * 4_i32
    !$omp parallel do default(none) shared(ratios, M_res, Ec_res, B5c_res, n_tot) &
    !$omp   private(idx, ic, ip, ir) schedule(dynamic, 8)
    do idx = 1_i32, n_tot
      block
        type(sim_params_t) :: p
        type(sim_result_t) :: res
        type(whorl_diag_t) :: diag
        integer(i32) :: rem, ib, ici

        rem = idx - 1_i32
        ic  = rem / (N_PSI * N_RAT) + 1_i32
        rem = mod(rem, N_PSI * N_RAT)
        ip  = rem / N_RAT + 1_i32
        ir  = mod(rem, N_RAT) + 1_i32

        ib  = mod(ic - 1_i32, 2_i32) + 1_i32
        ici = (ic - 1_i32) / 2_i32 + 1_i32

        call init_v2_base(p, ratios(ir), 2.0_wp, BG_LIST(ib), 200.0_wp, CI_LIST(ici))
        p%shell%psi0 = PSI_LIST(ip)
        call run_simulation(p, res)
        call analyze_whorl(p, res, diag)

        M_res(ir, ip, ic)   = diag%merosity
        Ec_res(ir, ip, ic)  = diag%e_contact_max
        B5c_res(ir, ip, ic) = diag%b5_c
      end block
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()

    open (newunit=u, file='data/sens_psi0.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write sens_psi0.csv'
    write (u, '(a)') 'couple_ini,beta_g_max,psi0_rad,M2_cnt,M4_cnt,M5_cnt,max_Ec,max_abs_B5c'

    write (output_unit, '(a,f6.2,a)') '--- [3] BASAL TILT psi0 SENSITIVITY (', t1 - t0, ' s) ---'
    do ip = 1_i32, N_PSI
      do ic = 1_i32, 4_i32
        block
          integer(i32) :: ib, ici
          ib  = mod(ic - 1_i32, 2_i32) + 1_i32
          ici = (ic - 1_i32) / 2_i32 + 1_i32
          m2 = count(M_res(:, ip, ic) == 2_i32)
          m4 = count(M_res(:, ip, ic) == 4_i32)
          m5 = count(M_res(:, ip, ic) == 5_i32)
          write (u, '(l1,a,f5.2,a,f5.2,3(a,i0),2(a,es13.5))') &
            CI_LIST(ici), ',', BG_LIST(ib), ',', PSI_LIST(ip), ',', m2, ',', m4, ',', m5, &
            ',', maxval(Ec_res(:, ip, ic)), ',', maxval(abs(B5c_res(:, ip, ic)))
        end block
      end do
      write (output_unit, '(a,f4.2,a,i2,a,i2,a,i2,a,i2)') &
        '  psi0=', PSI_LIST(ip), ' rad (cpl_ini=T): Bud M4=', count(M_res(:,ip,3)==4), &
        ', M5=', count(M_res(:,ip,3)==5), ' | Open M4=', count(M_res(:,ip,4)==4), &
        ', M5=', count(M_res(:,ip,4)==5)
    end do
    close (u)
  end subroutine run_psi0_audit

  ! ----------------------------------------------------------------------------
  ! Audit 4: Full 1D Metropolis MC stochastic phase-transition transect across
  !          beta_g_max in [0.0, 2.6] (27 pts x 30 reps x 2 couple_ini = 1620 MC).
  ! ----------------------------------------------------------------------------
  subroutine run_mc_fvk_transect()
    integer(i32), parameter :: N_BG = 27_i32, N_REPS = 30_i32
    logical,      parameter :: CI_LIST(2) = [.false., .true.]
    real(wp)     :: bgs(N_BG)
    integer(i32) :: rk4_M(N_BG, 2), mc_M(N_REPS, N_BG, 2)
    real(wp)     :: rk4_b5(N_BG, 2), rk4_b5c(N_BG, 2), rk4_kx1(N_BG, 2)
    real(wp)     :: mc_ec(N_REPS, N_BG, 2)
    integer(i32) :: ib, ici, ir, idx, n_tot, u, ios, c2, c4, c5, coth
    real(wp)     :: t0, t1
    character(len=256) :: errmsg

    t0 = omp_get_wtime()
    do ib = 1_i32, N_BG
      bgs(ib) = 0.1_wp * real(ib - 1_i32, wp)
    end do

    ! RK4 reference curve
    do ici = 1_i32, 2_i32
      do ib = 1_i32, N_BG
        block
          type(sim_params_t) :: p
          type(sim_result_t) :: res
          type(whorl_diag_t) :: diag
          call init_v2_base(p, 7.30_wp, 2.0_wp, bgs(ib), 200.0_wp, CI_LIST(ici))
          call run_simulation(p, res)
          call analyze_whorl(p, res, diag)
          rk4_M(ib, ici)   = diag%merosity
          rk4_b5(ib, ici)  = diag%b5_tot
          rk4_b5c(ib, ici) = diag%b5_c
          rk4_kx1(ib, ici) = res%kappa_x_bar(1)
        end block
      end do
    end do

    ! Parallel Metropolis MC ensemble
    n_tot = 2_i32 * N_BG * N_REPS
    !$omp parallel do default(none) shared(bgs, mc_M, mc_ec, n_tot) &
    !$omp   private(idx, ici, ib, ir) schedule(dynamic, 4)
    do idx = 1_i32, n_tot
      block
        type(sim_params_t) :: p
        type(sim_result_t) :: res
        type(whorl_diag_t) :: diag
        integer(i32) :: rem
        integer(i64) :: seed_val

        rem = idx - 1_i32
        ici = rem / (N_BG * N_REPS) + 1_i32
        rem = mod(rem, N_BG * N_REPS)
        ib  = rem / N_REPS + 1_i32
        ir  = mod(rem, N_REPS) + 1_i32

        call init_v2_base(p, 7.30_wp, 2.0_wp, bgs(ib), 200.0_wp, CI_LIST(ici))
        p%integ%mode = 'mc'
        seed_val = 20260401_i64 + int(ici, i64)*100003_i64 + int(ib, i64)*1009_i64 + int(ir, i64)*37_i64
        call run_simulation(p, res, seed_override=seed_val)
        call analyze_whorl(p, res, diag)
        mc_M(ir, ib, ici)  = diag%merosity
        mc_ec(ir, ib, ici) = diag%e_contact_max
      end block
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()

    open (newunit=u, file='data/sens_mc_fvk_transect.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write sens_mc_fvk_transect.csv'
    write (u, '(a)') 'couple_ini,beta_g_max,kappa_x_bar_1,rk4_M,P_M2,P_M4,P_M5,P_other,' // &
                     'rk4_B5_tot,rk4_B5_c,mc_mean_Ec'

    write (output_unit, '(a,f6.2,a)') '--- [4] MC STOCHASTIC FvK TRANSECT (1620 MC runs in ', t1 - t0, ' s) ---'
    do ici = 1_i32, 2_i32
      do ib = 1_i32, N_BG
        c2   = count(mc_M(:, ib, ici) == 2_i32)
        c4   = count(mc_M(:, ib, ici) == 4_i32)
        c5   = count(mc_M(:, ib, ici) == 5_i32)
        coth = N_REPS - (c2 + c4 + c5)
        write (u, '(l1,a,f5.2,a,es13.5,a,i0,4(a,f7.4),3(a,es13.5))') &
          CI_LIST(ici), ',', bgs(ib), ',', rk4_kx1(ib, ici), ',', rk4_M(ib, ici), &
          ',', real(c2,wp)/real(N_REPS,wp), ',', real(c4,wp)/real(N_REPS,wp),     &
          ',', real(c5,wp)/real(N_REPS,wp), ',', real(coth,wp)/real(N_REPS,wp),   &
          ',', rk4_b5(ib, ici), ',', rk4_b5c(ib, ici), ',', sum(mc_ec(:,ib,ici))/real(N_REPS,wp)
      end do
      write (output_unit, '(a,l1,a)') '  couple_ini=', CI_LIST(ici), ' selected points (bg -> P2 / P4 / P5):'
      do ib = 1_i32, N_BG, 4_i32
        write (output_unit, '(a,f4.1,a,f6.3,a,i0,a,f4.2,a,f4.2,a,f4.2)') &
          '    bg=', bgs(ib), ' (kx1=', rk4_kx1(ib,ici), ', RK4=', rk4_M(ib,ici), '): P2=', &
          real(count(mc_M(:,ib,ici)==2),wp)/real(N_REPS,wp), ', P4=', &
          real(count(mc_M(:,ib,ici)==4),wp)/real(N_REPS,wp), ', P5=', &
          real(count(mc_M(:,ib,ici)==5),wp)/real(N_REPS,wp)
      end do
    end do
    close (u)
  end subroutine run_mc_fvk_transect

  ! ----------------------------------------------------------------------------
  ! Audit 5: Thermal noise sensitivity beta_mc in {1e2, 3e2, 1e3, 3e3, 1e4, 1e5}
  !          (30 replicates each) for Bud (bg=0.2) vs Open (bg=2.5), cpl_ini=F/T.
  ! ----------------------------------------------------------------------------
  subroutine run_mc_temperature_audit()
    integer(i32), parameter :: N_T = 6_i32, N_REPS = 30_i32
    real(wp),     parameter :: BETA_LIST(N_T) = [1.0e2_wp, 3.0e2_wp, 1.0e3_wp, 3.0e3_wp, 1.0e4_wp, 1.0e5_wp]
    real(wp),     parameter :: BG_LIST(2)     = [0.20_wp, 2.50_wp]
    logical,      parameter :: CI_LIST(2)     = [.false., .true.]
    integer(i32) :: mc_M(N_REPS, N_T, 4)
    integer(i32) :: it, ic, ir, idx, n_tot, u, ios, c2, c4, c5, coth
    real(wp)     :: t0, t1
    character(len=256) :: errmsg

    t0 = omp_get_wtime()
    n_tot = 4_i32 * N_T * N_REPS
    !$omp parallel do default(none) shared(mc_M, n_tot) &
    !$omp   private(idx, ic, it, ir) schedule(dynamic, 4)
    do idx = 1_i32, n_tot
      block
        type(sim_params_t) :: p
        type(sim_result_t) :: res
        type(whorl_diag_t) :: diag
        integer(i32) :: rem, ib, ici
        integer(i64) :: seed_val

        rem = idx - 1_i32
        ic  = rem / (N_T * N_REPS) + 1_i32
        rem = mod(rem, N_T * N_REPS)
        it  = rem / N_REPS + 1_i32
        ir  = mod(rem, N_REPS) + 1_i32

        ib  = mod(ic - 1_i32, 2_i32) + 1_i32
        ici = (ic - 1_i32) / 2_i32 + 1_i32

        call init_v2_base(p, 7.30_wp, 2.0_wp, BG_LIST(ib), 200.0_wp, CI_LIST(ici))
        p%integ%mode    = 'mc'
        p%integ%beta_mc = BETA_LIST(it)
        seed_val = 20260501_i64 + int(ic, i64)*10007_i64 + int(it, i64)*313_i64 + int(ir, i64)*53_i64
        call run_simulation(p, res, seed_override=seed_val)
        call analyze_whorl(p, res, diag)
        mc_M(ir, it, ic) = diag%merosity
      end block
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()

    open (newunit=u, file='data/sens_mc_temperature.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write sens_mc_temperature.csv'
    write (u, '(a)') 'couple_ini,beta_g_max,beta_mc,P_M2,P_M4,P_M5,P_other'

    write (output_unit, '(a,f6.2,a)') '--- [5] MC NOISE TEMPERATURE beta_mc SENSITIVITY (', t1 - t0, ' s) ---'
    do it = 1_i32, N_T
      do ic = 1_i32, 4_i32
        block
          integer(i32) :: ib, ici
          ib  = mod(ic - 1_i32, 2_i32) + 1_i32
          ici = (ic - 1_i32) / 2_i32 + 1_i32
          c2   = count(mc_M(:, it, ic) == 2_i32)
          c4   = count(mc_M(:, it, ic) == 4_i32)
          c5   = count(mc_M(:, it, ic) == 5_i32)
          coth = N_REPS - (c2 + c4 + c5)
          write (u, '(l1,a,f5.2,a,es11.3,4(a,f7.4))') &
            CI_LIST(ici), ',', BG_LIST(ib), ',', BETA_LIST(it), ',', &
            real(c2,wp)/real(N_REPS,wp), ',', real(c4,wp)/real(N_REPS,wp), ',', &
            real(c5,wp)/real(N_REPS,wp), ',', real(coth,wp)/real(N_REPS,wp)
        end block
      end do
      write (output_unit, '(a,es8.1,a,f4.2,a,f4.2,a,f4.2,a,f4.2)') &
        '  beta_mc=', BETA_LIST(it), ' (cpl_ini=T): Bud P4=', &
        real(count(mc_M(:,it,3)==4),wp)/real(N_REPS,wp), ', P5=', &
        real(count(mc_M(:,it,3)==5),wp)/real(N_REPS,wp), ' | Open P4=', &
        real(count(mc_M(:,it,4)==4),wp)/real(N_REPS,wp), ', P5=', &
        real(count(mc_M(:,it,4)==5),wp)/real(N_REPS,wp)
    end do
    close (u)
  end subroutine run_mc_temperature_audit

end program run_sensitivity_suite
