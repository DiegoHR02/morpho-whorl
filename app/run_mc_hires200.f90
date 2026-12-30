! ==============================================================================
! Program: run_mc_hires200
! Purpose: Micro-calc B (Study 3) — High-precision N = 200 Metropolis MC
!          ensemble for the two flagship canalization benchmarks:
!            1. Silene coeli-rosa (alpha=3.0, R0=30, V*tau=12, lam=20)
!               at beta_mc in {3000, 10000}
!            2. Polymorphic zone (alpha=0.5, R0=20, R0/(V*tau)=7.30, lam=10)
!               at beta_mc in {300, 1000, 10000}
!
! Computes:
!   - Complete merosity histogram cnt_M0, M2, M3, M4, M5, M6, M7, M8, M9+
!   - Exact binomial SE(P) <= 3.54% (N = 200)
!   - MLE Shannon entropy H_bits, Miller-Madow bias-corrected H_MM_bits,
!     and exact delete-1 jackknife standard error SE(H_bits)
!   - Variance Var(M_all), Var(M_whorl), P(EIEIA | M=5), P(EIEI | M=4),
!     mean_dtheta23 +/- SD, and mean_whorl_spread
!
! Exports: data/study3_mc_hires200.csv
! ==============================================================================
program run_mc_hires200
  use omp_lib,         only: omp_get_wtime, omp_get_max_threads
  use mod_kinds,       only: wp, i32, i64, output_unit
  use mod_params,      only: sim_params_t
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl
  implicit none (type, external)

  integer(i32), parameter :: N_REPS  = 200_i32
  integer(i32), parameter :: N_CASES = 5_i32
  integer(i32), parameter :: N_REG   = 4_i32

  character(len=16), parameter :: CASE_SCEN(N_CASES) = &
    ['Silene_a3.0     ', 'Silene_a3.0     ', &
     'Polymorph_a0.5  ', 'Polymorph_a0.5  ', 'Polymorph_a0.5  ']
  real(wp), parameter :: CASE_BETA(N_CASES) = &
    [3.0e3_wp, 1.0e4_wp, 3.0e2_wp, 1.0e3_wp, 1.0e4_wp]

  character(len=16), parameter :: REG_NAME(N_REG) = &
    ['Ctrl_kc0        ', 'Bud_kc50_cpl    ', 'Bud_kc200_cpl   ', 'Open_kc200_cpl  ']
  real(wp), parameter :: REG_KC(N_REG) = [0.0_wp, 50.0_wp, 200.0_wp, 200.0_wp]
  real(wp), parameter :: REG_BG(N_REG) = [0.2_wp,  0.2_wp,   0.2_wp,   2.5_wp]
  logical,  parameter :: REG_CI(N_REG) = [.false., .true., .true., .true.]

  integer(i32) :: m_out(N_REPS, N_REG, N_CASES)
  logical      :: q_out(N_REPS, N_REG, N_CASES), e4_out(N_REPS, N_REG, N_CASES)
  logical      :: cont_out(N_REPS, N_REG, N_CASES), fin_out(N_REPS, N_REG, N_CASES)
  real(wp)     :: dth_out(N_REPS, N_REG, N_CASES), spr_out(N_REPS, N_REG, N_CASES)
  real(wp)     :: ec_out(N_REPS, N_REG, N_CASES)

  integer(i32) :: n_tot, idx, ic, irg, irep, u, ios, n_fin
  real(wp) :: t0, t1
  character(len=256) :: errmsg

  t0    = omp_get_wtime()
  n_tot = N_CASES * N_REG * N_REPS

  write (output_unit, '(a,i0,a,i0,a)') &
    '=== LAUNCHING MICRO-CALC B: N=200 MC CANALIZATION (', n_tot, ' runs on ', &
    omp_get_max_threads(), ' threads) ==='

  !$omp parallel do default(none) &
  !$omp   shared(m_out, q_out, e4_out, cont_out, fin_out, dth_out, spr_out, ec_out, n_tot) &
  !$omp   private(idx, ic, irg, irep) schedule(dynamic, 8)
  do idx = 1_i32, n_tot
    block
      type(sim_params_t) :: p
      type(sim_result_t) :: res
      type(whorl_diag_t) :: diag
      integer(i32) :: rem
      integer(i64) :: seed_val

      rem  = idx - 1_i32
      ic   = rem / (N_REG * N_REPS) + 1_i32
      rem  = mod(rem, N_REG * N_REPS)
      irg  = rem / N_REPS + 1_i32
      irep = mod(rem, N_REPS) + 1_i32

      if (ic <= 2_i32) then
        ! Silene coeli-rosa (Kitazawa 2015 Fig. 4: R0=30, V*tau=12, alpha=3.0, lam=20)
        call init_mc_params(p, 30.0_wp, 12.0_wp, 3.0_wp, 20.0_wp, 20.0_wp, &
                            90.0_wp, 30.0_wp, 3.0_wp, 12.0_wp,             &
                            REG_BG(irg), REG_KC(irg), REG_CI(irg), CASE_BETA(ic), 0.15_wp)
      else
        ! Polymorphic alpha=0.5, R0/(V*tau)=7.30
        call init_mc_params(p, 20.0_wp, 20.0_wp / 7.30_wp, 0.5_wp, 10.0_wp, 10.0_wp, &
                            60.0_wp, 20.0_wp, 2.0_wp, 8.0_wp,                        &
                            REG_BG(irg), REG_KC(irg), REG_CI(irg), CASE_BETA(ic), 0.05_wp)
      end if

      seed_val = 20260801_i64 + int(ic, i64)*3000017_i64 + int(irg, i64)*20011_i64 + &
                 int(irep, i64)*73_i64
      call run_simulation(p, res, seed_override=seed_val)
      call analyze_whorl(p, res, diag)

      m_out(irep, irg, ic)    = diag%merosity
      q_out(irep, irg, ic)    = diag%is_quincuncial
      e4_out(irep, irg, ic)   = (diag%merosity == 4_i32 .and. &
                                 diag%n_external == 2_i32 .and. diag%n_internal == 2_i32)
      cont_out(irep, irg, ic) = diag%is_contort
      fin_out(irep, irg, ic)  = diag%all_finite
      dth_out(irep, irg, ic)  = diag%dtheta_23_deg
      spr_out(irep, irg, ic)  = diag%whorl_radial_spread
      ec_out(irep, irg, ic)   = diag%e_contact_max
    end block
  end do
  !$omp end parallel do

  t1 = omp_get_wtime()

  open (newunit=u, file='data/study3_mc_hires200.csv', status='replace', action='write', &
        iostat=ios, iomsg=errmsg)
  if (ios /= 0_i32) error stop 'Cannot write study3_mc_hires200.csv'

  write (u, '(a)') 'scenario,beta_mc,regime,k_contact,beta_g_max,couple_ini,n_reps,n_finite,' // &
                   'H_mle_bits,H_mm_bits,se_H_bits,var_M_all,var_M_whorl,P_max,se_Pmax,mode_M,' // &
                   'P_M0,P_M2,P_M3,P_M4,se_P4,P_M5,se_P5,P_M6,P_M7,P_M8,P_M9plus,' // &
                   'cnt_M0,cnt_M2,cnt_M3,cnt_M4,cnt_M5,cnt_M6,cnt_M7,cnt_M8,cnt_M9plus,' // &
                   'P_quinc_given_M5,P_EIEI_given_M4,P_contort,mean_dth23_deg,sd_dth23_deg,' // &
                   'mean_whorl_spread,mean_Ec_max'

  do ic = 1_i32, N_CASES
    write (output_unit, '(a,a,a,es8.1,a)') &
      '--- ', trim(CASE_SCEN(ic)), ' (beta_mc = ', CASE_BETA(ic), ', N = 200) ---'
    do irg = 1_i32, N_REG
      block
        integer(i32) :: cnt(0:12), k_obs, mode_M, m, i, c9p, n_wh
        real(wp) :: inv_n, h_mle, h_mm, se_h, var_all, var_wh, mu_all, mu_wh
        real(wp) :: p_max, se_pm, p4, se_p4, p5, se_p5, pk, hj, h_bar, ss_j
        real(wp) :: pq5, pe4, pc, mdth, sdth, mspr, mec
        real(wp) :: h_loo(N_REPS)

        inv_n = 1.0_wp / real(N_REPS, wp)
        n_fin = count(fin_out(:, irg, ic))
        cnt   = 0_i32
        do i = 1_i32, N_REPS
          m = min(12_i32, max(0_i32, m_out(i, irg, ic)))
          cnt(m) = cnt(m) + 1_i32
        end do
        c9p = sum(cnt(9:12))

        ! MLE Shannon entropy & Miller-Madow finite-sample bias correction
        h_mle  = 0.0_wp
        k_obs  = 0_i32
        p_max  = 0.0_wp
        mode_M = 0_i32
        do m = 0_i32, 12_i32
          if (cnt(m) > 0_i32) then
            k_obs = k_obs + 1_i32
            pk    = real(cnt(m), wp) * inv_n
            h_mle = h_mle - pk * log(pk) / log(2.0_wp)
            if (pk > p_max) then
              p_max  = pk
              mode_M = m
            end if
          end if
        end do
        h_mm = h_mle + real(max(0_i32, k_obs - 1_i32), wp) / (2.0_wp * real(N_REPS, wp) * log(2.0_wp))

        ! Exact delete-1 jackknife standard error for H_mle_bits
        do i = 1_i32, N_REPS
          m = min(12_i32, max(0_i32, m_out(i, irg, ic)))
          cnt(m) = cnt(m) - 1_i32
          hj = 0.0_wp
          do k_obs = 0_i32, 12_i32
            if (cnt(k_obs) > 0_i32) then
              pk = real(cnt(k_obs), wp) / real(N_REPS - 1_i32, wp)
              hj = hj - pk * log(pk) / log(2.0_wp)
            end if
          end do
          h_loo(i) = hj
          cnt(m)   = cnt(m) + 1_i32
        end do
        h_bar = sum(h_loo) * inv_n
        ss_j  = sum((h_loo - h_bar)**2)
        se_h  = sqrt(real(N_REPS - 1_i32, wp) * inv_n * ss_j)

        ! Variances & binomial standard errors
        mu_all  = real(sum(m_out(:, irg, ic)), wp) * inv_n
        var_all = sum((real(m_out(:, irg, ic), wp) - mu_all)**2) * inv_n
        n_wh    = count(m_out(:, irg, ic) > 0_i32)
        if (n_wh > 0_i32) then
          mu_wh  = real(sum(m_out(:, irg, ic), mask=(m_out(:, irg, ic) > 0_i32)), wp) / real(n_wh, wp)
          var_wh = sum((real(m_out(:, irg, ic), wp) - mu_wh)**2, mask=(m_out(:, irg, ic) > 0_i32)) / real(n_wh, wp)
        else
          var_wh = 0.0_wp
        end if

        p4    = real(cnt(4), wp) * inv_n
        p5    = real(cnt(5), wp) * inv_n
        se_pm = sqrt(p_max * (1.0_wp - p_max) * inv_n)
        se_p4 = sqrt(p4 * (1.0_wp - p4) * inv_n)
        se_p5 = sqrt(p5 * (1.0_wp - p5) * inv_n)

        pq5  = merge(real(count(q_out(:,irg,ic)), wp) / real(max(1_i32, cnt(5)), wp), 0.0_wp, cnt(5) > 0_i32)
        pe4  = merge(real(count(e4_out(:,irg,ic)), wp) / real(max(1_i32, cnt(4)), wp), 0.0_wp, cnt(4) > 0_i32)
        pc   = real(count(cont_out(:,irg,ic)), wp) * inv_n
        mdth = sum(dth_out(:,irg,ic)) * inv_n
        sdth = sqrt(sum((dth_out(:,irg,ic) - mdth)**2) * inv_n)
        mspr = sum(spr_out(:,irg,ic)) * inv_n
        mec  = sum(ec_out(:,irg,ic)) * inv_n

        write (u, '(a,a,es10.2,a,a,a,f6.1,a,f5.2,a,l1,2(a,i0),7(a,es13.5),a,i0,11(a,es13.5),9(a,i0),7(a,es13.5))') &
          trim(CASE_SCEN(ic)), ',', CASE_BETA(ic), ',', trim(REG_NAME(irg)), ',', &
          REG_KC(irg), ',', REG_BG(irg), ',', REG_CI(irg), ',', N_REPS, ',', n_fin, ',', &
          h_mle, ',', h_mm, ',', se_h, ',', var_all, ',', var_wh, ',', p_max, ',', se_pm, ',', mode_M, ',', &
          real(cnt(0),wp)*inv_n, ',', real(cnt(2),wp)*inv_n, ',', real(cnt(3),wp)*inv_n, ',', &
          p4, ',', se_p4, ',', p5, ',', se_p5, ',', real(cnt(6),wp)*inv_n, ',', &
          real(cnt(7),wp)*inv_n, ',', real(cnt(8),wp)*inv_n, ',', real(c9p,wp)*inv_n, ',', &
          cnt(0), ',', cnt(2), ',', cnt(3), ',', cnt(4), ',', cnt(5), ',', cnt(6), ',', &
          cnt(7), ',', cnt(8), ',', c9p, ',', pq5, ',', pe4, ',', pc, ',', mdth, ',', sdth, ',', mspr, ',', mec

        write (output_unit, '(a,a15,a,f5.3,a,f5.3,a,f5.3,a,f5.2,a,f4.2,a,f4.2,a,f4.2,a,f4.2,a,f5.1,a,f4.1,a,9(i3,1x))') &
          '  ', REG_NAME(irg), ': H_MM=', h_mm, '+-', se_h, ' (MLE=', h_mle, ') | V=', var_all, &
          ' | P4=', p4, '+-', se_p4, ', P5=', p5, '+-', se_p5, ' | d23=', mdth, '+-', sdth, &
          ' | hist[0,2..9+]=', cnt(0), cnt(2), cnt(3), cnt(4), cnt(5), cnt(6), cnt(7), cnt(8), c9p
      end block
    end do
  end do

  close (u)
  write (output_unit, '(a,f6.2,a)') '=== MICRO-CALC B COMPLETED IN ', t1 - t0, ' s ==='
  write (output_unit, '(a)') 'Wrote: data/study3_mc_hires200.csv'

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

end program run_mc_hires200
