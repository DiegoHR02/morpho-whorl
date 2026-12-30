! ==============================================================================
! Program: run_study1_kc_invariance
! Purpose: Micro-calc A (Study 1) — Verify that the canopy-clearance linear
!          scaling law kappa_x,2^crit(G) = c0(k_c) + c1(k_c) * (V*tau/R0)
!          preserves its geometric canopy slope c1 across stiffness values
!          k_c in {50, 100, 200, 500} while shifting only the intercept
!          Delta_rho_c(k_c).
!
! Exports: data/study1_kc_invariance.csv
! ==============================================================================
program run_study1_kc_invariance
  use omp_lib,         only: omp_get_wtime
  use mod_kinds,       only: wp, i32, output_unit
  use mod_liang_shell, only: shell_state_t, evaluate_petal_state
  use mod_params,      only: sim_params_t
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl
  implicit none (type, external)

  integer(i32), parameter :: N_KC  = 4_i32
  integer(i32), parameter :: N_RAT = 21_i32
  real(wp),     parameter :: KC_LIST(N_KC) = [50.0_wp, 100.0_wp, 200.0_wp, 500.0_wp]

  real(wp) :: ratios(N_RAT)
  real(wp) :: bg_post(N_RAT, N_KC), bg_cpl(N_RAT, N_KC)
  real(wp) :: kx2_post(N_RAT, N_KC), kx2_cpl(N_RAT, N_KC)
  real(wp) :: r2_ctrl(N_RAT)
  integer(i32) :: ir, ik, idx, n_tot, u, ios
  real(wp) :: frac, t0, t1
  character(len=256) :: errmsg

  t0 = omp_get_wtime()

  do ir = 1_i32, N_RAT
    frac = real(ir - 1_i32, wp) / real(N_RAT - 1_i32, wp)
    ratios(ir) = 3.5_wp * ((12.0_wp / 3.5_wp) ** frac)
  end do

  ! Precompute uncoupled Kitazawa r2 at t = 4.0 for each ratio
  do ir = 1_i32, N_RAT
    block
      type(sim_params_t) :: p
      type(sim_result_t) :: res
      call init_v2_params(p, ratios(ir), 2.0_wp, 0.0_wp, 0.0_wp, .false.)
      p%phyllo%max_primordia = 4_i32
      call run_simulation(p, res)
      r2_ctrl(ir) = res%r(2)
    end block
  end do

  n_tot = N_KC * N_RAT
  !$omp parallel do default(none) shared(ratios, bg_post, bg_cpl, kx2_post, kx2_cpl, n_tot) &
  !$omp   private(idx, ik, ir) schedule(dynamic, 1)
  do idx = 1_i32, n_tot
    block
      type(sim_params_t)  :: p
      type(shell_state_t) :: st
      real(wp) :: bg_f, bg_t

      ik = (idx - 1_i32) / N_RAT + 1_i32
      ir = mod(idx - 1_i32, N_RAT) + 1_i32

      bg_f = bisect_m4_to_m5(ratios(ir), 2.0_wp, KC_LIST(ik), .false.)
      bg_t = bisect_m4_to_m5(ratios(ir), 2.0_wp, KC_LIST(ik), .true.)

      bg_post(ir, ik) = bg_f
      bg_cpl(ir, ik)  = bg_t

      call init_v2_params(p, ratios(ir), 2.0_wp, max(0.0_wp, bg_f), KC_LIST(ik), .false.)
      call evaluate_petal_state(p%shell, 3.5_wp, st)
      kx2_post(ir, ik) = st%kappa_x_bar

      call init_v2_params(p, ratios(ir), 2.0_wp, max(0.0_wp, bg_t), KC_LIST(ik), .true.)
      call evaluate_petal_state(p%shell, 3.5_wp, st)
      kx2_cpl(ir, ik) = st%kappa_x_bar
    end block
  end do
  !$omp end parallel do

  t1 = omp_get_wtime()

  open (newunit=u, file='data/study1_kc_invariance.csv', status='replace', action='write', &
        iostat=ios, iomsg=errmsg)
  if (ios /= 0_i32) error stop 'Cannot write study1_kc_invariance.csv'

  write (u, '(a)') 'k_contact,R0_over_Vtau,G_Vtau_over_R0,r2_pre_ctrl,' // &
                   'bg_ode_post,bg_ode_cpl,diff_post_cpl,kx2_post,kx2_cpl'
  do ik = 1_i32, N_KC
    do ir = 1_i32, N_RAT
      write (u, '(f7.1,8(",",es14.6))') &
        KC_LIST(ik), ratios(ir), 1.0_wp / ratios(ir), r2_ctrl(ir), &
        bg_post(ir, ik), bg_cpl(ir, ik), abs(bg_post(ir, ik) - bg_cpl(ir, ik)), &
        kx2_post(ir, ik), kx2_cpl(ir, ik)
    end do
  end do
  close (u)

  write (output_unit, '(a,f6.2,a)') '=== MICRO-CALC A (k_c=50,100,200,500) COMPLETED IN ', t1 - t0, ' s ==='
  write (output_unit, '(a)') 'Wrote: data/study1_kc_invariance.csv'

contains

  pure subroutine init_v2_params(p, ratio, alpha, beta_g, kc, couple_ini)
    type(sim_params_t), intent(out) :: p
    real(wp),           intent(in)  :: ratio, alpha, beta_g, kc
    logical,            intent(in)  :: couple_ini

    p%phyllo%R0            = 20.0_wp
    p%phyllo%V_tau         = 20.0_wp / ratio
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

    p%contact%k_contact  = kc
    p%contact%gamma_exp  = 3.0_wp
    p%contact%couple_ini = couple_ini

    p%integ%mode             = 'rk4'
    p%integ%steps_per_plasto = 80_i32
    p%integ%mu_r             = 1.0_wp
    p%integ%mu_theta         = 1.0_wp
  end subroutine init_v2_params

  ! ----------------------------------------------------------------------------
  ! Robust bracket-then-bisect finder for the FIRST M<=4 -> M=5 transition
  ! in beta_g in [0, 3.0]. Avoids false -2.0 when a non-whorled pocket appears
  ! at high beta_g (e.g. k_c=50, couple_ini=T, R0/Vt > 10).
  ! ----------------------------------------------------------------------------
  pure real(wp) function bisect_m4_to_m5(ratio, alpha, kc, couple_ini) result(bg_crit)
    real(wp), intent(in) :: ratio, alpha, kc
    logical,  intent(in) :: couple_ini

    integer(i32), parameter :: N_SCAN = 30_i32
    type(sim_params_t) :: p
    type(sim_result_t) :: res
    type(whorl_diag_t) :: diag
    real(wp) :: bg_s, lo, hi, mid
    integer(i32) :: k, iter
    logical :: found_hi

    ! Check bg = 0
    call init_v2_params(p, ratio, alpha, 0.0_wp, kc, couple_ini)
    call run_simulation(p, res); call analyze_whorl(p, res, diag)
    if (diag%merosity == 5_i32) then
      bg_crit = 0.0_wp
      return
    end if

    ! Coarse scan on [0, 3.0] to bracket the FIRST arrival of M = 5
    lo       = 0.0_wp
    hi       = 3.0_wp
    found_hi = .false.
    do k = 1_i32, N_SCAN
      bg_s = 3.0_wp * real(k, wp) / real(N_SCAN, wp)
      call init_v2_params(p, ratio, alpha, bg_s, kc, couple_ini)
      call run_simulation(p, res); call analyze_whorl(p, res, diag)
      if (diag%merosity == 5_i32) then
        hi       = bg_s
        found_hi = .true.
        exit
      else
        lo = bg_s
      end if
    end do

    if (.not. found_hi) then
      bg_crit = -2.0_wp
      return
    end if

    do iter = 1_i32, 18_i32
      mid = 0.5_wp * (lo + hi)
      call init_v2_params(p, ratio, alpha, mid, kc, couple_ini)
      call run_simulation(p, res); call analyze_whorl(p, res, diag)
      if (diag%merosity == 5_i32) then
        hi = mid
      else
        lo = mid
      end if
    end do
    bg_crit = 0.5_wp * (lo + hi)
  end function bisect_m4_to_m5

end program run_study1_kc_invariance
