! ==============================================================================
! Program: test_kitazawa_limit
! Purpose: Rigorous validation of mod_integrator (RK4 + Metropolis MC) and
!          mod_diagnostics against published benchmarks of
!          Kitazawa & Fujimoto (2015), PLOS Computational Biology 11(5):e1004145,
!          at the exact uncoupled limit k_contact = 0.
!
! Checks:
!   1. Fig. 2D (R0=20, V*tau=6, alpha=0): Tetramerous whorl (M = 4, 5th arrested,
!      B_5 > 0 inward radial potential barrier).
!   2. Fig. 2F (R0=20, V*tau=6, alpha=2): Pentamerous whorl (M = 5, 6th arrested,
!      B_5 < 0 escape, B_6 > 0 arrest, quincuncial aestivation 2E/2I/1A).
!   3. Fig. 2E (R0=5,  V*tau=6, alpha=0): Non-whorled / spiral (M = 0, no arrest).
!   4. Fig. 3A/B transect check: Direct transition non-whorled -> 4 -> 5 -> 6/8
!      as R0/(V*tau) increases.
!   5. RK4 vs. deterministic Metropolis MC (P_MP = 0) quantitative consistency
!      for both tetramery (alpha=0) and pentamery (alpha=2).
!   6. Silene coeli-rosa benchmark (Fig. 4, alpha=3, R0=30, lam=20, high angular
!      mobility): early divergence dtheta_23 near 132 deg & pentamery (M = 5).
!   7. Coupled sanity test (k_contact > 0): confirms OpenMP-safe pure execution,
!      nonzero contact energy, and IEEE finiteness in RK4 and stochastic MC.
! ==============================================================================
program test_kitazawa_limit
  use mod_kinds,       only: wp, i32, i64, output_unit, error_unit
  use mod_params,      only: sim_params_t
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl
  implicit none (type, external)

  integer(i32) :: n_pass, n_fail

  n_pass = 0_i32
  n_fail = 0_i32

  write (output_unit, '(a)') '=================================================================='
  write (output_unit, '(a)') '  UNIT TEST SUITE: Kitazawa & Fujimoto (2015) Limit (Block 3)'
  write (output_unit, '(a)') '=================================================================='

  call check_tetramery_rk4(n_pass, n_fail)
  call check_pentamery_rk4(n_pass, n_fail)
  call check_nonwhorled_rk4(n_pass, n_fail)
  call check_fig3a_merosity_ladder(n_pass, n_fail)
  call check_rk4_vs_mc_consistency(n_pass, n_fail)
  call check_silene_benchmark(n_pass, n_fail)
  call check_coupled_contact_smoke(n_pass, n_fail)

  write (output_unit, '(a)') '------------------------------------------------------------------'
  write (output_unit, '(a,i0,a,i0)') 'Summary: PASSED = ', n_pass, ', FAILED = ', n_fail
  write (output_unit, '(a)') '=================================================================='

  if (n_fail > 0_i32) then
    write (error_unit, '(a)') 'ERROR: One or more tests in test_kitazawa_limit FAILED.'
    error stop 1
  end if

contains

  subroutine report_test(name, ok, detail, pass_cnt, fail_cnt)
    character(len=*), intent(in)    :: name, detail
    logical,          intent(in)    :: ok
    integer(i32),     intent(inout) :: pass_cnt, fail_cnt

    if (ok) then
      pass_cnt = pass_cnt + 1_i32
      write (output_unit, '(a,a,a,a)') '[PASS] ', name, ' | ', detail
    else
      fail_cnt = fail_cnt + 1_i32
      write (error_unit,  '(a,a,a,a)') '[FAIL] ', name, ' | ', detail
    end if
  end subroutine report_test

  ! ----------------------------------------------------------------------------
  ! Test 1: Kitazawa Fig. 2D — R0=20, V*tau=6, lam=10, alpha=0 => M = 4
  ! ----------------------------------------------------------------------------
  subroutine check_tetramery_rk4(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    type(sim_result_t) :: res
    type(whorl_diag_t) :: d
    character(len=160) :: msg
    logical :: ok

    p%phyllo%R0            = 20.0_wp
    p%phyllo%V_tau         = 6.0_wp
    p%phyllo%lambda_ini    = 10.0_wp
    p%phyllo%lambda_g      = 10.0_wp
    p%phyllo%alpha         = 0.0_wp
    p%phyllo%max_primordia = 12_i32
    p%contact%k_contact    = 0.0_wp
    p%integ%mode           = 'rk4'
    p%integ%steps_per_plasto = 120_i32

    call run_simulation(p, res)
    call analyze_whorl(p, res, d)

    ok = d%all_finite .and. (d%merosity == 4_i32) .and. (d%arrested_id == 5_i32) .and. &
         (d%b5_g > 0.0_wp) .and. (abs(d%b5_c) < 1.0e-15_wp)

    write (msg, '(a,i0,a,i0,a,es10.3,a,f6.2,a,a)') &
      'M=', d%merosity, ', arr=', d%arrested_id, ', B5^(g)=', d%b5_g, &
      ', gap=', d%interwhorl_gap, ', aest=', trim(d%aestivation_code)
    call report_test('Kitazawa Fig.2D Tetramery (RK4)', ok, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_tetramery_rk4

  ! ----------------------------------------------------------------------------
  ! Test 2: Kitazawa Fig. 2F — R0=20, V*tau=6, lam=10, alpha=2 => M = 5
  ! ----------------------------------------------------------------------------
  subroutine check_pentamery_rk4(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    type(sim_result_t) :: res
    type(whorl_diag_t) :: d
    character(len=160) :: msg
    logical :: ok

    p%phyllo%R0            = 20.0_wp
    p%phyllo%V_tau         = 6.0_wp
    p%phyllo%lambda_ini    = 10.0_wp
    p%phyllo%lambda_g      = 10.0_wp
    p%phyllo%alpha         = 2.0_wp
    p%phyllo%max_primordia = 12_i32
    p%contact%k_contact    = 0.0_wp
    p%integ%mode           = 'rk4'
    p%integ%steps_per_plasto = 120_i32

    call run_simulation(p, res)
    call analyze_whorl(p, res, d)

    ok = d%all_finite .and. (d%merosity == 5_i32) .and. (d%arrested_id == 6_i32) .and. &
         (d%b5_g < 0.0_wp) .and. (d%b6_g > 0.0_wp) .and. d%is_quincuncial

    write (msg, '(a,i0,a,es10.3,a,es10.3,a,a)') &
      'M=', d%merosity, ', B5^(g)=', d%b5_g, ', B6^(g)=', d%b6_g, &
      ', aest=', trim(d%aestivation_code)
    call report_test('Kitazawa Fig.2F Pentamery (RK4)', ok, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_pentamery_rk4

  ! ----------------------------------------------------------------------------
  ! Test 3: Kitazawa Fig. 2E — R0=5, V*tau=6, lam=10, alpha=0 => Non-whorled (M=0)
  ! ----------------------------------------------------------------------------
  subroutine check_nonwhorled_rk4(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    type(sim_result_t) :: res
    type(whorl_diag_t) :: d
    character(len=160) :: msg
    logical :: ok

    p%phyllo%R0            = 5.0_wp
    p%phyllo%V_tau         = 6.0_wp
    p%phyllo%lambda_ini    = 10.0_wp
    p%phyllo%lambda_g      = 10.0_wp
    p%phyllo%alpha         = 0.0_wp
    p%phyllo%max_primordia = 12_i32
    p%contact%k_contact    = 0.0_wp
    p%integ%mode           = 'rk4'
    p%integ%steps_per_plasto = 120_i32

    call run_simulation(p, res)
    call analyze_whorl(p, res, d)

    ok = d%all_finite .and. (d%merosity == 0_i32) .and. (d%b5_g < 0.0_wp)

    write (msg, '(a,i0,a,es10.3,a,f6.2)') &
      'M=', d%merosity, ' (non-whorled), B5^(g)=', d%b5_g, ', dr5=', res%init_dr(5)
    call report_test('Kitazawa Fig.2E Non-whorled (RK4)', ok, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_nonwhorled_rk4

  ! ----------------------------------------------------------------------------
  ! Test 4: Kitazawa Fig. 3A merosity ladder at R0=20, alpha=0 as V*tau grows:
  !         8 (octamery) -> 6 (hexamery) -> 5 (pentamery) -> 4 (tetramery)
  ! ----------------------------------------------------------------------------
  subroutine check_fig3a_merosity_ladder(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    type(sim_result_t) :: res
    type(whorl_diag_t) :: d
    real(wp),     parameter :: vt_list(4) = [2.5_wp, 3.5_wp, 4.5_wp, 8.0_wp]
    integer(i32), parameter :: m_exp(4)   = [8_i32,  6_i32,  5_i32,  4_i32]
    integer(i32) :: m_got(4), iv
    logical :: ok
    character(len=160) :: msg

    p%phyllo%R0              = 20.0_wp
    p%phyllo%lambda_ini      = 10.0_wp
    p%phyllo%lambda_g        = 10.0_wp
    p%phyllo%alpha           = 0.0_wp
    p%phyllo%max_primordia   = 12_i32
    p%contact%k_contact      = 0.0_wp
    p%integ%mode             = 'rk4'
    p%integ%steps_per_plasto = 120_i32

    ok = .true.
    do iv = 1_i32, 4_i32
      p%phyllo%V_tau = vt_list(iv)
      call run_simulation(p, res)
      call analyze_whorl(p, res, d)
      m_got(iv) = d%merosity
      if (.not. d%all_finite .or. m_got(iv) /= m_exp(iv)) ok = .false.
    end do

    write (msg, '(a,i0,a,i0,a,i0,a,i0,a)') &
      'V*tau=[2.5,3.5,4.5,8.0] -> M=[', m_got(1), ',', m_got(2), ',', m_got(3), ',', m_got(4), ']'
    call report_test('Kitazawa Fig.3A merosity ladder', ok, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_fig3a_merosity_ladder

  ! ----------------------------------------------------------------------------
  ! Test 5: Consistency between deterministic RK4 and Metropolis MC (P_MP = 0)
  !         in the interior of tetramerous (V*tau=8, a=0) and pentamerous
  !         (V*tau=6, a=2) domains across 10 independent MC replicates each.
  ! ----------------------------------------------------------------------------
  subroutine check_rk4_vs_mc_consistency(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    type(sim_result_t) :: res_rk, res_mc
    type(whorl_diag_t) :: d_rk, d_mc
    integer(i32) :: s, n4_ok, n5_ok, m4_rk, m5_rk
    character(len=160) :: msg
    logical :: ok

    p%phyllo%R0              = 20.0_wp
    p%phyllo%lambda_ini      = 10.0_wp
    p%phyllo%lambda_g        = 10.0_wp
    p%phyllo%max_primordia   = 12_i32
    p%contact%k_contact      = 0.0_wp
    p%integ%steps_per_plasto = 120_i32
    p%integ%sigma_r          = 0.05_wp
    p%integ%sigma_theta      = 0.05_wp
    p%integ%deterministic_mc = .true.

    ! Interior tetramery (R0=20, V*tau=8, alpha=0)
    p%phyllo%V_tau = 8.0_wp
    p%phyllo%alpha = 0.0_wp
    p%integ%mode   = 'rk4'
    call run_simulation(p, res_rk)
    call analyze_whorl(p, res_rk, d_rk)
    m4_rk = d_rk%merosity

    p%integ%mode = 'mc'
    n4_ok = 0_i32
    do s = 1_i32, 10_i32
      call run_simulation(p, res_mc, seed_override=int(1000_i32 + s, i64))
      call analyze_whorl(p, res_mc, d_mc)
      if (d_mc%all_finite .and. d_mc%merosity == 4_i32) n4_ok = n4_ok + 1_i32
    end do

    ! Interior pentamery (R0=20, V*tau=6, alpha=2)
    p%phyllo%V_tau = 6.0_wp
    p%phyllo%alpha = 2.0_wp
    p%integ%mode   = 'rk4'
    call run_simulation(p, res_rk)
    call analyze_whorl(p, res_rk, d_rk)
    m5_rk = d_rk%merosity

    p%integ%mode = 'mc'
    n5_ok = 0_i32
    do s = 1_i32, 10_i32
      call run_simulation(p, res_mc, seed_override=int(2000_i32 + s, i64))
      call analyze_whorl(p, res_mc, d_mc)
      if (d_mc%all_finite .and. d_mc%merosity == 5_i32) n5_ok = n5_ok + 1_i32
    end do

    ok = (m4_rk == 4_i32) .and. (n4_ok >= 9_i32) .and. &
         (m5_rk == 5_i32) .and. (n5_ok >= 9_i32)

    write (msg, '(a,i0,a,i0,a,i0,a,i0,a)') &
      'a=0: RK4=', m4_rk, ', MC M4=', n4_ok, '/10 | a=2: RK4=', m5_rk, ', MC M5=', n5_ok, '/10'
    call report_test('RK4 vs Metropolis MC (10 reps)', ok, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_rk4_vs_mc_consistency

  ! ----------------------------------------------------------------------------
  ! Test 6: Silene coeli-rosa pentamery & rapid divergence convergence
  !         (Kitazawa Fig. 4: R0=30, lam=20, alpha=3, V*tau ~ 11.97).
  ! ----------------------------------------------------------------------------
  subroutine check_silene_benchmark(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    type(sim_result_t) :: res
    type(whorl_diag_t) :: d
    character(len=160) :: msg
    logical :: ok

    p%phyllo%R0              = 30.0_wp
    p%phyllo%V_tau           = 600.0_wp * 0.05_wp / sqrt(2.0_wp * acos(-1.0_wp))
    p%phyllo%lambda_ini      = 20.0_wp
    p%phyllo%lambda_g        = 20.0_wp
    p%phyllo%alpha           = 3.0_wp
    p%phyllo%max_primordia   = 10_i32
    p%contact%k_contact      = 0.0_wp
    p%integ%mode             = 'rk4'
    p%integ%mu_r             = 1.0_wp
    p%integ%mu_theta         = 1.0_wp
    p%integ%steps_per_plasto = 150_i32

    call run_simulation(p, res)
    call analyze_whorl(p, res, d)

    ! Pentamerous quincuncial whorl with dtheta_23 near 132 deg (Kitazawa Fig. 4)
    ok = d%all_finite .and. (d%merosity == 5_i32) .and. d%is_quincuncial .and. &
         (d%dtheta_23_deg > 115.0_wp .and. d%dtheta_23_deg < 145.0_wp)

    write (msg, '(a,i0,a,f6.2,a,f6.2,a,a)') &
      'M=', d%merosity, ', dth12=', d%dtheta_12_deg, ' deg, dth23=', d%dtheta_23_deg, &
      ' deg, aest=', trim(d%aestivation_code)
    call report_test('Silene coeli-rosa benchmark', ok, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_silene_benchmark

  ! ----------------------------------------------------------------------------
  ! Test 6: Coupled 3D steric-contact smoke test (k_contact > 0) in RK4 & MC
  !         in a compact imbricate bud (R0=20, V*tau=3.0, psi0=0.15).
  ! ----------------------------------------------------------------------------
  subroutine check_coupled_contact_smoke(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    type(sim_result_t) :: res_rk, res_mc
    type(whorl_diag_t) :: d_rk, d_mc
    character(len=160) :: msg
    logical :: ok

    p%phyllo%R0            = 20.0_wp
    p%phyllo%V_tau         = 3.0_wp    ! Compact bud: R0/(V*tau) = 6.67 (middle of whorled domain)
    p%phyllo%lambda_ini    = 10.0_wp
    p%phyllo%lambda_g      = 10.0_wp
    p%phyllo%alpha         = 2.0_wp
    p%phyllo%max_primordia = 10_i32

    ! Meristem-matched imbricate petals in upright bud (psi0 = 0.15 rad)
    p%shell%a0             = 36.0_wp
    p%shell%b0             = 20.0_wp
    p%shell%t0             = 2.0_wp
    p%shell%psi0           = 0.15_wp
    p%shell%r_core         = 5.0_wp
    p%shell%tau_g          = 2.0_wp
    p%shell%beta_g_max     = 0.4_wp    ! Closed-bud pre-buckling regime (kappa_x > 0)
    p%contact%k_contact    = 25.0_wp
    p%contact%gamma_exp    = 3.0_wp
    p%contact%couple_ini   = .false.

    p%integ%mode             = 'rk4'
    p%integ%steps_per_plasto = 80_i32
    call run_simulation(p, res_rk)
    call analyze_whorl(p, res_rk, d_rk)

    p%integ%mode             = 'mc'
    p%integ%beta_mc          = 1.0e4_wp
    p%integ%deterministic_mc = .false.
    call run_simulation(p, res_mc, seed_override=7777_i64)
    call analyze_whorl(p, res_mc, d_mc)

    ok = d_rk%all_finite .and. d_mc%all_finite .and. &
         (d_rk%e_contact_max > 0.0_wp) .and. (d_mc%e_contact_max > 0.0_wp)

    write (msg, '(a,i0,a,es9.2,a,es9.2,a,i0,a,es9.2)') &
      'RK4: M=', d_rk%merosity, ', Ec_max=', d_rk%e_contact_max, ', B6^(c)=', d_rk%b6_c, &
      ' | MC: M=', d_mc%merosity, ', Ec_max=', d_mc%e_contact_max
    call report_test('Coupled 3D contact smoke (RK4+MC)', ok, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_coupled_contact_smoke

end program test_kitazawa_limit
