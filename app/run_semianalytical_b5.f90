! ==============================================================================
! Program: run_semianalytical_b5
! Purpose: Study 1 — Semi-analytical derivation & verification of why the
!          M=4 <-> M=5 elastic transition curve beta_g^crit(R0/(V*tau)) is
!          quantitatively insensitive to couple_ini (.false. vs .true.).
!
! Exports:
!   1. data/study1_semianalytical_b5.csv
!      Across R0/(V*tau) in [3.5, 12.0] at alpha = 2.0 (k_c = 50 and 200):
!        - Exact ODE bisected beta_g^crit for couple_ini = F and couple_ini = T
!        - Static birth-barrier root beta_g^(B5=0) evaluated on:
!            (a) FROZEN uncoupled Kitazawa (k_c = 0) pre-birth positions
!            (b) Self-consistent coupled pre-birth positions (cpl=F and cpl=T)
!        - Pre-birth geometric deviation |r_j^cpl - r_j^post|, |th_5^cpl - th_5^post|
!        - Curvatures (kappa_x_bar_1, kappa_y_bar_1) and dominant pair (j, m)
!   2. data/study1_b5_vs_beta_curve.csv
!      Detailed decomposition of B5_tot, B5_g, B5_c, per-neighbor B5_c(j=1..4),
!      dU_bar_5, init_dr_5, theta_5, and (kappa_x_bar_1, kappa_y_bar_1) across
!      beta_g_max in [0.0, 2.5] at R0/(V*tau) = 5.35, 7.30, and 10.00.
! ==============================================================================
program run_semianalytical_b5
  use omp_lib,         only: omp_get_wtime
  use mod_kinds,       only: wp, i32, output_unit, rad2deg
  use mod_liang_shell, only: shell_state_t, petal_nodes_t, &
                             evaluate_petal_state, build_local_petal_nodes
  use mod_params,      only: sim_params_t
  use mod_potentials,  only: find_next_initiation_angle, eval_u_g_and_grad, &
                             eval_u_contact_pair, eval_radial_barrier
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl, angular_distance_deg
  implicit none (type, external)

  real(wp) :: t0, t1

  t0 = omp_get_wtime()
  call run_boundary_comparison()
  call run_detailed_b5_curves()
  t1 = omp_get_wtime()

  write (output_unit, '(a,f6.2,a)') '=== STUDY 1 COMPLETED IN ', t1 - t0, ' s ==='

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
  ! Bisect exact ODE critical beta_g where merosity transitions to M = 5.
  ! Returns -1.0 if M=5 already at bg=0, or -2.0 if M/=5 even at bg=3.0.
  ! ----------------------------------------------------------------------------
  pure real(wp) function bisect_ode_beta_crit(ratio, alpha, kc, couple_ini) result(bg_crit)
    real(wp), intent(in) :: ratio, alpha, kc
    logical,  intent(in) :: couple_ini

    type(sim_params_t) :: p
    type(sim_result_t) :: res
    type(whorl_diag_t) :: diag
    real(wp) :: lo, hi, mid
    integer(i32) :: iter

    call init_v2_params(p, ratio, alpha, 0.0_wp, kc, couple_ini)
    call run_simulation(p, res); call analyze_whorl(p, res, diag)
    if (diag%merosity == 5_i32) then
      bg_crit = 0.0_wp
      return
    end if

    call init_v2_params(p, ratio, alpha, 3.0_wp, kc, couple_ini)
    call run_simulation(p, res); call analyze_whorl(p, res, diag)
    if (diag%merosity /= 5_i32) then
      bg_crit = -2.0_wp
      return
    end if

    lo = 0.0_wp
    hi = 3.0_wp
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
  end function bisect_ode_beta_crit

  ! ----------------------------------------------------------------------------
  ! Evaluate B5_tot(bg) = B5_g + B5_c(bg) on a FROZEN 4-petal configuration
  ! (r_pre(1:4), th_pre(1:4), th5_fixed) at t = 4.
  ! Also returns per-neighbor B5_c(1:4) and petal-1 curvatures (kx1, ky1) at age=4.
  ! ----------------------------------------------------------------------------
  pure subroutine eval_b5_on_frozen(r_pre, th_pre, th5, params_base, bg, &
                                    b5_tot, b5_g, b5_c, b5_c_nbr, kx1_t4, ky1_t4)
    real(wp),           intent(in)  :: r_pre(4), th_pre(4), th5, bg
    type(sim_params_t), intent(in)  :: params_base
    real(wp),           intent(out) :: b5_tot, b5_g, b5_c, b5_c_nbr(4), kx1_t4, ky1_t4

    type(sim_params_t)  :: p
    type(shell_state_t) :: st
    type(petal_nodes_t) :: nodes(5)
    real(wp) :: r5(5), th5_arr(5), ug, gt, up, gr_j, gt_j
    integer(i32) :: j

    p = params_base
    p%shell%beta_g_max = bg

    r5(1:4)      = r_pre(1:4)
    r5(5)        = p%phyllo%R0
    th5_arr(1:4) = th_pre(1:4)
    th5_arr(5)   = th5

    do j = 1_i32, 4_i32
      call evaluate_petal_state(p%shell, real(5_i32 - j, wp), st)
      call build_local_petal_nodes(p%shell, st, nodes(j))
      if (j == 1_i32) then
        kx1_t4 = st%kappa_x_bar
        ky1_t4 = st%kappa_y_bar
      end if
    end do
    call evaluate_petal_state(p%shell, 0.0_wp, st)
    call build_local_petal_nodes(p%shell, st, nodes(5))

    call eval_u_g_and_grad(5_i32, r5, th5_arr, 5_i32, p%phyllo, ug, b5_g, gt)

    b5_c = 0.0_wp
    do j = 1_i32, 4_i32
      call eval_u_contact_pair(r5(5), th5_arr(5), nodes(5), &
                               r5(j), th5_arr(j), nodes(j), &
                               p%contact, up, gr_j, gt_j)
      b5_c_nbr(j) = gr_j
      b5_c        = b5_c + gr_j
    end do
    b5_tot = b5_g + b5_c
  end subroutine eval_b5_on_frozen

  ! ----------------------------------------------------------------------------
  ! Bisect static root B5_tot(bg) = 0 on frozen uncoupled Kitazawa geometry.
  ! ----------------------------------------------------------------------------
  pure real(wp) function bisect_static_b5_zero(r_pre, th_pre, th5, params_base) result(bg_zero)
    real(wp),           intent(in) :: r_pre(4), th_pre(4), th5
    type(sim_params_t), intent(in) :: params_base

    real(wp) :: lo, hi, mid, bt_lo, bt_hi, bt_m, bg_d, bc_d, nbr(4), kx, ky
    integer(i32) :: iter

    call eval_b5_on_frozen(r_pre, th_pre, th5, params_base, 0.0_wp, bt_lo, bg_d, bc_d, nbr, kx, ky)
    call eval_b5_on_frozen(r_pre, th_pre, th5, params_base, 3.0_wp, bt_hi, bg_d, bc_d, nbr, kx, ky)

    if (bt_lo <= 0.0_wp) then
      bg_zero = 0.0_wp
      return
    end if
    if (bt_hi >= 0.0_wp) then
      bg_zero = 3.0_wp
      return
    end if

    lo = 0.0_wp
    hi = 3.0_wp
    do iter = 1_i32, 24_i32
      mid = 0.5_wp * (lo + hi)
      call eval_b5_on_frozen(r_pre, th_pre, th5, params_base, mid, bt_m, bg_d, bc_d, nbr, kx, ky)
      if (bt_m > 0.0_wp) then
        lo = mid
      else
        hi = mid
      end if
    end do
    bg_zero = 0.5_wp * (lo + hi)
  end function bisect_static_b5_zero

  ! ----------------------------------------------------------------------------
  ! Extract exact pre-birth positions (r(1:4), th(1:4)) and birth angle th5 at t=4
  ! by running a 4-primordium simulation through t = 4.0.
  ! ----------------------------------------------------------------------------
  pure subroutine get_prebirth_state(ratio, alpha, bg, kc, couple_ini, &
                                     r_pre, th_pre, th5, b5_tot, b5_g, b5_c)
    real(wp), intent(in)  :: ratio, alpha, bg, kc
    logical,  intent(in)  :: couple_ini
    real(wp), intent(out) :: r_pre(4), th_pre(4), th5, b5_tot, b5_g, b5_c

    type(sim_params_t)  :: p
    type(sim_result_t)  :: res
    type(shell_state_t) :: st
    type(petal_nodes_t) :: nodes(5)
    real(wp) :: r5(5), th5_arr(5)
    integer(i32) :: j

    call init_v2_params(p, ratio, alpha, bg, kc, couple_ini)
    p%phyllo%max_primordia = 4_i32
    call run_simulation(p, res)

    r_pre(1:4)  = res%r(1:4)
    th_pre(1:4) = res%th(1:4)

    do j = 1_i32, 4_i32
      call evaluate_petal_state(p%shell, real(5_i32 - j, wp), st)
      call build_local_petal_nodes(p%shell, st, nodes(j))
    end do
    call evaluate_petal_state(p%shell, 0.0_wp, st)
    call build_local_petal_nodes(p%shell, st, nodes(5))

    th5 = find_next_initiation_angle(r_pre, th_pre, nodes(1:4), nodes(5), 4_i32, p)
    r5(1:4)      = r_pre(1:4);  r5(5)      = p%phyllo%R0
    th5_arr(1:4) = th_pre(1:4); th5_arr(5) = th5
    call eval_radial_barrier(5_i32, r5, th5_arr, nodes, 5_i32, p, b5_tot, b5_g, b5_c)
  end subroutine get_prebirth_state

  ! ----------------------------------------------------------------------------
  ! Part 1: Compare ODE beta_g^crit (cpl=F vs cpl=T) against static B5=0
  !         prediction on frozen uncoupled Kitazawa geometry across R0/(V*tau).
  ! ----------------------------------------------------------------------------
  subroutine run_boundary_comparison()
    integer(i32), parameter :: N_RAT = 21_i32
    real(wp),     parameter :: KC_LIST(2) = [50.0_wp, 200.0_wp]

    real(wp) :: ratios(N_RAT)
    real(wp) :: bg_post(N_RAT, 2), bg_cpl(N_RAT, 2), bg_stat0(N_RAT, 2)
    real(wp) :: max_dr_pre(N_RAT, 2), max_dth_pre(N_RAT, 2), dth5_diff(N_RAT, 2)
    real(wp) :: b5g_crit(N_RAT, 2), b5c_post(N_RAT, 2), b5c_cpl(N_RAT, 2)
    real(wp) :: kx1_crit(N_RAT, 2), ky1_crit(N_RAT, 2), frac_j1(N_RAT, 2), frac_j2(N_RAT, 2)
    real(wp) :: r1_pre(N_RAT, 2), r2_pre(N_RAT, 2)
    integer(i32) :: ir, ik, idx, n_tot, u, ios
    real(wp) :: frac
    character(len=256) :: errmsg

    do ir = 1_i32, N_RAT
      frac = real(ir - 1_i32, wp) / real(N_RAT - 1_i32, wp)
      ratios(ir) = 3.5_wp * ((12.0_wp / 3.5_wp) ** frac)
    end do

    n_tot = N_RAT * 2_i32
    !$omp parallel do default(none) &
    !$omp   shared(ratios, bg_post, bg_cpl, bg_stat0, max_dr_pre, max_dth_pre, dth5_diff, &
    !$omp          b5g_crit, b5c_post, b5c_cpl, kx1_crit, ky1_crit, frac_j1, frac_j2,     &
    !$omp          r1_pre, r2_pre, n_tot) &
    !$omp   private(idx, ik, ir) schedule(dynamic, 1)
    do idx = 1_i32, n_tot
      block
        type(sim_params_t) :: p_ref
        real(wp) :: r0_p(4), th0_p(4), th5_0, bt0, bg0, bc0
        real(wp) :: rp_f(4), thp_f(4), th5_f, btf, bgf, bcf
        real(wp) :: rp_t(4), thp_t(4), th5_t, btt, bgt, bct
        real(wp) :: nbr(4), kx1, ky1, bt_d, bg_d, bc_d, bg_eval
        integer(i32) :: j

        ik = (idx - 1_i32) / N_RAT + 1_i32
        ir = mod(idx - 1_i32, N_RAT) + 1_i32

        ! 1. Exact ODE bisected boundaries for cpl=F and cpl=T
        bg_post(ir, ik) = bisect_ode_beta_crit(ratios(ir), 2.0_wp, KC_LIST(ik), .false.)
        bg_cpl(ir, ik)  = bisect_ode_beta_crit(ratios(ir), 2.0_wp, KC_LIST(ik), .true.)

        ! 2. Frozen uncoupled Kitazawa (k_c = 0) pre-birth state at t = 4
        call get_prebirth_state(ratios(ir), 2.0_wp, 0.0_wp, 0.0_wp, .false., &
                                r0_p, th0_p, th5_0, bt0, bg0, bc0)
        call init_v2_params(p_ref, ratios(ir), 2.0_wp, 0.0_wp, KC_LIST(ik), .false.)
        bg_stat0(ir, ik) = bisect_static_b5_zero(r0_p, th0_p, th5_0, p_ref)

        ! 3. Compare coupled pre-birth geometry at bg = bg_cpl (both cpl=F and cpl=T)
        bg_eval = max(0.0_wp, bg_cpl(ir, ik))
        call get_prebirth_state(ratios(ir), 2.0_wp, bg_eval, KC_LIST(ik), .false., &
                                rp_f, thp_f, th5_f, btf, bgf, bcf)
        call get_prebirth_state(ratios(ir), 2.0_wp, bg_eval, KC_LIST(ik), .true.,  &
                                rp_t, thp_t, th5_t, btt, bgt, bct)

        max_dr_pre(ir, ik)  = maxval(abs(rp_t - rp_f))
        max_dth_pre(ir, ik) = 0.0_wp
        do j = 1_i32, 4_i32
          max_dth_pre(ir, ik) = max(max_dth_pre(ir, ik), angular_distance_deg(thp_t(j), thp_f(j)))
        end do
        dth5_diff(ir, ik) = angular_distance_deg(th5_t, th5_f)
        b5g_crit(ir, ik)  = bgf
        b5c_post(ir, ik)  = bcf
        b5c_cpl(ir, ik)   = bct
        r1_pre(ir, ik)    = r0_p(1)
        r2_pre(ir, ik)    = r0_p(2)

        ! Per-neighbor contribution on frozen geometry at bg_eval
        call eval_b5_on_frozen(rp_f, thp_f, th5_f, p_ref, bg_eval, bt_d, bg_d, bc_d, nbr, kx1, ky1)
        kx1_crit(ir, ik) = kx1
        ky1_crit(ir, ik) = ky1
        if (abs(bc_d) > 1.0e-12_wp) then
          frac_j1(ir, ik) = nbr(1) / bc_d
          frac_j2(ir, ik) = nbr(2) / bc_d
        else
          frac_j1(ir, ik) = 0.0_wp
          frac_j2(ir, ik) = 0.0_wp
        end if
      end block
    end do
    !$omp end parallel do

    open (newunit=u, file='data/study1_semianalytical_b5.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write study1_semianalytical_b5.csv'

    write (u, '(a)') 'k_contact,R0_over_Vtau,bg_ode_post,bg_ode_cpl,diff_post_cpl,bg_static_B5zero,' // &
                     'kx1_at_t4_crit,ky1_at_t4_crit,r1_pre_ctrl,r2_pre_ctrl,' // &
                     'max_dr_pre_cpl_vs_post,max_dth_pre_deg,dth5_cpl_vs_post_deg,' // &
                     'B5_g_at_crit,B5_c_post_at_crit,B5_c_cpl_at_crit,frac_B5c_petal1,frac_B5c_petal2'

    write (output_unit, '(a)') '=== STUDY 1A: SEMI-ANALYTICAL B5=0 & COUPLE_INI INVARIANCE (alpha=2.0) ==='
    do ik = 1_i32, 2_i32
      write (output_unit, '(a,f5.1,a)') '--- k_contact = ', KC_LIST(ik), ' ---'
      write (output_unit, '(a)') &
        '  R0/Vt | bg_post | bg_cpl  | |diff| | bg(B5=0)| kx1(t4) | max|dr| | dth5(deg)| B5_g     | B5_c(F)  | B5_c(T)  | f_p1'
      do ir = 1_i32, N_RAT
        write (u, '(f7.1,17(",",es14.6))') &
          KC_LIST(ik), ratios(ir), bg_post(ir,ik), bg_cpl(ir,ik), &
          abs(bg_post(ir,ik) - bg_cpl(ir,ik)), bg_stat0(ir,ik),   &
          kx1_crit(ir,ik), ky1_crit(ir,ik), r1_pre(ir,ik), r2_pre(ir,ik), &
          max_dr_pre(ir,ik), max_dth_pre(ir,ik), dth5_diff(ir,ik), &
          b5g_crit(ir,ik), b5c_post(ir,ik), b5c_cpl(ir,ik), frac_j1(ir,ik), frac_j2(ir,ik)

        if (mod(ir - 1_i32, 2_i32) == 0_i32) then
          write (output_unit, '(f7.2,a,f7.4,a,f7.4,a,f6.4,a,f7.4,a,f7.3,a,f7.4,a,f8.3,a,es9.2,a,es9.2,a,es9.2,a,f5.2)') &
            ratios(ir), ' | ', bg_post(ir,ik), ' | ', bg_cpl(ir,ik), ' | ', &
            abs(bg_post(ir,ik) - bg_cpl(ir,ik)), ' | ', bg_stat0(ir,ik), ' | ', &
            kx1_crit(ir,ik), ' | ', max_dr_pre(ir,ik), ' | ', dth5_diff(ir,ik), ' | ', &
            b5g_crit(ir,ik), ' | ', b5c_post(ir,ik), ' | ', b5c_cpl(ir,ik), ' | ', frac_j1(ir,ik)
        end if
      end do
    end do
    close (u)
    write (output_unit, '(a)') 'Wrote: data/study1_semianalytical_b5.csv'
  end subroutine run_boundary_comparison

  ! ----------------------------------------------------------------------------
  ! Part 2: Detailed B5_c(beta_g) and per-petal decomposition curves at 3 ratios.
  ! ----------------------------------------------------------------------------
  subroutine run_detailed_b5_curves()
    real(wp),     parameter :: RAT_PROBES(3) = [5.35_wp, 7.30_wp, 10.00_wp]
    integer(i32), parameter :: N_BG = 51_i32
    integer(i32) :: ip, ib, u, ios
    real(wp) :: bg, r_pre(4), th_pre(4), th5, bt, bg_v, bc_v
    real(wp) :: r_f(4), th_f(4), th5_f, bt_f, bg_f, bc_f
    real(wp) :: r_t(4), th_t(4), th5_t, bt_t, bg_t, bc_t
    real(wp) :: nbr(4), kx1, ky1
    type(sim_params_t) :: p_ref, p_full
    type(sim_result_t) :: res_f, res_t
    type(whorl_diag_t) :: diag_f, diag_t
    character(len=256) :: errmsg

    open (newunit=u, file='data/study1_b5_vs_beta_curve.csv', status='replace', action='write', &
          iostat=ios, iomsg=errmsg)
    if (ios /= 0_i32) error stop 'Cannot write study1_b5_vs_beta_curve.csv'

    write (u, '(a)') 'R0_over_Vtau,beta_g_max,kx1_t4,ky1_t4,' // &
                     'B5g_frozen,B5c_frozen,B5c_p1,B5c_p2,B5c_p3,B5c_p4,' // &
                     'B5tot_post,B5c_post,M_post,init_dr5_post,th5_post_deg,' // &
                     'B5tot_cpl,B5c_cpl,M_cpl,init_dr5_cpl,th5_cpl_deg'

    do ip = 1_i32, 3_i32
      call get_prebirth_state(RAT_PROBES(ip), 2.0_wp, 0.0_wp, 0.0_wp, .false., &
                              r_pre, th_pre, th5, bt, bg_v, bc_v)
      call init_v2_params(p_ref, RAT_PROBES(ip), 2.0_wp, 0.0_wp, 200.0_wp, .false.)

      do ib = 1_i32, N_BG
        bg = 2.5_wp * real(ib - 1_i32, wp) / real(N_BG - 1_i32, wp)
        call eval_b5_on_frozen(r_pre, th_pre, th5, p_ref, bg, bt, bg_v, bc_v, nbr, kx1, ky1)

        call get_prebirth_state(RAT_PROBES(ip), 2.0_wp, bg, 200.0_wp, .false., &
                                r_f, th_f, th5_f, bt_f, bg_f, bc_f)
        call get_prebirth_state(RAT_PROBES(ip), 2.0_wp, bg, 200.0_wp, .true.,  &
                                r_t, th_t, th5_t, bt_t, bg_t, bc_t)

        call init_v2_params(p_full, RAT_PROBES(ip), 2.0_wp, bg, 200.0_wp, .false.)
        call run_simulation(p_full, res_f); call analyze_whorl(p_full, res_f, diag_f)

        call init_v2_params(p_full, RAT_PROBES(ip), 2.0_wp, bg, 200.0_wp, .true.)
        call run_simulation(p_full, res_t); call analyze_whorl(p_full, res_t, diag_t)

        write (u, '(f6.2,11(",",es14.6),",",i0,4(",",es14.6),",",i0,2(",",es14.6))') &
          RAT_PROBES(ip), bg, kx1, ky1, bg_v, bc_v, nbr(1), nbr(2), nbr(3), nbr(4), &
          bt_f, bc_f, diag_f%merosity, res_f%init_dr(5), th5_f * rad2deg,           &
          bt_t, bc_t, diag_t%merosity, res_t%init_dr(5), th5_t * rad2deg
      end do
    end do
    close (u)
    write (output_unit, '(a)') 'Wrote: data/study1_b5_vs_beta_curve.csv'
  end subroutine run_detailed_b5_curves

end program run_semianalytical_b5
