! ==============================================================================
! Program: test_contact_grad
! Purpose: Rigorous numerical verification of mod_params and mod_potentials.
!
! Checks:
!   1. Namelist (.nml) parsing of configs/kitazawa_baseline.nml & couple_ini=.false.
!   2. Exact zero-contact limit: k_contact = 0 => U_contact = 0, grad = 0, B^(c) = 0.
!   3. Analytical gradients of U_g (dU_g/dr, dU_g/dtheta) vs. central finite
!      differences (< 1e-9).
!   4. Analytical gradients of U_contact (dU_c/dr, dU_c/dtheta) vs. central finite
!      differences (< 1e-8) for BOTH:
!        - gamma = 3.0 (C^2 cubic soft-sphere) and gamma = 2.5 (Hertzian),
!        - closed-bud (beta_g < beta_g*) and open-petal (beta_g > beta_g*) states,
!        - dense overlapping 5-petal heterochronic whorl (distinct ages s_k).
!   5. Exact global rotational symmetry invariant: sum_k dU_contact,k/dtheta_k = 0
!      and exact consistency grad_k U_tot,k == grad_k E_sys (< 1e-8).
!   6. Exact radial barrier decomposition B_k = B_k^(g) + B_k^(c) vs. FD (< 1e-8)
!      and confirmation that curvature reversal shifts B_k^(c).
!   7. Initiation angle finder accuracy vs. analytical 2nd/3rd primordium checks.
! ==============================================================================
program test_contact_grad
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_kinds,       only: wp, i32, output_unit, error_unit, pi, deg2rad
  use mod_liang_shell, only: shell_state_t, petal_nodes_t, &
                             evaluate_petal_state, build_local_petal_nodes
  use mod_params,      only: sim_params_t, read_params_nml
  use mod_potentials,  only: eval_u_ini, eval_u_ini_coupled, find_next_initiation_angle, &
                             eval_u_g_and_grad, eval_u_contact_and_grad,                 &
                             eval_total_potential_and_grad, eval_all_gradients,          &
                             eval_system_energy, eval_radial_barrier
  implicit none (type, external)

  real(wp), parameter :: TOL_GRAD  = 1.0e-8_wp
  real(wp), parameter :: TOL_EXACT = 1.0e-13_wp

  integer(i32) :: n_pass, n_fail

  n_pass = 0_i32
  n_fail = 0_i32

  write (output_unit, '(a)') '=================================================================='
  write (output_unit, '(a)') '  UNIT TEST SUITE: mod_params & mod_potentials (Block 2)'
  write (output_unit, '(a)') '=================================================================='

  call check_namelist_io(n_pass, n_fail)
  call check_zero_contact_limit(n_pass, n_fail)
  call check_u_g_gradient(n_pass, n_fail)
  call check_u_contact_gradients(3.0_wp, 0.2_wp, 'U_contact grad (gamma=3.0, bud)',   n_pass, n_fail)
  call check_u_contact_gradients(3.0_wp, 2.5_wp, 'U_contact grad (gamma=3.0, open)',  n_pass, n_fail)
  call check_u_contact_gradients(2.5_wp, 0.2_wp, 'U_contact grad (gamma=2.5, bud)',   n_pass, n_fail)
  call check_u_contact_gradients(2.5_wp, 2.5_wp, 'U_contact grad (gamma=2.5, open)',  n_pass, n_fail)
  call check_symmetry_and_system_energy(n_pass, n_fail)
  call check_radial_barrier_and_elastic_shift(n_pass, n_fail)
  call check_initiation_angle_finder(n_pass, n_fail)
  call check_fast_symmetric_and_phi0(n_pass, n_fail)

  write (output_unit, '(a)') '------------------------------------------------------------------'
  write (output_unit, '(a,i0,a,i0)') 'Summary: PASSED = ', n_pass, ', FAILED = ', n_fail
  write (output_unit, '(a)') '=================================================================='

  if (n_fail > 0_i32) then
    write (error_unit, '(a)') 'ERROR: One or more tests in test_contact_grad FAILED.'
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

  ! Helper: build a dense heterochronic 5-petal whorl at Kitazawa scale (R0=20)
  ! with exact Liang-Mahadevan aspect ratios (a0/b0=3, t0/b0=0.1) and strong 3D overlap
  subroutine build_test_whorl(params, r, th, nodes_arr)
    type(sim_params_t),  intent(in)  :: params
    real(wp),            intent(out) :: r(5), th(5)
    type(petal_nodes_t), intent(out) :: nodes_arr(5)

    type(shell_state_t) :: st
    real(wp), parameter :: ages(5) = [4.5_wp, 3.5_wp, 2.5_wp, 1.5_wp, 0.5_wp]
    integer(i32) :: k

    ! Compact bud radii around R0 = 20 so growing 3D petals overlap in aestivation
    r  = [23.5_wp, 22.8_wp, 21.9_wp, 21.0_wp, 20.0_wp]
    th = [0.0_wp, 2.95_wp, 1.05_wp, 4.45_wp, 1.95_wp]

    do k = 1_i32, 5_i32
      call evaluate_petal_state(params%shell, ages(k), st)
      call build_local_petal_nodes(params%shell, st, nodes_arr(k))
    end do
  end subroutine build_test_whorl

  ! ----------------------------------------------------------------------------
  ! Test 1: Namelist I/O on configs/kitazawa_baseline.nml
  ! ----------------------------------------------------------------------------
  subroutine check_namelist_io(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    integer(i32) :: ierr
    character(len=256) :: errmsg
    character(len=160) :: msg
    logical :: ok

    ! Perturb defaults before reading to confirm namelist overrides them
    p%phyllo%R0        = -1.0_wp
    p%contact%k_contact = 99.0_wp
    p%contact%couple_ini = .true.

    call read_params_nml('configs/kitazawa_baseline.nml', p, ierr, errmsg)

    ok = (ierr == 0_i32) .and. &
         (abs(p%phyllo%R0 - 20.0_wp) < TOL_EXACT) .and. &
         (abs(p%phyllo%V_tau - 6.0_wp) < TOL_EXACT) .and. &
         (abs(p%phyllo%alpha - 2.0_wp) < TOL_EXACT) .and. &
         (abs(p%contact%k_contact) < TOL_EXACT) .and. &
         (.not. p%contact%couple_ini) .and. &
         (trim(p%integ%mode) == 'rk4')

    if (ierr /= 0_i32) then
      msg = trim(errmsg)
    else
      write (msg, '(a,f5.1,a,f4.1,a,f4.1,a,l1)') &
        'R0=', p%phyllo%R0, ', alpha=', p%phyllo%alpha, &
        ', k_c=', p%contact%k_contact, ', couple_ini=', p%contact%couple_ini
    end if
    call report_test('Namelist I/O (kitazawa_baseline)', ok, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_namelist_io

  ! ----------------------------------------------------------------------------
  ! Test 2: Exact zero-contact limit when k_contact = 0.0
  ! ----------------------------------------------------------------------------
  subroutine check_zero_contact_limit(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t)  :: p
    type(petal_nodes_t) :: nodes(5)
    real(wp) :: r(5), th(5)
    real(wp) :: u_tot, u_g, u_c, gr_tot, gt_tot, u_g_only, gr_g, gt_g
    real(wp) :: b_tot, b_g, b_c, u_ini_base, u_ini_coup, max_diff
    integer(i32) :: k
    character(len=160) :: msg

    p%phyllo%R0         = 20.0_wp
    p%shell%a0          = 36.0_wp
    p%shell%b0          = 22.0_wp
    p%shell%t0          = 2.2_wp
    p%shell%r_core      = 5.0_wp
    p%shell%tau_g       = 2.0_wp
    p%contact%k_contact = 0.0_wp
    p%contact%couple_ini = .false.
    call build_test_whorl(p, r, th, nodes)

    max_diff = 0.0_wp
    do k = 1_i32, 5_i32
      call eval_total_potential_and_grad(k, r, th, nodes, 5_i32, p, &
                                         u_tot, u_g, u_c, gr_tot, gt_tot)
      call eval_u_g_and_grad(k, r, th, 5_i32, p%phyllo, u_g_only, gr_g, gt_g)
      call eval_radial_barrier(k, r, th, nodes, 5_i32, p, b_tot, b_g, b_c)

      max_diff = max(max_diff, abs(u_c), abs(b_c), abs(u_tot - u_g_only), &
                     abs(gr_tot - gr_g), abs(gt_tot - gt_g), abs(b_tot - b_g))
    end do

    u_ini_base = eval_u_ini(0.75_wp, r, th, 5_i32, p%phyllo)
    u_ini_coup = eval_u_ini_coupled(0.75_wp, r, th, nodes, nodes(5), 5_i32, p)
    max_diff   = max(max_diff, abs(u_ini_base - u_ini_coup))

    write (msg, '(a,es10.3)') 'max deviation from Kitazawa limit = ', max_diff
    call report_test('Exact k_contact=0 limit', max_diff < TOL_EXACT, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_zero_contact_limit

  ! ----------------------------------------------------------------------------
  ! Test 3: Analytical gradient of Kitazawa U_g vs. central finite differences
  ! ----------------------------------------------------------------------------
  subroutine check_u_g_gradient(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t) :: p
    real(wp) :: r(5), th(5), r_p(5), r_m(5), th_p(5), th_m(5)
    real(wp) :: u_g, gr_an, gt_an, up, um, gr_fd, gt_fd, d1, d2
    real(wp) :: eps, max_err
    integer(i32) :: k
    character(len=160) :: msg

    r   = [26.0_wp, 24.5_wp, 22.8_wp, 21.1_wp, 20.0_wp]
    th  = [0.0_wp, 3.05_wp, 1.12_wp, 4.68_wp, 2.31_wp]
    eps = 1.0e-6_wp
    max_err = 0.0_wp

    do k = 1_i32, 5_i32
      call eval_u_g_and_grad(k, r, th, 5_i32, p%phyllo, u_g, gr_an, gt_an)

      r_p = r; r_m = r
      r_p(k) = r(k) + eps; r_m(k) = r(k) - eps
      call eval_u_g_and_grad(k, r_p, th, 5_i32, p%phyllo, up, d1, d2)
      call eval_u_g_and_grad(k, r_m, th, 5_i32, p%phyllo, um, d1, d2)
      gr_fd = (up - um) / (2.0_wp * eps)

      th_p = th; th_m = th
      th_p(k) = th(k) + eps; th_m(k) = th(k) - eps
      call eval_u_g_and_grad(k, r, th_p, 5_i32, p%phyllo, up, d1, d2)
      call eval_u_g_and_grad(k, r, th_m, 5_i32, p%phyllo, um, d1, d2)
      gt_fd = (up - um) / (2.0_wp * eps)

      max_err = max(max_err, abs(gr_an - gr_fd), abs(gt_an - gt_fd))
    end do

    write (msg, '(a,es10.3)') 'max |grad(U_g) - FD| = ', max_err
    call report_test('Analytical grad(U_g) vs FD', max_err < 1.0e-9_wp, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_u_g_gradient

  ! ----------------------------------------------------------------------------
  ! Test 4: Analytical gradients of 3D U_contact vs. central finite differences
  ! ----------------------------------------------------------------------------
  subroutine check_u_contact_gradients(gamma_exp, beta_g_max, label, pass_cnt, fail_cnt)
    real(wp),         intent(in)    :: gamma_exp, beta_g_max
    character(len=*), intent(in)    :: label
    integer(i32),     intent(inout) :: pass_cnt, fail_cnt

    type(sim_params_t)  :: p
    type(petal_nodes_t) :: nodes(5)
    real(wp) :: r(5), th(5), r_p(5), r_m(5), th_p(5), th_m(5)
    real(wp) :: u_c, gr_an, gt_an, up, um, gr_fd, gt_fd, d1, d2
    real(wp) :: eps, max_err, max_uc
    integer(i32) :: k
    logical :: all_finite
    character(len=160) :: msg

    p%phyllo%R0         = 20.0_wp
    p%shell%a0          = 36.0_wp
    p%shell%b0          = 22.0_wp
    p%shell%t0          = 2.2_wp
    p%shell%r_core      = 5.0_wp   ! Imbricate bud overlap at R0=20 across all 5 heterochronic petals
    p%shell%tau_g       = 2.0_wp
    p%shell%beta_g_max  = beta_g_max
    p%contact%k_contact = 15.0_wp
    p%contact%gamma_exp = gamma_exp

    call build_test_whorl(p, r, th, nodes)

    eps        = 1.0e-6_wp
    max_err    = 0.0_wp
    max_uc     = 0.0_wp
    all_finite = .true.

    do k = 1_i32, 5_i32
      call eval_u_contact_and_grad(k, r, th, nodes, 5_i32, p%contact, u_c, gr_an, gt_an)
      max_uc = max(max_uc, u_c)
      if (.not. (ieee_is_finite(u_c) .and. ieee_is_finite(gr_an) .and. ieee_is_finite(gt_an))) then
        all_finite = .false.
      end if

      r_p = r; r_m = r
      r_p(k) = r(k) + eps; r_m(k) = r(k) - eps
      call eval_u_contact_and_grad(k, r_p, th, nodes, 5_i32, p%contact, up, d1, d2)
      call eval_u_contact_and_grad(k, r_m, th, nodes, 5_i32, p%contact, um, d1, d2)
      gr_fd = (up - um) / (2.0_wp * eps)

      th_p = th; th_m = th
      th_p(k) = th(k) + eps; th_m(k) = th(k) - eps
      call eval_u_contact_and_grad(k, r, th_p, nodes, 5_i32, p%contact, up, d1, d2)
      call eval_u_contact_and_grad(k, r, th_m, nodes, 5_i32, p%contact, um, d1, d2)
      gt_fd = (up - um) / (2.0_wp * eps)

      max_err = max(max_err, abs(gr_an - gr_fd), abs(gt_an - gt_fd))
    end do

    write (msg, '(a,es10.3,a,es10.3)') 'max(U_c)=', max_uc, ', max|grad - FD|=', max_err
    call report_test(label, all_finite .and. (max_uc > 1.0e-4_wp) .and. (max_err < TOL_GRAD), &
                     trim(msg), pass_cnt, fail_cnt)
  end subroutine check_u_contact_gradients

  ! ----------------------------------------------------------------------------
  ! Test 5: Global rotational torque conservation sum_k dU_contact,k/dtheta_k = 0
  !         and exact consistency grad_k U_tot,k == grad_k E_sys.
  ! ----------------------------------------------------------------------------
  subroutine check_symmetry_and_system_energy(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t)  :: p
    type(petal_nodes_t) :: nodes(5)
    real(wp) :: r(5), th(5), r_p(5), r_m(5), th_p(5), th_m(5)
    real(wp) :: u_tot, u_g, u_c, gr_an, gt_an
    real(wp) :: ep, em, eg_d, ec_d, gr_sys, gt_sys
    real(wp) :: sum_torque_c, sum_torque_tot, max_sys_err, eps
    integer(i32) :: k
    character(len=160) :: msg

    p%phyllo%R0         = 20.0_wp
    p%shell%a0          = 36.0_wp
    p%shell%b0          = 22.0_wp
    p%shell%t0          = 2.2_wp
    p%shell%r_core      = 5.0_wp
    p%shell%tau_g       = 2.0_wp
    p%shell%beta_g_max  = 1.8_wp
    p%contact%k_contact = 12.0_wp
    p%contact%gamma_exp = 3.0_wp
    call build_test_whorl(p, r, th, nodes)

    eps            = 1.0e-6_wp
    sum_torque_c   = 0.0_wp
    sum_torque_tot = 0.0_wp
    max_sys_err    = 0.0_wp

    do k = 1_i32, 5_i32
      call eval_total_potential_and_grad(k, r, th, nodes, 5_i32, p, &
                                         u_tot, u_g, u_c, gr_an, gt_an)
      sum_torque_tot = sum_torque_tot + gt_an

      call eval_u_contact_and_grad(k, r, th, nodes, 5_i32, p%contact, u_c, gr_sys, gt_sys)
      sum_torque_c = sum_torque_c + gt_sys

      r_p = r; r_m = r
      r_p(k) = r(k) + eps; r_m(k) = r(k) - eps
      call eval_system_energy(r_p, th, nodes, 5_i32, p, ep, eg_d, ec_d)
      call eval_system_energy(r_m, th, nodes, 5_i32, p, em, eg_d, ec_d)
      gr_sys = (ep - em) / (2.0_wp * eps)

      th_p = th; th_m = th
      th_p(k) = th(k) + eps; th_m(k) = th(k) - eps
      call eval_system_energy(r, th_p, nodes, 5_i32, p, ep, eg_d, ec_d)
      call eval_system_energy(r, th_m, nodes, 5_i32, p, em, eg_d, ec_d)
      gt_sys = (ep - em) / (2.0_wp * eps)

      max_sys_err = max(max_sys_err, abs(gr_an - gr_sys), abs(gt_an - gt_sys))
    end do

    write (msg, '(a,es9.2,a,es9.2,a,es9.2)') &
      '|sum tau_c|=', abs(sum_torque_c), ', |sum tau_tot|=', abs(sum_torque_tot), &
      ', max|grad U - grad E_sys|=', max_sys_err
    call report_test('Torque conservation & E_sys', &
                     abs(sum_torque_c) < TOL_EXACT .and. &
                     abs(sum_torque_tot) < TOL_EXACT .and. &
                     max_sys_err < TOL_GRAD, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_symmetry_and_system_energy

  ! ----------------------------------------------------------------------------
  ! Test 6: Radial barrier decomposition B_k = B_k^(g) + B_k^(c) vs. FD and
  !         sensitivity to Liang-Mahadevan curvature state (closed vs. open).
  ! ----------------------------------------------------------------------------
  subroutine check_radial_barrier_and_elastic_shift(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t)  :: p
    type(petal_nodes_t) :: nodes_bud(5), nodes_open(5)
    real(wp) :: r(5), th(5), rp(5), rm(5)
    real(wp) :: b_tot_bud, b_g_bud, b_c_bud
    real(wp) :: b_tot_open, b_g_open, b_c_open
    real(wp) :: up, um, ug_d, uc_d, gr_d, gt_d, b_fd, err_fd, eps
    character(len=160) :: msg

    p%phyllo%R0         = 20.0_wp
    p%shell%a0          = 36.0_wp
    p%shell%b0          = 22.0_wp
    p%shell%t0          = 2.2_wp
    p%shell%r_core      = 5.0_wp
    p%shell%tau_g       = 2.0_wp
    p%contact%k_contact = 10.0_wp
    p%contact%gamma_exp = 3.0_wp

    ! Closed-bud curvature regime (beta_g < beta_g*)
    p%shell%beta_g_max = 0.0_wp
    call build_test_whorl(p, r, th, nodes_bud)
    call eval_radial_barrier(5_i32, r, th, nodes_bud, 5_i32, p, b_tot_bud, b_g_bud, b_c_bud)

    ! Verify B_5 against finite difference of U_tot at r_5 = R0
    eps   = 1.0e-6_wp
    rp    = r; rm = r
    rp(5) = p%phyllo%R0 + eps
    rm(5) = p%phyllo%R0 - eps
    call eval_total_potential_and_grad(5_i32, rp, th, nodes_bud, 5_i32, p, &
                                       up, ug_d, uc_d, gr_d, gt_d)
    call eval_total_potential_and_grad(5_i32, rm, th, nodes_bud, 5_i32, p, &
                                       um, ug_d, uc_d, gr_d, gt_d)
    b_fd   = (up - um) / (2.0_wp * eps)
    err_fd = abs(b_tot_bud - b_fd)

    ! Open-petal curvature regime (beta_g > beta_g*)
    p%shell%beta_g_max = 3.0_wp
    call build_test_whorl(p, r, th, nodes_open)
    call eval_radial_barrier(5_i32, r, th, nodes_open, 5_i32, p, b_tot_open, b_g_open, b_c_open)

    write (msg, '(a,es9.2,a,es10.3,a,es10.3)') &
      '|B5-FD|=', err_fd, ', B5^(c)[bud]=', b_c_bud, ', B5^(c)[open]=', b_c_open
    call report_test('Radial barrier B_k & FvK shift', &
                     err_fd < TOL_GRAD .and. abs(b_c_bud) > 1.0e-8_wp .and. &
                     abs(b_c_bud - b_c_open) > 0.05_wp * max(abs(b_c_bud), abs(b_c_open)), &
                     trim(msg), pass_cnt, fail_cnt)
  end subroutine check_radial_barrier_and_elastic_shift

  ! ----------------------------------------------------------------------------
  ! Test 7: Initiation angle finder recovers pi for 2nd primordium and shifts
  !         3rd primordium below 90 deg when alpha > 0 (Kitazawa Fig. 6A).
  ! ----------------------------------------------------------------------------
  subroutine check_initiation_angle_finder(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t)  :: p
    type(petal_nodes_t) :: nodes(2), nb
    type(shell_state_t) :: st
    real(wp) :: r(2), th(2), th2, th3_a0, th3_a2, d_a0, d_a2
    character(len=160) :: msg

    p%phyllo%R0         = 20.0_wp
    p%phyllo%lambda_ini = 10.0_wp
    p%contact%k_contact = 0.0_wp

    call evaluate_petal_state(p%shell, 0.0_wp, st)
    call build_local_petal_nodes(p%shell, st, nb)
    nodes(1) = nb; nodes(2) = nb

    ! 2nd primordium opposite 1st (theta = pi)
    r(1)  = 26.0_wp; th(1) = 0.0_wp
    th2   = find_next_initiation_angle(r(1:1), th(1:1), nodes(1:1), nb, 1_i32, p)

    ! 3rd primordium: equal radii r1=r2=26 at alpha=0 => exact 90 deg (pi/2)
    r(1) = 26.0_wp; th(1) = 0.0_wp
    r(2) = 26.0_wp; th(2) = pi
    p%phyllo%alpha = 0.0_wp
    th3_a0 = find_next_initiation_angle(r, th, nodes, nb, 2_i32, p)
    d_a0   = min(th3_a0, abs(th3_a0 - pi)) / deg2rad

    ! With alpha = 2.0 (decaying inhibition from primordium 1), theta_3 shifts toward 0 (< 90 deg)
    p%phyllo%alpha = 2.0_wp
    th3_a2 = find_next_initiation_angle(r, th, nodes, nb, 2_i32, p)
    d_a2   = min(th3_a2, 2.0_wp * pi - th3_a2) / deg2rad

    write (msg, '(a,f7.3,a,f6.2,a,f6.2,a)') &
      'th2/pi=', th2 / pi, ', th3(a=0)=', d_a0, ' deg, th3(a=2)=', d_a2, ' deg'
    call report_test('Initiation angle finder (U_ini)', &
                     abs(th2 - pi) < 1.0e-12_wp .and. abs(d_a0 - 90.0_wp) < 0.05_wp .and. &
                     d_a2 < 75.0_wp .and. d_a2 > 30.0_wp, trim(msg), pass_cnt, fail_cnt)
  end subroutine check_initiation_angle_finder

  ! ----------------------------------------------------------------------------
  ! Test 8: Fast symmetric eval_all_gradients matches per-petal reference to
  !         machine precision (< 1e-13), AND newborn (age=0) with phi0 > 0
  !         exhibits non-zero direct steric radial barrier B_5^(c) vs FD.
  ! ----------------------------------------------------------------------------
  subroutine check_fast_symmetric_and_phi0(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(sim_params_t)  :: p
    type(petal_nodes_t) :: nodes(5)
    type(shell_state_t) :: st
    real(wp) :: r(5), th(5), ages(5), rp(5), rm(5)
    real(wp) :: gr_fast(5), gt_fast(5), u_tot, u_g, u_c, gr_ref, gt_ref
    real(wp) :: b_tot, b_g, b_c, up, um, ug_d, uc_d, gr_d, gt_d, b_fd
    real(wp) :: max_diff, err_fd, eps
    integer(i32) :: k
    character(len=160) :: msg

    p%phyllo%R0         = 20.0_wp
    p%shell%a0          = 60.0_wp
    p%shell%b0          = 20.0_wp
    p%shell%t0          = 2.0_wp
    p%shell%kappa_x0_bar = 0.80_wp
    p%shell%kappa_y0_bar = 1.00_wp
    p%shell%psi0        = 0.20_wp
    p%shell%r_core      = 8.0_wp
    p%shell%tau_g       = 1.5_wp
    p%shell%phi0        = 0.30_wp
    p%shell%beta_g_max  = 0.2_wp
    p%contact%k_contact = 50.0_wp
    p%contact%gamma_exp = 3.0_wp

    r    = [26.0_wp, 24.5_wp, 23.0_wp, 21.5_wp, 20.0_wp]
    th   = [0.0_wp, 140.0_wp, 275.0_wp, 65.0_wp, 205.0_wp] * deg2rad
    ages = [4.0_wp, 3.0_wp, 2.0_wp, 1.0_wp, 0.0_wp]  ! Primordium 5 is exact newborn (age = 0)

    do k = 1_i32, 5_i32
      call evaluate_petal_state(p%shell, ages(k), st)
      call build_local_petal_nodes(p%shell, st, nodes(k))
    end do

    ! 1. Exact agreement of fast symmetric kernel vs. per-petal kernel
    call eval_all_gradients(r, th, nodes, 5_i32, p, gr_fast, gt_fast)
    max_diff = 0.0_wp
    do k = 1_i32, 5_i32
      call eval_total_potential_and_grad(k, r, th, nodes, 5_i32, p, &
                                         u_tot, u_g, u_c, gr_ref, gt_ref)
      max_diff = max(max_diff, abs(gr_fast(k) - gr_ref), abs(gt_fast(k) - gt_ref))
    end do

    ! 2. Non-zero direct steric barrier B_5^(c) at birth (age = 0, phi0 = 0.30)
    call eval_radial_barrier(5_i32, r, th, nodes, 5_i32, p, b_tot, b_g, b_c)
    eps   = 1.0e-6_wp
    rp    = r; rm = r
    rp(5) = p%phyllo%R0 + eps
    rm(5) = p%phyllo%R0 - eps
    call eval_total_potential_and_grad(5_i32, rp, th, nodes, 5_i32, p, up, ug_d, uc_d, gr_d, gt_d)
    call eval_total_potential_and_grad(5_i32, rm, th, nodes, 5_i32, p, um, ug_d, uc_d, gr_d, gt_d)
    b_fd   = (up - um) / (2.0_wp * eps)
    err_fd = abs(b_tot - b_fd)

    write (msg, '(a,es9.2,a,es10.3,a,es9.2)') &
      'max|fast-ref|=', max_diff, ', B5^(c)[age=0]=', b_c, ', |B5-FD|=', err_fd
    call report_test('Fast symmetric grad & phi0 B5^(c)', &
                     max_diff < TOL_EXACT .and. abs(b_c) > 1.0e-6_wp .and. err_fd < TOL_GRAD, &
                     trim(msg), pass_cnt, fail_cnt)
  end subroutine check_fast_symmetric_and_phi0

end program test_contact_grad
