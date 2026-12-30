! ==============================================================================
! Program: test_liang_shell
! Purpose: Rigorous numerical verification of mod_liang_shell against
!          Liang & Mahadevan (2011), PNAS 108(14), 5516-5521.
!
! Checks:
!   1. Intrinsic length L against analytical formula for (a=3, b=1, t0=0.1, nu=0.3).
!   2. Exact pitchfork threshold beta_g* and continuity across beta_g = beta_g*
!      for spherical shells (m = 1, kappa0_bar in {0.0, 0.4, 0.8, 1.0}).
!   3. Quintic Eq. (21) residual |Q(beta)| < 1e-13 and coupled FvK system
!      residual < 1e-13 across wide sweep of m in [0, 1) and beta_g in [-2.5, 10].
!   4. Singularity-free sinc(x) and 3D node geometry at age = 0, kappa_x = 0
!      (straight beam exact limit), and post-buckling curvature reversal.
!   5. World-frame Jacobian check dX/dr and dX/dtheta vs. finite differences.
!   6. IEEE-754 finiteness audit on all outputs.
! ==============================================================================
program test_liang_shell
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_kinds,       only: wp, i32, output_unit, error_unit
  use mod_liang_shell, only: shell_params_t, shell_state_t, petal_nodes_t, &
                             sinc, compute_intrinsic_length,               &
                             compute_pitchfork_threshold,                  &
                             solve_lenticular_shell, evaluate_petal_state, &
                             build_local_petal_nodes, transform_nodes_to_world
  implicit none (type, external)

  real(wp), parameter :: TOL_RES   = 1.0e-13_wp
  real(wp), parameter :: TOL_EXACT = 1.0e-12_wp
  real(wp), parameter :: TOL_FD    = 1.0e-8_wp

  integer(i32) :: n_pass, n_fail

  n_pass = 0_i32
  n_fail = 0_i32

  write (output_unit, '(a)') '=================================================================='
  write (output_unit, '(a)') '  UNIT TEST SUITE: mod_liang_shell (Liang & Mahadevan, 2011)'
  write (output_unit, '(a)') '=================================================================='

  call check_intrinsic_length(n_pass, n_fail)
  call check_spherical_pitchfork(n_pass, n_fail)
  call check_quintic_sweep(n_pass, n_fail)
  call check_3d_nodes_and_limits(n_pass, n_fail)
  call check_world_jacobian(n_pass, n_fail)

  write (output_unit, '(a)') '------------------------------------------------------------------'
  write (output_unit, '(a,i0,a,i0)') 'Summary: PASSED = ', n_pass, ', FAILED = ', n_fail
  write (output_unit, '(a)') '=================================================================='

  if (n_fail > 0_i32) then
    write (error_unit, '(a)') 'ERROR: One or more tests in test_liang_shell FAILED.'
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
  ! Test 1: Intrinsic length L for canonical lily shell (a=3, b=1, t0=0.1, nu=0.3)
  ! ----------------------------------------------------------------------------
  subroutine check_intrinsic_length(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    real(wp) :: L_val, L_ref, err
    character(len=128) :: msg

    L_val = compute_intrinsic_length(3.0_wp, 1.0_wp, 0.1_wp, 0.3_wp)
    ! Exact: 30 * sqrt(0.91 / (4.6 + 5*(9 + 1/9))) = 30 * sqrt(0.91 / (4.6 + 45.555555...))
    L_ref = 30.0_wp * sqrt(0.91_wp / (4.6_wp + 5.0_wp * (9.0_wp + 1.0_wp / 9.0_wp)))
    err   = abs(L_val - L_ref)

    write (msg, '(a,f10.6,a,es10.3)') 'L = ', L_val, ', |err| = ', err
    call report_test('Intrinsic length L', err < TOL_EXACT .and. ieee_is_finite(L_val), &
                     trim(msg), pass_cnt, fail_cnt)
  end subroutine check_intrinsic_length

  ! ----------------------------------------------------------------------------
  ! Test 2: Spherical petal (m = 1) exact pitchfork threshold beta_g* and branches
  ! ----------------------------------------------------------------------------
  subroutine check_spherical_pitchfork(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(shell_params_t) :: p
    type(shell_state_t)  :: st, st_below, st_above
    real(wp), parameter  :: k0_list(4) = [0.0_wp, 0.4_wp, 0.8_wp, 1.0_wp]
    real(wp), parameter  :: bg_offsets(7) = [-2.0_wp, -0.5_wp, -1.0e-6_wp, 0.0_wp, &
                                              1.0e-6_wp, 0.5_wp, 3.0_wp]
    real(wp) :: bg_star, bg_star_ref, bg, max_fvk_res, max_jump, k0
    integer(i32) :: ik, ib
    logical :: ok_star, ok_res, ok_cont
    character(len=160) :: msg

    p%nu = 0.3_wp
    ok_star     = .true.
    ok_res      = .true.
    ok_cont     = .true.
    max_fvk_res = 0.0_wp
    max_jump    = 0.0_wp

    do ik = 1_i32, size(k0_list)
      k0             = k0_list(ik)
      p%kappa_x0_bar = k0
      p%kappa_y0_bar = k0
      bg_star        = compute_pitchfork_threshold(k0, p%nu)
      bg_star_ref    = (1.0_wp - p%nu) + 0.25_wp * (1.0_wp - p%nu) * (3.0_wp + p%nu) * k0 * k0

      if (abs(bg_star - bg_star_ref) > TOL_EXACT) ok_star = .false.

      do ib = 1_i32, size(bg_offsets)
        bg = bg_star + bg_offsets(ib)
        call solve_lenticular_shell(p, bg, st)
        if (.not. ieee_is_finite(st%beta) .or. &
            .not. ieee_is_finite(st%kappa_x_bar) .or. &
            .not. ieee_is_finite(st%kappa_y_bar)) then
          ok_res = .false.
        end if
        max_fvk_res = max(max_fvk_res, st%residual_fvk)
        if (st%residual_fvk >= TOL_RES) ok_res = .false.
      end do

      ! Verify continuity of beta and curvatures right across beta_g*
      call solve_lenticular_shell(p, bg_star - 1.0e-9_wp, st_below)
      call solve_lenticular_shell(p, bg_star + 1.0e-9_wp, st_above)
      max_jump = max(max_jump, abs(st_above%beta - st_below%beta))
      ! At beta_g = beta_g* + 1e-9, sqrt(1e-9) ~ 3.16e-5
      if (abs(st_above%beta - (p%nu - 1.0_wp)) > TOL_EXACT) ok_cont = .false.
      if (abs(st_above%beta - st_below%beta) > 1.0e-7_wp) ok_cont = .false.
    end do

    ! Check canonical Fig. 4C/D value at k0 = 1.0, nu = 0.3: beta_g* = 0.7 + 0.25*0.7*3.3 = 1.2775
    bg_star = compute_pitchfork_threshold(1.0_wp, 0.3_wp)
    if (abs(bg_star - 1.2775_wp) > TOL_EXACT) ok_star = .false.

    write (msg, '(a,f8.5,a,es10.3,a,es10.3)') &
      'beta_g*(1,0.3)=', bg_star, ', max_fvk_res=', max_fvk_res, ', max_dbeta_jump=', max_jump
    call report_test('Spherical pitchfork (m=1)', ok_star .and. ok_res .and. ok_cont, &
                     trim(msg), pass_cnt, fail_cnt)
  end subroutine check_spherical_pitchfork

  ! ----------------------------------------------------------------------------
  ! Test 3: Quintic Eq. (21) sweep over non-spherical petals m in [0, 0.99]
  !         and beta_g in [-2.5, 10.0]; verifies |Q(beta)| < 1e-13 & FvK < 1e-13.
  ! ----------------------------------------------------------------------------
  subroutine check_quintic_sweep(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(shell_params_t) :: p
    type(shell_state_t)  :: st
    real(wp), parameter  :: m_list(6)  = [0.0_wp, 0.2_wp, 0.5_wp, 0.55_wp, 0.8_wp, 0.99_wp]
    real(wp), parameter  :: ky_list(3) = [0.4_wp, 0.8_wp, 1.0_wp]
    integer(i32), parameter :: n_bg = 126_i32

    integer(i32) :: im, iky, ib, n_cases
    real(wp) :: bg, max_q_res, max_fvk_res, prev_kx
    logical :: ok_all, ok_mono
    character(len=160) :: msg

    p%nu        = 0.3_wp
    ok_all      = .true.
    ok_mono     = .true.
    max_q_res   = 0.0_wp
    max_fvk_res = 0.0_wp
    n_cases     = 0_i32

    do im = 1_i32, size(m_list)
      do iky = 1_i32, size(ky_list)
        p%kappa_y0_bar = ky_list(iky)
        p%kappa_x0_bar = m_list(im) * ky_list(iky)
        prev_kx = 1.0e30_wp

        do ib = 0_i32, n_bg - 1_i32
          bg = -2.5_wp + 12.5_wp * real(ib, wp) / real(n_bg - 1_i32, wp)
          call solve_lenticular_shell(p, bg, st)
          n_cases = n_cases + 1_i32

          if (.not. ieee_is_finite(st%beta) .or. &
              .not. ieee_is_finite(st%kappa_x_bar) .or. &
              .not. ieee_is_finite(st%kappa_y_bar)) then
            ok_all = .false.
          end if

          if (st%beta <= p%nu - 1.0_wp .or. st%beta >= 1.0_wp + p%nu) ok_all = .false.

          max_q_res   = max(max_q_res,   st%residual_q)
          max_fvk_res = max(max_fvk_res, st%residual_fvk)

          if (st%residual_q >= TOL_RES .or. st%residual_fvk >= TOL_RES) ok_all = .false.

          ! Longitudinal curvature must decrease monotonically as marginal growth beta_g rises
          if (ib > 0_i32 .and. st%kappa_x_bar > prev_kx + 1.0e-12_wp) ok_mono = .false.
          prev_kx = st%kappa_x_bar
        end do
      end do
    end do

    write (msg, '(i0,a,es10.3,a,es10.3)') &
      n_cases, ' cases | max|Q|=', max_q_res, ', max_fvk=', max_fvk_res
    call report_test('Quintic Eq.(21) & FvK sweep', ok_all .and. ok_mono, &
                     trim(msg), pass_cnt, fail_cnt)
  end subroutine check_quintic_sweep

  ! ----------------------------------------------------------------------------
  ! Test 4: Closed-form 3D node geometry, sinc(0) limit, age=0 limit, and
  !         longitudinal curvature reversal from closed bud to open petal.
  ! ----------------------------------------------------------------------------
  subroutine check_3d_nodes_and_limits(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(shell_params_t) :: p
    type(shell_state_t)  :: st0, st_flat, st_open
    type(petal_nodes_t)  :: nd0, nd_flat, nd_open
    real(wp) :: err_sinc, err_straight, sum_w, dr_tip_closed, dr_tip_open
    integer(i32) :: mid_last
    logical :: ok_sinc, ok_age0, ok_straight, ok_weights, ok_reversal
    character(len=160) :: msg

    ! Check sinc smoothness at x = 0 and x = 1e-8
    err_sinc = max(abs(sinc(0.0_wp) - 1.0_wp), &
                   abs(sinc(1.0e-8_wp) - (1.0_wp - 1.0e-16_wp / 6.0_wp)))
    ok_sinc = (err_sinc < 1.0e-15_wp)

    ! Age = 0: phi = 0 -> all nodes sit at (dr=0, y=0, z=0) with radius r_core
    call evaluate_petal_state(p, 0.0_wp, st0)
    call build_local_petal_nodes(p, st0, nd0)
    ok_age0 = (maxval(abs(nd0%dr_loc)) < TOL_EXACT) .and. &
              (maxval(abs(nd0%y_loc))  < TOL_EXACT) .and. &
              (maxval(abs(nd0%z_loc))  < TOL_EXACT) .and. &
              (maxval(abs(nd0%rad - p%r_core)) < TOL_EXACT)

    ! Exact straight-beam limit: kappa_x = 0, kappa_y = 0 -> dr = sigma*sin(psi0), z = sigma*cos(psi0)
    st_flat = st0
    st_flat%phi     = 1.0_wp
    st_flat%kappa_x = 0.0_wp
    st_flat%kappa_y = 0.0_wp
    call build_local_petal_nodes(p, st_flat, nd_flat)
    mid_last = 3_i32 * p%n_axial - 1_i32
    err_straight = max( &
      abs(nd_flat%dr_loc(mid_last) - 2.0_wp * p%a0 * (real(p%n_axial, wp) - 0.5_wp) / real(p%n_axial, wp) * sin(p%psi0)), &
      abs(nd_flat%z_loc(mid_last)  - 2.0_wp * p%a0 * (real(p%n_axial, wp) - 0.5_wp) / real(p%n_axial, wp) * cos(p%psi0)))
    ok_straight = (err_straight < TOL_EXACT)

    sum_w      = sum(nd_flat%weight)
    ok_weights = abs(sum_w - real(nd_flat%n_nodes, wp)) < TOL_EXACT

    ! Curvature reversal: closed bud (beta_g = 0) vs. mature open petal (beta_g = 2.5)
    p%beta_g_max = 0.0_wp
    call evaluate_petal_state(p, 10.0_wp, st0)
    call build_local_petal_nodes(p, st0, nd0)
    dr_tip_closed = nd0%dr_loc(mid_last)

    p%beta_g_max = 2.5_wp
    call evaluate_petal_state(p, 10.0_wp, st_open)
    call build_local_petal_nodes(p, st_open, nd_open)
    dr_tip_open = nd_open%dr_loc(mid_last)

    ok_reversal = (st0%kappa_x_bar > 0.0_wp) .and. (st_open%kappa_x_bar < 0.0_wp) .and. &
                  (dr_tip_open > dr_tip_closed)

    write (msg, '(a,es9.2,a,f7.3,a,f7.3,a,f7.3,a,f7.3)') &
      'err_str=', err_straight, ', kx_bar:', st0%kappa_x_bar, '->', st_open%kappa_x_bar, &
      ', dr_tip:', dr_tip_closed, '->', dr_tip_open
    call report_test('3D nodes, sinc & opening', &
                     ok_sinc .and. ok_age0 .and. ok_straight .and. ok_weights .and. ok_reversal, &
                     trim(msg), pass_cnt, fail_cnt)
  end subroutine check_3d_nodes_and_limits

  ! ----------------------------------------------------------------------------
  ! Test 5: Analytical world-frame derivatives dX/dr = e_r and
  !         dX/dtheta = rho*e_theta - y_loc*e_r against central finite differences.
  ! ----------------------------------------------------------------------------
  subroutine check_world_jacobian(pass_cnt, fail_cnt)
    integer(i32), intent(inout) :: pass_cnt, fail_cnt
    type(shell_params_t) :: p
    type(shell_state_t)  :: st
    type(petal_nodes_t)  :: nd
    real(wp), allocatable :: xp(:), yp(:), zp(:), xm(:), ym(:), zm(:)
    real(wp) :: r_k, th_k, eps, ct, st_th, rho
    real(wp) :: dxdr_fd, dydr_fd, dxdt_fd, dydt_fd
    real(wp) :: dxdr_an, dydr_an, dxdt_an, dydt_an
    real(wp) :: max_err
    integer(i32) :: k
    character(len=128) :: msg

    p%beta_g_max = 2.0_wp
    call evaluate_petal_state(p, 4.0_wp, st)
    call build_local_petal_nodes(p, st, nd)

    allocate(xp(nd%n_nodes), yp(nd%n_nodes), zp(nd%n_nodes), &
             xm(nd%n_nodes), ym(nd%n_nodes), zm(nd%n_nodes))

    r_k  = 20.0_wp
    th_k = 1.234567_wp
    eps  = 1.0e-6_wp
    ct   = cos(th_k)
    st_th = sin(th_k)

    max_err = 0.0_wp

    ! Radial finite difference
    call transform_nodes_to_world(nd, r_k + eps, th_k, xp, yp, zp)
    call transform_nodes_to_world(nd, r_k - eps, th_k, xm, ym, zm)
    do k = 1_i32, nd%n_nodes
      dxdr_fd = (xp(k) - xm(k)) / (2.0_wp * eps)
      dydr_fd = (yp(k) - ym(k)) / (2.0_wp * eps)
      dxdr_an = ct
      dydr_an = st_th
      max_err = max(max_err, abs(dxdr_fd - dxdr_an), abs(dydr_fd - dydr_an), &
                    abs((zp(k) - zm(k)) / (2.0_wp * eps)))
    end do

    ! Azimuthal finite difference
    call transform_nodes_to_world(nd, r_k, th_k + eps, xp, yp, zp)
    call transform_nodes_to_world(nd, r_k, th_k - eps, xm, ym, zm)
    do k = 1_i32, nd%n_nodes
      rho     = r_k + nd%dr_loc(k)
      dxdt_fd = (xp(k) - xm(k)) / (2.0_wp * eps)
      dydt_fd = (yp(k) - ym(k)) / (2.0_wp * eps)
      dxdt_an = -rho * st_th - nd%y_loc(k) * ct
      dydt_an =  rho * ct    - nd%y_loc(k) * st_th
      max_err = max(max_err, abs(dxdt_fd - dxdt_an), abs(dydt_fd - dydt_an), &
                    abs((zp(k) - zm(k)) / (2.0_wp * eps)))
    end do

    write (msg, '(a,es10.3)') 'max |FD - analytical Jacobian| = ', max_err
    call report_test('World Jacobian (dX/dr, dX/dtheta)', max_err < TOL_FD, &
                     trim(msg), pass_cnt, fail_cnt)
  end subroutine check_world_jacobian

end program test_liang_shell
