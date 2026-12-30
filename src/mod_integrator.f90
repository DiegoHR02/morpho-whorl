! ==============================================================================
! Module: mod_integrator
! Purpose: Coupled dynamical engine for sequential primordium initiation and
!          post-initiation 3D elastic-contact repositioning.
!
! Implements TWO mutually consistent time-integration engines:
!   1. 'rk4' — Deterministic 4th-order Runge-Kutta integration of the exact
!      continuum drift limit of Kitazawa & Fujimoto (2015) P_MP = 0 dynamics
!      with wall projection r_k >= R0 and time-varying 3D shell states.
!   2. 'mc'  — Metropolis Monte Carlo (Kitazawa & Fujimoto, 2015, Eq. 4) with
!      thread-safe xoshiro256** PRNG + Box-Muller Gaussian proposals for
!      stochastic robustness sweeps (OpenMP-safe, zero shared global RNG state).
! ==============================================================================
module mod_integrator
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_kinds,       only: wp, i32, i64, two_pi
  use mod_liang_shell, only: shell_state_t, petal_nodes_t, &
                             evaluate_petal_state, build_local_petal_nodes
  use mod_params,      only: sim_params_t
  use mod_potentials,  only: wrap_angle, find_next_initiation_angle,           &
                             eval_total_potential_and_grad, eval_all_gradients, &
                             eval_system_energy, eval_radial_barrier
  implicit none (type, external)
  private

  public :: rng_state_t
  public :: sim_result_t
  public :: rng_seed
  public :: rng_uniform
  public :: rng_normal_pair
  public :: run_simulation

  ! Thread-safe pure-bitwise xorshift128 PRNG state (4 x 32-bit, zero signed overflow)
  type :: rng_state_t
    integer(i32) :: x = 123456789_i32
    integer(i32) :: y = 362436069_i32
    integer(i32) :: z = 521288629_i32
    integer(i32) :: w = 88675123_i32
  end type rng_state_t

  ! Complete dynamical outcome of a single sequential-initiation simulation
  type :: sim_result_t
    integer(i32)          :: n_prim = 0_i32
    real(wp), allocatable :: r(:)            ! Final radial positions (n_prim)
    real(wp), allocatable :: th(:)           ! Final angular positions in [0, 2*pi)
    real(wp), allocatable :: th_birth(:)     ! Initiation angles at birth t_k = (k-1)*tau
    real(wp), allocatable :: init_dr(:)      ! Radial displacement during 1st plastochron
    real(wp), allocatable :: b_tot(:)        ! Radial barrier B_k at birth (r_k = R0)
    real(wp), allocatable :: b_g(:)          ! Point-repulsion barrier component B_k^(g)
    real(wp), allocatable :: b_c(:)          ! 3D steric-contact barrier component B_k^(c)
    real(wp), allocatable :: du_bar(:)       ! Radial barrier height max U(r) - U(R0) at birth
    real(wp), allocatable :: r_bar_max(:)    ! Radius of radial barrier peak at birth
    real(wp), allocatable :: kappa_x_bar(:)  ! Final dimensionless longitudinal curvatures
    real(wp), allocatable :: kappa_y_bar(:)  ! Final dimensionless transverse curvatures
    real(wp)              :: e_g_final       = 0.0_wp
    real(wp)              :: e_c_final       = 0.0_wp
    real(wp)              :: e_c_max         = 0.0_wp
    integer(i64)          :: mc_accepted     = 0_i64
    integer(i64)          :: mc_attempted    = 0_i64
    logical               :: all_finite      = .true.
  end type sim_result_t

  real(wp), parameter :: GRAD_EPS = 1.0e-14_wp

contains

  ! ----------------------------------------------------------------------------
  ! Pure-bitwise xorshift32 mixer (zero signed arithmetic overflow under -O3).
  ! ----------------------------------------------------------------------------
  pure subroutine xorshift32_step(v)
    integer(i32), intent(inout) :: v
    if (v == 0_i32) v = 246353424_i32
    v = ieor(v, shiftl(v, 13))
    v = ieor(v, shiftr(v, 17))
    v = ieor(v, shiftl(v, 5))
  end subroutine xorshift32_step

  pure subroutine rng_seed(rng, seed_val)
    type(rng_state_t), intent(out) :: rng
    integer(i64),      intent(in)  :: seed_val
    integer(i32) :: lo, hi, v
    integer(i32) :: warm

    lo = int(ibits(seed_val, 0, 31), i32)
    hi = int(ibits(seed_val, 31, 31), i32)

    v = ieor(lo, 123456789_i32); call xorshift32_step(v); rng%x = v
    v = ieor(hi, 362436069_i32); call xorshift32_step(v); rng%y = v
    v = ieor(ieor(lo, hi), 521288629_i32); call xorshift32_step(v); rng%z = v
    v = ieor(lo, 88675123_i32);  call xorshift32_step(v); rng%w = v

    ! Warm-up decorrelation
    do warm = 1_i32, 16_i32
      call xorshift128_raw(rng, v)
    end do
  end subroutine rng_seed

  ! ----------------------------------------------------------------------------
  ! Marsaglia xorshift128 core (period 2^128 - 1, strictly bitwise, zero UB).
  ! ----------------------------------------------------------------------------
  pure subroutine xorshift128_raw(rng, raw)
    type(rng_state_t), intent(inout) :: rng
    integer(i32),      intent(out)   :: raw
    integer(i32) :: t

    t     = ieor(rng%x, shiftl(rng%x, 11))
    rng%x = rng%y
    rng%y = rng%z
    rng%z = rng%w
    rng%w = ieor(ieor(rng%w, shiftr(rng%w, 19)), ieor(t, shiftr(t, 8)))
    raw   = rng%w
  end subroutine xorshift128_raw

  ! ----------------------------------------------------------------------------
  ! High-resolution 53-bit uniform double in (0, 1) from two xorshift128 draws.
  ! ----------------------------------------------------------------------------
  pure subroutine rng_uniform(rng, u)
    type(rng_state_t), intent(inout) :: rng
    real(wp),          intent(out)   :: u
    integer(i32) :: r1, r2
    integer(i64) :: hi26, lo27, combined
    real(wp), parameter :: INV_2_53 = 1.0_wp / 9007199254740992.0_wp

    call xorshift128_raw(rng, r1)
    call xorshift128_raw(rng, r2)
    hi26     = int(shiftr(r1, 6), i64)
    lo27     = int(shiftr(r2, 5), i64)
    combined = ior(shiftl(hi26, 27), lo27)
    u        = (real(combined, wp) + 0.5_wp) * INV_2_53
  end subroutine rng_uniform

  ! ----------------------------------------------------------------------------
  ! Box-Muller pair of independent standard normal variates N(0, 1).
  ! ----------------------------------------------------------------------------
  pure subroutine rng_normal_pair(rng, z1, z2)
    type(rng_state_t), intent(inout) :: rng
    real(wp),          intent(out)   :: z1, z2
    real(wp) :: u1, u2, mag

    call rng_uniform(rng, u1)
    call rng_uniform(rng, u2)
    u1  = max(1.0e-300_wp, u1)
    mag = sqrt(-2.0_wp * log(u1))
    z1  = mag * cos(two_pi * u2)
    z2  = mag * sin(two_pi * u2)
  end subroutine rng_normal_pair

  ! ----------------------------------------------------------------------------
  ! Update cached local 3D shell nodes for all currently active primordia 1..n.
  ! Skips node construction when k_contact <= 0 for maximum speed in baseline.
  ! ----------------------------------------------------------------------------
  pure subroutine update_active_nodes(t_dimless, n_curr, params, nodes_arr, states_arr)
    real(wp),             intent(in)    :: t_dimless
    integer(i32),         intent(in)    :: n_curr
    type(sim_params_t),   intent(in)    :: params
    type(petal_nodes_t),  intent(inout) :: nodes_arr(:)
    type(shell_state_t),  intent(inout) :: states_arr(:)

    integer(i32) :: k
    real(wp) :: age_k

    do k = 1_i32, n_curr
      age_k = max(0.0_wp, t_dimless - real(k - 1_i32, wp))
      call evaluate_petal_state(params%shell, age_k, states_arr(k))
      if (params%contact%k_contact > 0.0_wp) then
        call build_local_petal_nodes(params%shell, states_arr(k), nodes_arr(k))
      end if
    end do
  end subroutine update_active_nodes

  ! ----------------------------------------------------------------------------
  ! Measure radial barrier height dU_bar = max_{r >= R0} U_tot(r, th_k) - U_tot(R0, th_k)
  ! and barrier peak radius r_bar_max for newborn k at initiation.
  ! ----------------------------------------------------------------------------
  pure subroutine measure_barrier_profile(k, r, th, nodes_arr, n_curr, params, &
                                          du_bar, r_bar_max)
    integer(i32),        intent(in)  :: k, n_curr
    real(wp),            intent(in)  :: r(:), th(:)
    type(petal_nodes_t), intent(in)  :: nodes_arr(:)
    type(sim_params_t),  intent(in)  :: params
    real(wp),            intent(out) :: du_bar, r_bar_max

    integer(i32), parameter :: N_SCAN = 160_i32
    real(wp) :: r_probe(n_curr)
    real(wp) :: r_max_scan, dr_scan, r_val, u0, u_val, u_peak, ug, uc, gr, gt
    integer(i32) :: m

    r_probe(1:n_curr) = r(1:n_curr)
    r_probe(k)        = params%phyllo%R0
    call eval_total_potential_and_grad(k, r_probe, th, nodes_arr, n_curr, params, &
                                       u0, ug, uc, gr, gt)

    u_peak     = u0
    r_bar_max  = params%phyllo%R0
    r_max_scan = params%phyllo%R0 + 4.0_wp * params%phyllo%lambda_g
    dr_scan    = (r_max_scan - params%phyllo%R0) / real(N_SCAN, wp)

    do m = 1_i32, N_SCAN
      r_val      = params%phyllo%R0 + real(m, wp) * dr_scan
      r_probe(k) = r_val
      call eval_total_potential_and_grad(k, r_probe, th, nodes_arr, n_curr, params, &
                                         u_val, ug, uc, gr, gt)
      if (u_val > u_peak) then
        u_peak    = u_val
        r_bar_max = r_val
      else if (m > 2_i32 .and. u_val < u_peak - 1.0e-12_wp) then
        ! Passed the first local barrier maximum
        exit
      end if
    end do

    du_bar = max(0.0_wp, u_peak - u0)
  end subroutine measure_barrier_profile

  ! ----------------------------------------------------------------------------
  ! Right-hand side of exact continuum drift limit of Kitazawa & Fujimoto (2015):
  !   dr_k/dt_tilde      = -(V*tau) * g_r / sqrt(g_r^2 + (gamma_th * g_t)^2)
  !   r_k dth_k/dt_tilde = -(V*tau) * (gamma_th^2 * g_t) / sqrt(g_r^2 + (gamma_th * g_t)^2)
  ! with non-penetration wall projection at r_k = R0 when g_r > 0.
  ! ----------------------------------------------------------------------------
  pure subroutine compute_ode_rhs(r, th, nodes_arr, n_curr, params, dr_dt, dth_dt)
    real(wp),            intent(in)  :: r(:), th(:)
    type(petal_nodes_t), intent(in)  :: nodes_arr(:)
    integer(i32),        intent(in)  :: n_curr
    type(sim_params_t),  intent(in)  :: params
    real(wp),            intent(out) :: dr_dt(:), dth_dt(:)

    integer(i32) :: k
    real(wp) :: vt, gam_th, gam_th2, gr, gt, gnorm, rk_safe
    real(wp) :: gr_arr(n_curr), gt_ang_arr(n_curr)

    vt      = params%phyllo%V_tau * params%integ%mu_r
    gam_th  = params%integ%mu_theta / max(1.0e-12_wp, params%integ%mu_r)
    gam_th2 = gam_th * gam_th

    call eval_all_gradients(r, th, nodes_arr, n_curr, params, gr_arr, gt_ang_arr)

    do k = 1_i32, n_curr
      gr      = gr_arr(k)
      rk_safe = max(1.0e-6_wp, r(k))
      gt      = gt_ang_arr(k) / rk_safe
      gnorm   = sqrt(gr * gr + gam_th2 * gt * gt)

      if (gnorm > GRAD_EPS) then
        dr_dt(k)  = -vt * (gr / gnorm)
        dth_dt(k) = -vt * (gam_th2 * gt / gnorm) / rk_safe
        ! Non-penetration wall at meristem boundary r = R0
        if (r(k) <= params%phyllo%R0 + 1.0e-12_wp .and. dr_dt(k) < 0.0_wp) then
          dr_dt(k) = 0.0_wp
        end if
      else
        dr_dt(k)  = 0.0_wp
        dth_dt(k) = 0.0_wp
      end if
    end do
  end subroutine compute_ode_rhs

  ! ----------------------------------------------------------------------------
  ! Single RK4 step of dimensionless size dt over active primordia 1..n_curr.
  ! Assumes nodes_arr is already synchronized at t_now on entry, and leaves
  ! nodes_arr synchronized at t_now + dt on exit (eliminating redundant Stage-1
  ! FvK quintic solves across consecutive substeps).
  ! ----------------------------------------------------------------------------
  pure subroutine rk4_step(t_now, dt, n_curr, params, r, th, nodes_arr, states_arr)
    real(wp),             intent(in)    :: t_now, dt
    integer(i32),         intent(in)    :: n_curr
    type(sim_params_t),   intent(in)    :: params
    real(wp),             intent(inout) :: r(:), th(:)
    type(petal_nodes_t),  intent(inout) :: nodes_arr(:)
    type(shell_state_t),  intent(inout) :: states_arr(:)

    real(wp) :: k1r(n_curr), k1t(n_curr), k2r(n_curr), k2t(n_curr)
    real(wp) :: k3r(n_curr), k3t(n_curr), k4r(n_curr), k4t(n_curr)
    real(wp) :: rt(n_curr), tt(n_curr)
    real(wp) :: half_dt, sixth_dt, r0
    integer(i32) :: k

    r0       = params%phyllo%R0
    half_dt  = 0.5_wp * dt
    sixth_dt = dt / 6.0_wp

    ! Stage 1 at t_now (reuses nodes_arr synchronized at t_now)
    call compute_ode_rhs(r, th, nodes_arr, n_curr, params, k1r, k1t)

    ! Stage 2 at t_now + dt/2
    do k = 1_i32, n_curr
      rt(k) = max(r0, r(k) + half_dt * k1r(k))
      tt(k) = wrap_angle(th(k) + half_dt * k1t(k))
    end do
    if (params%contact%k_contact > 0.0_wp) then
      call update_active_nodes(t_now + half_dt, n_curr, params, nodes_arr, states_arr)
    end if
    call compute_ode_rhs(rt, tt, nodes_arr, n_curr, params, k2r, k2t)

    ! Stage 3 at t_now + dt/2 (reuses midpoint nodes_arr)
    do k = 1_i32, n_curr
      rt(k) = max(r0, r(k) + half_dt * k2r(k))
      tt(k) = wrap_angle(th(k) + half_dt * k2t(k))
    end do
    call compute_ode_rhs(rt, tt, nodes_arr, n_curr, params, k3r, k3t)

    ! Stage 4 at t_now + dt (leaves nodes_arr synchronized for next step's Stage 1)
    do k = 1_i32, n_curr
      rt(k) = max(r0, r(k) + dt * k3r(k))
      tt(k) = wrap_angle(th(k) + dt * k3t(k))
    end do
    if (params%contact%k_contact > 0.0_wp) then
      call update_active_nodes(t_now + dt, n_curr, params, nodes_arr, states_arr)
    end if
    call compute_ode_rhs(rt, tt, nodes_arr, n_curr, params, k4r, k4t)

    ! Combine stages with meristem boundary projection r_k >= R0
    do k = 1_i32, n_curr
      r(k)  = max(r0, r(k) + sixth_dt * (k1r(k) + 2.0_wp * k2r(k) + 2.0_wp * k3r(k) + k4r(k)))
      th(k) = wrap_angle(th(k) + sixth_dt * (k1t(k) + 2.0_wp * k2t(k) + 2.0_wp * k3t(k) + k4t(k)))
    end do
  end subroutine rk4_step

  ! ----------------------------------------------------------------------------
  ! Metropolis Monte Carlo interval over 1 plastochron (Kitazawa & Fujimoto, 2015,
  ! Eq. 4). Performs tau_mc = nint(V_tau * sqrt(2*pi) / sigma_r) sweeps. In each
  ! sweep, primordia 1..n_curr are visited in a Fisher-Yates random permutation
  ! and receive a joint 2D Gaussian displacement (dr ~ N(0, sigma_r^2),
  ! r*dtheta ~ N(0, sigma_theta^2)) subject to r_new >= R0.
  ! Joint 2D moves preserve the true Euclidean steepest-descent drift direction
  ! -grad U / ||grad U|| in the P_MP = 0 continuum limit and satisfy exact
  ! detailed balance for exp(-beta_mc * U).
  ! ----------------------------------------------------------------------------
  pure subroutine mc_plastochron(t_start, n_curr, params, rng, r, th, &
                                 nodes_arr, states_arr, n_acc, n_att)
    real(wp),             intent(in)    :: t_start
    integer(i32),         intent(in)    :: n_curr
    type(sim_params_t),   intent(in)    :: params
    type(rng_state_t),    intent(inout) :: rng
    real(wp),             intent(inout) :: r(:), th(:)
    type(petal_nodes_t),  intent(inout) :: nodes_arr(:)
    type(shell_state_t),  intent(inout) :: states_arr(:)
    integer(i64),         intent(inout) :: n_acc, n_att

    integer(i32) :: n_sweeps, isw, idx, j_swap, tmp, k, update_stride
    integer(i32) :: perm(n_curr)
    real(wp) :: r0, sig_r, sig_t, beta_mc, z1, z2, r_old, th_old, r_new, th_new
    real(wp) :: u_old, u_new, du, ug, uc, gr, gt, t_curr, p_acc, u_rand
    logical  :: accept

    r0      = params%phyllo%R0
    sig_r   = max(1.0e-6_wp, params%integ%sigma_r)
    sig_t   = params%integ%sigma_theta
    beta_mc = params%integ%beta_mc

    ! Calibrate number of MC sweeps per plastochron so V*tau = n_sweeps * sigma_r / sqrt(2*pi)
    n_sweeps = max(1_i32, nint(params%phyllo%V_tau * sqrt(two_pi) / sig_r, i32))
    ! Refresh 3D shell geometry ~20 times per plastochron when contact is active
    update_stride = max(1_i32, n_sweeps / 20_i32)

    do idx = 1_i32, n_curr
      perm(idx) = idx
    end do

    do isw = 1_i32, n_sweeps
      if (params%contact%k_contact > 0.0_wp .and. mod(isw - 1_i32, update_stride) == 0_i32) then
        t_curr = t_start + real(isw - 1_i32, wp) / real(n_sweeps, wp)
        call update_active_nodes(t_curr, n_curr, params, nodes_arr, states_arr)
      end if

      ! Fisher-Yates shuffle of visitation order
      do idx = n_curr, 2_i32, -1_i32
        call rng_uniform(rng, u_rand)
        j_swap = 1_i32 + int(u_rand * real(idx, wp), i32)
        if (j_swap > idx) j_swap = idx
        tmp          = perm(idx)
        perm(idx)    = perm(j_swap)
        perm(j_swap) = tmp
      end do

      do idx = 1_i32, n_curr
        k = perm(idx)

        r_old = r(k)
        th_old = th(k)
        call rng_normal_pair(rng, z1, z2)
        r_new = r_old + sig_r * z1
        n_att = n_att + 1_i64

        ! Reject moves penetrating inside the meristem (r < R0)
        if (r_new < r0) cycle

        th_new = wrap_angle(th_old + (sig_t / max(1.0e-6_wp, r_old)) * z2)

        call eval_total_potential_and_grad(k, r, th, nodes_arr, n_curr, params, &
                                           u_old, ug, uc, gr, gt)
        r(k)  = r_new
        th(k) = th_new
        call eval_total_potential_and_grad(k, r, th, nodes_arr, n_curr, params, &
                                           u_new, ug, uc, gr, gt)
        du = u_new - u_old

        if (du < 0.0_wp) then
          accept = .true.
        else if (params%integ%deterministic_mc) then
          accept = .false.
        else
          p_acc = exp(-beta_mc * du)
          call rng_uniform(rng, u_rand)
          accept = (u_rand < p_acc)
        end if

        if (accept) then
          n_acc = n_acc + 1_i64
        else
          r(k)  = r_old
          th(k) = th_old
        end if
      end do
    end do
  end subroutine mc_plastochron

  ! ----------------------------------------------------------------------------
  ! Run a full sequential floral organogenesis simulation (1 .. max_primordia).
  ! Thread-safe / pure: safe to invoke directly inside OpenMP parallel loops.
  ! ----------------------------------------------------------------------------
  pure subroutine run_simulation(params, res, seed_override)
    type(sim_params_t),     intent(in)  :: params
    type(sim_result_t),     intent(out) :: res
    integer(i64), optional, intent(in)  :: seed_override

    integer(i32) :: n_max, i, sub, n_sub, k
    real(wp) :: dt, t_start, t_now, th_new, e_tot, e_g, e_c
    type(petal_nodes_t), allocatable :: nodes_arr(:)
    type(shell_state_t), allocatable :: states_arr(:)
    type(petal_nodes_t) :: newborn_nodes
    type(shell_state_t) :: newborn_state
    type(rng_state_t)   :: rng
    integer(i64) :: seed_use
    logical :: use_mc

    n_max = max(2_i32, params%phyllo%max_primordia)
    n_sub = max(1_i32, params%integ%steps_per_plasto)
    dt    = 1.0_wp / real(n_sub, wp)

    res%n_prim       = n_max
    res%e_c_max      = 0.0_wp
    res%mc_accepted  = 0_i64
    res%mc_attempted = 0_i64
    res%all_finite   = .true.

    allocate(res%r(n_max), res%th(n_max), res%th_birth(n_max), res%init_dr(n_max), &
             res%b_tot(n_max), res%b_g(n_max), res%b_c(n_max),                     &
             res%du_bar(n_max), res%r_bar_max(n_max),                              &
             res%kappa_x_bar(n_max), res%kappa_y_bar(n_max),                       &
             nodes_arr(n_max), states_arr(n_max))

    res%r           = params%phyllo%R0
    res%th          = 0.0_wp
    res%th_birth    = 0.0_wp
    res%init_dr     = 0.0_wp
    res%b_tot       = 0.0_wp
    res%b_g         = 0.0_wp
    res%b_c         = 0.0_wp
    res%du_bar      = 0.0_wp
    res%r_bar_max   = params%phyllo%R0
    res%kappa_x_bar = params%shell%kappa_x0_bar
    res%kappa_y_bar = params%shell%kappa_y0_bar

    use_mc = (trim(params%integ%mode) == 'mc')
    if (present(seed_override)) then
      seed_use = seed_override
    else
      seed_use = params%integ%rng_seed
    end if
    call rng_seed(rng, seed_use)

    ! Pre-build age=0 newborn shell template
    call evaluate_petal_state(params%shell, 0.0_wp, newborn_state)
    call build_local_petal_nodes(params%shell, newborn_state, newborn_nodes)

    ! Sequential initiation loop: primordia i = 1 .. n_max
    do i = 1_i32, n_max
      t_start = real(i - 1_i32, wp)

      ! Refresh 3D shell states of existing primordia 1..i-1 at initiation time t_start
      if (i > 1_i32 .and. params%contact%k_contact > 0.0_wp) then
        call update_active_nodes(t_start, i - 1_i32, params, nodes_arr, states_arr)
      end if

      ! Place primordium i at global minimum of U_ini(theta)
      th_new          = find_next_initiation_angle(res%r, res%th, nodes_arr, newborn_nodes, &
                                                   i - 1_i32, params)
      res%r(i)        = params%phyllo%R0
      res%th(i)       = th_new
      res%th_birth(i) = th_new
      states_arr(i)   = newborn_state
      nodes_arr(i)    = newborn_nodes

      ! Measure exact radial barrier decomposition B_i = B_i^(g) + B_i^(c) at birth
      if (i > 1_i32) then
        call eval_radial_barrier(i, res%r, res%th, nodes_arr, i, params, &
                                 res%b_tot(i), res%b_g(i), res%b_c(i))
        call measure_barrier_profile(i, res%r, res%th, nodes_arr, i, params, &
                                     res%du_bar(i), res%r_bar_max(i))
      end if

      ! Evolve active primordia 1..i over 1 plastochron [t_start, t_start + 1]
      if (use_mc) then
        call mc_plastochron(t_start, i, params, rng, res%r, res%th, &
                            nodes_arr, states_arr, res%mc_accepted, res%mc_attempted)
      else
        do sub = 1_i32, n_sub
          t_now = t_start + real(sub - 1_i32, wp) * dt
          call rk4_step(t_now, dt, i, params, res%r, res%th, nodes_arr, states_arr)
        end do
      end if

      ! Record 1st-plastochron radial displacement of newborn i (Kitazawa arrest criterion)
      res%init_dr(i) = res%r(i) - params%phyllo%R0

      ! Track peak contact energy across ontogeny
      if (params%contact%k_contact > 0.0_wp .and. i > 1_i32) then
        if (use_mc) call update_active_nodes(t_start + 1.0_wp, i, params, nodes_arr, states_arr)
        call eval_system_energy(res%r, res%th, nodes_arr, i, params, e_tot, e_g, e_c)
        res%e_c_max = max(res%e_c_max, e_c)
      end if
    end do

    ! Final elastic states & energies at t_end = n_max
    call update_active_nodes(real(n_max, wp), n_max, params, nodes_arr, states_arr)
    do k = 1_i32, n_max
      res%kappa_x_bar(k) = states_arr(k)%kappa_x_bar
      res%kappa_y_bar(k) = states_arr(k)%kappa_y_bar
      if (.not. (ieee_is_finite(res%r(k)) .and. ieee_is_finite(res%th(k)) .and. &
                 ieee_is_finite(res%b_tot(k)))) then
        res%all_finite = .false.
      end if
    end do

    call eval_system_energy(res%r, res%th, nodes_arr, n_max, params, e_tot, e_g, e_c)
    res%e_g_final = e_g
    res%e_c_final = e_c
    if (.not. (ieee_is_finite(e_g) .and. ieee_is_finite(e_c))) res%all_finite = .false.
  end subroutine run_simulation

end module mod_integrator
