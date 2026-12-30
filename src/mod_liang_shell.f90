! ==============================================================================
! Module: mod_liang_shell
! Purpose: Reduced-order 3D elastic petal model based on the lenticular
!          inhomogeneous Foppl-von Karman (FvK) shell theory of
!          Liang & Mahadevan (2011), PNAS 108(14), 5516-5521.
!
! Implements:
!   - Intrinsic characteristic length L of elliptical lenticular shell.
!   - Exact pitchfork bifurcation threshold beta_g* for spherical petals (m = 1)
!     and unfolded stretch-to-bend crossover for non-spherical petals (0 <= m < 1).
!   - Exact algebraic solver for Eqs. (11)-(13) & quintic Eq. (21) to machine
!     precision via safeguarded Newton-Raphson.
!   - Age-dependent maturation envelope phi(s) = 1 - exp(-s / tau_g).
!   - Closed-form, singularity-free (sinc) 3D centerline and lateral margin
!     contact-node projection in local petal coordinates (dr_loc, y_loc, z_loc).
!
! All mathematical kernels are PURE for thread-safe OpenMP execution.
! ==============================================================================
module mod_liang_shell
  use mod_kinds, only: wp, i32, pi
  implicit none (type, external)
  private

  public :: shell_params_t
  public :: shell_state_t
  public :: petal_nodes_t
  public :: sinc
  public :: compute_intrinsic_length
  public :: compute_pitchfork_threshold
  public :: quintic_residual
  public :: quintic_derivative
  public :: fvk_system_residuals
  public :: maturation_envelope
  public :: solve_lenticular_shell
  public :: evaluate_petal_state
  public :: build_local_petal_nodes
  public :: transform_nodes_to_world

  ! Parameters of a lenticular elastic petal shell
  type :: shell_params_t
    real(wp)     :: a0           = 3.0_wp   ! Mature longitudinal semiaxis
    real(wp)     :: b0           = 1.0_wp   ! Mature transverse semiaxis
    real(wp)     :: t0           = 0.1_wp   ! Mature central lenticular thickness
    real(wp)     :: nu           = 0.3_wp   ! Poisson's ratio
    real(wp)     :: kappa_x0_bar = 0.55_wp  ! Natural longitudinal curvature (k_x0 * L)
    real(wp)     :: kappa_y0_bar = 1.0_wp   ! Natural transverse curvature (k_y0 * L)
    real(wp)     :: psi0         = 0.35_wp  ! Basal tilt angle from +z axis (rad)
    real(wp)     :: r_core       = 0.25_wp  ! Minimum primordium core contact radius
    real(wp)     :: tau_g        = 3.0_wp   ! Maturation timescale ratio (tau_g / tau)
    real(wp)     :: phi0         = 0.0_wp   ! Initial embryonic size fraction at birth s = 0
    real(wp)     :: beta_g_max   = 1.55_wp  ! Mature marginal growth parameter beta_g
    integer(i32) :: n_axial      = 4_i32    ! Axial stations (total nodes M = 3*n_axial)
  end type shell_params_t

  ! Solved quasi-static elastic state of a single petal
  type :: shell_state_t
    real(wp) :: age          = 0.0_wp
    real(wp) :: phi          = 0.0_wp
    real(wp) :: beta_g       = 0.0_wp
    real(wp) :: beta         = 0.0_wp
    real(wp) :: kappa_x_bar  = 0.0_wp
    real(wp) :: kappa_y_bar  = 0.0_wp
    real(wp) :: kappa_x      = 0.0_wp
    real(wp) :: kappa_y      = 0.0_wp
    real(wp) :: L_int        = 1.0_wp
    real(wp) :: beta_g_star  = 0.0_wp
    real(wp) :: residual_q   = 0.0_wp
    real(wp) :: residual_fvk = 0.0_wp
    logical  :: post_buckled = .false.
  end type shell_state_t

  ! Reduced-order 3D contact quadrature nodes in local petal frame (r_k, theta_k independent)
  ! World coordinates for anchor (r_k, theta_k):
  !   rho(p) = r_k + dr_loc(p)
  !   X(p)   = rho(p)*cos(theta_k) - y_loc(p)*sin(theta_k)
  !   Y(p)   = rho(p)*sin(theta_k) + y_loc(p)*cos(theta_k)
  !   Z(p)   = z_loc(p)
  type :: petal_nodes_t
    integer(i32)          :: n_nodes   = 0_i32
    real(wp)              :: dr_center = 0.0_wp
    real(wp)              :: z_center  = 0.0_wp
    real(wp)              :: r_bound   = 0.0_wp
    real(wp), allocatable :: dr_loc(:)
    real(wp), allocatable :: y_loc(:)
    real(wp), allocatable :: z_loc(:)
    real(wp), allocatable :: rad(:)
    real(wp), allocatable :: weight(:)
  end type petal_nodes_t

  real(wp), parameter :: SPHERICAL_TOL = 1.0e-12_wp
  real(wp), parameter :: EPS_MACH      = epsilon(1.0_wp)
  integer(i32), parameter :: MAX_ITER  = 120_i32

contains

  ! ----------------------------------------------------------------------------
  ! Unnormalized sinc(x) = sin(x)/x, smooth to machine precision near x = 0.
  ! ----------------------------------------------------------------------------
  pure real(wp) function sinc(x) result(val)
    real(wp), intent(in) :: x
    real(wp) :: x2

    if (abs(x) < 1.0e-5_wp) then
      x2  = x * x
      val = 1.0_wp - x2 * (1.0_wp / 6.0_wp - x2 * (1.0_wp / 120.0_wp - x2 / 5040.0_wp))
    else
      val = sin(x) / x
    end if
  end function sinc

  ! ----------------------------------------------------------------------------
  ! Intrinsic characteristic length L of an elliptical lenticular shell
  ! (Liang & Mahadevan, 2011, p. 5519):
  !   L = (a * b / t0) * sqrt((1 - nu^2) / (4 + 2*nu + 5*(a^2/b^2 + b^2/a^2)))
  ! ----------------------------------------------------------------------------
  pure real(wp) function compute_intrinsic_length(a, b, t0, nu) result(L_int)
    real(wp), intent(in) :: a, b, t0, nu
    real(wp) :: r2, lam

    r2    = (a * a) / (b * b) + (b * b) / (a * a)
    lam   = (1.0_wp - nu * nu) / (4.0_wp + 2.0_wp * nu + 5.0_wp * r2)
    L_int = sqrt(lam) * (a * b) / t0
  end function compute_intrinsic_length

  ! ----------------------------------------------------------------------------
  ! Exact pitchfork bifurcation threshold for an initially spherical petal (m = 1)
  ! (Liang & Mahadevan, 2011, p. 5519):
  !   beta_g* = (1 - nu) + (1/4) * (1 - nu) * (3 + nu) * kappa0_bar^2
  ! ----------------------------------------------------------------------------
  pure real(wp) function compute_pitchfork_threshold(kappa0_bar, nu) result(bg_star)
    real(wp), intent(in) :: kappa0_bar, nu

    bg_star = (1.0_wp - nu) + 0.25_wp * (1.0_wp - nu) * (3.0_wp + nu) * kappa0_bar * kappa0_bar
  end function compute_pitchfork_threshold

  ! ----------------------------------------------------------------------------
  ! Quintic polynomial Q(beta) (Liang & Mahadevan, 2011, Eq. 21):
  !   Q(beta) = (1+nu-beta)^2 * [4*(1-nu+beta)^2*(kx0*ky0 - beta - beta_g)
  !                              + (1-nu)^2*(kx0 - ky0)^2]
  !             - (1-nu+beta)^2 * (1+nu)^2 * (kx0 + ky0)^2
  ! ----------------------------------------------------------------------------
  pure real(wp) function quintic_residual(beta, beta_g, kx0, ky0, nu) result(q_val)
    real(wp), intent(in) :: beta, beta_g, kx0, ky0, nu
    real(wp) :: tp, tm, s0, d0, p0, a_coeff, b_coeff

    tp      = 1.0_wp + nu - beta
    tm      = 1.0_wp - nu + beta
    s0      = kx0 + ky0
    d0      = kx0 - ky0
    p0      = kx0 * ky0
    a_coeff = (1.0_wp - nu) * (1.0_wp - nu) * d0 * d0
    b_coeff = (1.0_wp + nu) * (1.0_wp + nu) * s0 * s0

    q_val = tp * tp * (4.0_wp * tm * tm * (p0 - beta - beta_g) + a_coeff) &
            - tm * tm * b_coeff
  end function quintic_residual

  ! ----------------------------------------------------------------------------
  ! Exact analytical derivative dQ/dbeta of Eq. (21).
  ! ----------------------------------------------------------------------------
  pure real(wp) function quintic_derivative(beta, beta_g, kx0, ky0, nu) result(dq_val)
    real(wp), intent(in) :: beta, beta_g, kx0, ky0, nu
    real(wp) :: tp, tm, c_val, s0, d0, p0, a_coeff, b_coeff

    tp      = 1.0_wp + nu - beta
    tm      = 1.0_wp - nu + beta
    s0      = kx0 + ky0
    d0      = kx0 - ky0
    p0      = kx0 * ky0
    c_val   = p0 - beta - beta_g
    a_coeff = (1.0_wp - nu) * (1.0_wp - nu) * d0 * d0
    b_coeff = (1.0_wp + nu) * (1.0_wp + nu) * s0 * s0

    dq_val = 4.0_wp * tp * tm * (2.0_wp * (tp - tm) * c_val - tp * tm) &
             - 2.0_wp * a_coeff * tp - 2.0_wp * b_coeff * tm
  end function quintic_derivative

  ! ----------------------------------------------------------------------------
  ! Maximum absolute residual across the three coupled FvK algebraic equations
  ! (Liang & Mahadevan, 2011, Eqs. 11-13).
  ! ----------------------------------------------------------------------------
  pure real(wp) function fvk_system_residuals(beta, kx, ky, beta_g, kx0, ky0, nu) result(max_res)
    real(wp), intent(in) :: beta, kx, ky, beta_g, kx0, ky0, nu
    real(wp) :: r1, r2, r3

    r1 = (kx * ky - kx0 * ky0) + beta + beta_g
    r2 = (1.0_wp + nu - beta) * (kx + ky) - (1.0_wp + nu) * (kx0 + ky0)
    r3 = (1.0_wp - nu + beta) * (kx - ky) - (1.0_wp - nu) * (kx0 - ky0)

    max_res = max(abs(r1), abs(r2), abs(r3))
  end function fvk_system_residuals

  ! ----------------------------------------------------------------------------
  ! Smooth maturation envelope:
  !   phi(s) = phi0 + (1 - phi0) * (1 - exp(-max(0, s) / tau_g)) in [phi0, 1).
  ! When phi0 is omitted or 0.0, reduces identically to 1 - exp(-s / tau_g).
  ! ----------------------------------------------------------------------------
  pure real(wp) function maturation_envelope(age, tau_g, phi0) result(phi)
    real(wp),           intent(in) :: age, tau_g
    real(wp), optional, intent(in) :: phi0
    real(wp) :: p0, g

    if (present(phi0)) then
      p0 = min(1.0_wp, max(0.0_wp, phi0))
    else
      p0 = 0.0_wp
    end if

    if (age <= 0.0_wp) then
      g = 0.0_wp
    else if (tau_g <= 0.0_wp) then
      g = 1.0_wp
    else
      g = 1.0_wp - exp(-age / tau_g)
    end if

    phi = p0 + (1.0_wp - p0) * g
  end function maturation_envelope

  ! ----------------------------------------------------------------------------
  ! Solve the lenticular FvK shell algebraic system for a given beta_g.
  !   Case 1: Initially spherical petal (|kx0 - ky0| <= SPHERICAL_TOL),
  !           using exact pitchfork Eqs. (17)-(20).
  !   Case 2: General non-spherical petal (0 <= m < 1), solving quintic Eq. (21)
  !           on (nu - 1, 1 + nu) by safeguarded Newton-Raphson.
  ! ----------------------------------------------------------------------------
  pure subroutine solve_lenticular_shell(params, beta_g, state)
    type(shell_params_t), intent(in)  :: params
    real(wp),             intent(in)  :: beta_g
    type(shell_state_t),  intent(out) :: state

    real(wp) :: nu, kx0, ky0, k0, s0, d0, m_ratio, alpha_coup
    real(wp) :: beta, kx, ky, sum_k, diff_k, root_term
    real(wp) :: klo, khi, fk_lo, fk_val, dfk_val, cand
    integer(i32) :: iter

    nu  = params%nu
    kx0 = params%kappa_x0_bar
    ky0 = params%kappa_y0_bar

    state%beta_g = beta_g
    state%L_int  = compute_intrinsic_length(params%a0, params%b0, params%t0, nu)

    ! Case 1: Initially spherical (m = 1) or flat (kx0 = ky0 = 0)
    if (abs(kx0 - ky0) <= SPHERICAL_TOL) then
      k0 = 0.5_wp * (kx0 + ky0)
      state%beta_g_star = compute_pitchfork_threshold(k0, nu)

      if (beta_g >= state%beta_g_star) then
        ! Post-buckling bend-dominated branch (Eqs. 19-20)
        beta      = nu - 1.0_wp
        root_term = sqrt(max(0.0_wp, beta_g - state%beta_g_star))
        kx        = 0.5_wp * (1.0_wp + nu) * k0 - root_term
        ky        = 0.5_wp * (1.0_wp + nu) * k0 + root_term
        state%post_buckled = .true.
      else if (abs(k0) <= SPHERICAL_TOL) then
        ! Pre-buckling flat plate
        beta = -beta_g
        kx   = 0.0_wp
        ky   = 0.0_wp
        state%post_buckled = .false.
      else
        ! Pre-buckling stretch-dominated spherical branch (cubic Eq. 17):
        !   f(kx) = (kx - k0)*(kx*(kx + k0) + 1 + nu) + beta_g*kx = 0
        ! Guaranteed f(klo) < 0 at klo = 0.5*(1+nu)*k0 for beta_g < beta_g*.
        klo = 0.5_wp * (1.0_wp + nu) * k0
        khi = max(k0, sqrt(max(0.0_wp, k0 * k0 - beta_g)) + k0 + 2.0_wp)
        do while ((khi - k0) * (khi * (khi + k0) + 1.0_wp + nu) + beta_g * khi <= 0.0_wp)
          khi = 2.0_wp * khi
        end do

        fk_lo = (klo - k0) * (klo * (klo + k0) + 1.0_wp + nu) + beta_g * klo
        kx    = 0.5_wp * (klo + khi)

        do iter = 1_i32, MAX_ITER
          fk_val = (kx - k0) * (kx * (kx + k0) + 1.0_wp + nu) + beta_g * kx
          if (abs(fk_val) <= 4.0_wp * EPS_MACH * max(1.0_wp, abs(kx)**3) .or. &
              (khi - klo) <= 4.0_wp * EPS_MACH * max(1.0_wp, abs(kx))) exit

          if ((fk_lo > 0.0_wp .and. fk_val > 0.0_wp) .or. &
              (fk_lo < 0.0_wp .and. fk_val < 0.0_wp)) then
            klo   = kx
            fk_lo = fk_val
          else
            khi = kx
          end if

          dfk_val = 3.0_wp * kx * kx + (1.0_wp + nu - k0 * k0 + beta_g)
          if (abs(dfk_val) > 1.0e-14_wp) then
            cand = kx - fk_val / dfk_val
          else
            cand = 0.5_wp * (klo + khi)
          end if

          if (cand > klo .and. cand < khi) then
            kx = cand
          else
            kx = 0.5_wp * (klo + khi)
          end if
        end do

        ky   = kx
        beta = (1.0_wp + nu) * (1.0_wp - k0 / kx)
        state%post_buckled = .false.
      end if

      state%beta         = beta
      state%kappa_x_bar  = kx
      state%kappa_y_bar  = ky
      state%kappa_x      = kx / state%L_int
      state%kappa_y      = ky / state%L_int
      state%residual_q   = abs(quintic_residual(beta, beta_g, kx0, ky0, nu))
      state%residual_fvk = fvk_system_residuals(beta, kx, ky, beta_g, kx0, ky0, nu)
      return
    end if

    ! Case 2: Non-spherical petal (kx0 /= ky0) — Quintic Eq. (21)
    ! Solve in shifted variable delta = 1 - nu + beta in (0, 2) to eliminate
    ! catastrophic cancellation near beta -> nu - 1 (deep post-buckling, m -> 1).
    ! Note: t_minus = delta, t_plus = 2 - delta, beta = delta - (1 - nu).
    s0 = kx0 + ky0
    d0 = kx0 - ky0
    if (abs(ky0) > SPHERICAL_TOL) then
      m_ratio = kx0 / ky0
    else
      m_ratio = 0.0_wp
    end if
    alpha_coup = kx0 * ky0
    state%beta_g_star = (1.0_wp - nu) * (0.45_wp + 0.55_wp * m_ratio) &
                        + 0.25_wp * (1.0_wp - nu) * (3.0_wp + nu) * alpha_coup

    block
      real(wp) :: a_c, b_c, c0, d_lo, d_hi, delta, tp, c_val
      real(wp) :: q_lo, q_val, dq_val, d_step, d_cand

      a_c  = (1.0_wp - nu) * (1.0_wp - nu) * d0 * d0
      b_c  = (1.0_wp + nu) * (1.0_wp + nu) * s0 * s0
      c0   = alpha_coup + (1.0_wp - nu) - beta_g

      d_lo = 0.0_wp
      d_hi = 2.0_wp
      q_lo = 4.0_wp * a_c   ! Exact Q at delta = 0 (> 0)

      ! Initial guess inside (0, 2)
      delta = 1.0_wp

      do iter = 1_i32, MAX_ITER
        tp    = 2.0_wp - delta
        c_val = c0 - delta
        q_val = tp * tp * (4.0_wp * delta * delta * c_val + a_c) - delta * delta * b_c

        if (abs(q_val) <= tiny(1.0_wp)) exit

        if ((q_lo > 0.0_wp .and. q_val > 0.0_wp) .or. &
            (q_lo < 0.0_wp .and. q_val < 0.0_wp)) then
          d_lo = delta
          q_lo = q_val
        else
          d_hi = delta
        end if

        if ((d_hi - d_lo) <= 4.0_wp * EPS_MACH * max(delta, 1.0e-30_wp)) exit

        dq_val = 4.0_wp * tp * delta * (2.0_wp * (tp - delta) * c_val - tp * delta) &
                 - 2.0_wp * a_c * tp - 2.0_wp * b_c * delta

        if (abs(dq_val) > 1.0e-30_wp) then
          d_step = q_val / dq_val
          d_cand = delta - d_step
        else
          d_step = d_hi - d_lo
          d_cand = 0.5_wp * (d_lo + d_hi)
        end if

        if (d_cand > d_lo .and. d_cand < d_hi) then
          delta = d_cand
          if (abs(d_step) <= 2.0_wp * EPS_MACH * max(delta, 1.0e-30_wp)) exit
        else
          delta = 0.5_wp * (d_lo + d_hi)
        end if
      end do

      beta   = delta - (1.0_wp - nu)
      sum_k  = ((1.0_wp + nu) / (2.0_wp - delta)) * s0
      diff_k = ((1.0_wp - nu) / delta) * d0
      kx     = 0.5_wp * (sum_k + diff_k)
      ky     = 0.5_wp * (sum_k - diff_k)

      ! Evaluate exact shifted quintic residual
      tp               = 2.0_wp - delta
      c_val            = c0 - delta
      state%residual_q = abs(tp * tp * (4.0_wp * delta * delta * c_val + a_c) - delta * delta * b_c)
    end block

    state%beta         = beta
    state%kappa_x_bar  = kx
    state%kappa_y_bar  = ky
    state%kappa_x      = kx / state%L_int
    state%kappa_y      = ky / state%L_int
    state%residual_fvk = fvk_system_residuals(beta, kx, ky, beta_g, kx0, ky0, nu)
    state%post_buckled = (beta_g >= state%beta_g_star)
  end subroutine solve_lenticular_shell

  ! ----------------------------------------------------------------------------
  ! Evaluate age-dependent elastic state for petal k at dimensionless age s_k.
  !   - Geometric size envelope: phi_size(s) = phi0 + (1 - phi0)*(1 - exp(-s/tau_g))
  !   - Marginal growth forcing: beta_g(s)   = beta_g_max * (1 - exp(-s/tau_g))
  ! Thus a newborn (s = 0) with phi0 > 0 begins as a finite embryonic dome in its
  ! natural bud curvature (beta_g = 0) before marginal growth drives opening.
  ! ----------------------------------------------------------------------------
  pure subroutine evaluate_petal_state(params, age, state)
    type(shell_params_t), intent(in)  :: params
    real(wp),             intent(in)  :: age
    type(shell_state_t),  intent(out) :: state
    real(wp) :: phi_size, phi_grow, bg

    phi_grow = maturation_envelope(age, params%tau_g, 0.0_wp)
    phi_size = maturation_envelope(age, params%tau_g, params%phi0)
    bg       = params%beta_g_max * phi_grow
    call solve_lenticular_shell(params, bg, state)
    state%age = max(0.0_wp, age)
    state%phi = phi_size
  end subroutine evaluate_petal_state

  ! ----------------------------------------------------------------------------
  ! Construct reduced-order 3D contact quadrature nodes in local petal frame
  ! (dr_loc, y_loc, z_loc, rad, weight) using closed-form sinc integration of
  ! (kappa_x, kappa_y) over an elliptical lenticular lamina of size (a_k, b_k).
  !
  ! Station layout: n_axial stations u_m = (m - 0.5) / n_axial in (0, 1);
  ! at each station, 3 transverse nodes: left edge (-1), midrib (0), right (+1).
  ! Transverse weights: (0.25, 0.50, 0.25) -> sum(weight) = n_nodes.
  ! ----------------------------------------------------------------------------
  pure subroutine build_local_petal_nodes(params, state, nodes)
    type(shell_params_t), intent(in)  :: params
    type(shell_state_t),  intent(in)  :: state
    type(petal_nodes_t),  intent(out) :: nodes

    integer(i32) :: na, m, idx
    real(wp) :: a_k, b_k, t_k, u_m, xi_m, sigma_m, half_ang_x
    real(wp) :: sc_x, psi_mid, psi_m, dr_spine, z_spine
    real(wp) :: b_loc, w_eff, dn_cup, sc_y_half
    real(wp) :: t_mid, t_edge, env_ell

    na = max(1_i32, params%n_axial)
    nodes%n_nodes = 3_i32 * na

    allocate(nodes%dr_loc(nodes%n_nodes), &
             nodes%y_loc(nodes%n_nodes),  &
             nodes%z_loc(nodes%n_nodes),  &
             nodes%rad(nodes%n_nodes),    &
             nodes%weight(nodes%n_nodes))

    a_k = params%a0 * state%phi
    b_k = params%b0 * state%phi
    t_k = params%t0 * state%phi

    idx = 0_i32
    do m = 1_i32, na
      ! Midpoint axial sampling u_m in (0, 1); xi_m = 2*u_m - 1 in (-1, 1)
      u_m     = (real(m, wp) - 0.5_wp) / real(na, wp)
      xi_m    = 2.0_wp * u_m - 1.0_wp
      env_ell = sqrt(max(0.0_wp, 1.0_wp - xi_m * xi_m))
      sigma_m = 2.0_wp * a_k * u_m

      ! Exact closed-form centerline arc integration under constant kappa_x
      half_ang_x = 0.5_wp * state%kappa_x * sigma_m
      sc_x       = sinc(half_ang_x)
      psi_mid    = params%psi0 - half_ang_x
      psi_m      = params%psi0 - state%kappa_x * sigma_m

      dr_spine = sigma_m * sc_x * sin(psi_mid)
      z_spine  = sigma_m * sc_x * cos(psi_mid)

      ! Transverse half-width and cupping sagitta along inward normal n_m
      b_loc     = b_k * env_ell
      w_eff     = b_loc * sinc(state%kappa_y * b_loc)
      sc_y_half = sinc(0.5_wp * state%kappa_y * b_loc)
      dn_cup    = 0.5_wp * state%kappa_y * b_loc * b_loc * sc_y_half * sc_y_half

      ! Lenticular half-thickness + primordium core radius
      ! Midrib: v = 0 -> t(xi, 0) = t_k * (1 - xi^2)
      ! Effective margin node placed at v = +-0.85 -> preserves finite edge thickness
      t_mid  = 0.5_wp * t_k * (1.0_wp - xi_m * xi_m) + params%r_core
      t_edge = 0.5_wp * t_k * max(0.0_wp, 1.0_wp - xi_m * xi_m - 0.7225_wp * (1.0_wp - xi_m * xi_m)) &
               + params%r_core

      ! Node 1: Left margin (-w_eff)
      idx = idx + 1_i32
      nodes%dr_loc(idx) = dr_spine - dn_cup * cos(psi_m)
      nodes%y_loc(idx)  = -0.85_wp * w_eff
      nodes%z_loc(idx)  = z_spine + dn_cup * sin(psi_m)
      nodes%rad(idx)    = t_edge
      nodes%weight(idx) = 0.75_wp

      ! Node 2: Midrib centerline (y = 0)
      idx = idx + 1_i32
      nodes%dr_loc(idx) = dr_spine
      nodes%y_loc(idx)  = 0.0_wp
      nodes%z_loc(idx)  = z_spine
      nodes%rad(idx)    = t_mid
      nodes%weight(idx) = 1.50_wp

      ! Node 3: Right margin (+w_eff)
      idx = idx + 1_i32
      nodes%dr_loc(idx) = dr_spine - dn_cup * cos(psi_m)
      nodes%y_loc(idx)  = 0.85_wp * w_eff
      nodes%z_loc(idx)  = z_spine + dn_cup * sin(psi_m)
      nodes%rad(idx)    = t_edge
      nodes%weight(idx) = 0.75_wp
    end do

    ! Exact local bounding sphere for fast, lossless pairwise broad-phase culling
    block
      integer(i32) :: p
      real(wp) :: dr_min, dr_max, z_min, z_max, dd, dz, r_dist

      dr_min = minval(nodes%dr_loc)
      dr_max = maxval(nodes%dr_loc)
      z_min  = minval(nodes%z_loc)
      z_max  = maxval(nodes%z_loc)

      nodes%dr_center = 0.5_wp * (dr_min + dr_max)
      nodes%z_center  = 0.5_wp * (z_min  + z_max)
      nodes%r_bound   = 0.0_wp

      do p = 1_i32, nodes%n_nodes
        dd     = nodes%dr_loc(p) - nodes%dr_center
        dz     = nodes%z_loc(p)  - nodes%z_center
        r_dist = sqrt(dd * dd + nodes%y_loc(p) * nodes%y_loc(p) + dz * dz) + nodes%rad(p)
        if (r_dist > nodes%r_bound) nodes%r_bound = r_dist
      end do
    end block
  end subroutine build_local_petal_nodes

  ! ----------------------------------------------------------------------------
  ! Map local petal nodes into 3D world coordinates for anchor (r_k, theta_k).
  ! ----------------------------------------------------------------------------
  pure subroutine transform_nodes_to_world(nodes, r_k, theta_k, x_w, y_w, z_w)
    type(petal_nodes_t), intent(in)  :: nodes
    real(wp),            intent(in)  :: r_k, theta_k
    real(wp),            intent(out) :: x_w(:), y_w(:), z_w(:)

    integer(i32) :: p
    real(wp) :: ct, st, rho

    ct = cos(theta_k)
    st = sin(theta_k)

    do p = 1_i32, nodes%n_nodes
      rho    = r_k + nodes%dr_loc(p)
      x_w(p) = rho * ct - nodes%y_loc(p) * st
      y_w(p) = rho * st + nodes%y_loc(p) * ct
      z_w(p) = nodes%z_loc(p)
    end do
  end subroutine transform_nodes_to_world

end module mod_liang_shell
