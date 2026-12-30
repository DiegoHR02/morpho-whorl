! ==============================================================================
! Module: mod_potentials
! Purpose: Pure, analytically differentiable interaction potentials coupling
!          Kitazawa & Fujimoto (2015) sequential initiation & mutual repulsion
!          with 3D elastic-shell steric contact from mod_liang_shell.
!
! Governing potentials:
!   - Initiation inhibition (Kitazawa & Fujimoto, 2015, Eq. 2):
!       U_ini(theta) = sum_{j=1}^{i-1} exp(-alpha*(i - j - 1)) * exp(-d_ij / lam_ini)
!       (plus optional U_contact term iff contact%couple_ini == .true.)
!   - Mutual growth repulsion (Kitazawa & Fujimoto, 2015, Eq. 3):
!       U_{g,k}(r_k, theta_k) = sum_{j /= k} exp(-d_kj / lam_g)
!   - 3D curved-lamina steric contact (C^2 compact support, gamma = 3 or 5/2):
!       U_{contact}(k, j) = (k_c / (M_k * M_j)) * sum_{p,q} (w_p * w_q / gamma)
!                           * max(0, 1 - D_{kp,jq} / (R_{k,p} + R_{j,q}))^gamma
!
! Exact limit property:
!   k_contact == 0  ==>  U_contact == 0, grad(U_contact) == 0, B_k^(c) == 0 identically.
! ==============================================================================
module mod_potentials
  use mod_kinds,       only: wp, i32, pi, two_pi
  use mod_liang_shell, only: petal_nodes_t
  use mod_params,      only: phyllo_params_t, contact_params_t, sim_params_t
  implicit none (type, external)
  private

  public :: polar_distance
  public :: wrap_angle
  public :: eval_u_ini
  public :: eval_u_ini_coupled
  public :: find_next_initiation_angle
  public :: eval_u_g_and_grad
  public :: eval_u_contact_pair
  public :: eval_u_contact_and_grad
  public :: eval_total_potential_and_grad
  public :: eval_all_gradients
  public :: eval_system_energy
  public :: eval_radial_barrier

  real(wp), parameter :: DIST_EPS = 1.0e-12_wp

contains

  ! ----------------------------------------------------------------------------
  ! Wrap angle into [0, 2*pi).
  ! ----------------------------------------------------------------------------
  pure real(wp) function wrap_angle(theta) result(th)
    real(wp), intent(in) :: theta

    th = modulo(theta, two_pi)
    if (th >= two_pi) th = 0.0_wp
  end function wrap_angle

  ! ----------------------------------------------------------------------------
  ! Euclidean distance between two points in polar coordinates (Eq. 1).
  ! ----------------------------------------------------------------------------
  pure real(wp) function polar_distance(r1, th1, r2, th2) result(d)
    real(wp), intent(in) :: r1, th1, r2, th2
    real(wp) :: d2

    d2 = r1 * r1 + r2 * r2 - 2.0_wp * r1 * r2 * cos(th1 - th2)
    d  = sqrt(max(0.0_wp, d2))
  end function polar_distance

  ! ----------------------------------------------------------------------------
  ! Kitazawa & Fujimoto (2015) initiation potential U_ini(theta) at r = R0 (Eq. 2).
  ! ----------------------------------------------------------------------------
  pure real(wp) function eval_u_ini(theta, r, th, n_curr, phyllo) result(u_val)
    real(wp),              intent(in) :: theta
    real(wp),              intent(in) :: r(:), th(:)
    integer(i32),          intent(in) :: n_curr
    type(phyllo_params_t), intent(in) :: phyllo

    integer(i32) :: j, i_new
    real(wp) :: d_ij, inv_lam, temporal

    u_val   = 0.0_wp
    i_new   = n_curr + 1_i32
    inv_lam = 1.0_wp / phyllo%lambda_ini

    do j = 1_i32, n_curr
      d_ij     = polar_distance(phyllo%R0, theta, r(j), th(j))
      temporal = exp(-phyllo%alpha * real(i_new - j - 1_i32, wp))
      u_val    = u_val + temporal * exp(-d_ij * inv_lam)
    end do
  end function eval_u_ini

  ! ----------------------------------------------------------------------------
  ! Initiation potential with optional mechanical exclusion (couple_ini flag).
  ! When couple_ini == .false. (default) or k_contact <= 0, reduces identically
  ! to eval_u_ini.
  ! ----------------------------------------------------------------------------
  pure real(wp) function eval_u_ini_coupled(theta, r, th, nodes_arr, newborn_nodes, &
                                            n_curr, params) result(u_val)
    real(wp),             intent(in) :: theta
    real(wp),             intent(in) :: r(:), th(:)
    type(petal_nodes_t),  intent(in) :: nodes_arr(:)
    type(petal_nodes_t),  intent(in) :: newborn_nodes
    integer(i32),         intent(in) :: n_curr
    type(sim_params_t),   intent(in) :: params

    integer(i32) :: j
    real(wp) :: u_pair, dudr_dum, dudt_dum

    u_val = eval_u_ini(theta, r, th, n_curr, params%phyllo)

    if (.not. params%contact%couple_ini .or. params%contact%k_contact <= 0.0_wp) return

    do j = 1_i32, n_curr
      call eval_u_contact_pair(params%phyllo%R0, theta, newborn_nodes, &
                               r(j), th(j), nodes_arr(j),              &
                               params%contact, u_pair, dudr_dum, dudt_dum)
      u_val = u_val + u_pair
    end do
  end function eval_u_ini_coupled

  ! ----------------------------------------------------------------------------
  ! Global angular minimization of initiation potential on [0, 2*pi):
  !   1. Uniform coarse scan (angle_samples) with tiny deterministic symmetry
  !      breaker for exact double wells (3rd primordium at alpha >= 0).
  !   2. Golden-section refinement around the global coarse minimum to ~1e-9 rad.
  ! ----------------------------------------------------------------------------
  pure real(wp) function find_next_initiation_angle(r, th, nodes_arr, newborn_nodes, &
                                                    n_curr, params) result(best_th)
    real(wp),            intent(in) :: r(:), th(:)
    type(petal_nodes_t), intent(in) :: nodes_arr(:)
    type(petal_nodes_t), intent(in) :: newborn_nodes
    integer(i32),        intent(in) :: n_curr
    type(sim_params_t),  intent(in) :: params

    real(wp), parameter :: INV_PHI = 0.6180339887498949_wp
    integer(i32) :: n_grid, m, iter
    real(wp) :: dth, th_cand, u_cand, u_min, a_br, b_br, c_pt, d_pt, fc, fd

    if (n_curr == 0_i32) then
      best_th = 0.0_wp
      return
    end if

    if (n_curr == 1_i32) then
      best_th = wrap_angle(th(1) + pi)
      return
    end if

    n_grid  = max(72_i32, params%phyllo%angle_samples)
    dth     = two_pi / real(n_grid, wp)
    u_min   = huge(1.0_wp)
    best_th = 0.0_wp

    do m = 0_i32, n_grid - 1_i32
      th_cand = real(m, wp) * dth
      u_cand  = eval_u_ini_coupled(th_cand, r, th, nodes_arr, newborn_nodes, n_curr, params) &
                + params%phyllo%sym_break_eps * sin(th_cand - 0.17_wp)
      if (u_cand < u_min) then
        u_min   = u_cand
        best_th = th_cand
      end if
    end do

    ! Golden-section refinement on [best_th - dth, best_th + dth]
    a_br = best_th - dth
    b_br = best_th + dth
    c_pt = b_br - INV_PHI * (b_br - a_br)
    d_pt = a_br + INV_PHI * (b_br - a_br)
    fc   = eval_u_ini_coupled(c_pt, r, th, nodes_arr, newborn_nodes, n_curr, params) &
           + params%phyllo%sym_break_eps * sin(c_pt - 0.17_wp)
    fd   = eval_u_ini_coupled(d_pt, r, th, nodes_arr, newborn_nodes, n_curr, params) &
           + params%phyllo%sym_break_eps * sin(d_pt - 0.17_wp)

    do iter = 1_i32, 36_i32
      if (fc < fd) then
        b_br = d_pt
        d_pt = c_pt
        fd   = fc
        c_pt = b_br - INV_PHI * (b_br - a_br)
        fc   = eval_u_ini_coupled(c_pt, r, th, nodes_arr, newborn_nodes, n_curr, params) &
               + params%phyllo%sym_break_eps * sin(c_pt - 0.17_wp)
      else
        a_br = c_pt
        c_pt = d_pt
        fc   = fd
        d_pt = a_br + INV_PHI * (b_br - a_br)
        fd   = eval_u_ini_coupled(d_pt, r, th, nodes_arr, newborn_nodes, n_curr, params) &
               + params%phyllo%sym_break_eps * sin(d_pt - 0.17_wp)
      end if
    end do

    best_th = wrap_angle(0.5_wp * (a_br + b_br))
  end function find_next_initiation_angle

  ! ----------------------------------------------------------------------------
  ! Kitazawa & Fujimoto (2015) mutual repulsion potential U_{g,k} and its exact
  ! analytical polar derivatives (dU_g/dr_k, dU_g/dtheta_k).
  ! ----------------------------------------------------------------------------
  pure subroutine eval_u_g_and_grad(k, r, th, n_curr, phyllo, u_g, du_dr, du_dth)
    integer(i32),          intent(in)  :: k, n_curr
    real(wp),              intent(in)  :: r(:), th(:)
    type(phyllo_params_t), intent(in)  :: phyllo
    real(wp),              intent(out) :: u_g, du_dr, du_dth

    integer(i32) :: j
    real(wp) :: rk, thk, rj, dth, cd, sd, d, inv_lam, e_val, pref

    u_g     = 0.0_wp
    du_dr   = 0.0_wp
    du_dth  = 0.0_wp
    rk      = r(k)
    thk     = th(k)
    inv_lam = 1.0_wp / phyllo%lambda_g

    do j = 1_i32, n_curr
      if (j == k) cycle
      rj  = r(j)
      dth = thk - th(j)
      cd  = cos(dth)
      sd  = sin(dth)
      d   = sqrt(max(0.0_wp, rk * rk + rj * rj - 2.0_wp * rk * rj * cd))

      e_val = exp(-d * inv_lam)
      u_g   = u_g + e_val

      if (d > DIST_EPS) then
        pref   = -inv_lam * e_val / d
        du_dr  = du_dr  + pref * (rk - rj * cd)
        du_dth = du_dth + pref * (rk * rj * sd)
      end if
    end do
  end subroutine eval_u_g_and_grad

  ! ----------------------------------------------------------------------------
  ! Pairwise 3D curved-lamina contact potential U_contact(k, j) and its exact
  ! analytical polar derivatives with respect to petal k's anchor (r_k, theta_k).
  ! ----------------------------------------------------------------------------
  pure subroutine eval_u_contact_pair(r_k, th_k, nodes_k, r_j, th_j, nodes_j, &
                                      contact, u_pair, du_dr, du_dth)
    real(wp),               intent(in)  :: r_k, th_k, r_j, th_j
    type(petal_nodes_t),    intent(in)  :: nodes_k, nodes_j
    type(contact_params_t), intent(in)  :: contact
    real(wp),               intent(out) :: u_pair, du_dr, du_dth

    integer(i32) :: p, q, mk, mj
    real(wp) :: ctk, stk, ctj, stj, norm_k, inv_gam, gam_m1
    real(wp) :: rhok, yk, xkp, ykp, zkp, rk_rad, wk
    real(wp) :: rhoj, yj, xjq, yjq, zjq
    real(wp) :: dx, dy, dz, d2, d, sig, delta, du_dd, proj_r, proj_t, coeff
    real(wp) :: dxdth_k, dydth_k
    real(wp) :: rck, rcj, dcx, dcy, dcz, rb_sum

    u_pair = 0.0_wp
    du_dr  = 0.0_wp
    du_dth = 0.0_wp

    if (contact%k_contact <= 0.0_wp) return

    mk = nodes_k%n_nodes
    mj = nodes_j%n_nodes
    if (mk <= 0_i32 .or. mj <= 0_i32) return

    ctk     = cos(th_k)
    stk     = sin(th_k)
    ctj     = cos(th_j)
    stj     = sin(th_j)

    ! Exact lossless bounding-sphere broad-phase cull
    rck    = r_k + nodes_k%dr_center
    rcj    = r_j + nodes_j%dr_center
    dcx    = rck * ctk - rcj * ctj
    dcy    = rck * stk - rcj * stj
    dcz    = nodes_k%z_center - nodes_j%z_center
    rb_sum = nodes_k%r_bound + nodes_j%r_bound + 1.0e-12_wp
    if (dcx * dcx + dcy * dcy + dcz * dcz >= rb_sum * rb_sum) return

    norm_k  = contact%k_contact / real(mk * mj, wp)
    inv_gam = 1.0_wp / contact%gamma_exp
    gam_m1  = contact%gamma_exp - 1.0_wp

    do p = 1_i32, mk
      rhok    = r_k + nodes_k%dr_loc(p)
      yk      = nodes_k%y_loc(p)
      xkp     = rhok * ctk - yk * stk
      ykp     = rhok * stk + yk * ctk
      zkp     = nodes_k%z_loc(p)
      rk_rad  = nodes_k%rad(p)
      wk      = nodes_k%weight(p)
      dxdth_k = -rhok * stk - yk * ctk
      dydth_k =  rhok * ctk - yk * stk

      do q = 1_i32, mj
        sig = rk_rad + nodes_j%rad(q)
        if (sig <= DIST_EPS) cycle

        rhoj = r_j + nodes_j%dr_loc(q)
        yj   = nodes_j%y_loc(q)
        xjq  = rhoj * ctj - yj * stj
        yjq  = rhoj * stj + yj * ctj
        zjq  = nodes_j%z_loc(q)

        dx = xkp - xjq
        dy = ykp - yjq
        dz = zkp - zjq
        d2 = dx * dx + dy * dy + dz * dz

        if (d2 < sig * sig) then
          d     = sqrt(d2)
          delta = 1.0_wp - d / sig
          coeff = norm_k * wk * nodes_j%weight(q)

          u_pair = u_pair + coeff * inv_gam * (delta ** contact%gamma_exp)

          if (d > DIST_EPS) then
            du_dd  = -coeff * (delta ** gam_m1) / (sig * d)
            proj_r = dx * ctk     + dy * stk
            proj_t = dx * dxdth_k + dy * dydth_k
            du_dr  = du_dr  + du_dd * proj_r
            du_dth = du_dth + du_dd * proj_t
          end if
        end if
      end do
    end do
  end subroutine eval_u_contact_pair

  ! ----------------------------------------------------------------------------
  ! Total 3D contact potential U_{contact,k} and polar gradient on petal k
  ! summed over all neighbors j /= k.
  ! ----------------------------------------------------------------------------
  pure subroutine eval_u_contact_and_grad(k, r, th, nodes_arr, n_curr, contact, &
                                          u_c, du_dr, du_dth)
    integer(i32),           intent(in)  :: k, n_curr
    real(wp),               intent(in)  :: r(:), th(:)
    type(petal_nodes_t),    intent(in)  :: nodes_arr(:)
    type(contact_params_t), intent(in)  :: contact
    real(wp),               intent(out) :: u_c, du_dr, du_dth

    integer(i32) :: j
    real(wp) :: u_p, gr_p, gt_p

    u_c    = 0.0_wp
    du_dr  = 0.0_wp
    du_dth = 0.0_wp

    if (contact%k_contact <= 0.0_wp) return

    do j = 1_i32, n_curr
      if (j == k) cycle
      call eval_u_contact_pair(r(k), th(k), nodes_arr(k), &
                               r(j), th(j), nodes_arr(j), &
                               contact, u_p, gr_p, gt_p)
      u_c    = u_c    + u_p
      du_dr  = du_dr  + gr_p
      du_dth = du_dth + gt_p
    end do
  end subroutine eval_u_contact_and_grad

  ! ----------------------------------------------------------------------------
  ! Combined potential U_tot = U_g + U_contact and exact polar gradients for k.
  ! ----------------------------------------------------------------------------
  pure subroutine eval_total_potential_and_grad(k, r, th, nodes_arr, n_curr, params, &
                                                u_tot, u_g, u_c, du_dr, du_dth)
    integer(i32),       intent(in)  :: k, n_curr
    real(wp),           intent(in)  :: r(:), th(:)
    type(petal_nodes_t),intent(in)  :: nodes_arr(:)
    type(sim_params_t), intent(in)  :: params
    real(wp),           intent(out) :: u_tot, u_g, u_c, du_dr, du_dth

    real(wp) :: gr_g, gt_g, gr_c, gt_c

    call eval_u_g_and_grad(k, r, th, n_curr, params%phyllo, u_g, gr_g, gt_g)
    call eval_u_contact_and_grad(k, r, th, nodes_arr, n_curr, params%contact, u_c, gr_c, gt_c)

    u_tot  = u_g  + u_c
    du_dr  = gr_g + gr_c
    du_dth = gt_g + gt_c
  end subroutine eval_total_potential_and_grad

  ! ----------------------------------------------------------------------------
  ! Fast, algebraically exact system-wide polar gradients (dU_tot/dr_k, dU_tot/dth_k)
  ! for all k = 1..n_curr simultaneously.
  ! Exploits:
  !   1. Precomputed world coordinates & tangent derivatives once per petal O(n*M).
  !   2. Unordered pairwise loop (k < j) via Newton's 3rd law (2x fewer pairs).
  !   3. Lossless 3D bounding-sphere culling per petal pair (k, j).
  ! ----------------------------------------------------------------------------
  pure subroutine eval_all_gradients(r, th, nodes_arr, n_curr, params, &
                                     du_dr_arr, du_dth_arr)
    real(wp),            intent(in)  :: r(:), th(:)
    type(petal_nodes_t), intent(in)  :: nodes_arr(:)
    integer(i32),        intent(in)  :: n_curr
    type(sim_params_t),  intent(in)  :: params
    real(wp),            intent(out) :: du_dr_arr(:), du_dth_arr(:)

    integer(i32) :: k, j, p, q, mk, mj, m_max
    real(wp) :: ct(n_curr), st(n_curr), xc(n_curr), yc(n_curr), zc(n_curr), rb(n_curr)
    real(wp) :: inv_lam, rk, rj, cd, sd, d, e_val, pref, gt_pair
    real(wp) :: dcx, dcy, dcz, rb_sum, norm_k, gam_m1
    real(wp) :: dx, dy, dz, d2, sig, delta, du_dd, coeff
    real(wp) :: gr_k, gt_k, gr_j, gt_j
    real(wp), allocatable :: xw(:,:), yw(:,:), zw(:,:), dxdt(:,:), dydt(:,:)
    logical :: do_contact

    du_dr_arr(1:n_curr)  = 0.0_wp
    du_dth_arr(1:n_curr) = 0.0_wp
    if (n_curr <= 1_i32) return

    inv_lam    = 1.0_wp / params%phyllo%lambda_g
    do_contact = (params%contact%k_contact > 0.0_wp)

    do k = 1_i32, n_curr
      ct(k) = cos(th(k))
      st(k) = sin(th(k))
    end do

    if (do_contact) then
      m_max = 0_i32
      do k = 1_i32, n_curr
        if (nodes_arr(k)%n_nodes > m_max) m_max = nodes_arr(k)%n_nodes
      end do

      if (m_max > 0_i32) then
        allocate(xw(m_max, n_curr), yw(m_max, n_curr), zw(m_max, n_curr), &
                 dxdt(m_max, n_curr), dydt(m_max, n_curr))
        do k = 1_i32, n_curr
          mk    = nodes_arr(k)%n_nodes
          xc(k) = (r(k) + nodes_arr(k)%dr_center) * ct(k)
          yc(k) = (r(k) + nodes_arr(k)%dr_center) * st(k)
          zc(k) = nodes_arr(k)%z_center
          rb(k) = nodes_arr(k)%r_bound
          do p = 1_i32, mk
            block
              real(wp) :: rho_p, y_p
              rho_p      = r(k) + nodes_arr(k)%dr_loc(p)
              y_p        = nodes_arr(k)%y_loc(p)
              xw(p, k)   = rho_p * ct(k) - y_p * st(k)
              yw(p, k)   = rho_p * st(k) + y_p * ct(k)
              zw(p, k)   = nodes_arr(k)%z_loc(p)
              dxdt(p, k) = -rho_p * st(k) - y_p * ct(k)
              dydt(p, k) =  rho_p * ct(k) - y_p * st(k)
            end block
          end do
        end do
      else
        do_contact = .false.
      end if
    end if

    gam_m1 = params%contact%gamma_exp - 1.0_wp

    do k = 1_i32, n_curr - 1_i32
      rk = r(k)
      mk = nodes_arr(k)%n_nodes

      do j = k + 1_i32, n_curr
        rj = r(j)

        ! 1. Symmetric Kitazawa mutual repulsion U_g(k, j)
        ! cos(th_k - th_j) = ct(k)*ct(j) + st(k)*st(j)
        ! sin(th_k - th_j) = st(k)*ct(j) - ct(k)*st(j)
        cd = ct(k) * ct(j) + st(k) * st(j)
        sd = st(k) * ct(j) - ct(k) * st(j)
        d  = sqrt(max(0.0_wp, rk * rk + rj * rj - 2.0_wp * rk * rj * cd))

        if (d > DIST_EPS) then
          e_val          = exp(-d * inv_lam)
          pref           = -inv_lam * e_val / d
          gt_pair        = pref * (rk * rj * sd)
          du_dr_arr(k)   = du_dr_arr(k)  + pref * (rk - rj * cd)
          du_dr_arr(j)   = du_dr_arr(j)  + pref * (rj - rk * cd)
          du_dth_arr(k)  = du_dth_arr(k) + gt_pair
          du_dth_arr(j)  = du_dth_arr(j) - gt_pair
        end if

        ! 2. Symmetric 3D elastic-shell steric contact U_contact(k, j)
        if (do_contact) then
          mj = nodes_arr(j)%n_nodes
          if (mk <= 0_i32 .or. mj <= 0_i32) cycle

          dcx    = xc(k) - xc(j)
          dcy    = yc(k) - yc(j)
          dcz    = zc(k) - zc(j)
          rb_sum = rb(k) + rb(j) + 1.0e-12_wp
          if (dcx * dcx + dcy * dcy + dcz * dcz >= rb_sum * rb_sum) cycle

          norm_k = params%contact%k_contact / real(mk * mj, wp)
          gr_k   = 0.0_wp
          gt_k   = 0.0_wp
          gr_j   = 0.0_wp
          gt_j   = 0.0_wp

          do p = 1_i32, mk
            do q = 1_i32, mj
              sig = nodes_arr(k)%rad(p) + nodes_arr(j)%rad(q)
              if (sig <= DIST_EPS) cycle

              dx = xw(p, k) - xw(q, j)
              dy = yw(p, k) - yw(q, j)
              dz = zw(p, k) - zw(q, j)
              d2 = dx * dx + dy * dy + dz * dz

              if (d2 < sig * sig) then
                d = sqrt(d2)
                if (d > DIST_EPS) then
                  delta = 1.0_wp - d / sig
                  coeff = norm_k * nodes_arr(k)%weight(p) * nodes_arr(j)%weight(q)
                  du_dd = -coeff * (delta ** gam_m1) / (sig * d)

                  gr_k = gr_k + du_dd * (dx * ct(k)      + dy * st(k))
                  gt_k = gt_k + du_dd * (dx * dxdt(p, k) + dy * dydt(p, k))
                  gr_j = gr_j - du_dd * (dx * ct(j)      + dy * st(j))
                  gt_j = gt_j - du_dd * (dx * dxdt(q, j) + dy * dydt(q, j))
                end if
              end if
            end do
          end do

          du_dr_arr(k)  = du_dr_arr(k)  + gr_k
          du_dth_arr(k) = du_dth_arr(k) + gt_k
          du_dr_arr(j)  = du_dr_arr(j)  + gr_j
          du_dth_arr(j) = du_dth_arr(j) + gt_j
        end if
      end do
    end do
  end subroutine eval_all_gradients

  ! ----------------------------------------------------------------------------
  ! Total system pair potential energy E_sys = 0.5 * sum_{k /= j} (u_g + u_c)
  ! (so dE_sys / d(r_k, theta_k) == grad_k U_{tot,k}).
  ! ----------------------------------------------------------------------------
  pure subroutine eval_system_energy(r, th, nodes_arr, n_curr, params, &
                                     e_tot, e_g, e_c)
    real(wp),           intent(in)  :: r(:), th(:)
    type(petal_nodes_t),intent(in)  :: nodes_arr(:)
    integer(i32),       intent(in)  :: n_curr
    type(sim_params_t), intent(in)  :: params
    real(wp),           intent(out) :: e_tot, e_g, e_c

    integer(i32) :: k, j
    real(wp) :: d, inv_lam, u_p, dum_r, dum_t

    e_g     = 0.0_wp
    e_c     = 0.0_wp
    inv_lam = 1.0_wp / params%phyllo%lambda_g

    do k = 1_i32, n_curr - 1_i32
      do j = k + 1_i32, n_curr
        d   = polar_distance(r(k), th(k), r(j), th(j))
        e_g = e_g + exp(-d * inv_lam)

        if (params%contact%k_contact > 0.0_wp) then
          call eval_u_contact_pair(r(k), th(k), nodes_arr(k), &
                                   r(j), th(j), nodes_arr(j), &
                                   params%contact, u_p, dum_r, dum_t)
          e_c = e_c + u_p
        end if
      end do
    end do

    e_tot = e_g + e_c
  end subroutine eval_system_energy

  ! ----------------------------------------------------------------------------
  ! Effective radial potential barrier diagnostic at r_k = R0:
  !   B_k = d(U_g + U_contact)/dr_k |_{r_k = R0} = B_k^(g) + B_k^(c)
  ! Positive B_k > 0 corresponds to an inward-directed arresting barrier.
  ! ----------------------------------------------------------------------------
  pure subroutine eval_radial_barrier(k, r, th, nodes_arr, n_curr, params, &
                                      b_tot, b_g, b_c)
    integer(i32),       intent(in)  :: k, n_curr
    real(wp),           intent(in)  :: r(:), th(:)
    type(petal_nodes_t),intent(in)  :: nodes_arr(:)
    type(sim_params_t), intent(in)  :: params
    real(wp),           intent(out) :: b_tot, b_g, b_c

    real(wp) :: r_probe(n_curr)
    real(wp) :: u_g, u_c, gt_g, gt_c

    r_probe(1:n_curr) = r(1:n_curr)
    r_probe(k)        = params%phyllo%R0

    call eval_u_g_and_grad(k, r_probe, th, n_curr, params%phyllo, u_g, b_g, gt_g)
    call eval_u_contact_and_grad(k, r_probe, th, nodes_arr, n_curr, params%contact, u_c, b_c, gt_c)

    b_tot = b_g + b_c
  end subroutine eval_radial_barrier

end module mod_potentials
