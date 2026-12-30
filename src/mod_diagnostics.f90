! ==============================================================================
! Module: mod_diagnostics
! Purpose: Pure post-processing diagnostics for floral merosity, divergence
!          angles, whorl compactness, radial barrier signatures, and emergent
!          aestivation (E/I/A) classification following Kitazawa & Fujimoto
!          (2015, 2018, 2020).
! ==============================================================================
module mod_diagnostics
  use mod_kinds,      only: wp, i32, two_pi, rad2deg
  use mod_params,     only: sim_params_t
  use mod_integrator, only: sim_result_t
  implicit none (type, external)
  private

  public :: whorl_diag_t
  public :: angular_distance_deg
  public :: analyze_whorl

  ! Summary diagnostic observables for a single simulated flower
  type :: whorl_diag_t
    integer(i32)      :: merosity            = 0_i32   ! 0 = non-whorled/spiral; >= 2 = whorl count M
    integer(i32)      :: arrested_id         = 0_i32   ! Primordium index that arrested (M + 1)
    real(wp)          :: dtheta_12_deg       = 0.0_wp  ! Final divergence |theta_2 - theta_1| (deg)
    real(wp)          :: dtheta_23_deg       = 0.0_wp  ! Final divergence |theta_3 - theta_2| (deg)
    real(wp)          :: dtheta_34_deg       = 0.0_wp  ! Final divergence |theta_4 - theta_3| (deg)
    real(wp)          :: whorl_radial_spread = 0.0_wp  ! (r_max - r_min) / R0 within 1st whorl
    real(wp)          :: interwhorl_gap      = 0.0_wp  ! (r_M - r_{M+1}) / (V*tau)
    real(wp)          :: b5_tot              = 0.0_wp  ! Radial barrier at birth of primordium 5
    real(wp)          :: b5_g                = 0.0_wp
    real(wp)          :: b5_c                = 0.0_wp
    real(wp)          :: b6_tot              = 0.0_wp  ! Radial barrier at birth of primordium 6
    real(wp)          :: b6_g                = 0.0_wp
    real(wp)          :: b6_c                = 0.0_wp
    real(wp)          :: e_contact_max       = 0.0_wp  ! Peak 3D steric contact energy
    real(wp)          :: e_contact_final     = 0.0_wp  ! Final 3D steric contact energy
    integer(i32)      :: n_external          = 0_i32   ! Count of 'E' organs in 1st whorl
    integer(i32)      :: n_internal          = 0_i32   ! Count of 'I' organs in 1st whorl
    integer(i32)      :: n_alternating       = 0_i32   ! Count of 'A' organs in 1st whorl
    character(len=16) :: aestivation_code    = 'NONE'  ! Azimuthally ordered E/I/A string
    logical           :: is_quincuncial      = .false. ! 5-merous 2E/2I/1A (Kitazawa 2018: 5-I)
    logical           :: is_contort          = .false. ! All 'A' (rotational overlap)
    logical           :: all_finite          = .true.
  end type whorl_diag_t

contains

  ! ----------------------------------------------------------------------------
  ! Shortest unsigned angular separation between two angles (in degrees, [0, 180]).
  ! ----------------------------------------------------------------------------
  pure real(wp) function angular_distance_deg(th1, th2) result(deg)
    real(wp), intent(in) :: th1, th2
    real(wp) :: d

    d = modulo(abs(th1 - th2), two_pi)
    if (d > 0.5_wp * two_pi) d = two_pi - d
    deg = d * rad2deg
  end function angular_distance_deg

  ! ----------------------------------------------------------------------------
  ! Classify aestivation (E = external, I = internal, A = alternating) of the
  ! first m_whorl organs by radial ordering of immediate azimuthal neighbors
  ! (Kitazawa & Fujimoto, 2018, 2020).
  ! ----------------------------------------------------------------------------
  pure subroutine classify_aestivation(r, th, m_whorl, code_str, n_ext, n_int, n_alt, &
                                       is_quinc, is_cont)
    real(wp),          intent(in)  :: r(:), th(:)
    integer(i32),      intent(in)  :: m_whorl
    character(len=16), intent(out) :: code_str
    integer(i32),      intent(out) :: n_ext, n_int, n_alt
    logical,           intent(out) :: is_quinc, is_cont

    integer(i32) :: order(m_whorl), i, j, tmp, prev_i, next_i, curr_i
    real(wp) :: r_curr, r_prev, r_next
    character(len=1) :: ch

    code_str = 'NONE'
    n_ext    = 0_i32
    n_int    = 0_i32
    n_alt    = 0_i32
    is_quinc = .false.
    is_cont  = .false.

    if (m_whorl < 3_i32 .or. m_whorl > 16_i32) return

    ! Insertion sort organ indices 1..m_whorl by ascending azimuth th
    do i = 1_i32, m_whorl
      order(i) = i
    end do
    do i = 2_i32, m_whorl
      tmp = order(i)
      j   = i - 1_i32
      do while (j >= 1_i32)
        if (th(order(j)) > th(tmp)) then
          order(j + 1_i32) = order(j)
          j = j - 1_i32
        else
          exit
        end if
      end do
      order(j + 1_i32) = tmp
    end do

    code_str = ''
    do i = 1_i32, m_whorl
      prev_i = order(merge(m_whorl, i - 1_i32, i == 1_i32))
      curr_i = order(i)
      next_i = order(merge(1_i32, i + 1_i32, i == m_whorl))

      r_prev = r(prev_i)
      r_curr = r(curr_i)
      r_next = r(next_i)

      ! Outer radius = older/external overlap; inner radius = younger/internal
      if (r_curr >= r_prev .and. r_curr >= r_next) then
        ch    = 'E'
        n_ext = n_ext + 1_i32
      else if (r_curr <= r_prev .and. r_curr <= r_next) then
        ch    = 'I'
        n_int = n_int + 1_i32
      else
        ch    = 'A'
        n_alt = n_alt + 1_i32
      end if
      code_str(i:i) = ch
    end do

    is_quinc = (m_whorl == 5_i32 .and. n_ext == 2_i32 .and. n_int == 2_i32 .and. n_alt == 1_i32)
    is_cont  = (m_whorl >= 3_i32 .and. n_alt == m_whorl)
  end subroutine classify_aestivation

  ! ----------------------------------------------------------------------------
  ! Extract all whorl, merosity, barrier, and aestivation diagnostics from a
  ! completed simulation.
  !
  ! Merosity criterion (Kitazawa & Fujimoto, 2015, pp. 9-10):
  !   Primordium k (>= 3) arrests if its 1st-plastochron radial displacement
  !   drops below 0.2 * init_dr(k - 1) (with prev > 0.25 * V*tau so we only
  !   detect arrest following an escaping whorl primordium).
  !   First-whorl organ number M = k - 1; M = 0 indicates non-whorled / spiral.
  ! ----------------------------------------------------------------------------
  pure subroutine analyze_whorl(params, res, diag)
    type(sim_params_t), intent(in)  :: params
    type(sim_result_t), intent(in)  :: res
    type(whorl_diag_t), intent(out) :: diag

    integer(i32) :: n, k, m_whorl
    real(wp) :: vt, r_min_w, r_max_w

    n  = res%n_prim
    vt = max(1.0e-12_wp, params%phyllo%V_tau)

    diag%merosity        = 0_i32
    diag%arrested_id     = 0_i32
    diag%e_contact_max   = res%e_c_max
    diag%e_contact_final = res%e_c_final
    diag%all_finite      = res%all_finite

    ! Kitazawa & Fujimoto (2015) primary radial arrest criterion (ratio < 0.20)
    do k = 3_i32, n
      if (res%init_dr(k - 1_i32) > 0.25_wp * vt .and. &
          res%init_dr(k) < 0.20_wp * res%init_dr(k - 1_i32)) then
        diag%merosity    = k - 1_i32
        diag%arrested_id = k
        exit
      end if
    end do

    ! Early divergence angles (degrees)
    if (n >= 2_i32) diag%dtheta_12_deg = angular_distance_deg(res%th(1), res%th(2))
    if (n >= 3_i32) diag%dtheta_23_deg = angular_distance_deg(res%th(2), res%th(3))
    if (n >= 4_i32) diag%dtheta_34_deg = angular_distance_deg(res%th(3), res%th(4))

    ! Birth radial barriers for primordia 5 and 6 (tetramery vs. pentamery gates)
    if (n >= 5_i32) then
      diag%b5_tot = res%b_tot(5)
      diag%b5_g   = res%b_g(5)
      diag%b5_c   = res%b_c(5)
    end if
    if (n >= 6_i32) then
      diag%b6_tot = res%b_tot(6)
      diag%b6_g   = res%b_g(6)
      diag%b6_c   = res%b_c(6)
    end if

    ! Whorl radial compactness, inter-whorl gap, and aestivation
    m_whorl = diag%merosity
    if (m_whorl >= 2_i32 .and. m_whorl <= n) then
      r_min_w = minval(res%r(1:m_whorl))
      r_max_w = maxval(res%r(1:m_whorl))
      diag%whorl_radial_spread = (r_max_w - r_min_w) / max(1.0e-12_wp, params%phyllo%R0)

      if (m_whorl < n) then
        diag%interwhorl_gap = (res%r(m_whorl) - res%r(m_whorl + 1_i32)) / vt
      end if

      call classify_aestivation(res%r, res%th, m_whorl, diag%aestivation_code, &
                                diag%n_external, diag%n_internal, diag%n_alternating, &
                                diag%is_quincuncial, diag%is_contort)
    end if
  end subroutine analyze_whorl

end module mod_diagnostics
