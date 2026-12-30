! ==============================================================================
! Module: mod_params
! Purpose: Structured parameter derived types and Fortran namelist (.nml) I/O
!          for the coupled phyllotaxis-morphoelasticity model.
!
! Conventions:
!   - Fortran 2023 free-form, implicit none (type, external), real64 precision.
!   - Safe I/O via newunit=, iostat=, iomsg= (no hardcoded unit numbers).
!   - couple_ini = .false. by default so U_tot = U_g + U_contact is the clean
!     baseline comparable to Kitazawa & Fujimoto (2015).
! ==============================================================================
module mod_params
  use mod_kinds,       only: wp, i32, i64, output_unit, error_unit
  use mod_liang_shell, only: shell_params_t
  implicit none (type, external)
  private

  public :: phyllo_params_t
  public :: contact_params_t
  public :: integrator_params_t
  public :: sim_params_t
  public :: read_params_nml
  public :: write_params_summary

  ! Kitazawa & Fujimoto (2015) meristem & phyllotaxis parameters
  type :: phyllo_params_t
    real(wp)     :: R0             = 20.0_wp   ! Floral meristem radius
    real(wp)     :: V_tau          = 6.0_wp    ! Characteristic radial drift per plastochron
    real(wp)     :: lambda_ini     = 10.0_wp   ! Spatial decay length of initiation inhibition U_ini
    real(wp)     :: lambda_g       = 10.0_wp   ! Spatial decay length of mutual repulsion U_g
    real(wp)     :: alpha          = 2.0_wp    ! Temporal decay rate of initiation inhibition
    integer(i32) :: max_primordia  = 12_i32    ! Total sequential primordia simulated
    integer(i32) :: angle_samples  = 720_i32   ! Coarse angular search grid on [0, 2*pi)
    real(wp)     :: sym_break_eps  = 1.0e-10_wp ! Deterministic tie-breaker for symmetric double wells
  end type phyllo_params_t

  ! 3D steric/elastic contact parameters
  type :: contact_params_t
    real(wp) :: k_contact  = 0.0_wp    ! Contact stiffness (0.0 => exact Kitazawa 2015 limit)
    real(wp) :: gamma_exp  = 3.0_wp    ! Contact exponent (3.0 = C^2 cubic; 2.5 = Hertzian)
    logical  :: couple_ini = .false.   ! If .true., include U_contact inside U_ini(theta)
  end type contact_params_t

  ! Time integration (RK4 deterministic ODE & Metropolis MC) parameters
  type :: integrator_params_t
    character(len=16) :: mode              = 'rk4'     ! 'rk4' (deterministic) or 'mc' (Metropolis)
    integer(i32)      :: steps_per_plasto  = 100_i32   ! RK4 substeps or MC sweeps per plastochron
    real(wp)          :: mu_r              = 1.0_wp    ! Radial mobility (calibrated against V_tau)
    real(wp)          :: mu_theta          = 1.0_wp    ! Azimuthal mobility
    real(wp)          :: beta_mc           = 1.0e4_wp  ! Inverse noise temperature (Kitazawa Eq. 4)
    real(wp)          :: sigma_r           = 0.05_wp   ! MC radial proposal std dev
    real(wp)          :: sigma_theta       = 0.05_wp   ! MC tangential proposal std dev (dtheta ~ sigma_theta / r)
    integer(i64)      :: rng_seed          = 20260315_i64
    logical           :: deterministic_mc  = .false.   ! If .true., P_MP = 0 (strict downhill MC)
  end type integrator_params_t

  ! Complete simulation configuration bundle
  type :: sim_params_t
    type(phyllo_params_t)     :: phyllo
    type(shell_params_t)      :: shell
    type(contact_params_t)    :: contact
    type(integrator_params_t) :: integ
  end type sim_params_t

contains

  ! ----------------------------------------------------------------------------
  ! Read simulation parameters from a Fortran namelist file (.nml).
  ! Unspecified entries keep their clean default values.
  ! ----------------------------------------------------------------------------
  subroutine read_params_nml(filepath, params, ierr, errmsg)
    character(len=*),   intent(in)    :: filepath
    type(sim_params_t), intent(inout) :: params
    integer(i32),       intent(out)   :: ierr
    character(len=*),   intent(out)   :: errmsg

    integer(i32) :: unit_no, ios
    character(len=256) :: msg

    ! Local mirrors for clean standard namelist groups
    real(wp)     :: R0, V_tau, lambda_ini, lambda_g, alpha, sym_break_eps
    integer(i32) :: max_primordia, angle_samples

    real(wp)     :: a0, b0, t0, nu, kappa_x0_bar, kappa_y0_bar
    real(wp)     :: psi0, r_core, tau_g, phi0, beta_g_max
    integer(i32) :: n_axial

    real(wp) :: k_contact, gamma_exp
    logical  :: couple_ini

    character(len=16) :: mode
    integer(i32)      :: steps_per_plasto
    real(wp)          :: mu_r, mu_theta, beta_mc, sigma_r, sigma_theta
    integer(i64)      :: rng_seed
    logical           :: deterministic_mc

    namelist /phyllo_nml/ R0, V_tau, lambda_ini, lambda_g, alpha, &
                          max_primordia, angle_samples, sym_break_eps
    namelist /shell_nml/  a0, b0, t0, nu, kappa_x0_bar, kappa_y0_bar, &
                          psi0, r_core, tau_g, phi0, beta_g_max, n_axial
    namelist /contact_nml/ k_contact, gamma_exp, couple_ini
    namelist /integ_nml/   mode, steps_per_plasto, mu_r, mu_theta, &
                           beta_mc, sigma_r, sigma_theta, rng_seed, deterministic_mc

    ierr   = 0_i32
    errmsg = ''

    ! Initialize mirrors from incoming defaults
    R0            = params%phyllo%R0
    V_tau         = params%phyllo%V_tau
    lambda_ini    = params%phyllo%lambda_ini
    lambda_g      = params%phyllo%lambda_g
    alpha         = params%phyllo%alpha
    max_primordia = params%phyllo%max_primordia
    angle_samples = params%phyllo%angle_samples
    sym_break_eps = params%phyllo%sym_break_eps

    a0           = params%shell%a0
    b0           = params%shell%b0
    t0           = params%shell%t0
    nu           = params%shell%nu
    kappa_x0_bar = params%shell%kappa_x0_bar
    kappa_y0_bar = params%shell%kappa_y0_bar
    psi0         = params%shell%psi0
    r_core       = params%shell%r_core
    tau_g        = params%shell%tau_g
    phi0         = params%shell%phi0
    beta_g_max   = params%shell%beta_g_max
    n_axial      = params%shell%n_axial

    k_contact  = params%contact%k_contact
    gamma_exp  = params%contact%gamma_exp
    couple_ini = params%contact%couple_ini

    mode             = params%integ%mode
    steps_per_plasto = params%integ%steps_per_plasto
    mu_r             = params%integ%mu_r
    mu_theta         = params%integ%mu_theta
    beta_mc          = params%integ%beta_mc
    sigma_r          = params%integ%sigma_r
    sigma_theta      = params%integ%sigma_theta
    rng_seed         = params%integ%rng_seed
    deterministic_mc = params%integ%deterministic_mc

    open (newunit=unit_no, file=trim(filepath), status='old', action='read', &
          iostat=ios, iomsg=msg)
    if (ios /= 0_i32) then
      ierr   = ios
      errmsg = 'Failed to open namelist file: ' // trim(msg)
      return
    end if

    ! Each namelist group is optional; rewind before each read
    read (unit_no, nml=phyllo_nml, iostat=ios, iomsg=msg)
    if (ios /= 0_i32 .and. .not. is_iostat_end(ios)) then
      ierr = ios; errmsg = 'Error in phyllo_nml: ' // trim(msg)
      close (unit_no); return
    end if
    rewind (unit_no)

    read (unit_no, nml=shell_nml, iostat=ios, iomsg=msg)
    if (ios /= 0_i32 .and. .not. is_iostat_end(ios)) then
      ierr = ios; errmsg = 'Error in shell_nml: ' // trim(msg)
      close (unit_no); return
    end if
    rewind (unit_no)

    read (unit_no, nml=contact_nml, iostat=ios, iomsg=msg)
    if (ios /= 0_i32 .and. .not. is_iostat_end(ios)) then
      ierr = ios; errmsg = 'Error in contact_nml: ' // trim(msg)
      close (unit_no); return
    end if
    rewind (unit_no)

    read (unit_no, nml=integ_nml, iostat=ios, iomsg=msg)
    if (ios /= 0_i32 .and. .not. is_iostat_end(ios)) then
      ierr = ios; errmsg = 'Error in integ_nml: ' // trim(msg)
      close (unit_no); return
    end if

    close (unit_no)

    ! Write back to derived type
    params%phyllo%R0            = R0
    params%phyllo%V_tau         = V_tau
    params%phyllo%lambda_ini    = lambda_ini
    params%phyllo%lambda_g      = lambda_g
    params%phyllo%alpha         = alpha
    params%phyllo%max_primordia = max_primordia
    params%phyllo%angle_samples = angle_samples
    params%phyllo%sym_break_eps = sym_break_eps

    params%shell%a0           = a0
    params%shell%b0           = b0
    params%shell%t0           = t0
    params%shell%nu           = nu
    params%shell%kappa_x0_bar = kappa_x0_bar
    params%shell%kappa_y0_bar = kappa_y0_bar
    params%shell%psi0         = psi0
    params%shell%r_core       = r_core
    params%shell%tau_g        = tau_g
    params%shell%phi0         = phi0
    params%shell%beta_g_max   = beta_g_max
    params%shell%n_axial      = n_axial

    params%contact%k_contact  = k_contact
    params%contact%gamma_exp  = gamma_exp
    params%contact%couple_ini = couple_ini

    params%integ%mode             = trim(adjustl(mode))
    params%integ%steps_per_plasto = steps_per_plasto
    params%integ%mu_r             = mu_r
    params%integ%mu_theta         = mu_theta
    params%integ%beta_mc          = beta_mc
    params%integ%sigma_r          = sigma_r
    params%integ%sigma_theta      = sigma_theta
    params%integ%rng_seed         = rng_seed
    params%integ%deterministic_mc = deterministic_mc
  end subroutine read_params_nml

  ! ----------------------------------------------------------------------------
  ! Print a concise human-readable summary of all active parameters.
  ! ----------------------------------------------------------------------------
  subroutine write_params_summary(params, unit_opt)
    type(sim_params_t),     intent(in) :: params
    integer(i32), optional, intent(in) :: unit_opt
    integer(i32) :: u

    if (present(unit_opt)) then
      u = unit_opt
    else
      u = output_unit
    end if

    write (u, '(a)') '--- Simulation Parameters ---'
    write (u, '(a,f8.3,a,f8.3,a,f8.3,a,f8.3,a,f8.3)') &
      '  [phyllo]  R0=', params%phyllo%R0, ', V_tau=', params%phyllo%V_tau, &
      ', R0/(V*tau)=', params%phyllo%R0 / max(1.0e-12_wp, params%phyllo%V_tau), &
      ', alpha=', params%phyllo%alpha, ', lam_g=', params%phyllo%lambda_g
    write (u, '(a,f7.3,a,f7.3,a,f7.3,a,f7.3,a,f6.3,a,i0)') &
      '  [shell]   a0=', params%shell%a0, ', b0=', params%shell%b0, &
      ', beta_g_max=', params%shell%beta_g_max, ', tau_g=', params%shell%tau_g, &
      ', phi0=', params%shell%phi0, ', n_axial=', params%shell%n_axial
    write (u, '(a,es10.3,a,f5.2,a,l1)') &
      '  [contact] k_contact=', params%contact%k_contact, &
      ', gamma=', params%contact%gamma_exp, ', couple_ini=', params%contact%couple_ini
    write (u, '(a,a,a,i0,a,f7.3,a,f7.3)') &
      '  [integ]   mode=', trim(params%integ%mode), &
      ', steps/plasto=', params%integ%steps_per_plasto, &
      ', mu_r=', params%integ%mu_r, ', mu_theta=', params%integ%mu_theta
  end subroutine write_params_summary

end module mod_params
