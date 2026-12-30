! ==============================================================================
! Module: mod_kinds
! Purpose: Portable Fortran 2018/2023 precision kinds, I/O units, and constants.
! ==============================================================================
module mod_kinds
  use, intrinsic :: iso_fortran_env, only: real64, int32, int64, &
                                           output_unit, error_unit
  implicit none (type, external)
  private

  ! Working precision and integer kinds
  integer, parameter, public :: wp  = real64
  integer, parameter, public :: i32 = int32
  integer, parameter, public :: i64 = int64

  ! Standard I/O units re-exported for convenience
  public :: output_unit, error_unit

  ! Mathematical constants in working precision (exact binary64 via intrinsic)
  real(wp), parameter, public :: pi      = acos(-1.0_wp)
  real(wp), parameter, public :: two_pi  = 2.0_wp * pi
  real(wp), parameter, public :: half_pi = 0.5_wp * pi
  real(wp), parameter, public :: deg2rad = pi / 180.0_wp
  real(wp), parameter, public :: rad2deg = 180.0_wp / pi

end module mod_kinds
