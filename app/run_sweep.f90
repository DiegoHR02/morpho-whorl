! ==============================================================================
! Program: run_sweep
! Purpose: OpenMP-parallel 2D/3D parametric sweep engine for comparing uncoupled
!          Kitazawa & Fujimoto (2015) (k_contact = 0) against 3D morphoelastic
!          contact coupling (k_contact > 0) across:
!            - sweep_type = 'phase_2d':    (R0/(V*tau), alpha) x slices(k_contact, beta_g_max)
!            - sweep_type = 'elastic_fvk': (R0/(V*tau), beta_g_max) x slices(k_contact, alpha)
!
! Exports pure, readable CSV tables (grid + aggregated slice summary) for
! numerical inspection before plotting.
!
! Usage:
!   bin/run_sweep <sweep_config.nml>
! ==============================================================================
program run_sweep
  use omp_lib,         only: omp_get_max_threads, omp_get_wtime
  use mod_kinds,       only: wp, i32, output_unit, error_unit
  use mod_params,      only: sim_params_t, read_params_nml
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl
  use mod_io,          only: sweep_record_t, write_sweep_csv, &
                             write_sweep_summary_csv, print_sweep_summary_table
  implicit none (type, external)

  integer(i32), parameter :: MAX_SLICES = 32_i32

  type(sim_params_t) :: base_params
  character(len=256) :: cfg_path, errmsg
  integer(i32)       :: n_args, ierr, u, ios, n_threads

  ! Sweep namelist controls
  character(len=32)  :: sweep_type   = 'phase_2d'
  character(len=128) :: out_prefix   = 'data/sweep_out'
  integer(i32)       :: n_ratio      = 61_i32
  real(wp)           :: ratio_min    = 1.0_wp
  real(wp)           :: ratio_max    = 12.0_wp
  logical            :: log_ratio    = .true.
  logical            :: vary_r0      = .false.
  integer(i32)       :: n_y          = 31_i32
  real(wp)           :: y_min        = 0.0_wp
  real(wp)           :: y_max        = 3.0_wp
  integer(i32)       :: n_slices     = 1_i32
  real(wp)           :: slice_kc(MAX_SLICES)    = 0.0_wp
  real(wp)           :: slice_param(MAX_SLICES) = 0.0_wp  ! beta_g_max (phase_2d) or alpha (elastic_fvk)

  namelist /sweep_nml/ sweep_type, out_prefix, n_ratio, ratio_min, ratio_max, &
                       log_ratio, vary_r0, n_y, y_min, y_max,                 &
                       n_slices, slice_kc, slice_param

  real(wp), allocatable :: ratio_grid(:), y_grid(:)
  type(sweep_record_t), allocatable :: records(:)
  integer(i32) :: n_total, idx, s, iy, ir, n_nonfinite
  real(wp) :: t0, t1, frac

  n_args = command_argument_count()
  if (n_args < 1_i32) then
    write (error_unit, '(a)') 'Usage: bin/run_sweep <sweep_config.nml>'
    error stop 1
  end if
  call get_command_argument(1_i32, cfg_path)

  ! 1. Load base physics/shell/integrator parameters
  call read_params_nml(trim(cfg_path), base_params, ierr, errmsg)
  if (ierr /= 0_i32) then
    write (error_unit, '(a,a)') 'ERROR reading base params: ', trim(errmsg)
    error stop 2
  end if

  ! 2. Load sweep_nml group from same file
  open (newunit=u, file=trim(cfg_path), status='old', action='read', iostat=ios, iomsg=errmsg)
  if (ios /= 0_i32) then
    write (error_unit, '(a,a)') 'ERROR opening sweep config: ', trim(errmsg)
    error stop 3
  end if
  read (u, nml=sweep_nml, iostat=ios, iomsg=errmsg)
  close (u)
  if (ios /= 0_i32) then
    write (error_unit, '(a,a)') 'ERROR reading sweep_nml: ', trim(errmsg)
    error stop 4
  end if

  if (n_slices < 1_i32 .or. n_slices > MAX_SLICES) then
    write (error_unit, '(a,i0)') 'ERROR: invalid n_slices = ', n_slices
    error stop 5
  end if

  ! 3. Build 1D grids
  allocate(ratio_grid(n_ratio), y_grid(n_y))
  do ir = 1_i32, n_ratio
    frac = real(ir - 1_i32, wp) / real(max(1_i32, n_ratio - 1_i32), wp)
    if (log_ratio) then
      ratio_grid(ir) = ratio_min * ((ratio_max / ratio_min) ** frac)
    else
      ratio_grid(ir) = ratio_min + (ratio_max - ratio_min) * frac
    end if
  end do
  do iy = 1_i32, n_y
    frac       = real(iy - 1_i32, wp) / real(max(1_i32, n_y - 1_i32), wp)
    y_grid(iy) = y_min + (y_max - y_min) * frac
  end do

  n_total   = n_slices * n_y * n_ratio
  n_threads = omp_get_max_threads()
  allocate(records(n_total))

  write (output_unit, '(a,a,a,a)') 'Launching OpenMP sweep: ', trim(sweep_type), &
                                   ' | config: ', trim(cfg_path)
  write (output_unit, '(a,i0,a,i0,a,i0,a,i0,a,i0)') &
    'Grid: ', n_slices, ' slices x ', n_y, ' x ', n_ratio, ' = ', n_total, &
    ' points on ', n_threads, ' OpenMP threads'

  t0 = omp_get_wtime()

  ! 4. Embarrassingly parallel flat loop with dynamic load balancing
  !$omp parallel do default(none)                                           &
  !$omp   shared(n_total, n_ratio, n_y, ratio_grid, y_grid, base_params,    &
  !$omp          sweep_type, vary_r0, slice_kc, slice_param, records)       &
  !$omp   private(idx, s, iy, ir)                                           &
  !$omp   schedule(dynamic, 16)
  do idx = 1_i32, n_total
    block
      type(sim_params_t) :: loc_p
      type(sim_result_t) :: loc_res
      type(whorl_diag_t) :: loc_diag
      integer(i32) :: rem
      real(wp)     :: ratio_val

      rem = idx - 1_i32
      s   = rem / (n_y * n_ratio) + 1_i32
      rem = mod(rem, n_y * n_ratio)
      iy  = rem / n_ratio + 1_i32
      ir  = mod(rem, n_ratio) + 1_i32

      loc_p                   = base_params
      loc_p%contact%k_contact = slice_kc(s)
      ratio_val               = ratio_grid(ir)

      if (vary_r0) then
        loc_p%phyllo%R0 = ratio_val * loc_p%phyllo%V_tau
      else
        loc_p%phyllo%V_tau = loc_p%phyllo%R0 / ratio_val
      end if

      if (trim(sweep_type) == 'phase_2d') then
        loc_p%phyllo%alpha      = y_grid(iy)
        loc_p%shell%beta_g_max  = slice_param(s)
      else if (trim(sweep_type) == 'elastic_fvk') then
        loc_p%shell%beta_g_max  = y_grid(iy)
        loc_p%phyllo%alpha      = slice_param(s)
      else if (trim(sweep_type) == 'heterochrony') then
        loc_p%shell%tau_g       = y_grid(iy)
        loc_p%shell%beta_g_max  = slice_param(s)
      else if (trim(sweep_type) == 'phi0_sens') then
        loc_p%shell%phi0        = y_grid(iy)
        loc_p%shell%beta_g_max  = slice_param(s)
      else if (trim(sweep_type) == 'size_sens') then
        loc_p%shell%b0          = y_grid(iy)
        loc_p%shell%a0          = 3.0_wp * y_grid(iy)
        loc_p%shell%t0          = 0.1_wp * y_grid(iy)
        loc_p%shell%beta_g_max  = slice_param(s)
      else
        error stop 'Unknown sweep_type in sweep_nml'
      end if

      call run_simulation(loc_p, loc_res)
      call analyze_whorl(loc_p, loc_res, loc_diag)

      records(idx)%slice_id            = s
      records(idx)%r0_over_vtau        = ratio_val
      records(idx)%r0                  = loc_p%phyllo%R0
      records(idx)%v_tau               = loc_p%phyllo%V_tau
      records(idx)%alpha               = loc_p%phyllo%alpha
      records(idx)%beta_g_max          = loc_p%shell%beta_g_max
      records(idx)%tau_g               = loc_p%shell%tau_g
      records(idx)%phi0                = loc_p%shell%phi0
      records(idx)%b0                  = loc_p%shell%b0
      records(idx)%k_contact           = loc_p%contact%k_contact
      records(idx)%merosity            = loc_diag%merosity
      records(idx)%arrested_id         = loc_diag%arrested_id
      records(idx)%dtheta_12_deg       = loc_diag%dtheta_12_deg
      records(idx)%dtheta_23_deg       = loc_diag%dtheta_23_deg
      records(idx)%dtheta_34_deg       = loc_diag%dtheta_34_deg
      records(idx)%whorl_radial_spread = loc_diag%whorl_radial_spread
      records(idx)%interwhorl_gap      = loc_diag%interwhorl_gap
      records(idx)%b5_tot              = loc_diag%b5_tot
      records(idx)%b5_g                = loc_diag%b5_g
      records(idx)%b5_c                = loc_diag%b5_c
      records(idx)%b6_tot              = loc_diag%b6_tot
      records(idx)%b6_g                = loc_diag%b6_g
      records(idx)%b6_c                = loc_diag%b6_c
      if (loc_res%n_prim >= 5_i32) records(idx)%du_bar_5 = loc_res%du_bar(5)
      if (loc_res%n_prim >= 6_i32) records(idx)%du_bar_6 = loc_res%du_bar(6)
      records(idx)%e_contact_max       = loc_diag%e_contact_max
      records(idx)%e_contact_final     = loc_diag%e_contact_final
      records(idx)%kx_bar_1            = loc_res%kappa_x_bar(1)
      records(idx)%ky_bar_1            = loc_res%kappa_y_bar(1)
      records(idx)%is_quincuncial      = merge(1_i32, 0_i32, loc_diag%is_quincuncial)
      records(idx)%is_contort          = merge(1_i32, 0_i32, loc_diag%is_contort)
      records(idx)%aestivation_code    = loc_diag%aestivation_code
      records(idx)%all_finite          = loc_diag%all_finite
    end block
  end do
  !$omp end parallel do

  t1 = omp_get_wtime()

  ! 5. IEEE audit + summary output + CSV export
  n_nonfinite = count(.not. records%all_finite)
  call print_sweep_summary_table(trim(sweep_type) // ' (' // trim(out_prefix) // ')', &
                                 records, n_slices, t1 - t0, n_threads)

  call write_sweep_csv(trim(out_prefix) // '_grid.csv', records, ierr, errmsg)
  if (ierr /= 0_i32) then
    write (error_unit, '(a,a)') 'ERROR: ', trim(errmsg)
    error stop 6
  end if

  call write_sweep_summary_csv(trim(out_prefix) // '_summary.csv', records, n_slices, ierr, errmsg)
  if (ierr /= 0_i32) then
    write (error_unit, '(a,a)') 'ERROR: ', trim(errmsg)
    error stop 7
  end if

  write (output_unit, '(a,a)') 'Wrote grid CSV:    ', trim(out_prefix) // '_grid.csv'
  write (output_unit, '(a,a)') 'Wrote summary CSV: ', trim(out_prefix) // '_summary.csv'

  if (n_nonfinite > 0_i32) then
    write (error_unit, '(a,i0)') 'WARNING: Non-finite IEEE states detected: ', n_nonfinite
    error stop 8
  end if

end program run_sweep
