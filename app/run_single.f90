! ==============================================================================
! Program: run_single
! Purpose: Execute a single floral organogenesis simulation from a .nml config,
!          print complete whorl & barrier diagnostics, and export readable CSVs:
!            - data/<prefix>_primordia.csv
!            - data/<prefix>_barrier_k5.csv
!            - data/<prefix>_barrier_k6.csv
!
! Usage:
!   bin/run_single [config.nml] [output_prefix]
! ==============================================================================
program run_single
  use mod_kinds,       only: wp, i32, output_unit, error_unit
  use mod_liang_shell, only: shell_state_t, petal_nodes_t, &
                             evaluate_petal_state, build_local_petal_nodes
  use mod_params,      only: sim_params_t, read_params_nml, write_params_summary
  use mod_potentials,  only: find_next_initiation_angle
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl
  use mod_io,          only: write_single_primordia_csv, write_barrier_profile_csv
  implicit none (type, external)

  type(sim_params_t) :: params, p_sub
  type(sim_result_t) :: res, res_snap
  type(whorl_diag_t) :: diag
  character(len=256) :: cfg_path, out_prefix, errmsg, csv_path
  integer(i32)       :: n_args, ierr, k_target, k
  type(petal_nodes_t), allocatable :: nodes_snap(:)
  type(shell_state_t) :: st_k
  real(wp), allocatable :: r_snap(:), th_snap(:)
  real(wp) :: t_birth, age_k

  n_args = command_argument_count()
  if (n_args >= 1_i32) then
    call get_command_argument(1_i32, cfg_path)
  else
    cfg_path = 'configs/kitazawa_baseline.nml'
  end if
  if (n_args >= 2_i32) then
    call get_command_argument(2_i32, out_prefix)
  else
    out_prefix = 'data/single'
  end if

  call read_params_nml(trim(cfg_path), params, ierr, errmsg)
  if (ierr /= 0_i32) then
    write (error_unit, '(a,a)') 'ERROR: ', trim(errmsg)
    error stop 1
  end if

  call write_params_summary(params, output_unit)
  call run_simulation(params, res)
  call analyze_whorl(params, res, diag)

  write (output_unit, '(a)') '--- Single-Run Diagnostics ---'
  write (output_unit, '(a,i0,a,i0,a,a)') &
    '  Merosity M = ', diag%merosity, ' | Arrested ID = ', diag%arrested_id, &
    ' | Aestivation = ', trim(diag%aestivation_code)
  write (output_unit, '(a,f7.2,a,f7.2,a,f7.2,a)') &
    '  Divergence: dth12=', diag%dtheta_12_deg, ' deg, dth23=', diag%dtheta_23_deg, &
    ' deg, dth34=', diag%dtheta_34_deg, ' deg'
  write (output_unit, '(a,f7.4,a,f7.3,a,es11.3)') &
    '  Whorl spread = ', diag%whorl_radial_spread, ' | Interwhorl gap = ', diag%interwhorl_gap, &
    ' | E_contact_max = ', diag%e_contact_max
  write (output_unit, '(a,3(es11.3,1x))') &
    '  Barrier k=5 (B_tot, B_g, B_c): ', diag%b5_tot, diag%b5_g, diag%b5_c
  write (output_unit, '(a,3(es11.3,1x))') &
    '  Barrier k=6 (B_tot, B_g, B_c): ', diag%b6_tot, diag%b6_g, diag%b6_c
  write (output_unit, '(a,l1)') '  IEEE all_finite = ', diag%all_finite

  ! Export per-primordium final table
  csv_path = trim(out_prefix) // '_primordia.csv'
  call write_single_primordia_csv(trim(csv_path), res, ierr, errmsg)
  if (ierr /= 0_i32) then
    write (error_unit, '(a,a)') 'ERROR: ', trim(errmsg)
    error stop 2
  end if
  write (output_unit, '(a,a)') '  Wrote: ', trim(csv_path)

  ! Export exact birth radial barrier profiles U_tot(r) for k = 5 and k = 6
  do k_target = 5_i32, 6_i32
    if (k_target > params%phyllo%max_primordia) cycle
    p_sub = params
    p_sub%phyllo%max_primordia = k_target - 1_i32
    call run_simulation(p_sub, res_snap)

    allocate(r_snap(k_target), th_snap(k_target), nodes_snap(k_target))
    r_snap(1:k_target-1_i32)  = res_snap%r(1:k_target-1_i32)
    th_snap(1:k_target-1_i32) = res_snap%th(1:k_target-1_i32)

    t_birth = real(k_target - 1_i32, wp)
    do k = 1_i32, k_target - 1_i32
      age_k = max(0.0_wp, t_birth - real(k - 1_i32, wp))
      call evaluate_petal_state(params%shell, age_k, st_k)
      call build_local_petal_nodes(params%shell, st_k, nodes_snap(k))
    end do

    call evaluate_petal_state(params%shell, 0.0_wp, st_k)
    call build_local_petal_nodes(params%shell, st_k, nodes_snap(k_target))
    r_snap(k_target)  = params%phyllo%R0
    th_snap(k_target) = find_next_initiation_angle(r_snap, th_snap, nodes_snap, &
                                                   nodes_snap(k_target), k_target - 1_i32, params)

    if (k_target == 5_i32) then
      csv_path = trim(out_prefix) // '_barrier_k5.csv'
    else
      csv_path = trim(out_prefix) // '_barrier_k6.csv'
    end if

    call write_barrier_profile_csv(trim(csv_path), k_target, r_snap, th_snap, &
                                   nodes_snap, k_target, params, ierr, errmsg)
    if (ierr /= 0_i32) then
      write (error_unit, '(a,a)') 'ERROR: ', trim(errmsg)
      error stop 3
    end if
    write (output_unit, '(a,a)') '  Wrote: ', trim(csv_path)

    deallocate(r_snap, th_snap, nodes_snap)
  end do

end program run_single
