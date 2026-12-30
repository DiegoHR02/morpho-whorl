! ==============================================================================
! Program: run_mc_check
! Purpose: OpenMP-parallel Metropolis Monte Carlo stochastic robustness check
!          (20 independent replicates per benchmark point) validating that the
!          RK4 morphoelastic phase transitions (M=2 / M=4 / M=5 across beta_g*,
!          couple_ini=F/T, and meristem-size crowding) persist under Kitazawa &
!          Fujimoto (2015) finite-temperature Metropolis dynamics.
!
! Exports: data/mc_robustness_v2.csv
! ==============================================================================
program run_mc_check
  use omp_lib,         only: omp_get_wtime, omp_get_max_threads
  use mod_kinds,       only: wp, i32, i64, output_unit, error_unit
  use mod_params,      only: sim_params_t
  use mod_integrator,  only: sim_result_t, run_simulation
  use mod_diagnostics, only: whorl_diag_t, analyze_whorl
  implicit none (type, external)

  integer(i32), parameter :: N_CASES = 10_i32
  integer(i32), parameter :: N_REPS  = 20_i32

  type :: case_spec_t
    character(len=36) :: label
    real(wp)          :: R0, V_tau, alpha, beta_g_max, k_contact
    logical           :: couple_ini
  end type case_spec_t

  type(case_spec_t) :: cases(N_CASES)
  integer(i32) :: rk4_M(N_CASES), mc_M(N_REPS, N_CASES)
  real(wp)     :: rk4_b5(N_CASES), rk4_b5c(N_CASES), rk4_ec(N_CASES)
  real(wp)     :: mc_dth23(N_REPS, N_CASES), mc_ec(N_REPS, N_CASES)
  logical      :: mc_fin(N_REPS, N_CASES)
  integer(i32) :: ic, ir, idx, n_tot, u, ios, c2, c4, c5, c_oth, n_fin
  real(wp)     :: t0, t1, mean_dth, mean_ec
  character(len=256) :: errmsg

  ! 10 benchmark points spanning all key v2 phase transitions
  cases(1)  = case_spec_t('Ctrl_a2_r7.3 (kc=0)',                20.0_wp, 20.0_wp/7.30_wp, 2.0_wp, 0.20_wp,   0.0_wp, .false.)
  cases(2)  = case_spec_t('Vel_Bud_a2_r7.3 (kc=50,bg=0.2)',     20.0_wp, 20.0_wp/7.30_wp, 2.0_wp, 0.20_wp,  50.0_wp, .false.)
  cases(3)  = case_spec_t('Vel_Open_a2_r7.3 (kc=50,bg=2.5)',    20.0_wp, 20.0_wp/7.30_wp, 2.0_wp, 2.50_wp,  50.0_wp, .false.)
  cases(4)  = case_spec_t('FvK_Bud_a2_r7.3 (kc=200,bg=0.2)',    20.0_wp, 20.0_wp/7.30_wp, 2.0_wp, 0.20_wp, 200.0_wp, .false.)
  cases(5)  = case_spec_t('FvK_Mid_a2_r7.3 (kc=200,bg=0.9)',    20.0_wp, 20.0_wp/7.30_wp, 2.0_wp, 0.90_wp, 200.0_wp, .false.)
  cases(6)  = case_spec_t('FvK_Open_a2_r7.3 (kc=200,bg=2.5)',   20.0_wp, 20.0_wp/7.30_wp, 2.0_wp, 2.50_wp, 200.0_wp, .false.)
  cases(7)  = case_spec_t('CplIni_Bud_a2_r7.3 (kc=200,bg=0.2)', 20.0_wp, 20.0_wp/7.30_wp, 2.0_wp, 0.20_wp, 200.0_wp, .true.)
  cases(8)  = case_spec_t('CplIni_Open_a2_r7.3 (kc=200,bg=2.5)',20.0_wp, 20.0_wp/7.30_wp, 2.0_wp, 2.50_wp, 200.0_wp, .true.)
  cases(9)  = case_spec_t('Merist_Bud_R16.5 (kc=200,bg=0.2)',   16.5_wp, 6.0_wp,          2.0_wp, 0.20_wp, 200.0_wp, .false.)
  cases(10) = case_spec_t('Merist_Open_R16.5 (kc=200,bg=2.5)',  16.5_wp, 6.0_wp,          2.0_wp, 2.50_wp, 200.0_wp, .false.)

  t0 = omp_get_wtime()

  ! 1. Reference RK4 evaluations
  do ic = 1_i32, N_CASES
    block
      type(sim_params_t) :: p
      type(sim_result_t) :: res
      type(whorl_diag_t) :: diag
      call fill_case_params(cases(ic), .false., p)
      call run_simulation(p, res)
      call analyze_whorl(p, res, diag)
      rk4_M(ic)   = diag%merosity
      rk4_b5(ic)  = diag%b5_tot
      rk4_b5c(ic) = diag%b5_c
      rk4_ec(ic)  = diag%e_contact_max
    end block
  end do

  ! 2. Parallel Metropolis MC ensemble (N_CASES x N_REPS)
  n_tot = N_CASES * N_REPS
  !$omp parallel do default(none) shared(cases, mc_M, mc_dth23, mc_ec, mc_fin, n_tot) &
  !$omp   private(idx, ic, ir) schedule(dynamic, 1)
  do idx = 1_i32, n_tot
    block
      type(sim_params_t) :: p
      type(sim_result_t) :: res
      type(whorl_diag_t) :: diag
      integer(i64) :: seed_val

      ic = (idx - 1_i32) / N_REPS + 1_i32
      ir = mod(idx - 1_i32, N_REPS) + 1_i32
      call fill_case_params(cases(ic), .true., p)
      seed_val = 20260315_i64 + int(ic, i64) * 10007_i64 + int(ir, i64) * 97_i64
      call run_simulation(p, res, seed_override=seed_val)
      call analyze_whorl(p, res, diag)
      mc_M(ir, ic)     = diag%merosity
      mc_dth23(ir, ic) = diag%dtheta_23_deg
      mc_ec(ir, ic)    = diag%e_contact_max
      mc_fin(ir, ic)   = diag%all_finite
    end block
  end do
  !$omp end parallel do

  t1 = omp_get_wtime()

  write (output_unit, '(a)') repeat('=', 108)
  write (output_unit, '(a,i0,a,i0,a,f7.2,a,i0,a)') &
    '  METROPOLIS MC ROBUSTNESS CHECK: ', N_CASES, ' cases x ', N_REPS, ' reps in ', &
    t1 - t0, ' s (', omp_get_max_threads(), ' threads)'
  write (output_unit, '(a)') repeat('-', 108)
  write (output_unit, '(a36,1x,a4,1x,a18,1x,a9,1x,a9,1x,a8,1x,a5)') &
    'Case', 'RK4', 'MC (M2/M4/M5/oth)', 'B5_tot', 'B5_c', 'MC_Ec', 'Fin'
  write (output_unit, '(a)') repeat('-', 108)

  open (newunit=u, file='data/mc_robustness_v2.csv', status='replace', action='write', &
        iostat=ios, iomsg=errmsg)
  if (ios /= 0_i32) then
    write (error_unit, '(a,a)') 'ERROR opening CSV: ', trim(errmsg)
    error stop 1
  end if
  write (u, '(a)') 'case_id,label,R0,V_tau,alpha,beta_g_max,k_contact,couple_ini,' // &
                   'rk4_M,mc_M2,mc_M4,mc_M5,mc_other,n_reps,n_finite,' // &
                   'rk4_B5_tot,rk4_B5_c,rk4_Ec_max,mc_mean_Ec_max,mc_mean_dtheta23_deg'

  do ic = 1_i32, N_CASES
    c2       = count(mc_M(:, ic) == 2_i32)
    c4       = count(mc_M(:, ic) == 4_i32)
    c5       = count(mc_M(:, ic) == 5_i32)
    c_oth    = N_REPS - (c2 + c4 + c5)
    n_fin    = count(mc_fin(:, ic))
    mean_dth = sum(mc_dth23(:, ic)) / real(N_REPS, wp)
    mean_ec  = sum(mc_ec(:, ic))    / real(N_REPS, wp)

    write (output_unit, '(a36,1x,i4,1x,i3,a,i2,a,i2,a,i2,7x,es9.2,1x,es9.2,1x,es8.2,1x,i2,a,i2)') &
      cases(ic)%label, rk4_M(ic), c2, '/', c4, '/', c5, '/', c_oth, &
      rk4_b5(ic), rk4_b5c(ic), mean_ec, n_fin, '/', N_REPS

    write (u, '(i0,a,a,a,5(f10.4,a),l1,a,6(i0,a),i0,a,4(es14.6,a),es14.6)') &
      ic, ',', trim(cases(ic)%label), ',', cases(ic)%R0, ',', cases(ic)%V_tau, ',', &
      cases(ic)%alpha, ',', cases(ic)%beta_g_max, ',', cases(ic)%k_contact, ',', &
      cases(ic)%couple_ini, ',', rk4_M(ic), ',', c2, ',', c4, ',', c5, ',', c_oth, ',', &
      N_REPS, ',', n_fin, ',', rk4_b5(ic), ',', rk4_b5c(ic), ',', rk4_ec(ic), ',', &
      mean_ec, ',', mean_dth
  end do

  close (u)
  write (output_unit, '(a)') repeat('=', 108)
  write (output_unit, '(a)') 'Wrote: data/mc_robustness_v2.csv'

contains

  pure subroutine fill_case_params(spec, use_mc, p)
    type(case_spec_t),  intent(in)  :: spec
    logical,            intent(in)  :: use_mc
    type(sim_params_t), intent(out) :: p

    p%phyllo%R0            = spec%R0
    p%phyllo%V_tau         = spec%V_tau
    p%phyllo%lambda_ini    = 10.0_wp
    p%phyllo%lambda_g      = 10.0_wp
    p%phyllo%alpha         = spec%alpha
    p%phyllo%max_primordia = 12_i32
    p%phyllo%angle_samples = 720_i32
    p%phyllo%sym_break_eps = 1.0e-10_wp

    p%shell%a0           = 60.0_wp
    p%shell%b0           = 20.0_wp
    p%shell%t0           = 2.0_wp
    p%shell%nu           = 0.3_wp
    p%shell%kappa_x0_bar = 0.80_wp
    p%shell%kappa_y0_bar = 1.00_wp
    p%shell%psi0         = 0.20_wp
    p%shell%r_core       = 8.0_wp
    p%shell%tau_g        = 1.5_wp
    p%shell%phi0         = 0.30_wp
    p%shell%beta_g_max   = spec%beta_g_max
    p%shell%n_axial      = 4_i32

    p%contact%k_contact  = spec%k_contact
    p%contact%gamma_exp  = 3.0_wp
    p%contact%couple_ini = spec%couple_ini

    if (use_mc) then
      p%integ%mode             = 'mc'
      p%integ%beta_mc          = 1.0e4_wp
      p%integ%sigma_r          = 0.05_wp
      p%integ%sigma_theta      = 0.05_wp
      p%integ%deterministic_mc = .false.
    else
      p%integ%mode             = 'rk4'
      p%integ%steps_per_plasto = 80_i32
      p%integ%mu_r             = 1.0_wp
      p%integ%mu_theta         = 1.0_wp
    end if
  end subroutine fill_case_params

end program run_mc_check
