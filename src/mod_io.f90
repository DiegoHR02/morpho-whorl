! ==============================================================================
! Module: mod_io
! Purpose: Clean, human-readable CSV & numerical summary export for single runs
!          and massive OpenMP parameter sweeps (plus optional raw binary stream).
!
! Conventions:
!   - Fortran 2023 free-form, implicit none (type, external), real64.
!   - Safe I/O via newunit=, iostat=, iomsg= (zero hardcoded unit numbers).
! ==============================================================================
module mod_io
  use mod_kinds,       only: wp, i32, i64, output_unit, error_unit, rad2deg
  use mod_liang_shell, only: petal_nodes_t
  use mod_params,      only: sim_params_t
  use mod_potentials,  only: eval_total_potential_and_grad
  use mod_integrator,  only: sim_result_t
  use mod_diagnostics, only: whorl_diag_t
  implicit none (type, external)
  private

  public :: sweep_record_t
  public :: write_single_primordia_csv
  public :: write_barrier_profile_csv
  public :: write_sweep_csv
  public :: write_sweep_summary_csv
  public :: print_sweep_summary_table

  ! Flat record per grid point in a parametric sweep (OpenMP thread-safe output)
  type :: sweep_record_t
    real(wp)          :: r0_over_vtau        = 0.0_wp
    real(wp)          :: r0                  = 0.0_wp
    real(wp)          :: v_tau               = 0.0_wp
    real(wp)          :: alpha               = 0.0_wp
    real(wp)          :: beta_g_max          = 0.0_wp
    real(wp)          :: tau_g               = 0.0_wp
    real(wp)          :: phi0                = 0.0_wp
    real(wp)          :: b0                  = 0.0_wp
    real(wp)          :: k_contact           = 0.0_wp
    integer(i32)      :: slice_id            = 0_i32
    integer(i32)      :: merosity            = 0_i32
    integer(i32)      :: arrested_id         = 0_i32
    real(wp)          :: dtheta_12_deg       = 0.0_wp
    real(wp)          :: dtheta_23_deg       = 0.0_wp
    real(wp)          :: dtheta_34_deg       = 0.0_wp
    real(wp)          :: whorl_radial_spread = 0.0_wp
    real(wp)          :: interwhorl_gap      = 0.0_wp
    real(wp)          :: b5_tot              = 0.0_wp
    real(wp)          :: b5_g                = 0.0_wp
    real(wp)          :: b5_c                = 0.0_wp
    real(wp)          :: b6_tot              = 0.0_wp
    real(wp)          :: b6_g                = 0.0_wp
    real(wp)          :: b6_c                = 0.0_wp
    real(wp)          :: du_bar_5            = 0.0_wp
    real(wp)          :: du_bar_6            = 0.0_wp
    real(wp)          :: e_contact_max       = 0.0_wp
    real(wp)          :: e_contact_final     = 0.0_wp
    real(wp)          :: kx_bar_1            = 0.0_wp
    real(wp)          :: ky_bar_1            = 0.0_wp
    integer(i32)      :: is_quincuncial      = 0_i32
    integer(i32)      :: is_contort          = 0_i32
    character(len=16) :: aestivation_code    = 'NONE'
    logical           :: all_finite          = .true.
  end type sweep_record_t

contains

  ! ----------------------------------------------------------------------------
  ! Write per-primordium diagnostics table from a single simulation to CSV.
  ! ----------------------------------------------------------------------------
  subroutine write_single_primordia_csv(filepath, res, ierr, errmsg)
    character(len=*),   intent(in)  :: filepath
    type(sim_result_t), intent(in)  :: res
    integer(i32),       intent(out) :: ierr
    character(len=*),   intent(out) :: errmsg

    integer(i32) :: u, ios, k
    character(len=256) :: msg

    ierr   = 0_i32
    errmsg = ''

    open (newunit=u, file=trim(filepath), status='replace', action='write', &
          iostat=ios, iomsg=msg)
    if (ios /= 0_i32) then
      ierr   = ios
      errmsg = 'Cannot open CSV for writing: ' // trim(msg)
      return
    end if

    write (u, '(a)') &
      'id,r_final,theta_deg,theta_birth_deg,init_dr,B_tot,B_g,B_c,dU_bar,r_bar_max,kappa_x_bar,kappa_y_bar'

    do k = 1_i32, res%n_prim
      write (u, '(i0,11(",",es15.7))') &
        k, res%r(k), res%th(k) * rad2deg, res%th_birth(k) * rad2deg, res%init_dr(k), &
        res%b_tot(k), res%b_g(k), res%b_c(k), res%du_bar(k), res%r_bar_max(k),       &
        res%kappa_x_bar(k), res%kappa_y_bar(k)
    end do

    close (u)
  end subroutine write_single_primordia_csv

  ! ----------------------------------------------------------------------------
  ! Scan and export radial potential & barrier profile U_tot(r) = U_g(r) + U_c(r)
  ! along r in [R0, R0 + 4*lambda_g] at fixed angle th(k_target) for a snapshot.
  ! ----------------------------------------------------------------------------
  subroutine write_barrier_profile_csv(filepath, k_target, r_snap, th_snap, &
                                       nodes_snap, n_curr, params, ierr, errmsg)
    character(len=*),    intent(in)  :: filepath
    integer(i32),        intent(in)  :: k_target, n_curr
    real(wp),            intent(in)  :: r_snap(:), th_snap(:)
    type(petal_nodes_t), intent(in)  :: nodes_snap(:)
    type(sim_params_t),  intent(in)  :: params
    integer(i32),        intent(out) :: ierr
    character(len=*),    intent(out) :: errmsg

    integer(i32), parameter :: N_PTS = 201_i32
    integer(i32) :: u, ios, m
    character(len=256) :: msg
    real(wp) :: r_probe(n_curr)
    real(wp) :: r_min, r_max, r_val, u_tot, u_g, u_c, gr_tot, gt_tot
    real(wp) :: u_tot0, u_g0, u_c0, gr_g, gt_g, gr_c, gt_c
    type(sim_params_t) :: p_zero

    ierr   = 0_i32
    errmsg = ''

    open (newunit=u, file=trim(filepath), status='replace', action='write', &
          iostat=ios, iomsg=msg)
    if (ios /= 0_i32) then
      ierr   = ios
      errmsg = 'Cannot open barrier profile CSV: ' // trim(msg)
      return
    end if

    write (u, '(a)') 'r,r_minus_R0,U_tot,U_g,U_c,dU_dr_tot,dU_dr_g,dU_dr_c'

    r_probe(1:n_curr) = r_snap(1:n_curr)
    p_zero            = params
    p_zero%contact%k_contact = 0.0_wp

    r_min = params%phyllo%R0
    r_max = params%phyllo%R0 + 4.0_wp * params%phyllo%lambda_g

    do m = 0_i32, N_PTS - 1_i32
      r_val             = r_min + (r_max - r_min) * real(m, wp) / real(N_PTS - 1_i32, wp)
      r_probe(k_target) = r_val

      call eval_total_potential_and_grad(k_target, r_probe, th_snap, nodes_snap, n_curr, &
                                         params, u_tot, u_g, u_c, gr_tot, gt_tot)
      call eval_total_potential_and_grad(k_target, r_probe, th_snap, nodes_snap, n_curr, &
                                         p_zero, u_tot0, u_g0, u_c0, gr_g, gt_g)
      gr_c = gr_tot - gr_g
      gt_c = gt_tot - gt_g

      write (u, '(es15.7,7(",",es15.7))') &
        r_val, r_val - r_min, u_tot, u_g, u_c, gr_tot, gr_g, gr_c
    end do

    close (u)
  end subroutine write_barrier_profile_csv

  ! ----------------------------------------------------------------------------
  ! Write full parametric sweep dataset to a clean CSV file.
  ! ----------------------------------------------------------------------------
  subroutine write_sweep_csv(filepath, records, ierr, errmsg)
    character(len=*),     intent(in)  :: filepath
    type(sweep_record_t), intent(in)  :: records(:)
    integer(i32),         intent(out) :: ierr
    character(len=*),     intent(out) :: errmsg

    integer(i32) :: u, ios, idx, n_rec
    character(len=256) :: msg

    ierr   = 0_i32
    errmsg = ''
    n_rec  = size(records)

    open (newunit=u, file=trim(filepath), status='replace', action='write', &
          iostat=ios, iomsg=msg)
    if (ios /= 0_i32) then
      ierr   = ios
      errmsg = 'Cannot open sweep CSV: ' // trim(msg)
      return
    end if

    write (u, '(a)') &
      'slice_id,R0_over_Vtau,R0,V_tau,alpha,beta_g_max,tau_g,phi0,b0,k_contact,' // &
      'merosity,arrested_id,dtheta_12_deg,dtheta_23_deg,dtheta_34_deg,' //          &
      'whorl_radial_spread,interwhorl_gap,' //                                      &
      'B5_tot,B5_g,B5_c,B6_tot,B6_g,B6_c,dU_bar_5,dU_bar_6,' //                     &
      'E_contact_max,E_contact_final,kappa_x_bar_1,kappa_y_bar_1,' //               &
      'is_quincuncial,is_contort,aestivation,all_finite'

    do idx = 1_i32, n_rec
      associate (rc => records(idx))
        write (u, '(i0,9(",",es14.6),2(",",i0),17(",",es14.6),2(",",i0),",",a,",",i0)') &
          rc%slice_id, rc%r0_over_vtau, rc%r0, rc%v_tau, rc%alpha,                      &
          rc%beta_g_max, rc%tau_g, rc%phi0, rc%b0, rc%k_contact,                        &
          rc%merosity, rc%arrested_id,                                                  &
          rc%dtheta_12_deg, rc%dtheta_23_deg, rc%dtheta_34_deg,                         &
          rc%whorl_radial_spread, rc%interwhorl_gap,                                    &
          rc%b5_tot, rc%b5_g, rc%b5_c, rc%b6_tot, rc%b6_g, rc%b6_c,                     &
          rc%du_bar_5, rc%du_bar_6,                                                     &
          rc%e_contact_max, rc%e_contact_final, rc%kx_bar_1, rc%ky_bar_1,               &
          rc%is_quincuncial, rc%is_contort, trim(rc%aestivation_code),                  &
          merge(1_i32, 0_i32, rc%all_finite)
      end associate
    end do

    close (u)
  end subroutine write_sweep_csv

  ! ----------------------------------------------------------------------------
  ! Aggregate phase-area fractions A_M (%) and barrier statistics per slice_id,
  ! writing both a CSV table and a readable console summary.
  ! ----------------------------------------------------------------------------
  subroutine write_sweep_summary_csv(filepath, records, n_slices, ierr, errmsg)
    character(len=*),     intent(in)  :: filepath
    type(sweep_record_t), intent(in)  :: records(:)
    integer(i32),         intent(in)  :: n_slices
    integer(i32),         intent(out) :: ierr
    character(len=*),     intent(out) :: errmsg

    integer(i32) :: u, ios, s, idx, n_tot, n_fin, m
    integer(i32) :: cnt(0:9), n_quinc, n_cont
    real(wp) :: kc_s, bg_s, alpha_s, inv_n
    real(wp) :: sum_ec, max_ec, sum_b5c, sum_b6c, max_abs_b5c, max_abs_b6c
    real(wp) :: sum_dth23, sum_spread
    character(len=256) :: msg

    ierr   = 0_i32
    errmsg = ''

    open (newunit=u, file=trim(filepath), status='replace', action='write', &
          iostat=ios, iomsg=msg)
    if (ios /= 0_i32) then
      ierr   = ios
      errmsg = 'Cannot open summary CSV: ' // trim(msg)
      return
    end if

    write (u, '(a)') &
      'slice_id,k_contact,beta_g_max,alpha_rep,n_pts,n_finite,' //            &
      'pct_M0,pct_M2,pct_M3,pct_M4,pct_M5,pct_M6,pct_M7,pct_M8,pct_M9plus,' // &
      'pct_quinc_of_M5,pct_contort_of_whorled,mean_dtheta23_deg,' //          &
      'mean_whorl_spread,mean_Ec_max,max_Ec_max,mean_B5c,max_abs_B5c,mean_B6c,max_abs_B6c'

    do s = 1_i32, n_slices
      cnt         = 0_i32
      n_tot       = 0_i32
      n_fin       = 0_i32
      n_quinc     = 0_i32
      n_cont      = 0_i32
      kc_s        = 0.0_wp
      bg_s        = 0.0_wp
      alpha_s     = 0.0_wp
      sum_ec      = 0.0_wp
      max_ec      = 0.0_wp
      sum_b5c     = 0.0_wp
      sum_b6c     = 0.0_wp
      max_abs_b5c = 0.0_wp
      max_abs_b6c = 0.0_wp
      sum_dth23   = 0.0_wp
      sum_spread  = 0.0_wp

      do idx = 1_i32, size(records)
        if (records(idx)%slice_id /= s) cycle
        n_tot = n_tot + 1_i32
        if (n_tot == 1_i32) then
          kc_s    = records(idx)%k_contact
          bg_s    = records(idx)%beta_g_max
          alpha_s = records(idx)%alpha
        end if
        if (records(idx)%all_finite) n_fin = n_fin + 1_i32

        m = records(idx)%merosity
        if (m <= 0_i32) then
          cnt(0) = cnt(0) + 1_i32
        else if (m >= 9_i32) then
          cnt(9) = cnt(9) + 1_i32
        else
          cnt(m) = cnt(m) + 1_i32
        end if

        if (records(idx)%is_quincuncial == 1_i32) n_quinc = n_quinc + 1_i32
        if (records(idx)%is_contort == 1_i32)     n_cont  = n_cont  + 1_i32

        sum_ec      = sum_ec      + records(idx)%e_contact_max
        max_ec      = max(max_ec,   records(idx)%e_contact_max)
        sum_b5c     = sum_b5c     + records(idx)%b5_c
        sum_b6c     = sum_b6c     + records(idx)%b6_c
        max_abs_b5c = max(max_abs_b5c, abs(records(idx)%b5_c))
        max_abs_b6c = max(max_abs_b6c, abs(records(idx)%b6_c))
        sum_dth23   = sum_dth23   + records(idx)%dtheta_23_deg
        sum_spread  = sum_spread  + records(idx)%whorl_radial_spread
      end do

      if (n_tot == 0_i32) cycle
      inv_n = 100.0_wp / real(n_tot, wp)

      write (u, '(i0,3(",",f10.4),2(",",i0),11(",",f8.3),8(",",es13.5))') &
        s, kc_s, bg_s, alpha_s, n_tot, n_fin,                              &
        real(cnt(0), wp) * inv_n, real(cnt(2), wp) * inv_n,                &
        real(cnt(3), wp) * inv_n, real(cnt(4), wp) * inv_n,                &
        real(cnt(5), wp) * inv_n, real(cnt(6), wp) * inv_n,                &
        real(cnt(7), wp) * inv_n, real(cnt(8), wp) * inv_n,                &
        real(cnt(9), wp) * inv_n,                                          &
        100.0_wp * real(n_quinc, wp) / real(max(1_i32, cnt(5)), wp),       &
        100.0_wp * real(n_cont,  wp) / real(max(1_i32, n_tot - cnt(0)), wp), &
        sum_dth23 / real(n_tot, wp), sum_spread / real(n_tot, wp),          &
        sum_ec / real(n_tot, wp), max_ec,                                  &
        sum_b5c / real(n_tot, wp), max_abs_b5c,                            &
        sum_b6c / real(n_tot, wp), max_abs_b6c
    end do

    close (u)
  end subroutine write_sweep_summary_csv

  ! ----------------------------------------------------------------------------
  ! Print concise slice-by-slice summary table to stdout for immediate inspection.
  ! ----------------------------------------------------------------------------
  subroutine print_sweep_summary_table(title, records, n_slices, elapsed_s, n_threads)
    character(len=*),     intent(in) :: title
    type(sweep_record_t), intent(in) :: records(:)
    integer(i32),         intent(in) :: n_slices, n_threads
    real(wp),             intent(in) :: elapsed_s

    integer(i32) :: s, idx, n_tot, n_fin, m, cnt(0:9)
    real(wp) :: kc_s, bg_s, alpha_s, inv_n, max_ec, max_b5c, max_b6c

    write (output_unit, '(a)') '=========================================================================================================='
    write (output_unit, '(a,a)') '  SWEEP SUMMARY: ', trim(title)
    write (output_unit, '(a,i0,a,i0,a,f8.3,a)') &
      '  Total points = ', size(records), ' | OpenMP threads = ', n_threads, &
      ' | Wall time = ', elapsed_s, ' s'
    write (output_unit, '(a)') '----------------------------------------------------------------------------------------------------------'
    write (output_unit, '(a)') &
      'Sl |   k_c  | beta_g |  M0% |  M3% |  M4% |  M5% |  M6% | M7+% |  max(Ec)  | max|B5c|  | max|B6c|  | Fin'
    write (output_unit, '(a)') '----------------------------------------------------------------------------------------------------------'

    do s = 1_i32, n_slices
      cnt     = 0_i32
      n_tot   = 0_i32
      n_fin   = 0_i32
      kc_s    = 0.0_wp
      bg_s    = 0.0_wp
      alpha_s = 0.0_wp
      max_ec  = 0.0_wp
      max_b5c = 0.0_wp
      max_b6c = 0.0_wp

      do idx = 1_i32, size(records)
        if (records(idx)%slice_id /= s) cycle
        n_tot = n_tot + 1_i32
        if (n_tot == 1_i32) then
          kc_s    = records(idx)%k_contact
          bg_s    = records(idx)%beta_g_max
          alpha_s = records(idx)%alpha
        end if
        if (records(idx)%all_finite) n_fin = n_fin + 1_i32

        m = records(idx)%merosity
        if (m <= 0_i32) then
          cnt(0) = cnt(0) + 1_i32
        else if (m >= 7_i32) then
          cnt(7) = cnt(7) + 1_i32
        else
          cnt(m) = cnt(m) + 1_i32
        end if

        max_ec  = max(max_ec,  records(idx)%e_contact_max)
        max_b5c = max(max_b5c, abs(records(idx)%b5_c))
        max_b6c = max(max_b6c, abs(records(idx)%b6_c))
      end do

      if (n_tot == 0_i32) cycle
      inv_n = 100.0_wp / real(n_tot, wp)

      write (output_unit, '(i2," |",f7.1," |",f7.2," |",6(f5.1," |"),3(es10.2," |"),i4,"/",i0)') &
        s, kc_s, bg_s,                                                  &
        real(cnt(0), wp) * inv_n, real(cnt(3), wp) * inv_n,             &
        real(cnt(4), wp) * inv_n, real(cnt(5), wp) * inv_n,             &
        real(cnt(6), wp) * inv_n, real(cnt(7), wp) * inv_n,             &
        max_ec, max_b5c, max_b6c, n_fin, n_tot
    end do
    write (output_unit, '(a)') '=========================================================================================================='
  end subroutine print_sweep_summary_table

end module mod_io
