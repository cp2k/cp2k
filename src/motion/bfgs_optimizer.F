!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines for Geometry optimization using BFGS algorithm
!> \par History
!>      Module modified by Pierre-André Cazade [pcazade] 01.2020 - University of Limerick.
!>      Modifications enable Space Group Symmetry.
! **************************************************************************************************
MODULE bfgs_optimizer

   USE atomic_kind_list_types,          ONLY: atomic_kind_list_type
   USE atomic_kind_types,               ONLY: get_atomic_kind,&
                                              get_atomic_kind_set
   USE bibliography,                    ONLY: Lindh1995,&
                                              cite_reference
   USE cell_manifold_utils,             ONLY: cell_manifold_chart_pullback_grad,&
                                              cell_manifold_pack_hmat,&
                                              cell_manifold_status_label,&
                                              info_ok,&
                                              n_slot
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE constraint_fxd,                  ONLY: fix_atom_control
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_external_control,             ONLY: external_control
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_matvec,&
                                              cp_fm_transpose
   USE cp_fm_diag,                      ONLY: choose_eigv_solver
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_read_unformatted,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_type,&
                                              cp_fm_write_unformatted
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type,&
                                              cp_to_string
   USE cp_output_handling,              ONLY: cp_iterate,&
                                              cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE cp_subsys_types,                 ONLY: cp_subsys_get,&
                                              cp_subsys_type
   USE force_env_types,                 ONLY: force_env_get,&
                                              force_env_get_nparticle,&
                                              force_env_type
   USE global_types,                    ONLY: global_environment_type
   USE gopt_f_methods,                  ONLY: &
        cp_eval_at, gopt_f_ii, gopt_f_io, gopt_f_io_finalize, gopt_f_io_init, &
        gopt_f_project_coord, gopt_f_project_vector, gopt_f_restore_cell_manifold, &
        gopt_f_set_h_ref, print_geo_opt_header, print_geo_opt_nc
   USE gopt_f_types,                    ONLY: gopt_f_type
   USE gopt_param_types,                ONLY: gopt_param_type
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: bfgs_direct,&
                                              bfgs_inverse,&
                                              default_cell_method_id,&
                                              default_ts_method_id
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get,&
                                              section_vals_val_set
   USE iso_fortran_env,                 ONLY: iostat_end
   USE kinds,                           ONLY: default_path_length,&
                                              dp
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE mathlib,                         ONLY: det_3x3,&
                                              inv_3x3,&
                                              vector_product
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_list_types,             ONLY: particle_list_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'bfgs_optimizer'
   ! Parameters of the Lindh 1995 model Hessian (atom rows H/C/O-N, pair
   ! columns). Screening constants for construct_initial_hess.
   REAL(KIND=dp), PARAMETER, PRIVATE :: lindh_alpha(3, 3) = &
                                        RESHAPE([1.0_dp, 0.3949_dp, 0.3949_dp, &
                                                 0.3949_dp, 0.2800_dp, 0.2800_dp, &
                                                 0.3949_dp, 0.2800_dp, 0.2800_dp], [3, 3])
   REAL(KIND=dp), PARAMETER, PRIVATE :: lindh_r0(3, 3) = &
                                        RESHAPE([1.35_dp, 2.10_dp, 2.53_dp, &
                                                 2.10_dp, 2.87_dp, 3.40_dp, &
                                                 2.53_dp, 3.40_dp, 3.40_dp], [3, 3])
   REAL(KIND=dp), PARAMETER, PRIVATE :: lindh_cutoff = 6.0_dp
   REAL(KIND=dp), PARAMETER, PRIVATE :: lindh_stretch_factor = 0.45_dp
   REAL(KIND=dp), PARAMETER, PRIVATE :: lindh_angle_factor = 0.15_dp
   REAL(KIND=dp), PARAMETER, PRIVATE :: lindh_denom_floor = 0.01_dp
   LOGICAL, PARAMETER                   :: debug_this_module = .TRUE.

   ! Both matrix representations share one restart format and the existing file name.
   CHARACTER(LEN=16), PARAMETER         :: bfgs_restart_magic = "CP2K BFGS STATE "
   INTEGER, PARAMETER                   :: bfgs_restart_version = 1
   REAL(KIND=dp), PARAMETER             :: min_hessian_eigenvalue = 1.0e-4_dp

   PUBLIC :: bfgs_read_restart_header, geoopt_bfgs

CONTAINS

! **************************************************************************************************
!> \brief Main driver for BFGS geometry optimizations
!> \param force_env ...
!> \param gopt_param ...
!> \param globenv ...
!> \param geo_section ...
!> \param gopt_env ...
!> \param x0 ...
!> \par History
!>      01.2020 modified to perform Space Group Symmetry [pcazade]
! **************************************************************************************************
   RECURSIVE SUBROUTINE geoopt_bfgs(force_env, gopt_param, globenv, geo_section, gopt_env, x0)

      TYPE(force_env_type), POINTER                      :: force_env
      TYPE(gopt_param_type), POINTER                     :: gopt_param
      TYPE(global_environment_type), POINTER             :: globenv
      TYPE(section_vals_type), POINTER                   :: geo_section
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(:), POINTER               :: x0

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'geoopt_bfgs'
      REAL(KIND=dp), PARAMETER                           :: one = 1.0_dp, zero = 0.0_dp

      CHARACTER(LEN=5)                                   :: wildcard
      INTEGER                                            :: handle, info, iter_nr, its, &
                                                            matrix_method, maxiter, ndf, &
                                                            output_unit
      LOGICAL                                            :: conv, hesrest, hess_reset, inverse, &
                                                            method_explicit, shell_present, &
                                                            should_stop, step_on_ray, use_mod_hes, &
                                                            use_rfo
      REAL(KIND=dp)                                      :: ediff, emin, eold, etot, pred, rad, rat, &
                                                            step, t_diff, t_now, t_old
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: b_dx, dg, dr, dx, eigval, gold, s_raw, &
                                                            work, xold
      REAL(KIND=dp), DIMENSION(:), POINTER               :: g
      TYPE(atomic_kind_list_type), POINTER               :: atomic_kinds
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_hes
      TYPE(cp_fm_type)                                   :: eigvec_mat, hess_mat, hess_tmp
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: print_key, root_section

      NULLIFY (logger, g, blacs_env)
      logger => cp_get_default_logger()
      para_env => force_env%para_env
      root_section => force_env%root_section
      t_old = m_walltime()

      CALL timeset(routineN, handle)
      CALL section_vals_val_get(geo_section, "BFGS%TRUST_RADIUS", r_val=rad)
      print_key => section_vals_get_subs_vals(geo_section, "BFGS%RESTART")
      CALL section_vals_val_get(geo_section, "BFGS%METHOD", i_val=matrix_method, explicit=method_explicit)
      CALL section_vals_val_get(geo_section, "BFGS%USE_RAT_FUN_OPT", l_val=use_rfo)
      IF (use_rfo .AND. .NOT. method_explicit) matrix_method = bfgs_direct
      inverse = matrix_method == bfgs_inverse
      maxiter = gopt_param%max_iter
      conv = .FALSE.
      step_on_ray = .FALSE.
      rat = 0.0_dp
      wildcard = " BFGS"

      ! Stop if not yet implemented
      SELECT CASE (gopt_env%type_id)
      CASE (default_ts_method_id)
         CPABORT("BFGS method not yet working with DIMER")
      END SELECT

      CALL section_vals_val_get(geo_section, "BFGS%USE_MODEL_HESSIAN", l_val=use_mod_hes)
      CALL section_vals_val_get(geo_section, "BFGS%RESTART_HESSIAN", l_val=hesrest)
      IF (inverse .AND. use_rfo) THEN
         CALL cp_abort(__LOCATION__, &
                       "BFGS METHOD INVERSE does not support USE_RAT_FUN_OPT")
      END IF
      IF (inverse) THEN
         IF (.NOT. ieee_is_finite(rad) .OR. rad <= 0.0_dp) THEN
            CALL cp_abort(__LOCATION__, &
                          "BFGS TRUST_RADIUS must be finite and positive")
         END IF
      END IF
      output_unit = cp_print_key_unit_nr(logger, geo_section, "PRINT%PROGRAM_RUN_INFO", &
                                         extension=".geoLog")
      IF (output_unit > 0) THEN
         IF (inverse) THEN
            WRITE (UNIT=output_unit, FMT="(/,T2,A)") "BFGS| Matrix update method: INVERSE"
         ELSE
            WRITE (UNIT=output_unit, FMT="(/,T2,A)") "BFGS| Matrix update method: DIRECT"
         END IF
         IF (use_rfo) THEN
            WRITE (UNIT=output_unit, FMT="(/,T2,A,T78,A3)") &
               "BFGS| Use rational function optimization for step estimation: ", "YES"
         ELSE
            WRITE (UNIT=output_unit, FMT="(/,T2,A,T78,A3)") &
               "BFGS| Use rational function optimization for step estimation: ", " NO"
         END IF
         IF (use_mod_hes) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T78,A3)") &
               "BFGS| Use model Hessian for initial guess: ", "YES"
         ELSE
            WRITE (UNIT=output_unit, FMT="(T2,A,T78,A3)") &
               "BFGS| Use model Hessian for initial guess: ", " NO"
         END IF
         IF (hesrest) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T78,A3)") &
               "BFGS| Restart Hessian: ", "YES"
         ELSE
            WRITE (UNIT=output_unit, FMT="(T2,A,T78,A3)") &
               "BFGS| Restart Hessian: ", " NO"
         END IF
         WRITE (UNIT=output_unit, FMT="(T2,A,T61,F20.3)") &
            "BFGS| Trust radius: ", rad
      END IF

      ndf = SIZE(x0)
      IF (ndf > 3000 .AND. .NOT. inverse) THEN
         CALL cp_warn(__LOCATION__, &
                      "The dimension of the Hessian matrix ("// &
                      TRIM(ADJUSTL(cp_to_string(ndf)))//") is greater than 3000. "// &
                      "The diagonalisation of the full Hessian  matrix needed for BFGS "// &
                      "is computationally expensive. You should consider to use the linear "// &
                      "scaling variant L-BFGS instead.")
      END IF

      ! Initialize hessian (hes = unitary matrix or model hessian )
      CALL cp_blacs_env_create(blacs_env, para_env, globenv%blacs_grid_layout, &
                               globenv%blacs_repeatable)
      CALL cp_fm_struct_create(fm_struct_hes, para_env=para_env, context=blacs_env, &
                               nrow_global=ndf, ncol_global=ndf)
      CALL cp_fm_create(hess_mat, fm_struct_hes, name="hess_mat")

      CALL force_env_get(force_env=force_env, subsys=subsys)
      CALL cp_subsys_get(subsys, atomic_kinds=atomic_kinds)
      CALL get_atomic_kind_set(atomic_kind_set=atomic_kinds%els, shell_present=shell_present)
      IF (use_mod_hes .AND. shell_present) THEN
         CALL cp_warn(__LOCATION__, &
                      "No model Hessian is available for core-shell models. "// &
                      "A unit matrix is used as the initial Hessian.")
         use_mod_hes = .FALSE.
      END IF

      ! hess_mat stores B for DIRECT and H = B^{-1} for INVERSE.
      ! DIRECT keeps the spectral work arrays for step construction; INVERSE
      ! only needs them while building a model-Hessian initial guess.
      IF (.NOT. inverse .OR. (use_mod_hes .AND. .NOT. hesrest)) THEN
         CALL cp_fm_create(hess_tmp, fm_struct_hes, name="hess_tmp")
         CALL cp_fm_create(eigvec_mat, fm_struct_hes, name="eigvec_mat")
         ALLOCATE (eigval(ndf))
         eigval(:) = zero
      END IF

      IF (inverse) THEN
         IF (use_mod_hes .AND. .NOT. hesrest) THEN
            CALL build_initial_hess(hess_mat, hess_tmp, eigvec_mat, eigval, gopt_env, &
                                    use_mod_hes, .TRUE.)
         ELSE
            CALL cp_fm_set_all(hess_mat, alpha=zero, beta=one)
         END IF
      ELSE
         ! read_bfgs_hessian replaces the start Hessian if RESTART_HESSIAN is set
         CALL build_initial_hess(hess_mat, hess_tmp, eigvec_mat, eigval, gopt_env, &
                                 use_mod_hes .AND. .NOT. hesrest, .FALSE.)
      END IF

      IF (inverse .AND. ALLOCATED(eigval)) THEN
         CALL cp_fm_release(eigvec_mat)
         CALL cp_fm_release(hess_tmp)
         DEALLOCATE (eigval)
      END IF

      ! Restore the reference coordinates before symmetry setup and the first evaluation.
      IF (hesrest) CALL read_bfgs_hessian(geo_section, hess_mat, logger, gopt_env, x0, matrix_method)

      ALLOCATE (xold(ndf))
      xold(:) = x0(:)

      ALLOCATE (g(ndf))
      g(:) = 0.0_dp

      ALLOCATE (gold(ndf))
      gold(:) = 0.0_dp

      ALLOCATE (dx(ndf))
      dx(:) = 0.0_dp

      ALLOCATE (dg(ndf))
      dg(:) = 0.0_dp

      ALLOCATE (work(ndf))
      work(:) = 0.0_dp

      ALLOCATE (dr(ndf))
      dr(:) = 0.0_dp
      IF (inverse) THEN
         ALLOCATE (b_dx(ndf), s_raw(ndf))
         b_dx(:) = 0.0_dp
         s_raw(:) = 0.0_dp
      END IF

      ! Geometry optimization starts now
      CALL cp_iterate(logger%iter_info, increment=0, iter_nr_out=iter_nr)
      CALL print_geo_opt_header(gopt_env, output_unit, wildcard)

      ! Calculate Energy & Gradients
      CALL cp_eval_at(gopt_env, x0, etot, g, master=gopt_env%force_env%para_env%mepos, &
                      para_env=gopt_env%force_env%para_env)

      ! Symmetrize coordinates and forces
      CALL gopt_f_project_coord(gopt_env, x0)
      CALL gopt_f_project_vector(gopt_env, g)

      ! Print info at time 0
      emin = etot
      t_now = m_walltime()
      t_diff = t_now - t_old
      t_old = t_now
      CALL gopt_f_io_init(gopt_env, output_unit, etot, wildcard=wildcard, its=iter_nr, used_time=t_diff)
      DO its = iter_nr + 1, maxiter
         CALL cp_iterate(logger%iter_info, last=(its == maxiter))
         CALL section_vals_val_set(geo_section, "STEP_START_VAL", i_val=its)
         CALL gopt_f_ii(its, output_unit)

         IF ((its - iter_nr) > 1) THEN
            ! Symmetrize old coordinates and old forces.
            CALL gopt_f_project_coord(gopt_env, xold)
            CALL gopt_f_project_vector(gopt_env, gold)

            ! cp_eval_at may project the proposed geometry: use the actual displacement.
            dx(:) = x0(:) - xold(:)
            dg(:) = g(:) - gold(:)
            IF (inverse) THEN
               ! Reuse step_on_ray checked when step dx = x0 - xold was accepted on the previous pass.
               IF (step_on_ray) THEN
                  CALL bfgs_inverse_update(ndf, dx, dg, hess_mat, work, b_dx=b_dx, &
                                           output_unit=output_unit)
               ELSE
                  CALL bfgs_inverse_update(ndf, dx, dg, hess_mat, work)
               END IF
            ELSE
               CALL bfgs(ndf, dx, dg, hess_mat, work, para_env, output_unit, hess_reset)
               IF (hess_reset) THEN
                  CALL build_initial_hess(hess_mat, hess_tmp, eigvec_mat, eigval, gopt_env, &
                                          use_mod_hes, .FALSE.)
               END IF
            END IF

            CALL gopt_f_project_vector(gopt_env, dx)
            CALL gopt_f_project_vector(gopt_env, dg)

            IF (BTEST(cp_print_key_should_output(logger%iter_info, print_key), cp_p_file)) THEN
               CALL write_bfgs_hessian(geo_section, hess_mat, logger, gopt_env, matrix_method)
            END IF
         END IF

         ! Symmetrize coordinates and forces
         CALL gopt_f_project_coord(gopt_env, x0)
         CALL gopt_f_project_vector(gopt_env, g)

         ! Setting the present positions & gradients as old
         xold(:) = x0
         gold(:) = g

         IF (inverse) THEN
            CALL bfgs_inverse_step(hess_mat, g, dr)
            s_raw(:) = dr(:)
         ELSE
            ! Copying hessian hes to (ndf x ndf) matrix hes_mat for diagonalization
            CALL cp_fm_to_fm(hess_mat, hess_tmp)

            CALL choose_eigv_solver(hess_tmp, eigvec_mat, eigval, info=info)

            ! In rare cases the diagonalization of hess_mat fails (bug in scalapack?)
            IF (info /= 0) THEN
               IF (output_unit > 0) THEN
                  WRITE (output_unit, *) &
                     "BFGS: Matrix diagonalization failed, resetting Hessian to unity."
               END IF
               CALL cp_fm_set_all(hess_mat, alpha=zero, beta=one)
               CALL cp_fm_to_fm(hess_mat, hess_tmp)
               CALL choose_eigv_solver(hess_tmp, eigvec_mat, eigval)
            END IF

            IF (use_rfo) THEN
               CALL set_hes_eig(ndf, eigval, work)
               dx(:) = eigval
               CALL rat_fun_opt(ndf, dg, eigval, work, eigvec_mat, g, para_env)
            END IF
            CALL geoopt_get_step(ndf, eigval, eigvec_mat, hess_tmp, dr, g, para_env, use_rfo)

         END IF
         CALL gopt_f_project_vector(gopt_env, dr)

         IF (inverse) THEN
            ! Avoid a zero-step division and initialize the reported scale on every step.
            rat = 1.0_dp
            step = MAXVAL(ABS(dr))
            IF (step > rad) THEN
               rat = rad/step
               dr(:) = rat*dr(:)
               step = rad
            END IF
            ! Along the scaled inverse-Newton ray s_raw = rat*(-H*g), B*s_raw = -rat*g
            ! holds without forming B, enabling primal Powell damping next step.
            s_raw(:) = rat*s_raw(:)
            b_dx(:) = -rat*gold(:)
         ELSE
            CALL trust_radius(ndf, step, rad, rat, dr, output_unit)
         END IF

         ! Update the atomic positions
         x0 = x0 + dr

         ! Symmetrize coordinates
         CALL gopt_f_project_coord(gopt_env, x0)

         eold = etot

         ! Energy & Gradients at new step
         CALL cp_eval_at(gopt_env, x0, etot, g, master=gopt_env%force_env%para_env%mepos, &
                         para_env=gopt_env%force_env%para_env)

         ! Use the displacement actually accepted by constraints and cell projection.
         dr(:) = x0(:) - xold(:)
         step = MAXVAL(ABS(dr))

         IF (inverse) THEN
            step_on_ray = is_step_on_ray(x0, xold, s_raw, dr)
            CALL para_env%bcast(step_on_ray, para_env%source)
            ! When dr stays on the ray rat*(-H*gold), B*dr = -rat*gold holds without forming B.
            IF (step_on_ray) pred = (one - 0.5_dp*rat)*DOT_PRODUCT(gold, dr)
         ELSE
            CALL energy_predict(ndf, work, hess_mat, dr, gold, pred, para_env)
            step_on_ray = .TRUE.
         END IF

         ediff = etot - eold

         ! Symmetrize forces
         CALL gopt_f_project_vector(gopt_env, g)

         ! check for an external exit command
         CALL external_control(should_stop, "GEO", globenv=globenv)
         IF (should_stop) EXIT

         ! Some IO and Convergence check
         t_now = m_walltime()
         t_diff = t_now - t_old
         t_old = t_now
         IF (step_on_ray) THEN
            CALL gopt_f_io(gopt_env, force_env, root_section, its, etot, output_unit, &
                           eold, emin, wildcard, gopt_param, ndf, dr, g, conv, pred, rat, &
                           step, rad, used_time=t_diff)
         ELSE
            CALL gopt_f_io(gopt_env, force_env, root_section, its, etot, output_unit, &
                           eold, emin, wildcard, gopt_param, ndf, dr, g, conv, &
                           rat=rat, step=step, rad=rad, used_time=t_diff)
         END IF

         IF (conv .OR. (its == maxiter)) EXIT
         IF (etot < emin) emin = etot
         IF (use_rfo) CALL update_trust_rad(rat, rad, step, ediff)
      END DO

      IF (its == maxiter .AND. (.NOT. conv)) THEN
         CALL print_geo_opt_nc(gopt_env, output_unit)
      END IF

      ! Write final  information, if converged
      CALL cp_iterate(logger%iter_info, last=.TRUE., increment=0)
      CALL write_bfgs_hessian(geo_section, hess_mat, logger, gopt_env, matrix_method)
      CALL gopt_f_io_finalize(gopt_env, force_env, x0, conv, its, root_section, &
                              gopt_env%force_env%para_env, gopt_env%force_env%para_env%mepos, output_unit)

      CALL cp_fm_struct_release(fm_struct_hes)
      CALL cp_fm_release(hess_mat)
      IF (.NOT. inverse) THEN
         CALL cp_fm_release(eigvec_mat)
         CALL cp_fm_release(hess_tmp)
      END IF

      CALL cp_blacs_env_release(blacs_env)
      DEALLOCATE (xold)
      DEALLOCATE (g)
      DEALLOCATE (gold)
      DEALLOCATE (dx)
      DEALLOCATE (dg)
      IF (ALLOCATED(eigval)) DEALLOCATE (eigval)
      DEALLOCATE (work)
      DEALLOCATE (dr)
      IF (ALLOCATED(b_dx)) DEALLOCATE (b_dx)
      IF (ALLOCATED(s_raw)) DEALLOCATE (s_raw)

      CALL cp_print_key_finished_output(output_unit, logger, geo_section, &
                                        "PRINT%PROGRAM_RUN_INFO")
      CALL timestop(handle)

   END SUBROUTINE geoopt_bfgs

! **************************************************************************************************
!> \brief Check whether the accepted geometry x0 remains on xold + s_raw.
!> \param x0 Accepted coordinates after projection and evaluation
!> \param xold Coordinates at the start of the step
!> \param s_raw Scaled inverse-Newton trial displacement
!> \param step_vec Accepted displacement x0 - xold
!> \return True when constraints or projections did not deflect the step off the ray
! **************************************************************************************************
   PURE FUNCTION is_step_on_ray(x0, xold, s_raw, step_vec) RESULT(on_ray)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: x0, xold, s_raw, step_vec
      LOGICAL                                            :: on_ray

      REAL(KIND=dp), PARAMETER :: coord_roundoff_tol = 64.0_dp*EPSILON(1.0_dp), &
         primal_step_tol = 1.0E-10_dp

      REAL(KIND=dp)                                      :: tol

      ! Compare x0 against xold + s_raw directly so small steps avoid cancellation noise, while
      ! still allowing coordinate-scale roundoff from projection transforms.
      tol = MAX(primal_step_tol*MAXVAL(ABS(step_vec)), &
                coord_roundoff_tol*MAXVAL(ABS(x0)), TINY(1.0_dp))
      on_ray = MAXVAL(ABS(x0 - (xold + s_raw))) <= tol
   END FUNCTION is_step_on_ray

! **************************************************************************************************
!> \brief Damped inverse-BFGS update, using only a matvec and local rank-two updates.
!> \param ndf Number of optimization variables
!> \param dx Actual change of optimization variables (not modified by damping)
!> \param dg Change of gradients in the same coordinate system
!> \param hess_mat Inverse Hessian, updated in place
!> \param work Replicated workspace for H*dg
!> \param b_dx Optional direct Hessian action B*dx; when present, applies
!>             primal Powell damping via Sherman-Morrison-Woodbury
!> \param output_unit Optional geometry log unit for damping diagnostics
! **************************************************************************************************
   SUBROUTINE bfgs_inverse_update(ndf, dx, dg, hess_mat, work, b_dx, output_unit)
      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(IN)                          :: dx(ndf), dg(ndf)
      TYPE(cp_fm_type), INTENT(IN)                       :: hess_mat
      REAL(KIND=dp), INTENT(OUT)                         :: work(ndf)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: b_dx(ndf)
      INTEGER, INTENT(IN), OPTIONAL                      :: output_unit

      REAL(KIND=dp), PARAMETER                           :: min_curvature = 0.2_dp, &
                                                            min_sbs = 10.0_dp*TINY(1.0_dp)

      INTEGER                                            :: handle, i, ig, invalid, j, jg, nc, nr
      INTEGER, DIMENSION(:), POINTER                     :: cols, rows
      REAL(KIND=dp)                                      :: coeff, rho, sbs, sy, theta, yhy
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: data
      REAL(KIND=dp), DIMENSION(ndf)                      :: secant

      CALL timeset("bfgs_inverse_update", handle)
      IF (.NOT. ALL(ieee_is_finite(dx)) .OR. .NOT. ALL(ieee_is_finite(dg))) THEN
         CPABORT("Non-finite displacement or gradient difference in inverse BFGS")
      END IF
      IF (PRESENT(b_dx)) THEN
         IF (.NOT. ALL(ieee_is_finite(b_dx))) THEN
            CPABORT("Non-finite curvature vector in inverse BFGS")
         END IF
      END IF
      work = 0.0_dp
      IF (NORM2(dx) == 0.0_dp .OR. NORM2(dg) == 0.0_dp) THEN
         CALL timestop(handle)
         RETURN
      END IF

      CALL cp_fm_matvec(hess_mat, dg, work)
      sy = DOT_PRODUCT(dx, dg)
      yhy = DOT_PRODUCT(dg, work)
      IF (.NOT. ieee_is_finite(sy) .OR. .NOT. ieee_is_finite(yhy)) THEN
         CPABORT("Non-finite curvature in inverse BFGS")
      END IF
      invalid = 0
      IF (yhy <= 0.0_dp) invalid = 1
      CALL hess_mat%matrix_struct%para_env%max(invalid)
      IF (invalid /= 0) THEN
         CALL cp_warn(__LOCATION__, &
                      "BFGS: non-positive inverse curvature; resetting to unity.")
         CALL cp_fm_set_all(hess_mat, alpha=0.0_dp, beta=1.0_dp)
         CALL timestop(handle)
         RETURN
      END IF

      secant = dx
      IF (PRESENT(b_dx)) THEN
         ! Primal Powell damping in inverse form: with H*b_dx = dx, replacing y
         ! by eta = theta*y + (1-theta)*B*s maps H*eta = theta*H*y + (1-theta)*dx
         ! without forming B, yielding the exact inverse of the DIRECT update.
         sbs = DOT_PRODUCT(dx, b_dx)
         invalid = 0
         IF (.NOT. ieee_is_finite(sbs) .OR. sbs <= MAX(EPSILON(1.0_dp)*ABS(sy), min_sbs)) invalid = 1
         CALL hess_mat%matrix_struct%para_env%max(invalid)
         IF (invalid /= 0) THEN
            CALL cp_warn(__LOCATION__, &
                         "BFGS: vanishing or non-positive predicted curvature; resetting to unity.")
            CALL cp_fm_set_all(hess_mat, alpha=0.0_dp, beta=1.0_dp)
            CALL timestop(handle)
            RETURN
         END IF
         IF (sy < min_curvature*sbs) THEN
            theta = ((1.0_dp - min_curvature)*sbs)/(sbs - sy)
            IF (PRESENT(output_unit)) THEN
               IF (output_unit > 0) THEN
                  WRITE (UNIT=output_unit, FMT="(T2,A,F10.4,A,F3.1,A)") &
                     "BFGS| Damped update, curvature ratio y.s/(s.B.s): ", sy/sbs, &
                     " (threshold ", min_curvature, ")"
                  CALL m_flush(output_unit)
               END IF
            END IF
            work = theta*work + (1.0_dp - theta)*dx
            sy = theta*sy + (1.0_dp - theta)*sbs
            yhy = theta*DOT_PRODUCT(dg, work) + (1.0_dp - theta)*DOT_PRODUCT(b_dx, work)
         END IF
      ELSE IF (sy < min_curvature*yhy) THEN
         ! Dual-space damping: y^T*s_tilde >= min_curvature*y^T*H*y.
         ! Unlike damping y with B*s, this does not need the direct Hessian.
         theta = ((1.0_dp - min_curvature)*yhy)/(yhy - sy)
         secant = theta*dx + (1.0_dp - theta)*work
         sy = DOT_PRODUCT(secant, dg)
      END IF
      IF (sy <= TINY(1.0_dp)/EPSILON(1.0_dp)) THEN
         CALL timestop(handle)
         RETURN
      END IF
      rho = 1.0_dp/sy
      coeff = (1.0_dp + yhy*rho)*rho
      IF (.NOT. ieee_is_finite(coeff)) THEN
         CALL cp_warn(__LOCATION__, &
                      "BFGS: unrepresentable inverse update; retaining the previous matrix.")
         CALL timestop(handle)
         RETURN
      END IF

      CALL cp_fm_get_info(hess_mat, row_indices=rows, col_indices=cols, &
                          local_data=DATA, nrow_local=nr, ncol_local=nc)
      !$OMP PARALLEL DO DEFAULT(NONE) SHARED(nc,nr,rows,cols,data,coeff,rho,secant,work) PRIVATE(i,j,ig,jg)
      DO j = 1, nc
         jg = cols(j)
         DO i = 1, nr
            ig = rows(i)
            DATA(i, j) = DATA(i, j) + coeff*(secant(ig)*secant(jg)) - &
                         rho*(secant(ig)*work(jg) + work(ig)*secant(jg))
         END DO
      END DO
      !$OMP END PARALLEL DO
      invalid = 0
      IF (.NOT. ALL(ieee_is_finite(DATA(1:nr, 1:nc)))) invalid = 1
      CALL hess_mat%matrix_struct%para_env%max(invalid)
      IF (invalid /= 0) THEN
         CALL cp_warn(__LOCATION__, &
                      "BFGS: non-finite inverse matrix; resetting to unity.")
         CALL cp_fm_set_all(hess_mat, alpha=0.0_dp, beta=1.0_dp)
      END IF
      CALL timestop(handle)
   END SUBROUTINE bfgs_inverse_update

! **************************************************************************************************
!> \brief Form -H*g and recover a descent direction if roundoff has corrupted H.
!> \param hess_mat Inverse Hessian
!> \param g Gradient
!> \param dr Search direction
! **************************************************************************************************
   SUBROUTINE bfgs_inverse_step(hess_mat, g, dr)
      TYPE(cp_fm_type), INTENT(IN)                       :: hess_mat
      REAL(KIND=dp), INTENT(IN)                          :: g(:)
      REAL(KIND=dp), INTENT(OUT)                         :: dr(:)

      REAL(KIND=dp)                                      :: slope

      IF (.NOT. ALL(ieee_is_finite(g))) THEN
         CALL cp_abort(__LOCATION__, "Non-finite gradient in inverse BFGS")
      END IF
      dr = 0.0_dp
      IF (MAXVAL(ABS(g)) == 0.0_dp) RETURN
      CALL cp_fm_matvec(hess_mat, g, dr, alpha=-1.0_dp)
      slope = DOT_PRODUCT(g, dr)
      IF (.NOT. ieee_is_finite(slope) .OR. slope >= 0.0_dp) THEN
         CALL cp_warn(__LOCATION__, &
                      "BFGS: inverse matrix is not a descent model; resetting to unity.")
         CALL cp_fm_set_all(hess_mat, alpha=0.0_dp, beta=1.0_dp)
         dr = -g
      END IF
   END SUBROUTINE bfgs_inverse_step

! **************************************************************************************************
!> \brief Convert a restart matrix once, not during normal inverse-BFGS iterations.
!> \param matrix Input matrix, replaced by its (regularized) inverse
!> \param from_inverse Whether the input already represents the inverse Hessian
! **************************************************************************************************
   SUBROUTINE bfgs_invert_matrix(matrix, from_inverse)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      LOGICAL, INTENT(IN)                                :: from_inverse

      INTEGER                                            :: handle, info, ndf
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_fm_type)                                   :: eigenvectors, scratch

      CALL timeset("bfgs_invert_matrix", handle)
      CALL cp_fm_get_info(matrix, matrix_struct=matrix_struct, nrow_global=ndf)
      CALL cp_fm_create(scratch, matrix_struct, name="bfgs_restart_scratch")
      CALL cp_fm_create(eigenvectors, matrix_struct, name="bfgs_restart_eigenvectors")
      ALLOCATE (eigenvalues(ndf))
      CALL cp_fm_to_fm(matrix, scratch)
      CALL choose_eigv_solver(scratch, eigenvectors, eigenvalues, info=info)
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "BFGS restart matrix diagonalization failed")
      END IF
      IF (.NOT. ALL(ieee_is_finite(eigenvalues))) THEN
         CALL cp_abort(__LOCATION__, "Non-finite BFGS restart spectrum")
      END IF
      IF (from_inverse) THEN
         ! Do not apply the direct-Hessian cutoff to inverse-Hessian eigenvalues.
         IF (MINVAL(eigenvalues) <= 0.0_dp) THEN
            CALL cp_abort(__LOCATION__, &
                          "BFGS inverse restart matrix is not positive definite")
         END IF
      ELSE
         IF (MINVAL(eigenvalues) < min_hessian_eigenvalue) THEN
            CALL cp_warn(__LOCATION__, &
                         "BFGS: regularizing the direct restart before conversion to INVERSE.")
         END IF
         eigenvalues(:) = MAX(min_hessian_eigenvalue, eigenvalues(:))
      END IF
      eigenvalues(:) = 1.0_dp/eigenvalues(:)
      IF (.NOT. ALL(ieee_is_finite(eigenvalues))) THEN
         CALL cp_abort(__LOCATION__, &
                       "Unrepresentable inverse of BFGS restart matrix")
      END IF
      CALL cp_fm_to_fm(eigenvectors, scratch)
      CALL cp_fm_column_scale(scratch, eigenvalues)
      CALL parallel_gemm("N", "T", ndf, ndf, ndf, 1.0_dp, scratch, eigenvectors, 0.0_dp, matrix)
      CALL cp_fm_release(scratch)
      CALL cp_fm_release(eigenvectors)
      DEALLOCATE (eigenvalues)
      CALL timestop(handle)
   END SUBROUTINE bfgs_invert_matrix

! **************************************************************************************************
!> \brief Read the metadata of a tagged BFGS restart, or identify a legacy raw Hessian.
!> \param unit File unit, returned positioned at the first matrix column
!> \param stored_method Matrix representation in the file
!> \param stored_ndf Matrix dimension stored in a tagged file; zero for legacy files
!> \param stored_type Optimization type stored in a tagged file; zero for legacy files
!> \param tagged Whether the file contains coordinate and representation metadata
!> \param reference_cell Stored CELL_OPT reference cell
!> \param cell_frame Stored canonical-to-input cell frame
! **************************************************************************************************
   SUBROUTINE bfgs_read_restart_header(unit, stored_method, stored_ndf, stored_type, tagged, &
                                       reference_cell, cell_frame)
      INTEGER, INTENT(IN)                                :: unit
      INTEGER, INTENT(OUT)                               :: stored_method, stored_ndf, stored_type
      LOGICAL, INTENT(OUT)                               :: tagged
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT)        :: reference_cell, cell_frame

      CHARACTER(LEN=16)                                  :: magic
      INTEGER                                            :: ios, version

      stored_method = bfgs_direct
      stored_ndf = 0
      stored_type = 0
      reference_cell = 0.0_dp
      cell_frame = 0.0_dp
      magic = ""
      READ (unit, IOSTAT=ios) magic
      tagged = ios == 0 .AND. magic == bfgs_restart_magic
      REWIND (unit)
      IF (tagged) THEN
         READ (unit, IOSTAT=ios) magic, version, stored_method, stored_ndf, stored_type, &
            reference_cell, cell_frame
         IF (ios /= 0) CPABORT("Invalid BFGS restart header")
         IF (version /= bfgs_restart_version) THEN
            CALL cp_abort(__LOCATION__, "Unsupported BFGS restart version")
         END IF
         IF (stored_method /= bfgs_direct .AND. stored_method /= bfgs_inverse) THEN
            CPABORT("Unknown matrix representation in BFGS restart")
         END IF
         IF (stored_ndf <= 0) CPABORT("Invalid matrix dimension in BFGS restart")
         IF (.NOT. ALL(ieee_is_finite(reference_cell)) .OR. .NOT. ALL(ieee_is_finite(cell_frame))) THEN
            CPABORT("Non-finite coordinate frame in BFGS restart")
         END IF
      END IF
   END SUBROUTINE bfgs_read_restart_header

! **************************************************************************************************
!> \brief Read and validate a tagged or legacy BFGS restart on the I/O rank.
!> \param unit File unit, returned positioned at the first matrix column
!> \param ndf Expected dimension
!> \param opt_type Expected optimization type
!> \param stored_method Matrix representation in the file
!> \param tagged Whether the file contains coordinate and representation metadata
!> \param reference_cell Stored CELL_OPT reference cell
!> \param cell_frame Stored canonical-to-input cell frame
! **************************************************************************************************
   SUBROUTINE bfgs_read_header(unit, ndf, opt_type, stored_method, tagged, reference_cell, cell_frame)
      INTEGER, INTENT(IN)                                :: unit, ndf, opt_type
      INTEGER, INTENT(OUT)                               :: stored_method
      LOGICAL, INTENT(OUT)                               :: tagged
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT)        :: reference_cell, cell_frame

      INTEGER                                            :: ios, j, stored_ndf, stored_type
      REAL(KIND=dp)                                      :: extra
      REAL(KIND=dp), DIMENSION(ndf)                      :: column

      CALL bfgs_read_restart_header(unit, stored_method, stored_ndf, stored_type, tagged, &
                                    reference_cell, cell_frame)
      IF (tagged) THEN
         IF (stored_ndf /= ndf) THEN
            CALL cp_abort(__LOCATION__, &
                          "BFGS restart dimension does not match the optimization variables")
         END IF
         IF (stored_type /= opt_type) THEN
            CALL cp_abort(__LOCATION__, "BFGS restart optimization type does not match")
         END IF
      END IF

      ! Preflight before any collective read: reject truncated/non-finite payloads and
      ! incompatible legacy dimensions with a CP2K error, not a rank-local Fortran I/O failure.
      DO j = 1, ndf
         READ (unit, IOSTAT=ios) column
         IF (ios /= 0) THEN
            CALL cp_abort(__LOCATION__, &
                          "Truncated BFGS restart or incompatible legacy matrix dimension")
         END IF
         IF (.NOT. ALL(ieee_is_finite(column))) THEN
            CALL cp_abort(__LOCATION__, "Non-finite matrix in BFGS restart")
         END IF
      END DO
      READ (unit, IOSTAT=ios) extra
      IF (ios /= iostat_end) THEN
         CALL cp_abort(__LOCATION__, &
                       "Extra matrix columns or invalid trailing data in BFGS restart")
      END IF
      REWIND (unit)
      IF (tagged) READ (unit)
   END SUBROUTINE bfgs_read_header

! **************************************************************************************************
!> \brief Read a common BFGS restart, restoring its coordinates and converting if needed.
!> \param geo_section BFGS input section
!> \param hess_mat Matrix to initialize
!> \param logger Logger
!> \param gopt_env Optimization environment
!> \param x0 Current coordinates, re-expressed in the stored reference cell for CELL_OPT
!> \param matrix_method Requested in-memory representation
! **************************************************************************************************
   SUBROUTINE read_bfgs_hessian(geo_section, hess_mat, logger, gopt_env, x0, matrix_method)
      TYPE(section_vals_type), POINTER                   :: geo_section
      TYPE(cp_fm_type), INTENT(INOUT)                    :: hess_mat
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: x0
      INTEGER, INTENT(IN)                                :: matrix_method

      CHARACTER(LEN=default_path_length)                 :: filename
      INTEGER                                            :: ndf, stored_method, unit
      LOGICAL                                            :: tagged
      REAL(KIND=dp), DIMENSION(3, 3)                     :: cell_frame, reference_cell
      TYPE(mp_para_env_type), POINTER                    :: para_env

      para_env => gopt_env%force_env%para_env
      ndf = SIZE(x0)
      unit = -1
      IF (para_env%is_source()) THEN
         CALL section_vals_val_get(geo_section, "BFGS%RESTART_FILE_NAME", c_val=filename)
         IF (LEN_TRIM(filename) == 0) filename = TRIM(logger%iter_info%project_name)//"-BFGS.Hessian"
         CALL open_file(file_name=TRIM(filename), file_status="OLD", &
                        file_form="UNFORMATTED", file_action="READ", unit_number=unit)
         CALL bfgs_read_header(unit, ndf, gopt_env%type_id, stored_method, tagged, reference_cell, cell_frame)
      END IF
      CALL para_env%bcast(stored_method, 0)
      CALL para_env%bcast(tagged, 0)
      CALL para_env%bcast(reference_cell, 0)
      CALL para_env%bcast(cell_frame, 0)
      CALL cp_fm_read_unformatted(hess_mat, unit)
      IF (para_env%is_source()) CALL close_file(unit_number=unit)

      IF (gopt_env%type_id == default_cell_method_id) THEN
         IF (tagged) THEN
            CALL bfgs_restore_cell_frame(gopt_env, x0, reference_cell, cell_frame)
         ELSE
            CALL cp_warn(__LOCATION__, "Legacy BFGS restart has no reference cell; "// &
                         "assuming the current CELL_OPT coordinate frame. Exact frame recovery is not possible.")
         END IF
      END IF
      IF (stored_method /= matrix_method) THEN
         CALL bfgs_invert_matrix(hess_mat, stored_method == bfgs_inverse)
      END IF
   END SUBROUTINE read_bfgs_hessian

! **************************************************************************************************
!> \brief Re-express coordinates in the saved frame without changing physical positions.
!> \param gopt_env Optimization environment
!> \param x0 Optimization coordinates
!> \param reference_cell Reference cell that defines the stored Hessian coordinates
!> \param cell_frame Canonical-to-input cell orientation used when writing the matrix
! **************************************************************************************************
   SUBROUTINE bfgs_restore_cell_frame(gopt_env, x0, reference_cell, cell_frame)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: x0
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: reference_cell, cell_frame

      INTEGER                                            :: i
      REAL(KIND=dp), DIMENSION(3, 3)                     :: transform

      ! A normal continuation preserves this orientation even when lengths and angles change.
      ! Do not silently attach a matrix to a separately rotated or reordered structure.
      IF (MAXVAL(ABS(cell_frame - gopt_env%cell_env%opt_to_input)) > 1.0E-8_dp) THEN
         CALL cp_abort(__LOCATION__, &
                       "BFGS restart cell orientation differs; use a matching structure or RESTART_HESSIAN F")
      END IF
      IF (ABS(det_3x3(reference_cell)) <= EPSILON(1.0_dp)*MAXVAL(ABS(reference_cell))**3) THEN
         CPABORT("Singular reference cell in BFGS restart")
      END IF
      transform = MATMUL(reference_cell, inv_3x3(gopt_env%h_ref))
      DO i = 1, 3*force_env_get_nparticle(gopt_env%force_env), 3
         x0(i:i + 2) = MATMUL(transform, x0(i:i + 2))
      END DO
      CALL gopt_f_set_h_ref(gopt_env, reference_cell)
      CALL gopt_f_restore_cell_manifold(gopt_env, reference_cell, x0)
   END SUBROUTINE bfgs_restore_cell_frame

! **************************************************************************************************
!> \brief ...
!> \param ndf ...
!> \param dg ...
!> \param eigval ...
!> \param work ...
!> \param eigvec_mat ...
!> \param g ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE rat_fun_opt(ndf, dg, eigval, work, eigvec_mat, g, para_env)

      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(INOUT)                       :: dg(ndf), eigval(ndf), work(ndf)
      TYPE(cp_fm_type), INTENT(IN)                       :: eigvec_mat
      REAL(KIND=dp), INTENT(INOUT)                       :: g(ndf)
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: para_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rat_fun_opt'
      REAL(KIND=dp), PARAMETER                           :: one = 1.0_dp

      INTEGER                                            :: handle, i, indf, iref, iter, j, k, l, &
                                                            maxit, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: bisec, conv, fail, set
      REAL(KIND=dp)                                      :: fun, fun1, fun2, fun3, fung, lam1, lam2, &
                                                            ln, lp, ssize, step, stol
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data

      CALL timeset(routineN, handle)

      stol = 1.0E-8_dp
      ssize = 0.2_dp
      maxit = 999
      fail = .FALSE.
      bisec = .FALSE.

      dg = 0._dp

      CALL cp_fm_get_info(eigvec_mat, row_indices=row_indices, col_indices=col_indices, &
                          local_data=local_data, nrow_local=nrow_local, ncol_local=ncol_local)

      DO i = 1, nrow_local
         j = row_indices(i)
         DO k = 1, ncol_local
            l = col_indices(k)
            dg(l) = dg(l) + local_data(i, k)*g(j)
         END DO
      END DO
      CALL para_env%sum(dg)

      set = .FALSE.

      DO

!   calculating Lambda

         lp = 0.0_dp
         iref = 1
         ln = 0.0_dp
         IF (eigval(iref) < 0.0_dp) ln = eigval(iref) - 0.01_dp

         conv = .FALSE.
         iter = 0
         DO
            iter = iter + 1
            fun = 0.0_dp
            fung = 0.0_dp
            DO indf = 1, ndf
               fun = fun + dg(indf)**2/(ln - eigval(indf))
               fung = fung - dg(indf)**2/((ln - eigval(indf))**2)
            END DO
            fun = fun - ln
            fung = fung - one
            step = fun/fung
            ln = ln - step
            IF (ABS(step) < stol) THEN
               conv = .TRUE.
               EXIT
            END IF
            IF (iter >= maxit) EXIT
         END DO
         outer: DO
            IF (.NOT. conv) THEN
               bisec = .TRUE.
               iter = 0
               maxit = 9999
               lam1 = 0.0_dp
               IF (eigval(iref) < 0.0_dp) lam1 = eigval(iref) - 0.01_dp
               fun1 = 0.0_dp
               DO indf = 1, ndf
                  fun1 = fun1 + dg(indf)**2/(lam1 - eigval(indf))
               END DO
               fun1 = fun1 - lam1
               step = ABS(lam1)/1000.0_dp
               IF (step < ssize) step = ssize
               inner: DO
                  iter = iter + 1
                  IF (iter > maxit) THEN
                     ln = 0.0_dp
                     lp = 0.0_dp
                     fail = .TRUE.
                     EXIT outer
                  END IF
                  fun2 = 0.0_dp
                  lam2 = lam1 - iter*step
                  DO indf = 1, ndf
                     fun2 = fun2 + dg(indf)**2/(lam2 - eigval(indf))
                  END DO
                  fun2 = fun2 - lam2
                  IF (fun2*fun1 < 0.0_dp) THEN
                     iter = 0
                     DO
                        iter = iter + 1
                        IF (iter > maxit) THEN
                           ln = 0.0_dp
                           lp = 0.0_dp
                           fail = .TRUE.
                           EXIT outer
                        END IF
                        step = (lam1 + lam2)/2
                        fun3 = 0.0_dp
                        DO indf = 1, ndf
                           fun3 = fun3 + dg(indf)**2/(step - eigval(indf))
                        END DO
                        fun3 = fun3 - step

                        IF (ABS(step - lam2) < stol) THEN
                           ln = step
                           EXIT inner
                        END IF

                        IF (fun3*fun1 < stol) THEN
                           lam2 = step
                        ELSE
                           lam1 = step
                        END IF
                     END DO
                  END IF
               END DO inner
            END IF
            IF ((ln > eigval(iref)) .OR. ((ln > 0.0_dp) .AND. &
                                          (eigval(iref) > 0.0_dp))) THEN

               IF (.NOT. bisec) THEN
                  conv = .FALSE.
                  CYCLE outer
               END IF
               ln = 0.0_dp
               lp = 0.0_dp
               fail = .TRUE.
            END IF
            EXIT outer
         END DO outer

         IF (fail .AND. .NOT. set) THEN
            set = .TRUE.
            DO indf = 1, ndf
               eigval(indf) = eigval(indf)*work(indf)
            END DO
            CYCLE
         END IF

         IF (.NOT. set) THEN
            work(1:ndf) = one
         END IF

         DO indf = 1, ndf
            eigval(indf) = eigval(indf) - ln
         END DO
         EXIT
      END DO

      CALL timestop(handle)

   END SUBROUTINE rat_fun_opt

! **************************************************************************************************
!> \brief Update the direct Hessian with the damped BFGS formula
!> \param ndf Number of optimization variables
!> \param dx Change of the optimization variables
!> \param dg Change of the gradients in the same coordinate system
!> \param hess_mat Direct Hessian, updated in place
!> \param work Replicated workspace, holds B*dx on exit
!> \param para_env ...
!> \param output_unit Geometry log unit, activates at the default MEDIUM print level
!> \param hess_reset Set if the update had to be refused and the caller must
!>                  collectively rebuild the initial Hessian
! **************************************************************************************************
   SUBROUTINE bfgs(ndf, dx, dg, hess_mat, work, para_env, output_unit, hess_reset)
      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(INOUT)                       :: dx(ndf), dg(ndf)
      TYPE(cp_fm_type), INTENT(IN)                       :: hess_mat
      REAL(KIND=dp), INTENT(INOUT)                       :: work(ndf)
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: para_env
      INTEGER, INTENT(IN)                                :: output_unit
      LOGICAL, INTENT(OUT)                               :: hess_reset

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'bfgs'
      INTEGER, PARAMETER                                 :: exit_reset = 2, exit_skip = 1, &
                                                            exit_update = 0
      REAL(KIND=dp), PARAMETER                           :: min_curvature = 0.2_dp, one = 1.0_dp, &
                                                            min_sbs = 10.0_dp*TINY(one), &
                                                            zero = 0.0_dp

      INTEGER                                            :: exit_flag, handle, i, invalid, j, k, l, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: dxw, eta_i, eta_j, gdx, sbs, seta, sy, &
                                                            theta
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_hes

      CALL timeset(routineN, handle)
      hess_reset = .FALSE.

      CALL cp_fm_get_info(hess_mat, row_indices=row_indices, col_indices=col_indices, &
                          local_data=local_hes, nrow_local=nrow_local, ncol_local=ncol_local)

      ! Refuse corrupted input instead of poisoning the Hessian with Inf/NaN.
      IF (.NOT. ALL(ieee_is_finite(dx(1:ndf))) .OR. .NOT. ALL(ieee_is_finite(dg(1:ndf)))) THEN
         CPABORT("Non-finite displacement or gradient difference")
      END IF

      work = zero
      DO i = 1, nrow_local
         j = row_indices(i)
         DO k = 1, ncol_local
            l = col_indices(k)
            work(j) = work(j) + local_hes(i, k)*dx(l)
         END DO
      END DO

      IF (PRESENT(para_env)) CALL para_env%sum(work)

      sy = DOT_PRODUCT(dg(1:ndf), dx(1:ndf))
      sbs = DOT_PRODUCT(dx(1:ndf), work(1:ndf))

      ! One collective decision covers every early exit, so that all ranks
      ! take the same path. sbs and sy share the units of the energy, so the
      ! curvature floor is relative to sy. min_sbs only fences off values for
      ! which the divisions in the update below would overflow: with a
      ! smaller sbs, 0.2*sbs (the least possible seta) falls below the
      ! smallest normal number. The floor is never negative, so a non-positive
      ! sbs (lost positive definiteness) is caught as well.
      exit_flag = exit_update
      IF (DOT_PRODUCT(dx(1:ndf), dx(1:ndf)) == zero .OR. &
          DOT_PRODUCT(dg(1:ndf), dg(1:ndf)) == zero) THEN
         exit_flag = exit_skip
      ELSE IF (.NOT. ieee_is_finite(sy) .OR. .NOT. ieee_is_finite(sbs) .OR. &
               sbs <= MAX(EPSILON(one)*ABS(sy), min_sbs)) THEN
         exit_flag = exit_reset
      END IF
      ! The max folds the votes into the most conservative action all ranks
      ! can agree on. The exit codes are ordered by severity, so a skip vote
      ! on one rank and a reset vote on another reset both. Every rank takes
      ! the same branch, so the rebuild stays collective.
      IF (PRESENT(para_env)) CALL para_env%max(exit_flag)

      IF (exit_flag == exit_skip) THEN
         ! A zero displacement or gradient difference carries no curvature
         ! information, so there is nothing to learn from this step.
      ELSE IF (exit_flag == exit_reset) THEN
         ! The Hessian has lost positive definiteness along dx or the predicted
         ! curvature is not representable, so the secant pair cannot be damped:
         ! the caller restarts from the initial Hessian and skips this update.
         CALL cp_warn(__LOCATION__, &
                      "BFGS: vanishing or non-positive predicted curvature, resetting the Hessian")
         hess_reset = .TRUE.
      ELSE
         ! Damped update after M.J.D. Powell, Lecture Notes in Mathematics 630 (1978),
         ! eq. 3.7: whenever the measured curvature sy drops below 20% of the predicted
         ! curvature s.B.s, replace y by eta = theta*y + (1-theta)*B*s. The blended
         ! curvature satisfies eta.s = 0.2*s.B.s exactly, so the update stays positive
         ! definite in exact arithmetic, also for secant pairs that no line search
         ! checked. Because sbs passed the floor above, seta >= 0.2*sbs stays a
         ! normal number, so one/seta cannot overflow and no further floor on seta
         ! is needed.
         theta = one
         IF (sy < min_curvature*sbs) THEN
            theta = ((one - min_curvature)*sbs)/(sbs - sy)
            IF (output_unit > 0) THEN
               WRITE (UNIT=output_unit, FMT="(T2,A,F10.4,A,F3.1,A)") &
                  "BFGS| Damped update, curvature ratio y.s/(s.B.s): ", sy/sbs, &
                  " (threshold ", min_curvature, ")"
               CALL m_flush(output_unit)
            END IF
         END IF
         seta = theta*sy + (one - theta)*sbs
         gdx = one/seta
         dxw = one/sbs

         DO i = 1, nrow_local
            j = row_indices(i)
            eta_i = theta*dg(j) + (one - theta)*work(j)
            DO k = 1, ncol_local
               l = col_indices(k)
               eta_j = theta*dg(l) + (one - theta)*work(l)
               local_hes(i, k) = local_hes(i, k) + gdx*eta_i*eta_j - &
                                 dxw*work(j)*work(l)
            END DO
         END DO

         ! Collective verdict: if any local block is corrupted, every rank resets.
         invalid = 0
         IF (.NOT. ALL(ieee_is_finite(local_hes(1:nrow_local, 1:ncol_local)))) invalid = 1
         IF (PRESENT(para_env)) CALL para_env%max(invalid)
         IF (invalid /= 0) THEN
            CALL cp_warn(__LOCATION__, "BFGS: non-finite Hessian after the update, resetting")
            hess_reset = .TRUE.
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE bfgs

! **************************************************************************************************
!> \brief Build the initial direct or inverse Hessian: sanitized model Hessian or unity
!> \param hess_mat BFGS matrix (direct or inverse Hessian), replaced in place
!> \param hess_tmp Eigensolver scratch matrix, same structure as hess_mat
!> \param eigvec Eigensolver eigenvector matrix, same structure as hess_mat
!> \param eigval Eigensolver workspace of length ndf
!> \param gopt_env Optimization environment providing the model Hessian at the current geometry
!> \param use_model Build the sanitized model Hessian; otherwise fall back to unity
!> \param inverse Store the inverse of the sanitized model Hessian
!> \note Must be called by all ranks together: construct_initial_hess reduces internally.
! **************************************************************************************************
   SUBROUTINE build_initial_hess(hess_mat, hess_tmp, eigvec, eigval, gopt_env, use_model, inverse)
      TYPE(cp_fm_type), INTENT(IN)                       :: hess_mat, hess_tmp, eigvec
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigval
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      LOGICAL, INTENT(IN)                                :: use_model, inverse

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_initial_hess'
      REAL(KIND=dp), PARAMETER                           :: one = 1.0_dp, zero = 0.0_dp

      INTEGER                                            :: handle, indf, info, ndf
      REAL(KIND=dp)                                      :: min_eig

      CALL timeset(routineN, handle)

      IF (use_model) THEN
         ndf = SIZE(eigval)
         ! The raw model Hessian is not guaranteed positive definite, so
         ! eigenfactorize, floor the eigenvalues, and rebuild.
         CALL cp_fm_set_all(hess_mat, alpha=zero)
         IF (gopt_env%type_id == default_cell_method_id) THEN
            CALL construct_initial_hess_atoms_and_cell(gopt_env, hess_mat)
            min_eig = 1.0E-3_dp
         ELSE
            CALL construct_initial_hess(gopt_env%force_env, hess_mat)
            min_eig = 0.1_dp
         END IF
         CALL cp_fm_to_fm(hess_mat, hess_tmp)
         CALL choose_eigv_solver(hess_tmp, eigvec, eigval, info=info)
         IF (info /= 0) THEN
            ! In rare cases the diagonalization fails (bug in scalapack?)
            CALL cp_warn(__LOCATION__, "BFGS: model Hessian diagonalization failed, using unity")
            CALL cp_fm_set_all(hess_mat, alpha=zero, beta=one)
            eigval = one
         ELSE
            DO indf = 1, ndf
               IF (eigval(indf) < min_eig) eigval(indf) = min_eig
               IF (inverse) eigval(indf) = one/eigval(indf)
            END DO
            CALL cp_fm_to_fm(eigvec, hess_tmp)
            CALL cp_fm_column_scale(eigvec, eigval)
            CALL parallel_gemm("N", "T", ndf, ndf, ndf, one, hess_tmp, eigvec, zero, hess_mat)
         END IF
      ELSE
         ! No sanitized prior exists (user opt-out or
         ! core-shell model): fall back to unity. eigval mirrors the unity
         ! spectrum, keeping the INTENT(OUT) argument defined on every path.
         CALL cp_fm_set_all(hess_mat, alpha=zero, beta=one)
         eigval = one
      END IF

      CALL timestop(handle)

   END SUBROUTINE build_initial_hess

! **************************************************************************************************
!> \brief ...
!> \param ndf ...
!> \param eigval ...
!> \param work ...
! **************************************************************************************************
   SUBROUTINE set_hes_eig(ndf, eigval, work)
      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(INOUT)                       :: eigval(ndf), work(ndf)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'set_hes_eig'
      REAL(KIND=dp), PARAMETER                           :: max_eig = 1000.0_dp, max_neg = -0.5_dp, &
                                                            max_pos = 5.0_dp, min_eig = 0.005_dp, &
                                                            one = 1.0_dp

      INTEGER                                            :: handle, indf

      CALL timeset(routineN, handle)

      DO indf = 1, ndf
         IF (eigval(indf) > max_eig) eigval(indf) = max_eig
      END DO
      DO indf = 1, ndf
         IF (eigval(indf) < 0.0_dp) THEN
            IF (eigval(indf) < max_neg) THEN
               eigval(indf) = max_neg
            ELSE IF (eigval(indf) > -min_eig) THEN
               eigval(indf) = -min_eig
            END IF
         ELSE IF (eigval(indf) < 1000.0_dp) THEN
            IF (eigval(indf) < min_eig) THEN
               eigval(indf) = min_eig
            ELSE IF (eigval(indf) > max_pos) THEN
               eigval(indf) = max_pos
            END IF
         END IF
      END DO

      DO indf = 1, ndf
         IF (eigval(indf) < 0.0_dp) THEN
            work(indf) = -one
         ELSE
            work(indf) = one
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE set_hes_eig

! **************************************************************************************************
!> \brief ...
!> \param ndf ...
!> \param eigval ...
!> \param eigvec_mat ...
!> \param hess_tmp ...
!> \param dr ...
!> \param g ...
!> \param para_env ...
!> \param use_rfo ...
! **************************************************************************************************
   SUBROUTINE geoopt_get_step(ndf, eigval, eigvec_mat, hess_tmp, dr, g, para_env, use_rfo)

      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(INOUT)                       :: eigval(ndf)
      TYPE(cp_fm_type), INTENT(IN)                       :: eigvec_mat, hess_tmp
      REAL(KIND=dp), INTENT(INOUT)                       :: dr(ndf), g(ndf)
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: para_env
      LOGICAL                                            :: use_rfo

      REAL(KIND=dp), PARAMETER                           :: one = 1.0_dp, zero = 0.0_dp

      INTEGER                                            :: i, indf, j, k, l, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_fm_type)                                   :: tmp

      CALL cp_fm_to_fm(eigvec_mat, hess_tmp)
      IF (use_rfo) THEN
         DO indf = 1, ndf
            eigval(indf) = one/eigval(indf)
         END DO
      ELSE
         DO indf = 1, ndf
            eigval(indf) = one/MAX(min_hessian_eigenvalue, eigval(indf))
         END DO
      END IF

      CALL cp_fm_column_scale(hess_tmp, eigval)
      CALL cp_fm_get_info(eigvec_mat, matrix_struct=matrix_struct)
      CALL cp_fm_create(tmp, matrix_struct, name="tmp")
      CALL cp_fm_set_all(tmp, alpha=zero)

      CALL parallel_gemm("N", "T", ndf, ndf, ndf, one, hess_tmp, eigvec_mat, zero, tmp)

      CALL cp_fm_transpose(tmp, hess_tmp)
      CALL cp_fm_release(tmp)

      ! New step

      CALL cp_fm_get_info(hess_tmp, row_indices=row_indices, col_indices=col_indices, &
                          local_data=local_data, nrow_local=nrow_local, ncol_local=ncol_local)

      dr = 0.0_dp
      DO i = 1, nrow_local
         j = row_indices(i)
         DO k = 1, ncol_local
            l = col_indices(k)
            dr(j) = dr(j) - local_data(i, k)*g(l)
         END DO
      END DO

      CALL para_env%sum(dr)

   END SUBROUTINE geoopt_get_step

! **************************************************************************************************
!> \brief ...
!> \param ndf ...
!> \param step ...
!> \param rad ...
!> \param rat ...
!> \param dr ...
!> \param output_unit ...
! **************************************************************************************************
   SUBROUTINE trust_radius(ndf, step, rad, rat, dr, output_unit)
      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(INOUT)                       :: step, rad, rat, dr(ndf)
      INTEGER, INTENT(IN)                                :: output_unit

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'trust_radius'
      REAL(KIND=dp), PARAMETER                           :: one = 1.0_dp

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: scal

      CALL timeset(routineN, handle)

      step = MAXVAL(ABS(dr))
      scal = MAX(one, rad/step)

      IF (step > rad) THEN
         rat = rad/step
         CALL DSCAL(ndf, rat, dr, 1)
         step = rad
         IF (output_unit > 0) THEN
            WRITE (unit=output_unit, FMT="(/,T2,A,F8.5)") &
               " Step is scaled; Scaling factor = ", rat
            CALL m_flush(output_unit)
         END IF
      END IF
      CALL timestop(handle)

   END SUBROUTINE trust_radius

! **************************************************************************************************
!> \brief ...
!> \param ndf ...
!> \param work ...
!> \param hess_mat ...
!> \param dr ...
!> \param g ...
!> \param pred ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE energy_predict(ndf, work, hess_mat, dr, g, pred, para_env)

      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(INOUT)                       :: work(ndf)
      TYPE(cp_fm_type), INTENT(IN)                       :: hess_mat
      REAL(KIND=dp), INTENT(INOUT)                       :: dr(ndf), g(ndf), pred
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'energy_predict'
      REAL(KIND=dp), PARAMETER                           :: zero = 0.0_dp

      INTEGER                                            :: handle, i, j, k, l, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: ener1, ener2
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data

      CALL timeset(routineN, handle)

      ener1 = DOT_PRODUCT(g(1:ndf), dr(1:ndf))

      CALL cp_fm_get_info(hess_mat, row_indices=row_indices, col_indices=col_indices, &
                          local_data=local_data, nrow_local=nrow_local, ncol_local=ncol_local)

      work = zero
      DO i = 1, nrow_local
         j = row_indices(i)
         DO k = 1, ncol_local
            l = col_indices(k)
            work(j) = work(j) + local_data(i, k)*dr(l)
         END DO
      END DO

      CALL para_env%sum(work)
      ener2 = DOT_PRODUCT(dr(1:ndf), work(1:ndf))
      pred = ener1 + 0.5_dp*ener2
      CALL timestop(handle)

   END SUBROUTINE energy_predict

! **************************************************************************************************
!> \brief ...
!> \param rat ...
!> \param rad ...
!> \param step ...
!> \param ediff ...
! **************************************************************************************************
   SUBROUTINE update_trust_rad(rat, rad, step, ediff)

      REAL(KIND=dp), INTENT(INOUT)                       :: rat, rad, step, ediff

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'update_trust_rad'
      REAL(KIND=dp), PARAMETER                           :: max_trust = 1.0_dp, min_trust = 0.1_dp

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (rat > 4.0_dp) THEN
         IF (ediff < 0.0_dp) THEN
            rad = step*0.5_dp
         ELSE
            rad = step*0.25_dp
         END IF
      ELSE IF (rat > 2.0_dp) THEN
         IF (ediff < 0.0_dp) THEN
            rad = step*0.75_dp
         ELSE
            rad = step*0.5_dp
         END IF
      ELSE IF (rat > 4.0_dp/3.0_dp) THEN
         IF (ediff < 0.0_dp) THEN
            rad = step
         ELSE
            rad = step*0.75_dp
         END IF
      ELSE IF (rat > 10.0_dp/9.0_dp) THEN
         IF (ediff < 0.0_dp) THEN
            rad = step*1.25_dp
         ELSE
            rad = step
         END IF
      ELSE IF (rat > 0.9_dp) THEN
         IF (ediff < 0.0_dp) THEN
            rad = step*1.5_dp
         ELSE
            rad = step*1.25_dp
         END IF
      ELSE IF (rat > 0.75_dp) THEN
         IF (ediff < 0.0_dp) THEN
            rad = step*1.25_dp
         ELSE
            rad = step
         END IF
      ELSE IF (rat > 0.5_dp) THEN
         IF (ediff < 0.0_dp) THEN
            rad = step
         ELSE
            rad = step*0.75_dp
         END IF
      ELSE IF (rat > 0.25_dp) THEN
         IF (ediff < 0.0_dp) THEN
            rad = step*0.75_dp
         ELSE
            rad = step*0.5_dp
         END IF
      ELSE IF (ediff < 0.0_dp) THEN
         rad = step*0.5_dp
      ELSE
         rad = step*0.25_dp
      END IF

      rad = MAX(rad, min_trust)
      rad = MIN(rad, max_trust)
      CALL timestop(handle)

   END SUBROUTINE update_trust_rad

! **************************************************************************************************

! **************************************************************************************************
!> \brief ...
!> \param geo_section ...
!> \param hess_mat ...
!> \param logger ...
!> \param gopt_env Optimization coordinate system
!> \param matrix_method Stored matrix representation
! **************************************************************************************************
   SUBROUTINE write_bfgs_hessian(geo_section, hess_mat, logger, gopt_env, matrix_method)

      TYPE(section_vals_type), POINTER                   :: geo_section
      TYPE(cp_fm_type), INTENT(IN)                       :: hess_mat
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      INTEGER, INTENT(IN)                                :: matrix_method

      CHARACTER(LEN=*), PARAMETER :: routineN = 'write_bfgs_hessian'

      INTEGER                                            :: handle, hesunit, ndf
      REAL(KIND=dp), DIMENSION(3, 3)                     :: cell_frame

      CALL timeset(routineN, handle)
      CALL cp_fm_get_info(hess_mat, nrow_global=ndf)
      cell_frame = 0.0_dp
      IF (gopt_env%type_id == default_cell_method_id) cell_frame = gopt_env%cell_env%opt_to_input
      hesunit = cp_print_key_unit_nr(logger, geo_section, "BFGS%RESTART", &
                                     extension=".Hessian", file_form="UNFORMATTED", file_action="WRITE", &
                                     file_position="REWIND")
      IF (hesunit > 0) THEN
         WRITE (hesunit) bfgs_restart_magic, bfgs_restart_version, matrix_method, ndf, &
            gopt_env%type_id, gopt_env%h_ref, cell_frame
      END IF
      ! Store the native representation. Conversions occur only when reading a different METHOD.
      CALL cp_fm_write_unformatted(hess_mat, hesunit)
      CALL cp_print_key_finished_output(hesunit, logger, geo_section, "BFGS%RESTART")
      CALL timestop(handle)

   END SUBROUTINE write_bfgs_hessian

! **************************************************************************************************
!> \brief Constructs model Hessian as described in https://doi.org/10.1016/0009-2614(95)00646-L.
!> \param force_env ...
!> \param hess_mat ...
!> \author Florian Schiffmann
! **************************************************************************************************
   SUBROUTINE construct_initial_hess(force_env, hess_mat)

      TYPE(force_env_type), POINTER                      :: force_env
      TYPE(cp_fm_type), INTENT(IN)                       :: hess_mat

      INTEGER                                            :: i, iat_col, iat_row, iglobal, iind, j, &
                                                            jat_row, jglobal, jind, k, natom, &
                                                            ncol_local, nrow_local, z
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: at_row
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: d_ij, rho_ij
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: r_ij
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: fixed, local_data
      REAL(KIND=dp), DIMENSION(3, 3)                     :: alpha, r0
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(particle_list_type), POINTER                  :: particles

      CALL cite_reference(Lindh1995)

      CALL force_env_get(force_env=force_env, subsys=subsys, cell=cell)
      CALL cp_subsys_get(subsys, &
                         particles=particles)

      alpha = lindh_alpha
      r0 = lindh_r0

      CALL cp_fm_get_info(hess_mat, row_indices=row_indices, col_indices=col_indices, &
                          local_data=local_data, nrow_local=nrow_local, ncol_local=ncol_local)
      natom = particles%n_els
      ALLOCATE (at_row(natom))
      ALLOCATE (rho_ij(natom, natom))
      ALLOCATE (d_ij(natom, natom))
      ALLOCATE (r_ij(natom, natom, 3))
      ALLOCATE (fixed(3, natom))
      fixed = 1.0_dp
      CALL fix_atom_control(force_env, fixed)
      DO i = 1, 3
         CALL hess_mat%matrix_struct%para_env%min(fixed(i, :))
      END DO
      rho_ij = 0
      at_row = 3
      DO i = 1, natom
         CALL get_atomic_kind(atomic_kind=particles%els(i)%atomic_kind, z=z)
         IF (z <= 10) at_row(i) = 2
         IF (z <= 2) at_row(i) = 1
      END DO
      DO i = 2, natom
         iat_row = at_row(i)
         DO j = 1, i - 1
            jat_row = at_row(j)
            !pbc for a distance vector
            r_ij(j, i, :) = pbc(particles%els(i)%r, particles%els(j)%r, cell)
            r_ij(i, j, :) = -r_ij(j, i, :)
            d_ij(j, i) = NORM2(r_ij(j, i, :))
            d_ij(i, j) = d_ij(j, i)
            rho_ij(j, i) = EXP(alpha(jat_row, iat_row)*(r0(jat_row, iat_row)**2 - d_ij(j, i)**2))
            rho_ij(i, j) = rho_ij(j, i)
         END DO
      END DO
      DO i = 1, ncol_local
         iglobal = col_indices(i)
         iind = MOD(iglobal - 1, 3) + 1
         iat_col = (iglobal + 2)/3
         IF (iat_col > natom) CYCLE
         DO j = 1, nrow_local
            jglobal = row_indices(j)
            jind = MOD(jglobal - 1, 3) + 1
            iat_row = (jglobal + 2)/3
            IF (iat_row > natom) CYCLE
            IF (iat_row /= iat_col) THEN
               IF (d_ij(iat_row, iat_col) < lindh_cutoff) THEN
                  local_data(j, i) = local_data(j, i) + &
                                     angle_second_deriv(r_ij, d_ij, rho_ij, iind, jind, iat_col, iat_row, natom)
               END IF
            ELSE
               local_data(j, i) = local_data(j, i) + &
                                  angle_second_deriv(r_ij, d_ij, rho_ij, iind, jind, iat_col, iat_row, natom)
            END IF
            IF (iat_col /= iat_row) THEN
               IF (d_ij(iat_row, iat_col) < lindh_cutoff) THEN
                  local_data(j, i) = local_data(j, i) - &
                                     dist_second_deriv(r_ij(iat_col, iat_row, :), &
                                                       iind, jind, d_ij(iat_row, iat_col), rho_ij(iat_row, iat_col))
               END IF
            ELSE
               DO k = 1, natom
                  IF (k == iat_col) CYCLE
                  IF (d_ij(iat_row, k) < lindh_cutoff) THEN
                     local_data(j, i) = local_data(j, i) + &
                                        dist_second_deriv(r_ij(iat_col, k, :), &
                                                          iind, jind, d_ij(iat_row, k), rho_ij(iat_row, k))
                  END IF
               END DO
            END IF
            IF (fixed(jind, iat_row) < 0.5_dp .OR. fixed(iind, iat_col) < 0.5_dp) THEN
               local_data(j, i) = 0.0_dp
               IF (jind == iind .AND. iat_row == iat_col) local_data(j, i) = 1.0_dp
            END IF
         END DO
      END DO
      DEALLOCATE (fixed)
      DEALLOCATE (rho_ij)
      DEALLOCATE (d_ij)
      DEALLOCATE (r_ij)
      DEALLOCATE (at_row)

   END SUBROUTINE construct_initial_hess

! **************************************************************************************************
!> \brief Model Hessian for CELL_OPT in the atom positions and the cell variables: Lindh springs
!>        (Chem. Phys. Lett. 241, 423 (1995)) on bond lengths and bond angles, including bonds to
!>        periodic images. Soft cell directions, e.g. the stacking axis of a layered crystal, start
!>        with a small curvature.
!> \param gopt_env Optimization environment of CELL_OPT
!> \param hess_mat Hessian, zero on entry
! **************************************************************************************************
   SUBROUTINE construct_initial_hess_atoms_and_cell(gopt_env, hess_mat)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      TYPE(cp_fm_type), INTENT(IN)                       :: hess_mat

      CHARACTER(LEN=*), PARAMETER :: routineN = 'construct_initial_hess_atoms_and_cell'
      REAL(KIND=dp), PARAMETER                           :: min_spring = 1.0E-5_dp

      INTEGER :: handle, i, ia, iatom, ib, ibend, iglobal, info, j, jatom, jglobal, n1, n2, n3, &
         n_bend, n_bond, n_coord, natom, ncol_local, ndf, ndof_cell, nrow_local, z
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: at_row, col_local, partner, row_local
      INTEGER, DIMENSION(3)                              :: n_image
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: fixed_coord
      LOGICAL, DIMENSION(3)                              :: rigid_translation
      REAL(KIND=dp)                                      :: alpha, cos_ab, d2, kspring, r0, rc2, &
                                                            sin_ab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: blen, dq_dx, rho
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: bdir, fixed, frac_bond
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_hess
      REAL(KIND=dp), DIMENSION(3)                        :: axis, chain, d, frac, frac_ij
      REAL(KIND=dp), DIMENSION(3, 2)                     :: dangle_dbond_a, dangle_dbond_b, perp
      REAL(KIND=dp), DIMENSION(3, 3)                     :: dbond_dx_t
      REAL(KIND=dp), DIMENSION(n_slot)                   :: cell_component, cell_now
      REAL(KIND=dp), DIMENSION(n_slot, n_slot)           :: dcell_du
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(particle_list_type), POINTER                  :: particles

      CALL timeset(routineN, handle)

      CALL cite_reference(Lindh1995)
      CALL force_env_get(gopt_env%force_env, subsys=subsys, cell=cell)
      CALL cp_subsys_get(subsys, particles=particles)
      natom = particles%n_els
      n_coord = 3*natom
      ndof_cell = gopt_env%cell_env%manifold%ndof
      ndf = n_coord + ndof_cell
      ! transposed derivative of a bond vector with respect to the atom positions (given in the cell h_ref)
      dbond_dx_t(:, :) = MATMUL(TRANSPOSE(inv_3x3(gopt_env%h_ref)), TRANSPOSE(cell%hmat))

      ! derivative of the cell components AX, BX, BY, CX, CY, CZ with respect to the cell variables u at
      ! the current cell; with KEEP_VOLUME or KEEP_ANGLES it changes from cell to cell
      cell_now(:) = cell_manifold_pack_hmat(gopt_env%cell_env%opt_cell%hmat)
      dcell_du(:, :) = 0.0_dp
      DO i = 1, n_slot
         cell_component(:) = 0.0_dp
         cell_component(i) = 1.0_dp
         CALL cell_manifold_chart_pullback_grad(gopt_env%cell_env%manifold, cell_now, cell_component, &
                                                dcell_du(i, 1:ndof_cell), info)
         IF (info /= info_ok) THEN
            CALL cp_abort(__LOCATION__, &
                          "CELL_OPT: cannot compute the model Hessian of the constrained cell ("// &
                          TRIM(cell_manifold_status_label(info))//").")
         END IF
      END DO

      ! period of every atom in the Lindh table (1: H-He, 2: Li-Ne, 3: all heavier elements)
      ALLOCATE (at_row(natom))
      at_row(:) = 3
      DO iatom = 1, natom
         CALL get_atomic_kind(atomic_kind=particles%els(iatom)%atomic_kind, z=z)
         IF (z <= 10) at_row(iatom) = 2
         IF (z <= 2) at_row(iatom) = 1
      END DO

      ! periodic images within the longest bond of the Lindh table; lindh_stretch_factor*rho = min_spring at d**2 = rc2
      rc2 = MAXVAL(lindh_r0**2 + LOG(lindh_stretch_factor/min_spring)/lindh_alpha)
      n_image(:) = 0
      DO i = 1, 3
         IF (cell%perd(i) == 1) n_image(i) = CEILING(SQRT(rc2)*NORM2(cell%h_inv(i, :)))
      END DO
      ! upper bound of the number of bonds of one atom
      n_bond = natom*PRODUCT(2*n_image + 1)
      ALLOCATE (partner(n_bond), frac_bond(3, n_bond), bdir(3, n_bond), blen(n_bond), rho(n_bond))
      ALLOCATE (dq_dx(ndf))
      dq_dx(:) = 0.0_dp

      CALL cp_fm_get_info(hess_mat, row_indices=row_indices, col_indices=col_indices, &
                          local_data=local_hess, nrow_local=nrow_local, ncol_local=ncol_local)
      ! local row and column of every Hessian index, 0 if it is stored on another rank
      ALLOCATE (row_local(ndf), col_local(ndf))
      row_local(:) = 0
      col_local(:) = 0
      DO i = 1, nrow_local
         row_local(row_indices(i)) = i
      END DO
      DO j = 1, ncol_local
         col_local(col_indices(j)) = j
      END DO

      DO iatom = 1, natom
         ! bonds from iatom to all atoms and periodic images with a stretch spring of at least min_spring
         n_bond = 0
         DO jatom = 1, natom
            alpha = lindh_alpha(at_row(iatom), at_row(jatom))
            r0 = lindh_r0(at_row(iatom), at_row(jatom))
            rc2 = r0**2 + LOG(lindh_stretch_factor/min_spring)/alpha
            frac_ij = MATMUL(cell%h_inv, particles%els(jatom)%r - particles%els(iatom)%r)
            ! nearest image along the periodic directions only
            WHERE (cell%perd == 1) frac_ij = frac_ij - ANINT(frac_ij)
            DO n3 = -n_image(3), n_image(3)
               DO n2 = -n_image(2), n_image(2)
                  DO n1 = -n_image(1), n_image(1)
                     IF (jatom == iatom .AND. ALL([n1, n2, n3] == 0)) CYCLE
                     frac = frac_ij + REAL([n1, n2, n3], dp)
                     d = MATMUL(cell%hmat, frac)
                     d2 = SUM(d**2)
                     IF (d2 > rc2) CYCLE
                     n_bond = n_bond + 1
                     partner(n_bond) = jatom
                     frac_bond(:, n_bond) = frac
                     blen(n_bond) = SQRT(d2)
                     bdir(:, n_bond) = d/blen(n_bond)
                     rho(n_bond) = EXP(alpha*(r0**2 - d2))
                  END DO
               END DO
            END DO
         END DO

         ! bond stretching, half a spring per bond end: every bond is found from both of its atoms
         DO ia = 1, n_bond
            kspring = 0.5_dp*lindh_stretch_factor*rho(ia)
            CALL add_bond_vector_gradient(dq_dx, bdir(:, ia), iatom, partner(ia), frac_bond(:, ia), &
                                          dbond_dx_t, gopt_env%cell_env%opt_to_input, &
                                          dcell_du(:, 1:ndof_cell), n_coord)
            CALL add_spring_to_hessian(local_hess, row_local, col_local, kspring, dq_dx, &
                                       [iatom, partner(ia)], n_coord)
         END DO

         ! bending of the angle between the bonds ia and ib at iatom
         DO ia = 1, n_bond - 1
            DO ib = ia + 1, n_bond
               kspring = lindh_angle_factor*rho(ia)*rho(ib)
               IF (kspring < min_spring) CYCLE
               cos_ab = DOT_PRODUCT(bdir(:, ia), bdir(:, ib))
               IF (1.0_dp - cos_ab**2 >= lindh_denom_floor) THEN
                  n_bend = 1
                  sin_ab = SQRT(1.0_dp - cos_ab**2)
                  dangle_dbond_a(:, 1) = (cos_ab*bdir(:, ia) - bdir(:, ib))/(blen(ia)*sin_ab)
                  dangle_dbond_b(:, 1) = (cos_ab*bdir(:, ib) - bdir(:, ia))/(blen(ib)*sin_ab)
               ELSE
                  ! nearly linear angle: bending in two perpendicular planes through the chain direction,
                  ! which is the same line for both orders of the bonds ia and ib
                  n_bend = 2
                  chain(:) = bdir(:, ia) + SIGN(1.0_dp, cos_ab)*bdir(:, ib)
                  chain(:) = chain/NORM2(chain)
                  axis(:) = 0.0_dp
                  axis(MINLOC(ABS(chain), 1)) = 1.0_dp
                  perp(:, 1) = axis - DOT_PRODUCT(axis, chain)*chain
                  perp(:, 1) = perp(:, 1)/NORM2(perp(:, 1))
                  perp(:, 2) = vector_product(chain, perp(:, 1))
                  dangle_dbond_a(:, :) = perp/blen(ia)
                  dangle_dbond_b(:, :) = -SIGN(1.0_dp, cos_ab)*perp/blen(ib)
               END IF
               DO ibend = 1, n_bend
                  CALL add_bond_vector_gradient(dq_dx, dangle_dbond_a(:, ibend), iatom, partner(ia), &
                                                frac_bond(:, ia), dbond_dx_t, &
                                                gopt_env%cell_env%opt_to_input, &
                                                dcell_du(:, 1:ndof_cell), n_coord)
                  CALL add_bond_vector_gradient(dq_dx, dangle_dbond_b(:, ibend), iatom, partner(ib), &
                                                frac_bond(:, ib), dbond_dx_t, &
                                                gopt_env%cell_env%opt_to_input, &
                                                dcell_du(:, 1:ndof_cell), n_coord)
                  CALL add_spring_to_hessian(local_hess, row_local, col_local, kspring, dq_dx, &
                                             [iatom, partner(ia), partner(ib)], n_coord)
               END DO
            END DO
         END DO
      END DO

      ALLOCATE (fixed(3, natom), fixed_coord(ndf))
      fixed(:, :) = 1.0_dp
      CALL fix_atom_control(gopt_env%force_env, fixed)
      DO i = 1, 3
         CALL hess_mat%matrix_struct%para_env%min(fixed(i, :))
      END DO
      fixed_coord(:) = .FALSE.
      fixed_coord(1:n_coord) = RESHAPE(fixed < 0.5_dp, [n_coord])
      rigid_translation(:) = ALL(fixed > 0.5_dp, DIM=2)

      DO j = 1, ncol_local
         jglobal = col_indices(j)
         DO i = 1, nrow_local
            iglobal = row_indices(i)
            ! unit curvature for the rigid translations of all atoms; a direction with a fixed atom
            ! coordinate has no rigid translation
            IF (iglobal <= n_coord .AND. jglobal <= n_coord .AND. MOD(iglobal - jglobal, 3) == 0) THEN
               IF (rigid_translation(MOD(iglobal - 1, 3) + 1)) THEN
                  local_hess(i, j) = local_hess(i, j) + 1.0_dp/REAL(natom, dp)
               END IF
            END IF
            ! unit curvature for the fixed atom coordinates
            IF (fixed_coord(iglobal) .OR. fixed_coord(jglobal)) THEN
               local_hess(i, j) = 0.0_dp
               IF (iglobal == jglobal) local_hess(i, j) = 1.0_dp
            END IF
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE construct_initial_hess_atoms_and_cell

! **************************************************************************************************
!> \brief Adds to dq_dx the gradient of dq_dbond . d with respect to the positions of the atoms
!>        iatom and jatom and the cell variables; d = h*frac_bond is the bond vector.
!> \param dq_dx Gradient of an internal coordinate q over the atom positions and the cell variables
!> \param dq_dbond Derivative of q with respect to the bond vector
!> \param iatom Atom the bond starts from
!> \param jatom Atom the bond ends at
!> \param frac_bond Fractional bond vector s_j - s_i + R
!> \param dbond_dx_t Transposed derivative of the bond vector with respect to the atom positions
!> \param opt_to_input Rotation from the frame of the cell components AX, BX, BY, CX, CY, CZ to the input frame
!> \param dcell_du Derivative of the cell components with respect to the cell variables at the current cell
!> \param n_coord Number of atom coordinates (3 per atom); the cell variables follow
! **************************************************************************************************
   SUBROUTINE add_bond_vector_gradient(dq_dx, dq_dbond, iatom, jatom, frac_bond, dbond_dx_t, opt_to_input, &
                                       dcell_du, n_coord)
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: dq_dx
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: dq_dbond
      INTEGER, INTENT(IN)                                :: iatom, jatom
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: frac_bond
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: dbond_dx_t, opt_to_input
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: dcell_du
      INTEGER, INTENT(IN)                                :: n_coord

      REAL(KIND=dp), DIMENSION(3)                        :: dq_dbond_opt, dq_dr
      REAL(KIND=dp), DIMENSION(n_slot)                   :: dq_dcell

      dq_dr = MATMUL(dbond_dx_t, dq_dbond)
      dq_dx(3*iatom - 2:3*iatom) = dq_dx(3*iatom - 2:3*iatom) - dq_dr
      dq_dx(3*jatom - 2:3*jatom) = dq_dx(3*jatom - 2:3*jatom) + dq_dr
      ! derivative with respect to the cell components AX, BX, BY, CX, CY, CZ
      dq_dbond_opt = MATMUL(TRANSPOSE(opt_to_input), dq_dbond)
      dq_dcell(:) = cell_manifold_pack_hmat(SPREAD(dq_dbond_opt, 2, 3)*SPREAD(frac_bond, 1, 3))
      dq_dx(n_coord + 1:) = dq_dx(n_coord + 1:) + MATMUL(dq_dcell, dcell_du)

   END SUBROUTINE add_bond_vector_gradient

! **************************************************************************************************
!> \brief Adds the spring kspring*dq_dx*dq_dx^T of one bond length or bond angle q to the Hessian
!>        and sets dq_dx back to zero.
!> \param local_hess Local part of the distributed Hessian
!> \param row_local Local row of every Hessian index, 0 on another rank
!> \param col_local Local column of every Hessian index, 0 on another rank
!> \param kspring Spring constant [Ha/bohr^2 or Ha/rad^2]
!> \param dq_dx Gradient of q over the atom positions and the cell variables, zero on return
!> \param atoms Atoms of q (repeated atoms allowed)
!> \param n_coord Number of atom coordinates (3 per atom); the cell variables follow
! **************************************************************************************************
   SUBROUTINE add_spring_to_hessian(local_hess, row_local, col_local, kspring, dq_dx, atoms, n_coord)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: local_hess
      INTEGER, DIMENSION(:), INTENT(IN)                  :: row_local, col_local
      REAL(KIND=dp), INTENT(IN)                          :: kspring
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: dq_dx
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atoms
      INTEGER, INTENT(IN)                                :: n_coord

      INTEGER                                            :: i, icol, irow, j, n
      INTEGER, &
         DIMENSION(3*SIZE(atoms)+SIZE(dq_dx)-n_coord)    :: idx

      ! Hessian indices with a non-zero gradient: coordinates of the atoms of q and all cell variables
      n = 0
      DO i = 1, SIZE(atoms)
         IF (ANY(atoms(1:i - 1) == atoms(i))) CYCLE
         idx(n + 1:n + 3) = [3*atoms(i) - 2, 3*atoms(i) - 1, 3*atoms(i)]
         n = n + 3
      END DO
      DO i = n_coord + 1, SIZE(dq_dx)
         n = n + 1
         idx(n) = i
      END DO
      DO j = 1, n
         icol = col_local(idx(j))
         IF (icol == 0) CYCLE
         DO i = 1, n
            irow = row_local(idx(i))
            IF (irow == 0) CYCLE
            local_hess(irow, icol) = local_hess(irow, icol) + kspring*dq_dx(idx(i))*dq_dx(idx(j))
         END DO
      END DO
      dq_dx(idx(1:n)) = 0.0_dp

   END SUBROUTINE add_spring_to_hessian

! **************************************************************************************************
!> \brief ...
!> \param r1 ...
!> \param i ...
!> \param j ...
!> \param d ...
!> \param rho ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION dist_second_deriv(r1, i, j, d, rho) RESULT(deriv)
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: r1
      INTEGER, INTENT(IN)                                :: i, j
      REAL(KIND=dp), INTENT(IN)                          :: d, rho
      REAL(KIND=dp)                                      :: deriv

      deriv = lindh_stretch_factor*rho*(r1(i)*r1(j))/d**2
   END FUNCTION dist_second_deriv

! **************************************************************************************************
!> \brief ...
!> \param r_ij ...
!> \param d_ij ...
!> \param rho_ij ...
!> \param idir ...
!> \param jdir ...
!> \param iat_der ...
!> \param jat_der ...
!> \param natom ...
!> \return ...
! **************************************************************************************************
   FUNCTION angle_second_deriv(r_ij, d_ij, rho_ij, idir, jdir, iat_der, jat_der, natom) RESULT(deriv)
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: r_ij
      REAL(KIND=dp), DIMENSION(:, :)                     :: d_ij, rho_ij
      INTEGER                                            :: idir, jdir, iat_der, jat_der, natom
      REAL(KIND=dp)                                      :: deriv

      REAL(KIND=dp), PARAMETER                           :: rho_thre = 1.0E-5_dp

      INTEGER                                            :: i, iat, idr, j, jat, jdr
      REAL(KIND=dp)                                      :: d12, d23, d31, D_mat(3, 2), denom1, &
                                                            denom2, denom3, ka1, ka2, ka3, rho12, &
                                                            rho23, rho31, rsst1, rsst2, rsst3
      REAL(KIND=dp), DIMENSION(3)                        :: r12, r23, r31

      deriv = 0._dp
      IF (iat_der == jat_der) THEN
         DO i = 1, natom - 1
            IF (rho_ij(iat_der, i) < rho_thre) CYCLE
            DO j = i + 1, natom
               IF (rho_ij(iat_der, j) < rho_thre) CYCLE
               IF (i == iat_der .OR. j == iat_der) CYCLE
               IF (iat_der < i .OR. iat_der > j) THEN
                  r12 = r_ij(iat_der, i, :); r23 = r_ij(i, j, :); r31 = r_ij(j, iat_der, :)
                  d12 = d_ij(iat_der, i); d23 = d_ij(i, j); d31 = d_ij(j, iat_der)
                  rho12 = rho_ij(iat_der, i); rho23 = rho_ij(i, j); rho31 = rho_ij(j, iat_der)
               ELSE
                  r12 = r_ij(iat_der, j, :); r23 = r_ij(j, i, :); r31 = r_ij(i, iat_der, :)
                  d12 = d_ij(iat_der, j); d23 = d_ij(j, i); d31 = d_ij(i, iat_der)
                  rho12 = rho_ij(iat_der, j); rho23 = rho_ij(j, i); rho31 = rho_ij(i, iat_der)
               END IF
               ka1 = lindh_angle_factor*rho12*rho23; ka2 = lindh_angle_factor*rho23*rho31; ka3 = lindh_angle_factor*rho31*rho12
               rsst1 = DOT_PRODUCT(r12, r23); rsst2 = DOT_PRODUCT(r23, r31); rsst3 = DOT_PRODUCT(r31, r12)
               denom1 = 1.0_dp - rsst1**2/(d12**2*d23**2); denom2 = 1.0_dp - rsst2**2/(d23**2*d31**2)
               denom3 = 1.0_dp - rsst3**2/(d31**2*d12**2)
               denom1 = SIGN(1.0_dp, denom1)*MAX(ABS(denom1), lindh_denom_floor)
               denom2 = SIGN(1.0_dp, denom2)*MAX(ABS(denom2), lindh_denom_floor)
               denom3 = SIGN(1.0_dp, denom3)*MAX(ABS(denom3), lindh_denom_floor)
               D_mat(1, 1) = r23(idir)/(d12*d23) - rsst1*r12(idir)/(d12**3*d23)
               D_mat(1, 2) = r23(jdir)/(d12*d23) - rsst1*r12(jdir)/(d12**3*d23)
               D_mat(2, 1) = -r23(idir)/(d23*d31) + rsst2*r31(idir)/(d23*d31**3)
               D_mat(2, 2) = -r23(jdir)/(d23*d31) + rsst2*r31(jdir)/(d23*d31**3)
               D_mat(3, 1) = (r31(idir) - r12(idir))/(d31*d12) + rsst3*r31(idir)/(d31**3*d12) - &
                             rsst3*r12(idir)/(d31*d12**3)
               D_mat(3, 2) = (r31(jdir) - r12(jdir))/(d31*d12) + rsst3*r31(jdir)/(d31**3*d12) - &
                             rsst3*r12(jdir)/(d31*d12**3)
               IF (ABS(denom1) <= 0.011_dp) D_mat(1, 1) = 0.0_dp
               IF (ABS(denom2) <= 0.011_dp) D_mat(2, 1) = 0.0_dp
               IF (ABS(denom3) <= 0.011_dp) D_mat(3, 1) = 0.0_dp
               deriv = deriv + ka1*D_mat(1, 1)*D_mat(1, 2)/denom1 + &
                       ka2*D_mat(2, 1)*D_mat(2, 2)/denom2 + &
                       ka3*D_mat(3, 1)*D_mat(3, 2)/denom3

            END DO
         END DO
      ELSE
         DO i = 1, natom
            IF (i == iat_der .OR. i == jat_der) CYCLE
            IF (jat_der < iat_der) THEN
               iat = jat_der; jat = iat_der; idr = jdir; jdr = idir
            ELSE
               iat = iat_der; jat = jat_der; idr = idir; jdr = jdir
            END IF
            IF (jat < i .OR. iat > i) THEN
               r12 = r_ij(iat, jat, :); r23 = r_ij(jat, i, :); r31 = r_ij(i, iat, :)
               d12 = d_ij(iat, jat); d23 = d_ij(jat, i); d31 = d_ij(i, iat)
               rho12 = rho_ij(iat, jat); rho23 = rho_ij(jat, i); rho31 = rho_ij(i, iat)
            ELSE
               r12 = r_ij(iat, i, :); r23 = r_ij(i, jat, :); r31 = r_ij(jat, iat, :)
               d12 = d_ij(iat, i); d23 = d_ij(i, jat); d31 = d_ij(jat, iat)
               rho12 = rho_ij(iat, i); rho23 = rho_ij(i, jat); rho31 = rho_ij(jat, iat)
            END IF
            ka1 = lindh_angle_factor*rho12*rho23; ka2 = lindh_angle_factor*rho23*rho31; ka3 = lindh_angle_factor*rho31*rho12
            rsst1 = DOT_PRODUCT(r12, r23); rsst2 = DOT_PRODUCT(r23, r31); rsst3 = DOT_PRODUCT(r31, r12)
            denom1 = 1.0_dp - rsst1**2/(d12**2*d23**2); denom2 = 1.0_dp - rsst2**2/(d23**2*d31**2)
            denom3 = 1.0_dp - rsst3**2/(d31**2*d12**2)
            denom1 = SIGN(1.0_dp, denom1)*MAX(ABS(denom1), lindh_denom_floor)
            denom2 = SIGN(1.0_dp, denom2)*MAX(ABS(denom2), lindh_denom_floor)
            denom3 = SIGN(1.0_dp, denom3)*MAX(ABS(denom3), lindh_denom_floor)
            D_mat(1, 1) = r23(idr)/(d12*d23) - rsst1*r12(idr)/(d12**3*d23)
            D_mat(2, 1) = -r23(idr)/(d23*d31) + rsst2*r31(idr)/(d23*d31**3)
            D_mat(3, 1) = (r31(idr) - r12(idr))/(d31*d12) + rsst3*r31(idr)/(d31**3*d12) - &
                          rsst3*r12(idr)/(d31*d12**3)
            IF (jat < i .OR. iat > i) THEN
               D_mat(1, 2) = (r12(jdr) - r23(jdr))/(d12*d23) + rsst1*r12(jdr)/(d12**3*d23) - &
                             rsst1*r23(jdr)/(d12*d23**3)
               D_mat(2, 2) = r31(jdr)/(d23*d31) - rsst2*r23(jdr)/(d23**3*d31)
               D_mat(3, 2) = -r31(jdr)/(d31*d12) + rsst3*r12(jdr)/(d31*d12**3)
            ELSE
               D_mat(1, 2) = -r12(jdr)/(d12*d23) + rsst1*r23(jdr)/(d12*d23**3)
               D_mat(2, 2) = (r23(jdr) - r31(jdr))/(d23*d31) + rsst2*r23(jdr)/(d23**3*d31) - &
                             rsst2*r31(jdr)/(d23*d31**3)
               D_mat(3, 2) = r12(jdr)/(d31*d12) - rsst3*r31(jdr)/(d31**3*d12)
            END IF
            IF (ABS(denom1) <= 0.011_dp) D_mat(1, 1) = 0.0_dp
            IF (ABS(denom2) <= 0.011_dp) D_mat(2, 1) = 0.0_dp
            IF (ABS(denom3) <= 0.011_dp) D_mat(3, 1) = 0.0_dp

            deriv = deriv + ka1*D_mat(1, 1)*D_mat(1, 2)/denom1 + &
                    ka2*D_mat(2, 1)*D_mat(2, 2)/denom2 + &
                    ka3*D_mat(3, 1)*D_mat(3, 2)/denom3
         END DO
      END IF
      deriv = 0.25_dp*deriv

   END FUNCTION angle_second_deriv

END MODULE bfgs_optimizer
