!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2025 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Structures/types for Semiconductor Bloch Equations (SBE) code
!> \author Stepan Marek
!> \date 11.2025
! **************************************************************************************************
MODULE sbe_types
   USE kpoint_types, ONLY: kpoint_type, &
                           kpoint_create, &
                           kpoint_release, &
                           read_kpoint_section, &
                           kpoint_set_type, &
                           kpoint_set_release
   USE kpoint_methods, ONLY: kpoint_init_cell_index, &
                             read_kpoint_set
   USE kinds, ONLY: dp
   USE message_passing, ONLY: mp_para_env_type
   USE cp_control_types, ONLY: dft_control_type
   USE force_env_types, ONLY: force_env_type, &
                              force_env_get
   USE qs_environment_types, ONLY: qs_environment_type, &
                                   get_qs_env
   USE qs_neighbor_list_types, ONLY: neighbor_list_set_p_type
   USE cp_dbcsr_api, ONLY: dbcsr_p_type, &
                           dbcsr_get_info
   USE cell_types, ONLY: cell_type
   USE input_section_types, ONLY: section_vals_type, &
                                  section_vals_get_subs_vals, &
                                  section_vals_get, &
                                  section_vals_val_get
   USE post_scf_bandstructure_utils, ONLY: compute_xkp
   USE qs_mo_types, ONLY: mo_set_type
   USE qs_moments, ONLY: build_local_moment_matrix_rs_img
   USE moments_utils, ONLY: get_reference_point
   USE cp_log_handling, ONLY: cp_logger_get_default_io_unit, &
                              cp_logger_type, &
                              cp_get_default_logger
   USE physcon, ONLY: femtoseconds, evolt
   USE input_constants, ONLY: sbe_propagator_rk4, &
                              sbe_propagator_euler, &
                              sbe_kpoints_mpack, &
                              sbe_kpoints_kset, &
                              sbe_kpoints_kset_mpack, &
                              sbe_kpoints_general
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'sbe'

! **************************************************************************************************
!> \author Stepan Marek
!> \date 11.2025
! **************************************************************************************************
   TYPE sbe_env_type
      TYPE(kpoint_type), POINTER                         :: kpoints => NULL()
      INTEGER                                            :: local_nkp = 1, &
                                                            mepos = 0, &
                                                            integrand_nkp, &
                                                            kset_nkp
      INTEGER, DIMENSION(:,:), ALLOCATABLE               :: integrand_dist, & ! distribution of integrable kpoints
                                                            kset_dist ! distribution of k-resolved kpoints
      REAL(kind=dp), DIMENSION(:,:), POINTER             :: kset_xkp
      TYPE(dft_control_type), POINTER                    :: dft_control => NULL()
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
              POINTER                                    :: sab_all => NULL()
      REAL(kind=dp), DIMENSION(:,:,:,:), ALLOCATABLE     :: overlap_rs, &
                                                            ham_zero_rs, &! dim 1 : spins, dim 2 : rows, dim 3 : cols, dim 4 : images
                                                            moments_rs
      ! Propagation target - density matrix
      COMPLEX(kind=dp), DIMENSION(:,:,:,:), ALLOCATABLE  :: densmat, &  ! dim 1 : spins, dim 2 : rows, dim 3 : cols, dim 4 : local kpoints
                                                            densmat_next! dim 1 : spins, dim 2 : rows, dim 3 : cols, dim 4 : local kpoints
      INTEGER                                            :: n_ao = 0, &
                                                            n_images = 0, &
                                                            n_spin = 1, &
                                                            n_elec_ref = 0, & ! Equilibrium/reference number of electrons
                                                            unit_nr = 6, &
                                                            sim_nsteps = -1, &
                                                            sim_start = 0, &
                                                            sim_start_orig = 0, &
                                                            sim_step = 0, &
                                                            lwork
      INTEGER                                            :: propagator_method = sbe_propagator_rk4
      REAL(kind=dp)                                      :: sim_dt = 1.0e-3_dp / femtoseconds, &
                                                            sim_time = 0.0_dp, &
                                                            dephasing_time = 1.0e3_dp / femtoseconds, &
                                                            soothing_width = 25.0e-3_dp / evolt, &
                                                            delta_pulse_scale = 0.0_dp
      REAL(kind=dp), DIMENSION(3)                        :: field = 0.0_dp, &
                                                            vector_potential = 0.0_dp, &
                                                            field_next = 0.0_dp, &
                                                            vector_potential_next = 0.0_dp, &
                                                            xkp_shift = 0.0_dp ! In the units of b-vector
      REAL(kind=dp), DIMENSION(4,3)                      :: vector_potential_ks ! for RK4 staging TODO : on-demand allocation?
      INTEGER, DIMENSION(3)                              :: delta_pulse_direction = 0.0_dp
      LOGICAL                                            :: apply_delta_pulse = .FALSE.
      REAL(kind=dp), DIMENSION(3,3)                      :: hmat = 0.0_dp
      REAL(kind=dp), DIMENSION(:), ALLOCATABLE           :: time_trace, &
                                                            eigrwork
      REAL(kind=dp), DIMENSION(:,:), ALLOCATABLE         :: eigvals
      COMPLEX(kind=dp), DIMENSION(:,:), ALLOCATABLE      :: occ_numbers
      COMPLEX(kind=dp), DIMENSION(:,:,:), POINTER        :: band_occupations => NULL(), &
                                                            gathered_occupations => NULL()
      COMPLEX(kind=dp), DIMENSION(:), ALLOCATABLE        :: eigwork
      COMPLEX(kind=dp), DIMENSION(:,:), ALLOCATABLE      :: damping, &
                                                            overlap_kp, &
                                                            inv_overlap_kp, &
                                                            grad_work ! dim 1 : rows, dim 2 : cols
      COMPLEX(kind=dp), DIMENSION(:,:,:), ALLOCATABLE    :: damping_work, & ! dim 1 : work index, dim 2 : rows, dim 3 : cols
                                                            densmat_work, & ! dim 1 : work index, dim 2 : rows, dim 3 : cols
                                                            ham_zero_kp, & ! dim 1 : spins, dim 2 : rows, dim 3 : cols
                                                            ham_kp, & ! dim 1 : spins, dim 2 : rows, dim 3 : cols
                                                            eigvectors, & ! dim 1 : spins, dim 2 : rows, dim 3 : cols
                                                            moments_kp, & ! dim 1 : direction, dim 2 : rows, dim 3 : cols
                                                            overlap_grad ! dim 1 : direction, dim 2 : rows, dim 3 : cols
      TYPE(section_vals_type), POINTER                   :: field_section, &
                                                            occ_kp_section, &
                                                            ham_rs_restart_section, &
                                                            bandstructure_section, &
                                                            occ_section, &
                                                            current_section, &
                                                            run_info_section
   END TYPE sbe_env_type

   PUBLIC :: sbe_env_type, &
             init_sbe_env, &
             release_sbe_env, &
             get_moments_rs_dbcsr, &
             ikp_in_dist
CONTAINS
! **************************************************************************************************
!> \brief Initializes the sbe_env - allocates objects and retrieves parameters from DFT
!> \param sbe_env null pointer to the sbe_env type, which will be allocated and filled
!> \param force_env pointer to the force env type, which contains data from the DFT run
!> \author Stepan Marek
!> \date 11.2025
! **************************************************************************************************
   SUBROUTINE init_sbe_env(sbe_env, force_env)
      TYPE(sbe_env_type), POINTER                        :: sbe_env
      TYPE(force_env_type), POINTER                      :: force_env
      CHARACTER(len=*), PARAMETER                        :: routineN="init_sbe_env"
      INTEGER                                            :: handle, &
                                                            i, &
                                                            info, &
                                                            kp_scheme_i, &
                                                            kset_local
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(dbcsr_p_type), DIMENSION(:,:), POINTER        :: matrix_s_kp, &
                                                            matrix_ks_kp
      TYPE(cell_type), POINTER                           :: cell
      TYPE(section_vals_type), POINTER                   :: force_input, &
                                                            hfx_section
      REAL(kind=dp)                                      :: efficiency
      TYPE(cp_logger_type), POINTER                      :: logger
      LOGICAL                                            :: do_hfx

      CALL timeset(routineN, handle)

      ! Allocation done in this routine, release done in separate routine
      IF (ASSOCIATED(sbe_env)) THEN
         CALL cp_abort(__LOCATION__, "init_sbe_env expects uninitialized pointer to sbe_env.")
      END IF

      ALLOCATE (sbe_env)

      ! Start with kpoints allocation
      CALL force_env_get(force_env, qs_env=qs_env, input=force_input)
      CALL get_qs_env(qs_env, para_env=para_env, dft_control=dft_control, cell=cell)
      ! If kp_hfx, use sab_kp_nosym, otherwise use sab_all
      hfx_section => section_vals_get_subs_vals(force_input, "DFT%XC%HF")
      CALL section_vals_get(hfx_section, explicit=do_hfx)
      IF ( do_hfx ) THEN
         CALL get_qs_env(qs_env, sab_kp_nosym=sbe_env%sab_all)
      ELSE
         CALL get_qs_env(qs_env, sab_all=sbe_env%sab_all)
      END IF
      ! Save the output sections
      sbe_env%field_section => section_vals_get_subs_vals(force_input, "DFT%REAL_TIME_PROPAGATION%PRINT%FIELD")
      sbe_env%occ_section => section_vals_get_subs_vals(force_input, "DFT%REAL_TIME_PROPAGATION%PRINT%OCCUPATIONS_MO")
      sbe_env%occ_kp_section => section_vals_get_subs_vals(force_input, "DFT%REAL_TIME_PROPAGATION%PRINT%OCCUPATIONS_KP")
      sbe_env%current_section => section_vals_get_subs_vals(force_input, "DFT%REAL_TIME_PROPAGATION%PRINT%CURRENT_INT")
      sbe_env%ham_rs_restart_section => section_vals_get_subs_vals(force_input, "DFT%REAL_TIME_PROPAGATION%PRINT%RESTART_HAM")
      sbe_env%bandstructure_section => section_vals_get_subs_vals(force_input, "DFT%REAL_TIME_PROPAGATION%PRINT%BANDSTRUCTURE")
      sbe_env%run_info_section => section_vals_get_subs_vals(force_input, "DFT%REAL_TIME_PROPAGATION%PRINT%PROGRAM_RUN_INFO")
      ! Save dft_control pointer - necessary for make_field during propagation
      sbe_env%dft_control => dft_control
      ! Save cell - need for k-gradient construction during propagation
      sbe_env%hmat = cell%hmat

      ! Initialize kpoints
      CALL kpoint_create(sbe_env%kpoints)
      ! Populate the rs_to_kp required data
      CALL kpoint_init_cell_index(sbe_env%kpoints, sbe_env%sab_all, para_env, sbe_env%n_images)
      ! Register para_env with kpoint
      sbe_env%kpoints%para_env => para_env
      CALL para_env%retain()

      ! Create kpoint grid and distribution
      CALL create_kpoint_grid(sbe_env, force_input, efficiency)

      ! mepos saved in 1-indexing
      sbe_env%mepos = sbe_env%kpoints%para_env%mepos + 1

      ! local kpoints serviced are based on the overall kp_dist
      sbe_env%local_nkp = sbe_env%kpoints%kp_dist(2, sbe_env%mepos) - &
                          sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1

      ! Allocate space for k-resolved occupations
      ! Need to get n_ao and n_spin already here
      CALL get_qs_env(qs_env, matrix_s_kp=matrix_s_kp, matrix_ks_kp=matrix_ks_kp)
      CALL dbcsr_get_info(matrix_s_kp(1,1)%matrix, nfullrows_total=sbe_env%n_ao)
      sbe_env%n_spin = SIZE(matrix_ks_kp, 1)

      ! Need local occupation storage on all ranks
      ! TODO : Might need to do some memory tricks for unequal kpoint distribution
      kset_local = sbe_env%kset_dist(2,sbe_env%mepos) - sbe_env%kset_dist(1,sbe_env%mepos) + 1
      ALLOCATE (sbe_env%band_occupations(kset_local, sbe_env%n_spin, sbe_env%n_ao), & ! Local kpoints
         source=CMPLX(0.0, 0.0, kind=dp))
      IF (sbe_env%unit_nr > 0) THEN
         ALLOCATE (sbe_env%gathered_occupations(sbe_env%kset_nkp, sbe_env%n_spin, sbe_env%n_ao), &
            source=CMPLX(0.0, 0.0, kind=dp))
      ELSE
         ! Allocate empty gather storage, needed for functional gather
         ALLOCATE (sbe_env%gathered_occupations(0,0,0))
      END IF

      logger => cp_get_default_logger()
      sbe_env%unit_nr = cp_logger_get_default_io_unit(logger)
      ! Print info about kpoint distribution efficiency
      IF (sbe_env%unit_nr > 0) THEN
         WRITE (sbe_env%unit_nr, "(A36,F42.2,A2)") " SBE| Kpoint work balance efficiency", 100.0_dp * efficiency, " %"
         DO i=1, sbe_env%kpoints%para_env%num_pe
            WRITE (sbe_env%unit_nr, "(A11,I4,A13,I38,I4,A6,I4)") " SBE| Task ", i-1, &
               " kpoint range", sbe_env%kpoints%kp_dist(1,i), &
               sbe_env%kpoints%kp_dist(2,i), " total", &
               sbe_env%kpoints%kp_dist(2,i) - sbe_env%kpoints%kp_dist(1,i) + 1
            ! If dual grids are used, report grid contributions per rank
            IF (kp_scheme_i == sbe_kpoints_kset_mpack) THEN
               WRITE (sbe_env%unit_nr, "(A11,I4,A10,I41,I4,A6,I4)") " SBE| Task ", i-1, &
                  " grid part", sbe_env%integrand_dist(1,i), &
                  sbe_env%integrand_dist(2,i), " total", &
                  sbe_env%integrand_dist(2,i) - sbe_env%integrand_dist(1,i) + 1
               WRITE (sbe_env%unit_nr, "(A11,I4,A10,I41,I4,A6,I4)") " SBE| Task ", i-1, &
                  " kset part", sbe_env%kset_dist(1,i), &
                  sbe_env%kset_dist(2,i), " total", &
                  sbe_env%kset_dist(2,i) - sbe_env%kset_dist(1,i) + 1
            END IF
         END DO
      END IF
      ! Print out info about kpoints themselves
      ! TODO : Separate into new PRINT section or not?
      IF (sbe_env%unit_nr > 0) THEN
         DO i=1,sbe_env%kpoints%nkp
            WRITE (sbe_env%unit_nr, "(A12,I8,E20.8E3,E20.8E3,E20.8E3)") &
               " SBE| Kpoint", i, sbe_env%kpoints%xkp(:,i)
         END DO
      END IF

      ! Continue with allocation of rs-matrices (these are defined on full, non-symmetric grid)
      ALLOCATE (sbe_env%overlap_rs(1, sbe_env%n_ao, sbe_env%n_ao, sbe_env%n_images), source=0.0_dp)
      ALLOCATE (sbe_env%ham_zero_rs(sbe_env%n_spin, sbe_env%n_ao, sbe_env%n_ao, sbe_env%n_images), source=0.0_dp)
      ALLOCATE (sbe_env%moments_rs(3, sbe_env%n_ao, sbe_env%n_ao, sbe_env%n_images), source=0.0_dp)

      ! Allocate k-matrices
      ALLOCATE (sbe_env%overlap_kp(sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ALLOCATE (sbe_env%inv_overlap_kp(sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ALLOCATE (sbe_env%ham_zero_kp(sbe_env%n_spin, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ALLOCATE (sbe_env%ham_kp(sbe_env%n_spin, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ALLOCATE (sbe_env%moments_kp(3, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ALLOCATE (sbe_env%overlap_grad(3, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ! Allocate density matrix
      ALLOCATE (sbe_env%densmat(sbe_env%n_spin, sbe_env%n_ao, &
                sbe_env%n_ao, sbe_env%local_nkp), source=CMPLX(0.0, 0.0, kind=dp))
      ALLOCATE (sbe_env%densmat_next(sbe_env%n_spin, sbe_env%n_ao, &
                sbe_env%n_ao, sbe_env%local_nkp), source=CMPLX(0.0, 0.0, kind=dp))
      ! TODO : Different numbers for different propagators - we start with euler/RK4, which is determined by RK4
      ! RK4 requires 4, Euler requires 1, damping requires ...
      ! Also used by current, which requires 4
      ALLOCATE (sbe_env%densmat_work(4, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ! Allocate space for eigenvalues
      ALLOCATE (sbe_env%eigvals(sbe_env%n_spin, sbe_env%n_ao), source=0.0_dp)
      ALLOCATE (sbe_env%eigvectors(sbe_env%n_spin, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ! Allocate work for diagonalization routines
      ! Get the lwork by workspace query
      ALLOCATE (sbe_env%eigrwork(3*sbe_env%n_ao - 2), source=0.0_dp)
      ! Execute the workspace query
      CALL ZHEGV(1, 'V', 'U', sbe_env%n_ao, sbe_env%ham_zero_kp(1, :, :), &
                 sbe_env%n_ao, sbe_env%overlap_kp(:, :), sbe_env%n_ao, &
                 sbe_env%eigvals(1,:), sbe_env%eigvals(1,:), -1, sbe_env%eigrwork, info)
      IF (info /= 0) THEN
         CPABORT("Could not get preffered size of LWORK for ZHEGV.")
      END IF
      sbe_env%lwork = int(sbe_env%eigvals(1,1))
      ALLOCATE (sbe_env%eigwork(sbe_env%lwork), source=CMPLX(0.0, 0.0, kind=dp))
      ! Allocate damping term - per spin+kpoint basis
      ALLOCATE (sbe_env%damping(sbe_env%n_ao,sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))
      ALLOCATE (sbe_env%damping_work(2,sbe_env%n_ao,sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))

      ! Workspace for the overlap gradient term (need to accumulate before 3-multiplications to get the result
      ALLOCATE (sbe_env%grad_work(sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))

      ! Allocate occupation numbers
      ! TODO : Only when output required?
      ALLOCATE (sbe_env%occ_numbers(sbe_env%n_spin, sbe_env%n_ao), source=CMPLX(0.0, 0.0, kind=dp))

      ! Get the other parameters for the simulation - time, number of steps etc
      CALL section_vals_val_get(force_env%root_section, "MOTION%MD%TIMESTEP", r_val=sbe_env%sim_dt)
      CALL section_vals_val_get(force_env%root_section, "MOTION%MD%STEPS", i_val=sbe_env%sim_nsteps)
      CALL section_vals_val_get(force_env%root_section, "MOTION%MD%STEP_START_VAL", i_val=sbe_env%sim_start)
      sbe_env%sim_start_orig = sbe_env%sim_start

      ! Propagator method
      CALL section_vals_val_get(force_input, "DFT%REAL_TIME_PROPAGATION%SBE%PROPAGATOR", &
                                i_val=sbe_env%propagator_method)
      IF (sbe_env%unit_nr > 0) THEN
         WRITE (sbe_env%unit_nr, "(A16)", advance="no") " SBE| Propagator"
         SELECT CASE(sbe_env%propagator_method)
         CASE (sbe_propagator_rk4)
            WRITE(sbe_env%unit_nr, "(A64)") "RK4"
         CASE (sbe_propagator_euler)
            WRITE(sbe_env%unit_nr, "(A64)") "EULER"
         END SELECT
      END IF

      ! Phenomenological dephasing time
      CALL section_vals_val_get(force_input, "DFT%REAL_TIME_PROPAGATION%SBE%DEPHASING_TIME", &
                                r_val=sbe_env%dephasing_time)
      CALL section_vals_val_get(force_input, "DFT%REAL_TIME_PROPAGATION%SBE%SOOTHING_WIDTH", &
                                r_val=sbe_env%soothing_width)
      IF (sbe_env%unit_nr > 0) WRITE(sbe_env%unit_nr, "(A20,E60.8E3)") &
         " SBE| Dephasing time", sbe_env%dephasing_time * femtoseconds
      IF (sbe_env%unit_nr > 0) WRITE(sbe_env%unit_nr, "(A20,E60.8E3)") &
         " SBE| Soothing width", sbe_env%soothing_width * evolt

      ! Allocate time
      ALLOCATE (sbe_env%time_trace(sbe_env%sim_nsteps - sbe_env%sim_start + 1), source=0.0_dp)

      ! Get the delta-kick configuration
      sbe_env%apply_delta_pulse = dft_control%rtp_control%apply_delta_pulse
      sbe_env%delta_pulse_direction(:) = dft_control%rtp_control%delta_pulse_direction(:)
      sbe_env%delta_pulse_scale = dft_control%rtp_control%delta_pulse_scale
      ! TODO : Change the scale/direction by cell dimensions? Done in TDDFT... But probably only relevant for length gauge
      IF (sbe_env%unit_nr > 0) THEN
         IF (sbe_env%apply_delta_pulse) THEN
            WRITE (sbe_env%unit_nr, "(A23,L57)") " SBE| Apply delta pulse", .TRUE.
            WRITE (sbe_env%unit_nr, "(A27,I45,I4,I4)") &
               " SBE| Delta pulse direction", sbe_env%delta_pulse_direction(:)
            WRITE (sbe_env%unit_nr, "(A23,E57.3E3)") " SBE| Delta pulse scale", sbe_env%delta_pulse_scale
         ELSE
            WRITE (sbe_env%unit_nr, "(A23,L57)") " SBE| Apply delta pulse", .FALSE.
         END IF
      END IF

      ! Log the equilibrium number of electrons
      CALL get_qs_env(qs_env, mos=mos)
      DO i=1, sbe_env%n_spin
         sbe_env%n_elec_ref = sbe_env%n_elec_ref + mos(i)%nelectron
      END DO

      CALL timestop(handle)
   END SUBROUTINE init_sbe_env
! **************************************************************************************************
!> \brief Deallocates the memory and the structure
!> \param sbe_env pointer to the existing sbe_env structure
!> \author Stepan Marek
!> \date 11.2025
! **************************************************************************************************
   SUBROUTINE release_sbe_env(sbe_env)
      TYPE(sbe_env_type), POINTER                        :: sbe_env

      CPASSERT(ASSOCIATED(sbe_env))

      DEALLOCATE (sbe_env%kset_xkp)
      DEALLOCATE (sbe_env%kset_dist)

      DEALLOCATE (sbe_env%integrand_dist)
      CALL kpoint_release(sbe_env%kpoints)

      DEALLOCATE (sbe_env%overlap_rs)
      DEALLOCATE (sbe_env%overlap_kp)
      DEALLOCATE (sbe_env%inv_overlap_kp)
      DEALLOCATE (sbe_env%overlap_grad)

      DEALLOCATE (sbe_env%ham_zero_rs)
      DEALLOCATE (sbe_env%ham_zero_kp)
      DEALLOCATE (sbe_env%ham_kp)

      DEALLOCATE (sbe_env%band_occupations)
      DEALLOCATE (sbe_env%gathered_occupations)

      DEALLOCATE (sbe_env%moments_rs)
      DEALLOCATE (sbe_env%moments_kp)

      DEALLOCATE (sbe_env%time_trace)

      DEALLOCATE (sbe_env%densmat)
      DEALLOCATE (sbe_env%densmat_next)

      DEALLOCATE (sbe_env%densmat_work)

      DEALLOCATE (sbe_env%eigvals)
      DEALLOCATE (sbe_env%eigwork)
      DEALLOCATE (sbe_env%eigrwork)
      DEALLOCATE (sbe_env%eigvectors)

      DEALLOCATE (sbe_env%damping)
      DEALLOCATE (sbe_env%damping_work)

      DEALLOCATE (sbe_env%grad_work)

      DEALLOCATE (sbe_env%occ_numbers)

      ! Finish by deallocating the pointer itself
      DEALLOCATE (sbe_env)
   END SUBROUTINE release_sbe_env
! **************************************************************************************************
!> \brief Create the kpoint grid -- decide on scheme, prepare xkp and distribute among MPI ranks
!> \param sbe_env SBE Environment, with loaded input sections
!> \param force_input Input of the force eval section
!> \author Stepan Marek
!> \date 12.2026
! **************************************************************************************************
   SUBROUTINE create_kpoint_grid(sbe_env, force_input, efficiency)
      TYPE(sbe_env_type), POINTER, INTENT(INOUT)         :: sbe_env
      TYPE(section_vals_type), POINTER, INTENT(IN)       :: force_input
      REAL(kind=dp), INTENT(OUT)                         :: efficiency
      TYPE(section_vals_type), POINTER                   :: kp_section
      INTEGER                                            :: kp_scheme_i, &
                                                            i, j, k
      INTEGER, DIMENSION(:), POINTER                     :: mpack_dim
      REAL(kind=dp), DIMENSION(:), POINTER               :: general_xwkp
      REAL(kind=dp), DIMENSION(:,:), POINTER             :: mpack_xkp
      REAL(kind=dp), DIMENSION(:), ALLOCATABLE           :: mpack_wkp, &
                                                            kset_wkp
      TYPE(kpoint_set_type), DIMENSION(:), ALLOCATABLE   :: kp_sets

      ! Start by getting the info about kpoints
      kp_section => section_vals_get_subs_vals(force_input, "DFT%REAL_TIME_PROPAGATION%SBE%KPOINTS")
      CALL section_vals_val_get(kp_section, "SCHEME", i_val=kp_scheme_i)
      ! The scheme uses binary flag system
      !  - mpack has number 1( = 2^0)
      !  - kset has number 2( = 2^1)
      ! Whether a given set is used is determined by IAND(flag, feature) == feature
      !  - e.g. flag 3 implies both kset and mpack
      SELECT CASE (kp_scheme_i)
         CASE (sbe_kpoints_mpack)
            sbe_env%kpoints%kp_scheme = "MONKHORST-PACK"
         CASE (sbe_kpoints_kset)
            ! For compatibility, use GENERAL
            ! TODO : Maybe do integers here as well?
            sbe_env%kpoints%kp_scheme = "GENERAL"
         CASE (sbe_kpoints_kset_mpack)
            ! Do both general and mpack kpoints -- grid kpoints are always before set kpoints
            sbe_env%kpoints%kp_scheme = "MPACK+SET"
         CASE (sbe_kpoints_general)
            ! Explicitly specified points and weights
            sbe_env%kpoints%kp_scheme = "GENERAL"
         CASE DEFAULT
            CPABORT("Unknown kpoint set scheme")
      END SELECT

      ! From now on, the kpoint scheme is verified correct
      ! Depending on whether set is requested or not, allocate xkp and wkp

      ! Monkhorst-Pack grid
      NULLIFY (mpack_dim)
      IF (IAND(kp_scheme_i, sbe_kpoints_mpack) == sbe_kpoints_mpack) THEN
         ! Read the dimensions
         CALL section_vals_val_get(kp_section, "GRID", i_vals=mpack_dim)

         ! This is setup but not used typically
         sbe_env%kpoints%nkp_grid(:) = mpack_dim(:)

         ! Actual xkp+wkp calculation
         sbe_env%integrand_nkp = PRODUCT(mpack_dim)
         NULLIFY (mpack_xkp)
         ALLOCATE (mpack_xkp(3,sbe_env%integrand_nkp), source=0.0_dp)
         ! This routine requires a pointer
         CALL compute_xkp(mpack_xkp, 1, SIZE(mpack_xkp, 2), mpack_dim)
         ! Equal weight for all points
         ALLOCATE (mpack_wkp(SIZE(mpack_xkp, 2)))
         mpack_wkp(:) = 1.0_dp/REAL(SIZE(mpack_xkp, 2), kind=dp)

      ELSE IF (IAND(kp_scheme_i, sbe_kpoints_general) == sbe_kpoints_general) THEN
         ! Get the number of kpoints
         CALL section_vals_val_get(kp_section, "KPOINT", n_rep_val=sbe_env%integrand_nkp)

         ! Allocate xkp and wkp array
         NULLIFY (mpack_xkp)
         ALLOCATE (mpack_xkp(3,sbe_env%integrand_nkp), source=0.0_dp)
         ! Allocatable, no need to nullify
         ! TODO : Pointer vs. allocatable?
         ALLOCATE (mpack_wkp(sbe_env%integrand_nkp))

         DO i=1, sbe_env%integrand_nkp
            ! Get the pointer to the values
            CALL section_vals_val_get(kp_section, "KPOINT", i_rep_val=i, &
               r_vals=general_xwkp)
            mpack_xkp(1:3,i) = general_xwkp(1:3)
            mpack_wkp(i) = general_xwkp(4)
         END DO

      ELSE
         ! Empty grid
         sbe_env%kpoints%nkp_grid(:) = 0
         sbe_env%integrand_nkp = 0
         NULLIFY (mpack_xkp)
         ALLOCATE (mpack_xkp(3,0))
         ALLOCATE (mpack_wkp(0))
      END IF

      ! Kset -- can be done alongside or instead of mpack
      IF (IAND(kp_scheme_i, sbe_kpoints_kset) == sbe_kpoints_kset) THEN
         ! Get the definitions
         CALL read_kpoint_set(section_vals_get_subs_vals(kp_section, "KPOINT_SET"), &
            kp_sets, sbe_env%hmat)
         sbe_env%kset_nkp = 0
         DO i=1, SIZE(kp_sets, 1)
            sbe_env%kset_nkp = sbe_env%kset_nkp + &
               kp_sets(i)%n_segments * kp_sets(i)%nkp + 1
         END DO
         NULLIFY (sbe_env%kset_xkp)
         ALLOCATE (sbe_env%kset_xkp(3,sbe_env%kset_nkp), source=0.0_dp)
         ! By default, no integration, so no kpoint weight
         ALLOCATE (kset_wkp(sbe_env%kset_nkp), source=0.0_dp)
         ! Copy + union the segments
         DO i=1, SIZE(kp_sets, 1)
            DO j=1, kp_sets(i)%n_segments
               IF (j==1) sbe_env%kset_xkp(:,1) = kp_sets(i)%xkp(:, 1, 1)
               ! For all segments, we iterate up to last, which is nkp+1
               DO k=2, kp_sets(i)%nkp+1
                  sbe_env%kset_xkp(:,kp_sets(i)%nkp*(j-1) + k) = &
                     kp_sets(i)%xkp(:, k, j)
               END DO
            END DO
         END DO
         CALL kpoint_set_release(kp_sets)
      ELSE
         ! Empty kset
         sbe_env%kset_nkp = 0
         NULLIFY (sbe_env%kset_xkp)
         ALLOCATE (sbe_env%kset_xkp(3,0))
         ALLOCATE (kset_wkp(0))
      END IF

      ! Calculate the distribution
      CALL sbe_create_kpoint_dist(sbe_env%kpoints, sbe_env%integrand_dist, sbe_env%kset_dist, & ! Outputs
                                      mpack_xkp, sbe_env%kset_xkp, mpack_wkp, kset_wkp, & ! Inputs
                                      efficiency) ! Efficiency report

      DEALLOCATE (kset_wkp)
      DEALLOCATE (mpack_xkp)
      DEALLOCATE (mpack_wkp)
   END SUBROUTINE create_kpoint_grid
! **************************************************************************************************
!> \brief Calculates the kpoint distribution - tries put equal number of kpoints on each MPI rank
!> \param kpoints kpoint_type structure, populated here
!> \param mpack_dist piece-wise contiguous distribution of grid kpoints, allocated here
!> \param kset_dist piece-wise contiguous distribution of kset kpoints, allocated here
!> \param mpack_xkp Coordinates of kpoints on the grid
!> \param kset_xkp Coordinates of kpoints in the set
!> \param mpack_wkp Weights of kpoints on the grid
!> \param kset_wkp Weights of kpoints in the set
!> \param efficiency_opt reports optional efficiency (actual work/(num_pe * max_work_per_pe))
!> \author Stepan Marek
!> \date 10.2026
! **************************************************************************************************
   SUBROUTINE sbe_create_kpoint_dist(kpoints, mpack_dist, kset_dist, &
         mpack_xkp, kset_xkp, mpack_wkp, kset_wkp, efficiency_opt)
      TYPE(kpoint_type), POINTER, INTENT(INOUT)          :: kpoints
      INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(OUT)  :: mpack_dist, &
                                                            kset_dist
      REAL(kind=dp), DIMENSION(:,:), INTENT(IN)          :: mpack_xkp, &
                                                            kset_xkp
      REAL(kind=dp), DIMENSION(:), INTENT(IN)            :: mpack_wkp, &
                                                            kset_wkp
      REAL(kind=dp), INTENT(OUT), OPTIONAL               :: efficiency_opt
      INTEGER                                            :: mpack_nkp, &
                                                            kset_nkp, &
                                                            num_pe, &
                                                            mpack_per_rank, &
                                                            kset_per_rank, &
                                                            mpack_remainder, &
                                                            kset_remainder, &
                                                            i, rank_size, prev_end, &
                                                            mpack_rank_size, &
                                                            kset_rank_size, &
                                                            current_rank, &
                                                            mpack_i, kset_i, &
                                                            max_per_rank

      ! Get dimensions
      num_pe = kpoints%para_env%num_pe
      mpack_nkp = SIZE(mpack_xkp, 2)
      kset_nkp = SIZE(kset_xkp, 2)

      ! Mpack minimal per rank
      mpack_per_rank = mpack_nkp / num_pe
      mpack_remainder = MODULO(mpack_nkp, num_pe)
      ! Kset minimal per rank
      kset_per_rank = kset_nkp / num_pe
      kset_remainder = MODULO(kset_nkp, num_pe)

      ! Set already known parameters for kpoints
      kpoints%nkp = mpack_nkp + kset_nkp
      ! By default, no kpoints at each rank -- this corresponds to the following limits
      ALLOCATE (kpoints%kp_dist(2, num_pe), source=-2)
      kpoints%kp_dist(1,:) = -1
      ALLOCATE (mpack_dist(2, num_pe), source=-2)
      mpack_dist(1,:) = -1
      ALLOCATE (kset_dist(2, num_pe), source=-2)
      kset_dist(1,:) = -1

      prev_end = 0
      DO i=1, num_pe
         ! Determine the size for current rank
         ! Start with mpack contribution
         mpack_rank_size = mpack_per_rank
         IF (i <= mpack_remainder) mpack_rank_size = mpack_rank_size + 1
         IF (mpack_rank_size > 0) THEN
            mpack_dist(1,i) = prev_end + 1
            mpack_dist(2,i) = prev_end + mpack_rank_size
         END IF

         ! Continue with kset contribution
         ! Remainder added in opposite direction
         kset_rank_size = kset_per_rank
         IF (i > num_pe - kset_remainder) kset_rank_size = kset_rank_size + 1
         IF (kset_rank_size > 0) THEN
            kset_dist(1,i) = prev_end + mpack_rank_size + 1
            kset_dist(2,i) = prev_end + mpack_rank_size + kset_rank_size
         END IF
         rank_size = mpack_rank_size + kset_rank_size
         ! Only update the default distribution if non-zero rank size
         IF (rank_size > 0) THEN
            ! Start is based on previous end
            kpoints%kp_dist(1,i) = prev_end + 1
            ! Update prev_end to current end
            prev_end = prev_end + rank_size
            ! Write current end
            kpoints%kp_dist(2,i) = prev_end
         END IF
      END DO

      ! TODO : validate that xkp and wkp are populated from provided ones, couple to initialisation
      ALLOCATE (kpoints%xkp(3, kpoints%nkp), source=0.0_dp)
      ALLOCATE (kpoints%wkp(kpoints%nkp), source=0.0_dp)
      ! Iterate over all global kpoint indices
      current_rank = 1
      mpack_i = 1
      kset_i = 1
      DO i=1, kpoints%nkp
         ! If we are outside of current rank, increment
         IF (i > kpoints%kp_dist(2, current_rank)) THEN
            current_rank = current_rank + 1
         END IF
         CPASSERT(current_rank <= num_pe)
         ! Determine whether this is mpack or kset part
         IF (ikp_in_dist(mpack_dist, i, current_rank)) THEN
            kpoints%xkp(:,i) = mpack_xkp(:,mpack_i)
            kpoints%wkp(i) = mpack_wkp(mpack_i)
            mpack_i = mpack_i + 1
         ELSE IF (ikp_in_dist(kset_dist, i, current_rank)) THEN
            kpoints%xkp(:,i) = kset_xkp(:,kset_i)
            kpoints%wkp(i) = kset_wkp(kset_i)
            kset_i = kset_i + 1
         END IF
      END DO

      ! If required, calculate the efficiency
      IF (PRESENT(efficiency_opt)) THEN
         max_per_rank = kpoints%kp_dist(2,1) - kpoints%kp_dist(1,1) + 1
         IF (max_per_rank < (kpoints%kp_dist(2,num_pe) - kpoints%kp_dist(1,num_pe) + 1)) THEN
            max_per_rank = kpoints%kp_dist(2,num_pe) - kpoints%kp_dist(1,num_pe) + 1
         END IF
         efficiency_opt = REAL(kpoints%nkp, kind=dp) / ( & ! Total work
            REAL(num_pe, kind=dp) * & ! Number of ranks
            REAL(max_per_rank, kind=dp) & ! Largest work per rank
            )
      END IF
   END SUBROUTINE sbe_create_kpoint_dist
! **************************************************************************************************
!> \brief Determines whether given index is part of the distribution for given position
!> \note Useful for multiple kpoint distributions
!> \param dist Distribution of indices among ranks
!> \param ikp Queried index
!> \param pos Rank position
!> \author Stepan Marek
!> \date 10.2026
! **************************************************************************************************
   FUNCTION ikp_in_dist(dist, ikp, pos) RESULT (res)
      INTEGER, DIMENSION(:,:), INTENT(IN)                :: dist
      INTEGER, INTENT(IN)                                :: ikp, &
                                                            pos
      LOGICAL                                            :: res

      res = (ikp >= dist(1,pos)) .AND. (ikp <= dist(2,pos))
   END FUNCTION ikp_in_dist
! **************************************************************************************************
!> \brief Calculates the AO atomic moments for images present in qs_env
!> \note Moment reference point is taken from REAL_TIME_PROPAGATION%PRINT%MOMENTS
!> \param qs_env Quickstep entry point
!> \param moments The resulting AO image matrices
!> \author Stepan Marek
!> \date 01.2026
! **************************************************************************************************
   SUBROUTINE get_moments_rs_dbcsr(qs_env, moments, sab_all)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:,:), POINTER        :: moments
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
              POINTER                                    :: sab_all
      CHARACTER(len=*), PARAMETER                        :: routineN="get_moments_rs_dbcsr"
      INTEGER                                            :: handle, &
                                                            ref_type
      REAL(kind=dp), DIMENSION(3)                        :: ref_point
      REAL(kind=dp), DIMENSION(:), POINTER               :: ref_custom
      TYPE(section_vals_type), POINTER                   :: input

      CALL timeset(routineN, handle)

      ! Get the input
      CALL get_qs_env(qs_env, input=input)

      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%PRINT%MOMENTS%REFERENCE", &
                                      i_val=ref_type)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%PRINT%MOMENTS%REFERENCE_POINT", &
                                      r_vals=ref_custom)

      ! Get the custom reference point from the input
      CALL get_reference_point(ref_point, qs_env=qs_env, reference=ref_type, ref_point=ref_custom)

      ! With the given reference point, call the moment function
      CALL build_local_moment_matrix_rs_img(qs_env, moments, ref_point, sab_all)

      CALL timestop(handle)
   END SUBROUTINE get_moments_rs_dbcsr
END MODULE sbe_types
