!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Structures/types for Semiconductor Bloch Equations (SBE) code
!> \author Stepan Marek
!> \date 11.2025
! **************************************************************************************************
MODULE sbe_types
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_info,&
                                              dbcsr_p_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE force_env_types,                 ONLY: force_env_get,&
                                              force_env_type
   USE input_constants,                 ONLY: sbe_kpoints_general,&
                                              sbe_kpoints_kset,&
                                              sbe_kpoints_kset_mpack,&
                                              sbe_kpoints_mpack
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length, &
                                              dp
   USE kpoint_methods,                  ONLY: kpoint_init_cell_index
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_release,&
                                              kpoint_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE moments_utils,                   ONLY: get_reference_point
   USE physcon,                         ONLY: evolt,&
                                              femtoseconds
   USE post_scf_bandstructure_utils,    ONLY: compute_xkp
   USE qs_band_structure,               ONLY: bs_build_kpath
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_mo_types,                     ONLY: mo_set_type
   USE qs_moments,                      ONLY: build_local_moment_matrix_rs_img
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'sbe_types'

! **************************************************************************************************
!> \author Stepan Marek
!> \date 11.2025
! **************************************************************************************************
   TYPE sbe_env_type
      TYPE(kpoint_type), POINTER                         :: kpoints => NULL()
      INTEGER                                            :: local_nkp = 1, &
                                                            mepos = 0, &
                                                            integrand_nkp = 0, &
                                                            kset_nkp = 9
      INTEGER, DIMENSION(:, :), ALLOCATABLE               :: integrand_dist, & ! distribution of integrable kpoints
                                                             kset_dist ! distribution of k-resolved kpoints
      REAL(KIND=dp), DIMENSION(:, :), POINTER             :: kset_xkp => null()
      TYPE(dft_control_type), POINTER                    :: dft_control => NULL()
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                    :: sab_all => NULL()
      REAL(KIND=dp), DIMENSION(:, :, :, :), ALLOCATABLE     :: overlap_rs, &
                                                               ham_zero_rs, &! d 1 : spins, d 2 : rows, d 3 : cols, d 4 : images
                                                               moments_rs
      ! Propagation target - density matrix
      COMPLEX(KIND=dp), DIMENSION(:, :, :, :), ALLOCATABLE  :: densmat, &  ! d1 : spins, d2 : rows, d3 : cols, d4 : local kpoints
                                                               densmat_next! d1 : spins, d2 : rows, d3 : cols, d4 : local kpoints
      INTEGER                                            :: n_ao = 0, &
                                                            n_images = 0, &
                                                            n_spin = 1, &
                                                            n_elec_ref = 0, & ! Equilibrium/reference number of electrons
                                                            unit_nr = 6, &
                                                            sim_nsteps = -1, &
                                                            sim_start = 0, &
                                                            sim_start_orig = 0, &
                                                            sim_step = 0, &
                                                            lwork = 0
      REAL(KIND=dp)                                      :: sim_dt = 1.0e-3_dp/femtoseconds, &
                                                            sim_time = 0.0_dp, &
                                                            dephasing_time = 1.0e3_dp/femtoseconds, &
                                                            energy_window_without_dephasing = 25.0e-3_dp/evolt, &
                                                            delta_pulse_scale = 0.0_dp
      REAL(KIND=dp), DIMENSION(3)                        :: field = 0.0_dp, &
                                                            vector_potential = 0.0_dp, &
                                                            field_next = 0.0_dp, &
                                                            vector_potential_next = 0.0_dp, &
                                                            xkp_shift = 0.0_dp ! In the units of b-vector
      REAL(KIND=dp), DIMENSION(4, 3)                      :: vector_potential_ks = 0.0_dp ! for RK4 staging
      INTEGER, DIMENSION(3)                              :: delta_pulse_direction = 0.0_dp
      LOGICAL                                            :: apply_delta_pulse = .FALSE.
      REAL(KIND=dp), DIMENSION(3, 3)                      :: hmat = 0.0_dp
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE           :: time_trace, &
                                                            eigrwork
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE         :: eigvals
      COMPLEX(KIND=dp), DIMENSION(:, :), ALLOCATABLE      :: occ_numbers
      COMPLEX(KIND=dp), DIMENSION(:, :, :), POINTER        :: band_occupations => NULL(), &
                                                              gathered_occupations => NULL()
      COMPLEX(KIND=dp), DIMENSION(:), ALLOCATABLE        :: eigwork
      COMPLEX(KIND=dp), DIMENSION(:, :), ALLOCATABLE      :: damping, &
                                                             overlap_kp, &
                                                             inv_overlap_kp, &
                                                             grad_work ! dim 1 : rows, dim 2 : cols
      COMPLEX(KIND=dp), DIMENSION(:, :, :), ALLOCATABLE    :: damping_work, & ! dim 1 : work index, dim 2 : rows, dim 3 : cols
                                                              densmat_work, & ! dim 1 : work index, dim 2 : rows, dim 3 : cols
                                                              ham_zero_kp, & ! dim 1 : spins, dim 2 : rows, dim 3 : cols
                                                              ham_kp, & ! dim 1 : spins, dim 2 : rows, dim 3 : cols
                                                              eigvectors, & ! dim 1 : spins, dim 2 : rows, dim 3 : cols
                                                              moments_kp ! dim 1 : direction, dim 2 : rows, dim 3 : cols
      TYPE(section_vals_type), POINTER                   :: field_section => null(), &
                                                            occ_kp_section => null(), &
                                                            ham_rs_restart_section => null(), &
                                                            bandstructure_section => null(), &
                                                            occ_section => null(), &
                                                            current_section => null(), &
                                                            run_info_section => null()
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
!> \date 11.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE init_sbe_env(sbe_env, force_env)
      TYPE(sbe_env_type), POINTER                        :: sbe_env
      TYPE(force_env_type), POINTER                      :: force_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'init_sbe_env'

      INTEGER                                            :: handle, i, info, kset_local
      LOGICAL                                            :: do_hfx
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_kp, matrix_s_kp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: force_input, hfx_section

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
      IF (do_hfx) THEN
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

      ! Prepare the unit for reporting
      logger => cp_get_default_logger()
      sbe_env%unit_nr = cp_logger_get_default_io_unit(logger)

      ! Create and report kpoint grid and distribution
      CALL create_kpoint_grid(sbe_env, force_input)

      ! mepos saved in 1-indexing
      sbe_env%mepos = sbe_env%kpoints%para_env%mepos + 1

      ! local kpoints serviced are based on the overall kp_dist
      sbe_env%local_nkp = sbe_env%kpoints%kp_dist(2, sbe_env%mepos) - &
                          sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1

      ! Allocate space for k-resolved occupations
      ! Need to get n_ao and n_spin already here
      CALL get_qs_env(qs_env, matrix_s_kp=matrix_s_kp, matrix_ks_kp=matrix_ks_kp)
      CALL dbcsr_get_info(matrix_s_kp(1, 1)%matrix, nfullrows_total=sbe_env%n_ao)
      sbe_env%n_spin = SIZE(matrix_ks_kp, 1)

      ! Need local occupation storage on all ranks
      ! TODO : Might need to do some memory tricks for unequal kpoint distribution
      kset_local = sbe_env%kset_dist(2, sbe_env%mepos) - sbe_env%kset_dist(1, sbe_env%mepos) + 1
      ALLOCATE (sbe_env%band_occupations(kset_local, sbe_env%n_spin, sbe_env%n_ao), & ! Local kpoints
                source=CMPLX(0.0, 0.0, KIND=dp))
      IF (sbe_env%kpoints%para_env%mepos == sbe_env%kpoints%para_env%source) THEN
         ALLOCATE (sbe_env%gathered_occupations(sbe_env%kset_nkp, sbe_env%n_spin, sbe_env%n_ao), &
                   source=CMPLX(0.0, 0.0, KIND=dp))
      ELSE
         ! Allocate empty gather storage, needed for functional gather
         ALLOCATE (sbe_env%gathered_occupations(0, 0, 0))
      END IF

      ! Continue with allocation of rs-matrices (these are defined on full, non-symmetric grid)
      ALLOCATE (sbe_env%overlap_rs(1, sbe_env%n_ao, sbe_env%n_ao, sbe_env%n_images), source=0.0_dp)
      ALLOCATE (sbe_env%ham_zero_rs(sbe_env%n_spin, sbe_env%n_ao, sbe_env%n_ao, sbe_env%n_images), source=0.0_dp)
      ALLOCATE (sbe_env%moments_rs(3, sbe_env%n_ao, sbe_env%n_ao, sbe_env%n_images), source=0.0_dp)

      ! Allocate k-matrices
      ALLOCATE (sbe_env%overlap_kp(sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))
      ALLOCATE (sbe_env%inv_overlap_kp(sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))
      ALLOCATE (sbe_env%ham_zero_kp(sbe_env%n_spin, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))
      ALLOCATE (sbe_env%ham_kp(sbe_env%n_spin, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))
      ALLOCATE (sbe_env%moments_kp(3, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))
      ! Allocate density matrix
      ALLOCATE (sbe_env%densmat(sbe_env%n_spin, sbe_env%n_ao, &
                                sbe_env%n_ao, sbe_env%local_nkp), source=CMPLX(0.0, 0.0, KIND=dp))
      ALLOCATE (sbe_env%densmat_next(sbe_env%n_spin, sbe_env%n_ao, &
                                     sbe_env%n_ao, sbe_env%local_nkp), source=CMPLX(0.0, 0.0, KIND=dp))
      ! RK4 requires 4
      ! Also used by current, which requires 4
      ALLOCATE (sbe_env%densmat_work(4, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))
      ! Allocate space for eigenvalues
      ALLOCATE (sbe_env%eigvals(sbe_env%n_spin, sbe_env%n_ao), source=0.0_dp)
      ALLOCATE (sbe_env%eigvectors(sbe_env%n_spin, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))
      ! Allocate work for diagonalization routines
      ! Get the lwork by workspace query
      ALLOCATE (sbe_env%eigrwork(3*sbe_env%n_ao - 2), source=0.0_dp)
      ! Execute the workspace query
      CALL ZHEGV(1, 'V', 'U', sbe_env%n_ao, sbe_env%ham_zero_kp(1, :, :), &
                 sbe_env%n_ao, sbe_env%overlap_kp(:, :), sbe_env%n_ao, &
                 sbe_env%eigvals(1, :), sbe_env%eigvals(1, :), -1, sbe_env%eigrwork, info)
      IF (info /= 0) THEN
         CPABORT("Could not get preffered size of LWORK for ZHEGV.")
      END IF
      sbe_env%lwork = INT(sbe_env%eigvals(1, 1))
      ALLOCATE (sbe_env%eigwork(sbe_env%lwork), source=CMPLX(0.0, 0.0, KIND=dp))
      ! Allocate damping term - per spin+kpoint basis
      ALLOCATE (sbe_env%damping(sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))
      ALLOCATE (sbe_env%damping_work(2, sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))

      ! Workspace for the overlap gradient term (need to accumulate before 3-multiplications to get the result
      ALLOCATE (sbe_env%grad_work(sbe_env%n_ao, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))

      ! Allocate occupation numbers
      ! TODO : Only when output required?
      ALLOCATE (sbe_env%occ_numbers(sbe_env%n_spin, sbe_env%n_ao), source=CMPLX(0.0, 0.0, KIND=dp))

      ! Get the other parameters for the simulation - time, number of steps etc
      CALL section_vals_val_get(force_env%root_section, "MOTION%MD%TIMESTEP", r_val=sbe_env%sim_dt)
      CALL section_vals_val_get(force_env%root_section, "MOTION%MD%STEPS", i_val=sbe_env%sim_nsteps)
      CALL section_vals_val_get(force_env%root_section, "MOTION%MD%STEP_START_VAL", i_val=sbe_env%sim_start)
      sbe_env%sim_start_orig = sbe_env%sim_start

      ! TODO : Only applicable for restarts, as the field needs to be integrated up to the given time
      IF (sbe_env%sim_start /= 0) THEN
         CPABORT("STEP_START_VAL different from 0 not yet implemented for SBE.")
      END IF

      ! Phenomenological dephasing time
      CALL section_vals_val_get(force_input, &
                                "DFT%REAL_TIME_PROPAGATION%STRONG_FIELD_PROPAGATION_IN_SOLIDS%DEPHASING_TIME", &
                                r_val=sbe_env%dephasing_time)
      CALL section_vals_val_get(force_input, &
                                "DFT%REAL_TIME_PROPAGATION%STRONG_FIELD_PROPAGATION_IN_SOLIDS%ENERGY_WINDOW_WITHOUT_DEPHASING", &
                                r_val=sbe_env%energy_window_without_dephasing)
      IF (sbe_env%energy_window_without_dephasing <= 0.0_dp) &
         CPABORT("ENERGY_WINDOW_WITHOUT_DEPHASING must be greater than 0.0!")
      IF (sbe_env%unit_nr > 0) WRITE (sbe_env%unit_nr, "(A20,E60.8E3)") &
         " SBE| Dephasing time", sbe_env%dephasing_time*femtoseconds
      IF (sbe_env%unit_nr > 0) WRITE (sbe_env%unit_nr, "(A37,E43.8E3)") &
         " SBE| Energy window without dephasing", sbe_env%energy_window_without_dephasing*evolt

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

      IF (sbe_env%apply_delta_pulse) THEN
         ! TODO : Above is left for future implementation
         CPABORT("Delta pulse for SBE propagation not yet implemented!")
      END IF

      ! Log the equilibrium number of electrons
      CALL get_qs_env(qs_env, mos=mos)
      DO i = 1, sbe_env%n_spin
         sbe_env%n_elec_ref = sbe_env%n_elec_ref + mos(i)%nelectron
      END DO

      CALL timestop(handle)
   END SUBROUTINE init_sbe_env
! **************************************************************************************************
!> \brief Deallocates the memory and the structure
!> \param sbe_env pointer to the existing sbe_env structure
!> \date 11.2025
!> \author Stepan Marek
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
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE create_kpoint_grid(sbe_env, force_input)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      TYPE(section_vals_type), INTENT(IN), POINTER       :: force_input

      INTEGER                                            :: i, kp_scheme_i
      INTEGER, DIMENSION(:), POINTER                     :: mpack_dim
      REAL(KIND=dp)                                      :: efficiency, &
                                                            norm_factor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: kset_wkp, mpack_wkp
      REAL(KIND=dp), DIMENSION(:), POINTER               :: general_xwkp
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: mpack_xkp
      TYPE(section_vals_type), POINTER                   :: kp_section, &
                                                            kp_set_section
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE        :: single_kset_xkp, &
                                                            kset_special_xkp
      CHARACTER(len=default_string_length), &
         DIMENSION(:), ALLOCATABLE                       :: kset_special_names
      INTEGER                                            :: kset_num_special, &
                                                            kset_per_line, &
                                                            nsets, &
                                                            kset_start

      ! Start by getting the info about kpoints
      kp_section => section_vals_get_subs_vals(force_input, &
         "DFT%REAL_TIME_PROPAGATION%STRONG_FIELD_PROPAGATION_IN_SOLIDS%KPOINTS")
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
         ALLOCATE (mpack_xkp(3, sbe_env%integrand_nkp), source=0.0_dp)
         ! This routine requires a pointer
         CALL compute_xkp(mpack_xkp, 1, SIZE(mpack_xkp, 2), mpack_dim)
         ! Equal weight for all points
         ALLOCATE (mpack_wkp(SIZE(mpack_xkp, 2)))
         mpack_wkp(:) = 1.0_dp/REAL(SIZE(mpack_xkp, 2), KIND=dp)

      ELSE IF (IAND(kp_scheme_i, sbe_kpoints_general) == sbe_kpoints_general) THEN
         ! Get the number of kpoints
         CALL section_vals_val_get(kp_section, "KPOINT", n_rep_val=sbe_env%integrand_nkp)

         ! Allocate xkp and wkp array
         NULLIFY (mpack_xkp)
         ALLOCATE (mpack_xkp(3, sbe_env%integrand_nkp), source=0.0_dp)
         ! Allocatable, no need to nullify
         ! TODO : Pointer vs. allocatable?
         ALLOCATE (mpack_wkp(sbe_env%integrand_nkp))

         DO i = 1, sbe_env%integrand_nkp
            ! Get the pointer to the values
            CALL section_vals_val_get(kp_section, "KPOINT", i_rep_val=i, &
                                      r_vals=general_xwkp)
            mpack_xkp(1:3, i) = general_xwkp(1:3)
            mpack_wkp(i) = general_xwkp(4)
         END DO

         ! Normalize the weights
         norm_factor = SUM(mpack_wkp(:))
         mpack_wkp(:) = mpack_wkp(:)/norm_factor

      ELSE
         ! Empty grid
         sbe_env%kpoints%nkp_grid(:) = 0
         sbe_env%integrand_nkp = 0
         NULLIFY (mpack_xkp)
         ALLOCATE (mpack_xkp(3, 0))
         ALLOCATE (mpack_wkp(0))
      END IF

      ! Kset -- can be done alongside or instead of mpack
      IF (IAND(kp_scheme_i, sbe_kpoints_kset) == sbe_kpoints_kset) THEN
         ! Get the definitions
         CALL section_vals_get(kp_section)
         kp_set_section => section_vals_get_subs_vals(kp_section, "KPOINT_SET")
         CALL section_vals_get(kp_set_section, n_repetition=nsets)
         sbe_env%kset_nkp = 0
         ! In order to allocate the storage correctly, have to probe the values a lot
         ! For each set, determine the total number of points
         DO i = 1, nsets
            CALL section_vals_val_get(kp_set_section, "NPOINTS", i_rep_section=i, &
               i_val=kset_per_line)
            CALL section_vals_val_get(kp_set_section, "SPECIAL_POINT", i_rep_section=i, &
               n_rep_val=kset_num_special)
            sbe_env%kset_nkp = sbe_env%kset_nkp + (kset_num_special - 1) * kset_per_line + 1
         END DO
         ! Now, we have total number of kpoints, so we can allocate the storage
         NULLIFY (sbe_env%kset_xkp)
         ALLOCATE (sbe_env%kset_xkp(3, sbe_env%kset_nkp), source=0.0_dp)
         ! Proceed by reading the sets one-by-one
         kset_start = 1
         DO i = 1, nsets
            ! Build the current kset
            CALL bs_build_kpath(kp_set_section, i_rep=i, cart_hmat=sbe_env%hmat, &
                                 unit_nr=sbe_env%unit_nr, kspecial=kset_special_xkp, &
                                 spname=kset_special_names, kpgeneral=single_kset_xkp)
            ! Copy it to correct location in union
            sbe_env%kset_xkp(1:3,kset_start:kset_start+SIZE(single_kset_xkp, 2)-1) = &
               single_kset_xkp(1:3,1:SIZE(single_kset_xkp, 2))
            kset_start = kset_start + SIZE(single_kset_xkp, 2)
            ! Deallocate for next kset
            DEALLOCATE (single_kset_xkp)
            DEALLOCATE (kset_special_xkp)
            DEALLOCATE (kset_special_names)
         END DO
         ! By default, no integration, so no kpoint weight
         ALLOCATE (kset_wkp(sbe_env%kset_nkp), source=0.0_dp)
      ELSE
         ! Empty kset
         sbe_env%kset_nkp = 0
         NULLIFY (sbe_env%kset_xkp)
         ALLOCATE (sbe_env%kset_xkp(3, 0))
         ALLOCATE (kset_wkp(0))
      END IF

      ! Calculate the distribution
      CALL sbe_create_kpoint_dist(sbe_env%kpoints, sbe_env%integrand_dist, sbe_env%kset_dist, & ! Outputs
                                  mpack_xkp, sbe_env%kset_xkp, mpack_wkp, kset_wkp, & ! Inputs
                                  efficiency) ! Efficiency report

      DEALLOCATE (kset_wkp)
      DEALLOCATE (mpack_xkp)
      DEALLOCATE (mpack_wkp)

      ! Report the distribution
      ! Print info about kpoint distribution efficiency
      IF (sbe_env%unit_nr > 0) THEN
         WRITE (sbe_env%unit_nr, "(A36,F42.2,A2)") " SBE| Kpoint work balance efficiency", 100.0_dp*efficiency, " %"
         DO i = 1, sbe_env%kpoints%para_env%num_pe
            WRITE (sbe_env%unit_nr, "(A11,I6,A13,I30,A1,I6,A7,I6)") " SBE| Task ", i - 1, &
               " kpoint range", sbe_env%kpoints%kp_dist(1, i), " ", &
               sbe_env%kpoints%kp_dist(2, i), " total ", &
               sbe_env%kpoints%kp_dist(2, i) - sbe_env%kpoints%kp_dist(1, i) + 1
            ! If dual grids are used, report grid contributions per rank
            IF (kp_scheme_i == sbe_kpoints_kset_mpack) THEN
               WRITE (sbe_env%unit_nr, "(A11,I6,A10,I33,A1,I6,A7,I6)") " SBE| Task ", i - 1, &
                  " grid part", sbe_env%integrand_dist(1, i), " ", &
                  sbe_env%integrand_dist(2, i), " total ", &
                  sbe_env%integrand_dist(2, i) - sbe_env%integrand_dist(1, i) + 1
               WRITE (sbe_env%unit_nr, "(A11,I6,A10,I33,A1,I6,A7,I6)") " SBE| Task ", i - 1, &
                  " kset part", sbe_env%kset_dist(1, i), " ", &
                  sbe_env%kset_dist(2, i), " total ", &
                  sbe_env%kset_dist(2, i) - sbe_env%kset_dist(1, i) + 1
            END IF
         END DO
      END IF
      ! Print out info about kpoints themselves
      ! TODO : Separate into new PRINT section or not?
      IF (sbe_env%unit_nr > 0) THEN
         DO i = 1, sbe_env%kpoints%nkp
            WRITE (sbe_env%unit_nr, "(A12,I8,E20.8E3,E20.8E3,E20.8E3)") &
               " SBE| Kpoint", i, sbe_env%kpoints%xkp(:, i)
         END DO
      END IF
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
!> \date 10.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE sbe_create_kpoint_dist(kpoints, mpack_dist, kset_dist, &
                                     mpack_xkp, kset_xkp, mpack_wkp, kset_wkp, efficiency_opt)
      TYPE(kpoint_type), INTENT(INOUT), POINTER          :: kpoints
      INTEGER, ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: mpack_dist, kset_dist
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: mpack_xkp, kset_xkp
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: mpack_wkp, kset_wkp
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: efficiency_opt

      INTEGER :: current_rank, i, irank, kset_i, kset_nkp, kset_per_rank, kset_rank_size, kset_remainder, &
         max_per_rank, mpack_i, mpack_nkp, mpack_per_rank, mpack_rank_size, mpack_remainder, &
         num_pe, prev_end, rank_size

      ! Get dimensions
      num_pe = kpoints%para_env%num_pe
      mpack_nkp = SIZE(mpack_xkp, 2)
      kset_nkp = SIZE(kset_xkp, 2)

      ! Mpack minimal per rank
      mpack_per_rank = mpack_nkp/num_pe
      mpack_remainder = MODULO(mpack_nkp, num_pe)
      ! Kset minimal per rank
      kset_per_rank = kset_nkp/num_pe
      kset_remainder = MODULO(kset_nkp, num_pe)

      ! Set already known parameters for kpoints
      kpoints%nkp = mpack_nkp + kset_nkp
      ! By default, no kpoints at each rank -- this corresponds to the following limits
      ALLOCATE (kpoints%kp_dist(2, num_pe), source=-2)
      kpoints%kp_dist(1, :) = -1
      ALLOCATE (mpack_dist(2, num_pe), source=-2)
      mpack_dist(1, :) = -1
      ALLOCATE (kset_dist(2, num_pe), source=-2)
      kset_dist(1, :) = -1

      prev_end = 0
      DO i = 1, num_pe
         ! Determine the size for current rank
         ! Start with mpack contribution
         mpack_rank_size = mpack_per_rank
         IF (i <= mpack_remainder) mpack_rank_size = mpack_rank_size + 1
         IF (mpack_rank_size > 0) THEN
            mpack_dist(1, i) = prev_end + 1
            mpack_dist(2, i) = prev_end + mpack_rank_size
         END IF

         ! Continue with kset contribution
         ! Remainder added in opposite direction
         kset_rank_size = kset_per_rank
         IF (i > num_pe - kset_remainder) kset_rank_size = kset_rank_size + 1
         IF (kset_rank_size > 0) THEN
            kset_dist(1, i) = prev_end + mpack_rank_size + 1
            kset_dist(2, i) = prev_end + mpack_rank_size + kset_rank_size
         END IF
         rank_size = mpack_rank_size + kset_rank_size
         ! Only update the default distribution if non-zero rank size
         IF (rank_size > 0) THEN
            ! Start is based on previous end
            kpoints%kp_dist(1, i) = prev_end + 1
            ! Update prev_end to current end
            prev_end = prev_end + rank_size
            ! Write current end
            kpoints%kp_dist(2, i) = prev_end
         END IF
      END DO

      ! TODO : validate that xkp and wkp are populated from provided ones, couple to initialisation
      ALLOCATE (kpoints%xkp(3, kpoints%nkp), source=0.0_dp)
      ALLOCATE (kpoints%wkp(kpoints%nkp), source=0.0_dp)
      ! Iterate over all global kpoint indices
      current_rank = 1
      mpack_i = 1
      kset_i = 1
      DO i = 1, kpoints%nkp
         ! If we are outside of current rank, increment
         DO irank = current_rank, num_pe
            IF (i > kpoints%kp_dist(2, current_rank)) THEN
               current_rank = current_rank + 1
            ELSE
               EXIT
            END IF
         END DO
         CPASSERT(current_rank <= num_pe)
         ! Determine whether this is mpack or kset part
         IF (ikp_in_dist(mpack_dist, i, current_rank)) THEN
            kpoints%xkp(:, i) = mpack_xkp(:, mpack_i)
            kpoints%wkp(i) = mpack_wkp(mpack_i)
            mpack_i = mpack_i + 1
         ELSE IF (ikp_in_dist(kset_dist, i, current_rank)) THEN
            kpoints%xkp(:, i) = kset_xkp(:, kset_i)
            kpoints%wkp(i) = kset_wkp(kset_i)
            kset_i = kset_i + 1
         END IF
      END DO

      ! If required, calculate the efficiency
      IF (PRESENT(efficiency_opt)) THEN
         max_per_rank = kpoints%kp_dist(2, 1) - kpoints%kp_dist(1, 1) + 1
         IF (max_per_rank < (kpoints%kp_dist(2, num_pe) - kpoints%kp_dist(1, num_pe) + 1)) THEN
            max_per_rank = kpoints%kp_dist(2, num_pe) - kpoints%kp_dist(1, num_pe) + 1
         END IF
         efficiency_opt = REAL(kpoints%nkp, KIND=dp)/( & ! Total work
                          REAL(num_pe, KIND=dp)* & ! Number of ranks
                          REAL(max_per_rank, KIND=dp) & ! Largest work per rank
                          )
      END IF
   END SUBROUTINE sbe_create_kpoint_dist
! **************************************************************************************************
!> \brief Determines whether given index is part of the distribution for given position
!> \param dist Distribution of indices among ranks
!> \param ikp Queried index
!> \param pos Rank position
!> \return ...
!> \date 10.2026
!> \author Stepan Marek
!> \note Useful for multiple kpoint distributions
! **************************************************************************************************
   FUNCTION ikp_in_dist(dist, ikp, pos) RESULT(res)
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: dist
      INTEGER, INTENT(IN)                                :: ikp, pos
      LOGICAL                                            :: res

      res = (ikp >= dist(1, pos)) .AND. (ikp <= dist(2, pos))
   END FUNCTION ikp_in_dist
! **************************************************************************************************
!> \brief Calculates the AO atomic moments for images present in qs_env
!> \param qs_env Quickstep entry point
!> \param moments The resulting AO image matrices
!> \param sab_all ...
!> \date 01.2026
!> \author Stepan Marek
!> \note Moment reference point is taken from REAL_TIME_PROPAGATION%PRINT%MOMENTS
! **************************************************************************************************
   SUBROUTINE get_moments_rs_dbcsr(qs_env, moments, sab_all)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: moments
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_all

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_moments_rs_dbcsr'

      INTEGER                                            :: handle, ref_type
      REAL(KIND=dp), DIMENSION(3)                        :: ref_point
      REAL(KIND=dp), DIMENSION(:), POINTER               :: ref_custom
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
