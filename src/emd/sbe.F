!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Main structure of the semiconductor Bloch equations (SBE) code
!> \author Stepan Marek
!> \date 10.2025
! **************************************************************************************************
MODULE sbe
   USE cell_types,                      ONLY: cell_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_release_p
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_add_iter_level,&
                                              cp_iterate,&
                                              cp_print_key_should_output,&
                                              cp_rm_iter_level
   USE efield_utils,                    ONLY: make_field
   USE force_env_types,                 ONLY: force_env_get,&
                                              force_env_type
   USE kinds,                           ONLY: dp
   USE kpoint_k_r_trafo_simple,         ONLY: replicate_rs_matrices,&
                                              rs_to_kp
   USE kpoint_types,                    ONLY: kpoint_type
   USE mathconstants,                   ONLY: twopi
   USE mathlib,                         ONLY: gemm_square,&
                                              invcmat
   USE particle_types,                  ONLY: particle_type
   USE qs_energy_init,                  ONLY: qs_energies_init
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_scf,                          ONLY: scf
   USE sbe_io,                          ONLY: &
        output_current, output_field, output_ham_rs_restart, output_occupation_file, &
        output_occupations_kp_file, output_run_info, prepare_bandstructure, print_bandstructure, &
        read_ham_rs_restart
   USE sbe_methods,                     ONLY: add_current_kp,&
                                              add_occ_numbers_kp,&
                                              diagonalize_ham_zero,&
                                              get_damping_term,&
                                              init_densmat_at_kp,&
                                              nonidempot_metric,&
                                              propagate_field
   USE sbe_types,                       ONLY: get_moments_rs_dbcsr,&
                                              ikp_in_dist,&
                                              init_sbe_env,&
                                              release_sbe_env,&
                                              sbe_env_type
   USE sbe_utils,                       ONLY: print_sbe_header_info
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'sbe'

   PUBLIC :: run_propagation_sbe

CONTAINS
! **************************************************************************************************
!> \brief Runs the electron-only real time SBE propagation
!> \param force_env ...
!> \date 10.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE run_propagation_sbe(force_env)
      TYPE(force_env_type), POINTER                      :: force_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'run_propagation_sbe'

      COMPLEX(KIND=dp), DIMENSION(3)                     :: current_induced, total_current
      INTEGER                                            :: handle, i, i_local, i_step, j, unit_nr
      LOGICAL                                            :: do_band_occs, do_current_induced_output, &
                                                            do_current_output, do_info, do_kp_occs
      REAL(KIND=dp)                                      :: max_buffer
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: local_eigvals
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: global_eigvals
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp, moments_rs_img
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(sbe_env_type), POINTER                        :: sbe_env

      unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) CALL print_sbe_header_info(unit_nr)

      CALL force_env_get(force_env, qs_env=qs_env)

      ! Allocate the basics
      CALL qs_energies_init(qs_env, calc_forces=.FALSE.)

      ! Initialize the environment
      NULLIFY (sbe_env)
      CALL init_sbe_env(sbe_env, force_env)
      IF (unit_nr > 0) WRITE (unit_nr, "(A29,I51)") " SBE| Number of mirror images", sbe_env%n_images
      IF (unit_nr > 0) WRITE (unit_nr, "(A52,E25.3,A3)") &
         " SBE| Approximate memory per rank for overlap matrix", REAL(sbe_env%n_spin, KIND=dp)* &
         REAL(sbe_env%n_images, KIND=dp)*REAL(sbe_env%n_ao, KIND=dp)*REAL(sbe_env%n_ao, KIND=dp)/ &
         (1024.0_dp*1024.0_dp*1024.0_dp), "GiB"

      ! Read restart file if it exists, run scf otherwise
      ! Calculates and distributes the equilibrium Hamiltonian
      CALL read_restart_or_run_scf(sbe_env, qs_env)

      ! Distribute the S matrix
      ! Needed here, as bandstructure already uses S^{-1}
      CALL get_qs_env(qs_env, matrix_s_kp=matrix_s_kp, kpoints=kpoints)
      CALL replicate_rs_matrices(matrix_s_kp, kpoints, sbe_env%overlap_rs, sbe_env%kpoints%cell_to_index, 1)

      ! Prepare and print the equilibrium bandstructure
      ! Is relevant for cases, where the excited state k-path differs from equilibrium one
      CALL prepare_bandstructure(sbe_env%n_spin, sbe_env%n_ao, &
                                 sbe_env%kset_dist, sbe_env%kset_nkp, sbe_env%kpoints, &
                                 local_eigvals, global_eigvals)

      CALL calculate_local_bandstructure(sbe_env, local_eigvals)

      ! Print initial bandstructure
      ! local_eigvals and global_eigvals are deallocated there, based on where they were allocated before
      CALL print_bandstructure(sbe_env%bandstructure_section, &
                               sbe_env%kpoints, sbe_env%kset_dist, sbe_env%kset_xkp, &
                               local_eigvals, global_eigvals)

      ! Calculate and distribute the dipole matrices
      NULLIFY (moments_rs_img)
      ALLOCATE (moments_rs_img(3, sbe_env%n_images))
      CALL get_moments_rs_dbcsr(qs_env, moments_rs_img, sbe_env%sab_all)
      CALL replicate_rs_matrices(moments_rs_img, sbe_env%kpoints, &
                                 sbe_env%moments_rs, sbe_env%kpoints%cell_to_index)
      ! Free the moment dbcsr matrices
      DO i = 1, 3
         DO j = 1, sbe_env%n_images
            CALL dbcsr_release_p(moments_rs_img(i, j)%matrix)
         END DO
      END DO
      DEALLOCATE (moments_rs_img)

      ! Initialization of the density matrix
      ! Needs KS orbitals at full kp_dist -- need to get kpoint overlap and ham_zero
      DO i = sbe_env%kpoints%kp_dist(1, sbe_env%mepos), sbe_env%kpoints%kp_dist(2, sbe_env%mepos)
         ! Explicitly set the fields to zero
         sbe_env%field(:) = 0.0_dp
         sbe_env%vector_potential(:) = 0.0_dp
         i_local = i - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
         DO j = 1, sbe_env%n_spin
            CALL update_kp_matrices(sbe_env, ikp=i, ispin_opt=j)
            CALL diagonalize_ham_zero(sbe_env, ispin_opt=j)
            ! Initialize the density
            CALL init_densmat_at_kp(sbe_env%densmat(j, :, :, i_local), j, &
                                    qs_env, sbe_env)
         END DO
      END DO

      ! RT-schemes typically use "MD" as the iteration level
      logger => cp_get_default_logger()
      CALL cp_add_iter_level(logger, "MD")

      ! Start time measure
      CALL timeset(routineN, handle)

      ! Start the actual simulation
      DO i_step = sbe_env%sim_start, sbe_env%sim_nsteps
         ! Update timestep parameters
         sbe_env%sim_step = i_step
         sbe_env%sim_time = REAL(i_step, KIND=dp)*sbe_env%sim_dt

         ! Determine various outputs -- if not needed, do not calculate expensive matrices
         !                              or run mpi summations
         do_current_output = (cp_print_key_should_output(logger%iter_info, &
                                                         sbe_env%current_section) /= 0)
         do_info = (cp_print_key_should_output(logger%iter_info, sbe_env%run_info_section) /= 0)
         do_band_occs = do_info .OR. & ! Info prints difference in total el. number, so needs band occs.
                        (cp_print_key_should_output(logger%iter_info, sbe_env%occ_section) /= 0)
         do_kp_occs = (cp_print_key_should_output(logger%iter_info, sbe_env%occ_kp_section) /= 0)
         do_current_induced_output = (cp_print_key_should_output(logger%iter_info, &
                                                                 sbe_env%current_induced_section) /= 0)
         ! Update the field to current value
         ! Vector potential holds value from last iteration
         IF (sbe_env%dft_control%apply_efield_field) THEN
            CALL make_field(sbe_env%dft_control, sbe_env%field, sbe_env%sim_step, sbe_env%sim_time)
         END IF
         ! Output the field value to the file/to the __STDOUT__
         ! Default field is zero, so should be safe
         CALL output_field(sbe_env%sim_time, sbe_env%field, sbe_env%vector_potential, &
                           sbe_env%field_section, i_step == sbe_env%sim_start_orig)

         ! Propagate matrices and log observables from the local kpoint group
         CALL propagate_local_kp(sbe_env, qs_env, max_buffer, total_current, current_induced, &
                                 do_info, do_band_occs, do_kp_occs, do_current_output, do_current_induced_output)

         ! Sum over the occupation numbers across all ranks
         IF (sbe_env%integrand_nkp > 0) THEN
            IF (do_band_occs) CALL sbe_env%kpoints%para_env%sum(sbe_env%occ_numbers)
            IF (do_current_output) CALL sbe_env%kpoints%para_env%sum(total_current)
            IF (do_current_induced_output) CALL sbe_env%kpoints%para_env%sum(current_induced)
         END IF

         ! Time-resolved outputs
         ! Done before iteration to match conditions for setting of do_current_output etc.

         ! Run info - outputs initial time/timestep
         CALL output_run_info(sbe_env, max_buffer)

         ! We are now at the next time
         sbe_env%sim_time = REAL(i_step + 1, KIND=dp)*sbe_env%sim_dt

         ! Polarisation current calculation in AO
         ! Therefore, time is increased
         IF (do_current_output) THEN
            CALL output_current(total_current, sbe_env%sim_time, sbe_env%current_section, &
                                do_headers=(i_step == sbe_env%sim_start_orig))
         END IF
         IF (do_current_induced_output) THEN
            CALL output_current(current_induced, sbe_env%sim_time, sbe_env%current_induced_section, &
                                do_headers=(i_step == sbe_env%sim_start_orig), &
                                prefix_opt=" SBE_CURRENT_INDUCED|")
         END IF

         ! Output occupations/vacancies into files
         ! Only output when there is some data, i.e. there is some integrand distribution
         CALL output_occupation_file(sbe_env%occ_numbers(:, :), sbe_env%sim_time, sbe_env%occ_section, &
                                     sbe_env%integrand_dist, header_opt=(i_step == sbe_env%sim_start_orig), vacancy_opt=.FALSE.)
         CALL output_occupation_file(sbe_env%occ_numbers(:, :), sbe_env%sim_time, sbe_env%occ_section, &
                                     sbe_env%integrand_dist, header_opt=(i_step == sbe_env%sim_start_orig), vacancy_opt=.TRUE.)

         ! k-resolved
         CALL output_occupations_kp_file(sbe_env, sbe_env%band_occupations, sbe_env%gathered_occupations, &
                                         headers_opt=(i_step == sbe_env%sim_start_orig))
         CALL output_occupations_kp_file(sbe_env, sbe_env%band_occupations, sbe_env%gathered_occupations, &
                                         headers_opt=(i_step == sbe_env%sim_start_orig), vacancy_opt=.TRUE.)

         ! Increment iterations
         CALL cp_iterate(logger%iter_info, iter_nr=i_step, last=(i_step == sbe_env%sim_nsteps))

         ! Set the current density matrix for the next step
         sbe_env%densmat(:, :, :, :) = sbe_env%densmat_next(:, :, :, :)

         ! Update vector potential
         sbe_env%vector_potential(:) = sbe_env%vector_potential_next(:)

      END DO

      ! Stop iterations
      CALL cp_rm_iter_level(logger, "MD")
      ! Deallocations
      CALL release_sbe_env(sbe_env)

      CALL timestop(handle)
   END SUBROUTINE run_propagation_sbe
! **************************************************************************************************
!> \brief Propagates the local kp group matrices and other observables to the next timestep
!> \param sbe_env SBE environment
!> \param qs_env QS environment, provides the occupations of the initial state
!> \param max_nonidempot Maximum non-idempotency deviation within the local kpoint group
!> \param total_current Current integrated over the local kpoint group
!> \param current_induced Current of rho minus the initially filled bands at k+A, local kpoint group
!> \param do_info Whether to carry out calculations of observables for info printing
!> \param do_band_occs Whether to carry out calculations of observables for band occupations
!> \param do_kp_occs Whether to carry out calculations of observables for k-resolved occupations
!> \param do_current_output Whether to carry out calculations of observables for current
!> \param do_current_induced_output Whether to carry out calculations of observables for the induced current
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE propagate_local_kp(sbe_env, qs_env, max_nonidempot, total_current, current_induced, &
                                 do_info, do_band_occs, do_kp_occs, do_current_output, do_current_induced_output)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      REAL(KIND=dp), INTENT(OUT)                         :: max_nonidempot
      COMPLEX(KIND=dp), DIMENSION(3), INTENT(OUT)        :: total_current, current_induced
      LOGICAL, INTENT(IN)                                :: do_info, do_band_occs, do_kp_occs, &
                                                            do_current_output, &
                                                            do_current_induced_output

      CHARACTER(LEN=*), PARAMETER :: routineN = 'propagate_local_kp'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: densmat_zero
      INTEGER                                            :: handle, ikp, ikp_local, ispin, k
      REAL(KIND=dp)                                      :: buffer

      CALL timeset(routineN, handle)

      ! Default values
      max_nonidempot = 0.0_dp
      total_current(:) = CMPLX(0.0, 0.0, KIND=dp)
      current_induced(:) = CMPLX(0.0, 0.0, KIND=dp)
      IF (do_current_induced_output) ALLOCATE (densmat_zero(sbe_env%n_ao, sbe_env%n_ao))
      sbe_env%occ_numbers(:, :) = 0.0_dp
      ! The source rank prints A(t) to FIELD and can hold no kpoints
      IF (sbe_env%local_nkp == 0) CALL propagate_vector_potential(sbe_env)

      ! Iterate over local group of kpoints
      DO ikp = sbe_env%kpoints%kp_dist(1, sbe_env%mepos), sbe_env%kpoints%kp_dist(2, sbe_env%mepos)
         ikp_local = ikp - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
         ! Recalculate the k-matrices at new kpoints
         DO ispin = 1, sbe_env%n_spin
            ! Set the matrices to the current field
            ! If there is more than one spin species
            ! All spinless matrices are updated, only the ispin matrices are updated
            CALL update_kp_matrices(sbe_env, ikp=ikp, ispin_opt=ispin)
            CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)
            ! Log max idempotency violation in this k-point cycle
            ! Needed here, because only in this loop, the relevant S_kp matrix is calculated
            IF (do_info) THEN
               buffer = nonidempot_metric(sbe_env%densmat(ispin, :, :, ikp_local), sbe_env%overlap_kp, sbe_env%densmat_work)
               IF (buffer > max_nonidempot) max_nonidempot = buffer
            END IF
            CALL propagate_density_at_kp(sbe_env, sbe_env%densmat(ispin, :, :, ikp_local), &
                                         sbe_env%densmat_next(ispin, :, :, ikp_local), ispin, ikp)
         END DO

         ! All k-matrices are now evaluated at the next timestep, i.e. at time t+dt,
         ! with exception of density matrix -- t+dt one is stored in densmat_next

         ! K-point observables

         IF ((do_kp_occs .AND. ikp_in_dist(sbe_env%kset_dist, ikp, sbe_env%mepos)) .OR. & ! kset grid needs densmat^MO
             ((do_band_occs .OR. do_current_output .OR. do_current_induced_output) .AND. &
              ikp_in_dist(sbe_env%integrand_dist, ikp, sbe_env%mepos))) THEN ! mgrid needs densmat^MO
            ! for kset, the spin iteration is outside
            DO ispin = 1, sbe_env%n_spin
               ikp_local = ikp - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
               ! Determine the k-resolved occupations and save them
               CALL gemm_square(sbe_env%eigvectors(ispin, :, :), "C", sbe_env%overlap_kp, "N", &
                                sbe_env%densmat_work(1, :, :))
               CALL gemm_square(sbe_env%densmat_work(1, :, :), "N", sbe_env%densmat_next(ispin, :, :, ikp_local), "N", &
                                sbe_env%densmat_work(2, :, :))
               CALL gemm_square(sbe_env%densmat_work(2, :, :), "N", sbe_env%overlap_kp, "N", &
                                sbe_env%densmat_work(1, :, :))
               CALL gemm_square(sbe_env%densmat_work(1, :, :), "N", sbe_env%eigvectors(ispin, :, :), "N", &
                                sbe_env%densmat_work(2, :, :))
               IF (ikp_in_dist(sbe_env%kset_dist, ikp, sbe_env%mepos)) THEN
                  ikp_local = ikp - sbe_env%kset_dist(1, sbe_env%mepos) + 1
                  DO k = 1, sbe_env%n_ao
                     sbe_env%band_occupations(ikp_local, ispin, k) = sbe_env%densmat_work(2, k, k)
                  END DO
               END IF
            END DO

            ! For integrand grid, the spin iteration is inside add_occ_numbers_kp
            ! Export integrated observables
            IF (ikp_in_dist(sbe_env%integrand_dist, ikp, sbe_env%mepos)) THEN
               ikp_local = ikp - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
               IF (do_band_occs) THEN
                  CALL add_occ_numbers_kp(sbe_env, sbe_env%occ_numbers, sbe_env%densmat_next(:, :, :, ikp_local), ikp)
               END IF
               ! both arms accumulate total_current, the first also the current of densmat - P^0
               IF (do_current_induced_output) THEN
                  DO ispin = 1, sbe_env%n_spin
                     ! P^0: filled bands of the initial state at k+A(t+dt), eigenvectors set by the propagation
                     CALL init_densmat_at_kp(densmat_zero, ispin, qs_env, sbe_env)
                     CALL add_current_kp(sbe_env, sbe_env%densmat_next(ispin, :, :, ikp_local), &
                                         ispin, total_current(:), ikp, densmat_zero, current_induced(:))
                  END DO
               ELSE IF (do_current_output) THEN
                  DO ispin = 1, sbe_env%n_spin
                     CALL add_current_kp(sbe_env, sbe_env%densmat_next(ispin, :, :, ikp_local), &
                                         ispin, total_current(:), ikp)
                  END DO
               END IF
            END IF
         END IF

      END DO

      IF (do_current_induced_output) DEALLOCATE (densmat_zero)

      CALL timestop(handle)
   END SUBROUTINE propagate_local_kp
! **************************************************************************************************
!> \brief Propagates from one density to other, switch between different propagators here
!> \param sbe_env SBE environment
!> \param densmat_old Explicit old density
!> \param densmat_new Explicit new density
!> \param ispin ...
!> \param ikp ...
!> \date 12.2025
!> \author Stepan Marek
!> \note Uses the previously calculated overlap, inverse overlap and hamiltonian in kspace
!> \note Field/vector potential calculation done in here, since there is explicit t dependence
! **************************************************************************************************
   SUBROUTINE propagate_density_at_kp(sbe_env, densmat_old, densmat_new, ispin, ikp)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: densmat_old
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: densmat_new
      INTEGER, INTENT(IN)                                :: ispin, ikp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'propagate_density_at_kp'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! RK-4
      ! k1 term
      ! Vector potential is always set from before
      CALL propagator_commutator(sbe_env%densmat_work(1, :, :), &
                                 sbe_env%inv_overlap_kp(:, :), &
                                 sbe_env%ham_kp(ispin, :, :), &
                                 densmat_old(:, :), &
                                 densmat_new(:, :))
      ! Add the damping term -- eigvectors set before
      CALL get_damping_term(sbe_env, sbe_env%damping, densmat_old(:, :), ispin)
      ! k1 term for the density matrix
      sbe_env%densmat_work(1, :, :) = sbe_env%densmat_work(1, :, :) + sbe_env%damping(:, :)
      ! k1 term for vector potential
      sbe_env%vector_potential_ks(1, :) = -sbe_env%field(:)
      ! k2 and k3 terms are evaluated at t+Delta t/2 - recalculate h, S, S^(-1), eigectors and field
      ! k2 term
      ! Update the field, mid-point
      CALL propagate_field(sbe_env, sbe_env%field_next, sbe_env%vector_potential_next, &
                           step_opt=0, dt_opt=0.5_dp*sbe_env%sim_dt)
      sbe_env%vector_potential_ks(2, :) = -sbe_env%field_next(:)
      ! Use staging vector potential from k1 for kp-matrices
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + &
                                         sbe_env%vector_potential_ks(1, :)*0.5_dp*sbe_env%sim_dt
      ! Since vector potential changes, update kp matrices
      CALL update_kp_matrices(sbe_env, ikp, sbe_env%vector_potential_next, sbe_env%field_next(:), &
                              ispin_opt=ispin)
      ! Update the eigvectors
      CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)
      ! Propagate
      CALL propagator_commutator(sbe_env%densmat_work(2, :, :), &
                                 sbe_env%inv_overlap_kp(:, :), &
                                 sbe_env%ham_kp(ispin, :, :), &
                                 densmat_old(:, :) + &
                                 sbe_env%sim_dt*0.5_dp*sbe_env%densmat_work(1, :, :), &
                                 densmat_new(:, :))
      ! Add the non-commutator terms - damping
      CALL get_damping_term(sbe_env, sbe_env%damping, &
                            densmat_old(:, :) + sbe_env%sim_dt*0.5_dp*sbe_env%densmat_work(1, :, :), &
                            ispin)
      sbe_env%densmat_work(2, :, :) = sbe_env%densmat_work(2, :, :) + sbe_env%damping(:, :)
      ! k3 term
      sbe_env%vector_potential_ks(3, :) = -sbe_env%field_next(:)
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + &
                                         sbe_env%vector_potential_ks(2, :)*0.5_dp*sbe_env%sim_dt
      ! Vector potential updated, update kp-matrices
      CALL update_kp_matrices(sbe_env, ikp, sbe_env%vector_potential_next, sbe_env%field_next(:), &
                              ispin_opt=ispin)
      CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)
      CALL propagator_commutator(sbe_env%densmat_work(3, :, :), &
                                 sbe_env%inv_overlap_kp(:, :), &
                                 sbe_env%ham_kp(ispin, :, :), &
                                 densmat_old(:, :) + &
                                 sbe_env%sim_dt*0.5_dp*sbe_env%densmat_work(2, :, :), &
                                 densmat_new(:, :))
      ! Add the non-commutator terms - damping
      CALL get_damping_term(sbe_env, sbe_env%damping, &
                            densmat_old(:, :) + sbe_env%sim_dt*0.5_dp*sbe_env%densmat_work(2, :, :), &
                            ispin)
      sbe_env%densmat_work(3, :, :) = sbe_env%densmat_work(3, :, :) + sbe_env%damping(:, :)
      ! k4 term is evaluated at t+Delta t - recalculate h, S, S^(-1) and field
      ! k4 term
      CALL propagate_field(sbe_env, sbe_env%field_next, sbe_env%vector_potential_next, &
                           step_opt=1, dt_opt=sbe_env%sim_dt)
      sbe_env%vector_potential_ks(4, :) = -sbe_env%field_next(:)
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + &
                                         sbe_env%vector_potential_ks(3, :)*sbe_env%sim_dt
      ! Since vector potential changes, update kp matrices
      CALL update_kp_matrices(sbe_env, ikp, sbe_env%vector_potential_next, sbe_env%field_next(:), &
                              ispin_opt=ispin)
      ! Update the eigvectors
      CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)
      CALL propagator_commutator(sbe_env%densmat_work(4, :, :), &
                                 sbe_env%inv_overlap_kp(:, :), &
                                 sbe_env%ham_kp(ispin, :, :), &
                                 densmat_old(:, :) + &
                                 sbe_env%sim_dt*sbe_env%densmat_work(3, :, :), &
                                 densmat_new(:, :))
      ! Add the non-commutator terms - damping
      CALL get_damping_term(sbe_env, sbe_env%damping, &
                            densmat_old(:, :) + sbe_env%sim_dt*sbe_env%densmat_work(3, :, :), &
                            ispin)
      sbe_env%densmat_work(4, :, :) = sbe_env%densmat_work(4, :, :) + sbe_env%damping(:, :)
      ! Final determination of next step
      densmat_new(:, :) = densmat_old(:, :) + &
                          sbe_env%sim_dt*(sbe_env%densmat_work(1, :, :) + 2.0_dp*sbe_env%densmat_work(2, :, :) + &
                                          2.0_dp*sbe_env%densmat_work(3, :, :) + sbe_env%densmat_work(4, :, :))/6.0_dp
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + (sbe_env%sim_dt/6.0_dp)* &
                                         (sbe_env%vector_potential_ks(1, :) + 2.0_dp*sbe_env%vector_potential_ks(2, :) + &
                                          2.0_dp*sbe_env%vector_potential_ks(3, :) + sbe_env%vector_potential_ks(4, :))
      ! Determine the kp-matrices at the proper integrated k-point
      CALL update_kp_matrices(sbe_env, ikp, sbe_env%vector_potential_next, sbe_env%field_next(:), &
                              ispin_opt=ispin)
      CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)

      CALL timestop(handle)
   END SUBROUTINE propagate_density_at_kp
! **************************************************************************************************
!> \brief A(t+dt) into vector_potential_next by the RK4 step of propagate_density_at_kp, so that a
!>        rank without kpoints holds the A(t) the propagating ranks use:
!>        A(t+dt) = A(t) - dt/6 (E(t) + 4 E(t+dt/2) + E(t+dt))
!> \param sbe_env SBE environment
!> \date 12.2026
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE propagate_vector_potential(sbe_env)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env

      sbe_env%vector_potential_ks(1, :) = -sbe_env%field(:)
      CALL propagate_field(sbe_env, sbe_env%field_next, sbe_env%vector_potential_next, &
                           step_opt=0, dt_opt=0.5_dp*sbe_env%sim_dt)
      sbe_env%vector_potential_ks(2, :) = -sbe_env%field_next(:)
      sbe_env%vector_potential_ks(3, :) = -sbe_env%field_next(:)
      CALL propagate_field(sbe_env, sbe_env%field_next, sbe_env%vector_potential_next, &
                           step_opt=1, dt_opt=sbe_env%sim_dt)
      sbe_env%vector_potential_ks(4, :) = -sbe_env%field_next(:)
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + (sbe_env%sim_dt/6.0_dp)* &
                                         (sbe_env%vector_potential_ks(1, :) + 2.0_dp*sbe_env%vector_potential_ks(2, :) + &
                                          2.0_dp*sbe_env%vector_potential_ks(3, :) + sbe_env%vector_potential_ks(4, :))
   END SUBROUTINE propagate_vector_potential
! **************************************************************************************************
!> \brief Calculates the propagator commutator, used in different propagator methods
!> \param commutator Resulting commutator matrix
!> \param inv_overlap Inverse overlap matrix
!> \param ham Hamiltonian matrix
!> \param densmat density matrix
!> \param work workspace, same dimensions as the matrices
!> \date 12.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE propagator_commutator(commutator, inv_overlap, ham, densmat, work)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: commutator
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: inv_overlap, ham, densmat
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: work

      ! S^(-1) h rho(t)
      CALL gemm_square(inv_overlap, 'N', ham, 'C', densmat, 'N', work)
      ! rho (t) h S^(-1)
      CALL gemm_square(densmat, 'N', ham, 'N', inv_overlap, 'N', commutator)

      commutator(:, :) = CMPLX(0.0, -1.0, KIND=dp)*(work(:, :) - commutator(:, :))
   END SUBROUTINE propagator_commutator
! **************************************************************************************************
!> \brief Updates kpoint matrices based on the current value of field and vector potential
!> \param sbe_env SBE Environment -- kpoint matrices are stored there
!> \param ikp Current (global) kpoint index
!> \param current_vector_opt Use this vector potential instead of the one in sbe_env (for staging)
!> \param field_opt Use this E-field instead of the one in sbe_env (for staging)
!> \param ispin_opt Only carry out calculations for this spin (concerns only H^0)
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE update_kp_matrices(sbe_env, ikp, current_vector_opt, field_opt, ispin_opt)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      INTEGER, INTENT(IN)                                :: ikp
      REAL(KIND=dp), DIMENSION(3), OPTIONAL              :: current_vector_opt, field_opt
      INTEGER, INTENT(IN), OPTIONAL                      :: ispin_opt

      INTEGER                                            :: info, ispin, j, k, spin_high, spin_low
      REAL(KIND=dp), DIMENSION(3)                        :: field, xkp_current

      ! Calculate the xkp based on equilibrium xkp and vector potential
      ! Save the shift for use with observables
      IF (PRESENT(current_vector_opt)) THEN
         sbe_env%xkp_shift(:) = &
            MATMUL(TRANSPOSE(sbe_env%hmat), current_vector_opt(:))/twopi
      ELSE
         sbe_env%xkp_shift(:) = &
            MATMUL(TRANSPOSE(sbe_env%hmat), sbe_env%vector_potential(:))/twopi
      END IF

      xkp_current(:) = sbe_env%kpoints%xkp(:, ikp) + sbe_env%xkp_shift(:)

      ! Determine the field
      IF (PRESENT(field_opt)) THEN
         field(:) = field_opt(:)
      ELSE
         field(:) = sbe_env%field(:)
      END IF

      ! Now, with the kpoint coordinate, calculate the matrices
      ! Start with overlap
      CALL rs_to_kp(sbe_env%overlap_rs(1, :, :, :), sbe_env%overlap_kp(:, :), &
                    sbe_env%kpoints%index_to_cell, xkp_current)

      ! Calculate the inverse overlap
      sbe_env%inv_overlap_kp(:, :) = sbe_env%overlap_kp(:, :)
      CALL invcmat(sbe_env%inv_overlap_kp, info)
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "Overlap matrix inverse failed.")
      END IF

      ! Continue with direction dependent operators
      DO j = 1, 3
         ! Moments
         CALL rs_to_kp(sbe_env%moments_rs(j, :, :, :), sbe_env%moments_kp(j, :, :), &
                       sbe_env%kpoints%index_to_cell, xkp_current)
      END DO

      ! Continue with spin dependent operators
      IF (PRESENT(ispin_opt)) THEN
         spin_low = ispin_opt
         spin_high = ispin_opt
      ELSE
         spin_low = 1
         spin_high = sbe_env%n_spin
      END IF
      DO ispin = spin_low, spin_high
         ! Equilibrium Hamiltonian
         CALL rs_to_kp(sbe_env%ham_zero_rs(ispin, :, :, :), sbe_env%ham_zero_kp(ispin, :, :), &
                       sbe_env%kpoints%index_to_cell, xkp_current)
         ! Purify the equilibrium Hamiltonian
         DO j = 1, sbe_env%n_ao
            DO k = 1, sbe_env%n_ao
               ! Use ham_kp as workspace
               sbe_env%ham_kp(ispin, j, k) = CMPLX(0.5, 0.0, KIND=dp)* &
                                             (sbe_env%ham_zero_kp(ispin, j, k) + CONJG(sbe_env%ham_zero_kp(ispin, k, j)))
            END DO
         END DO
         ! Overwrite the original Hamiltonian
         sbe_env%ham_zero_kp(ispin, :, :) = sbe_env%ham_kp(ispin, :, :)
         ! ham_zero_kp is now manifestly Hermitian
         ! With moments in place, construct the effective Hamiltonian
         ! ham_kp already contains ham_zero_kp
         DO j = 1, 3
            sbe_env%ham_kp(ispin, :, :) = sbe_env%ham_kp(ispin, :, :) + &
                                          field(j)*sbe_env%moments_kp(j, :, :)
         END DO
      END DO
   END SUBROUTINE update_kp_matrices
! **************************************************************************************************
!> \brief Either reads RS Hamiltonian from restart file or runs scf
!> \param sbe_env SBE environment
!> \param qs_env QS environment, for running the SCF
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE read_restart_or_run_scf(sbe_env, qs_env)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: info
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_h_kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      NULLIFY (cell, particle_set)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)

      CALL read_ham_rs_restart(sbe_env%ham_rs_restart_section, sbe_env%ham_zero_rs, &
                               cell, particle_set, info)

      IF (info > 0) THEN
         ! Report
         SELECT CASE (info)
         CASE (1)
            ! File not found
            IF (sbe_env%unit_nr > 0) WRITE (sbe_env%unit_nr, "(A)") &
               " SBE| Restart Hamiltonian file not found - running SCF calculation"
         CASE (2)
            ! Mismatched restart file - need to abort to not overwrite different file
            CPABORT("SBE : Restart Hamiltonian file mismatched (dimensions or file format).")
         CASE (3)
            CPABORT("SBE : Restart Hamiltonian file mismatched (cell).")
         CASE (4)
            CPABORT("SBE : Restart Hamiltonian file mismatched (atomic positions).")
         CASE (5)
            CPABORT("SBE : Restart Hamiltonian file mismatched (atomic numbers or kind labels).")
         CASE DEFAULT
            ! Other unknown error, rerun SCF
            IF (sbe_env%unit_nr > 0) WRITE (sbe_env%unit_nr, "(A)") &
               " SBE| Restart Hamiltonian file error - running SCF calculation"
         END SELECT
         ! Run the actual SCF calculation
         CALL scf(qs_env)
         ! Extract the ks-matrix and distribute it
         CALL get_qs_env(qs_env, matrix_ks_kp=matrix_h_kp, kpoints=kpoints)
         CALL replicate_rs_matrices(matrix_h_kp, kpoints, sbe_env%ham_zero_rs, sbe_env%kpoints%cell_to_index)
         ! Save it for later, if required
         CALL output_ham_rs_restart(sbe_env%ham_rs_restart_section, sbe_env%ham_zero_rs, &
                                    cell, particle_set)
      ELSE
         IF (sbe_env%unit_nr > 0) WRITE (sbe_env%unit_nr, "(A)") " SBE| Skipping SCF calculation - RS Hamiltonian read from file"
      END IF
   END SUBROUTINE read_restart_or_run_scf
! **************************************************************************************************
!> \brief Calculates the eigenvalues on the local part of the kset grid
!> \param sbe_env SBE environment
!> \param local_eigvals Correctly (according to sbe_env%kset_dist) allocated array for band energies
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE calculate_local_bandstructure(sbe_env, local_eigvals)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: local_eigvals

      INTEGER                                            :: ikp, ikp_local, ispin

      ! Iterate over local part of kset_dist, for which bandstructure is calculated
      DO ikp = sbe_env%kset_dist(1, sbe_env%mepos), sbe_env%kset_dist(2, sbe_env%mepos)
         ! Explicitly set the fields to zero
         sbe_env%field(:) = 0.0_dp
         sbe_env%vector_potential(:) = 0.0_dp
         ikp_local = ikp - sbe_env%kset_dist(1, sbe_env%mepos) + 1
         DO ispin = 1, sbe_env%n_spin
            CALL update_kp_matrices(sbe_env, ikp=ikp, ispin_opt=ispin)
            CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)

            ! Log the eigenvalues
            local_eigvals(ikp_local, :, ispin) = sbe_env%eigvals(ispin, :)
         END DO
      END DO
   END SUBROUTINE calculate_local_bandstructure
END MODULE sbe
