!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief  Methods dealing with Neural Network potentials
!> \author Christoph Schran (christoph.schran@rub.de)
!> \author Dhruv Sharma (ds2173@cam.ac.uk)
!> \author Claudio Malvino (claudiormal@gmail.com)
!> \date   2020-10-10
! **************************************************************************************************
MODULE nnp_force

   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE cp_subsys_types,                 ONLY: cp_subsys_get,&
                                              cp_subsys_type
   USE cp_units,                        ONLY: cp_unit_from_cp2k
   USE distribution_1d_types,           ONLY: distribution_1d_type
   USE input_constants,                 ONLY: nnp_gpu_prec_mixed,&
                                              nnp_use_gpu_on
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp
   USE nnp_acsf,                        ONLY: nnp_calc_acsf,&
                                              nnp_prepare_neighbor_cache
   USE nnp_environment_types,           ONLY: nnp_arc_type,&
                                              nnp_env_get,&
                                              nnp_type
   USE nnp_gpu,                         ONLY: nnp_gpu_energy_force
   USE nnp_model,                       ONLY: nnp_gradients,&
                                              nnp_predict
   USE particle_types,                  ONLY: particle_type
   USE periodic_table,                  ONLY: get_ptable_info
   USE physcon,                         ONLY: angstrom
   USE virial_types,                    ONLY: virial_type

!$ USE OMP_LIB, ONLY: omp_get_max_threads, omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   LOGICAL, PARAMETER, PRIVATE :: debug_this_module = .FALSE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'nnp_force'

   PUBLIC :: nnp_calc_energy_force, nnp_scatter_dgdr_to_forces

CONTAINS

! **************************************************************************************************
!> \brief Calculate the energy and force for a given configuration with the NNP
!> \param nnp ...
!> \param calc_forces ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
!> \author Claudio Malvino (claudiormal@gmail.com)
! **************************************************************************************************
   SUBROUTINE nnp_calc_energy_force(nnp, calc_forces)
      TYPE(nnp_type), INTENT(INOUT), POINTER             :: nnp
      LOGICAL, INTENT(IN)                                :: calc_forces

      CHARACTER(LEN=*), PARAMETER :: routineN = 'nnp_calc_energy_force'

      INTEGER                                            :: handle, handle_loop, i, i_com, ie, ig, &
                                                            il, ind, istart, j, k, m, &
                                                            max_input_nodes, mecalc, &
                                                            n_input_nodes, nthreads, t, tid
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: allcalc
      LOGICAL                                            :: calc_stress, run_cpu_path, use_gpu_path, &
                                                            validate
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: denergydsym
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: val_energy
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: stress, val_force, val_stress
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: my_cstress_t, my_force_t
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(distribution_1d_type), POINTER                :: local_particles
      TYPE(nnp_arc_type), ALLOCATABLE, DIMENSION(:)      :: my_arc
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(section_vals_type), POINTER                   :: print_section
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)

      NULLIFY (particle_set, logger, local_particles, subsys, &
               atomic_kind_set)
      logger => cp_get_default_logger()

      CPASSERT(ASSOCIATED(nnp))
      CPASSERT(nnp%n_committee >= 1)
      CALL nnp_env_get(nnp_env=nnp, particle_set=particle_set, &
                       subsys=subsys, local_particles=local_particles, &
                       atomic_kind_set=atomic_kind_set)

      CALL cp_subsys_get(subsys, &
                         virial=virial)

      calc_stress = virial%pv_availability .AND. (.NOT. virial%pv_numer)
      IF (calc_stress .AND. .NOT. calc_forces) THEN
         CPABORT('Stress cannot be calculated without forces')
      END IF

      nnp%atomic_energy(:, :) = 0.0_dp
      IF (calc_forces) nnp%myforce(:, :, :) = 0.0_dp
      IF (calc_forces) nnp%committee_forces(:, :, :) = 0.0_dp
      IF (calc_stress) nnp%committee_stress(:, :, :) = 0.0_dp

      !fill coord array
      ig = 1
      DO i = 1, nnp%n_ele
         DO j = 1, nnp%num_atoms
            IF (nnp%ele(i) == particle_set(j)%atomic_kind%element_symbol) THEN
               DO m = 1, 3
                  nnp%coord(m, ig) = particle_set(j)%r(m)
               END DO
               nnp%atoms(ig) = nnp%ele(i)
               CALL get_ptable_info(nnp%atoms(ig) (1:2), number=nnp%nuc_atoms(ig))
               nnp%ele_ind(ig) = i
               nnp%sort(ig) = j
               nnp%sort_inv(j) = ig
               ig = ig + 1
            END IF
         END DO
      END DO

      ! parallelization:
      mecalc = nnp%num_atoms/logger%para_env%num_pe + &
               MIN(MOD(nnp%num_atoms, logger%para_env%num_pe)/ &
                   (logger%para_env%mepos + 1), 1)
      ALLOCATE (allcalc(logger%para_env%num_pe))
      allcalc(:) = 0
      CALL logger%para_env%allgather(mecalc, allcalc)
      istart = 1
      DO i = 2, logger%para_env%mepos + 1
         istart = istart + allcalc(i - 1)
      END DO

      ! reset extrapolation status
      nnp%output_expol = .FALSE.

      CALL nnp_prepare_neighbor_cache(nnp)

      max_input_nodes = 0
      DO i = 1, nnp%n_ele
         max_input_nodes = MAX(max_input_nodes, nnp%arc(i)%n_nodes(1))
      END DO

      ! The GPU path runs the whole per-rank step (neighbour walk, descriptors,
      ! network and force assembly) on the device. It handles energies, forces
      ! and, when a stress tensor is requested, the analytical virial the
      ! scatter kernels accumulate alongside the forces. Energy-only evaluations
      ! always use the CPU loop.
      use_gpu_path = (nnp%use_gpu == nnp_use_gpu_on) .AND. calc_forces
      ! VALIDATE runs the CPU reference in shadow mode against the device
      ! results, so both paths execute on a validating evaluation.
      validate = use_gpu_path .AND. nnp%validate_gpu
      run_cpu_path = (.NOT. use_gpu_path) .OR. validate

      ! number of threads that will run the atom loop below. The per-thread
      ! accumulator slabs belong to the CPU loop: the device kernels scatter
      ! straight into nnp%myforce and nnp%committee_stress.
      nthreads = 1
!$    nthreads = omp_get_max_threads()
      IF (calc_forces .AND. run_cpu_path) THEN
         ! dGdr lives in per-element workspace; no global (3, n_sf, num_atoms) slab.
         ALLOCATE (my_force_t(3, nnp%num_atoms, nnp%n_committee, 0:nthreads - 1))
         my_force_t(:, :, :, :) = 0.0_dp
         IF (calc_stress) THEN
            ALLOCATE (my_cstress_t(3, 3, nnp%n_committee, 0:nthreads - 1))
            my_cstress_t(:, :, :, :) = 0.0_dp
         END IF
      END IF

      ! Per-rank timer around the per-atom work. CP2K aggregates the label as
      ! avg/max across ranks, so max - avg measures the load imbalance.
      CALL timeset('nnp_per_rank_atom_loop', handle_loop)

      IF (use_gpu_path) THEN
         CALL nnp_gpu_energy_force(nnp, istart, mecalc, max_input_nodes, calc_stress)
         IF (validate) THEN
            ! Snapshot the device results and clear the accumulators, so the
            ! CPU reference below rebuilds them from scratch for the comparison.
            ALLOCATE (val_energy, SOURCE=nnp%atomic_energy)
            ALLOCATE (val_force, SOURCE=nnp%myforce)
            IF (calc_stress) ALLOCATE (val_stress, SOURCE=nnp%committee_stress)
            nnp%atomic_energy(:, :) = 0.0_dp
            nnp%myforce(:, :, :) = 0.0_dp
            IF (calc_stress) nnp%committee_stress(:, :, :) = 0.0_dp
         END IF
      END IF
      IF (run_cpu_path) THEN

         ! Thread the loop over atomic centres. Each thread works on its own copy
         ! of the networks (my_arc), its own workspace column (selected by
         ! omp_get_thread_num inside the ACSF routines) and its own slab of
         ! my_force_t/my_cstress_t. SCHEDULE(STATIC) hands out contiguous atom
         ! blocks in thread order, so the ordered sum over threads after the
         ! region reproduces the serial summation order exactly.
         !$OMP PARALLEL DEFAULT(NONE) &
         !$OMP          SHARED(calc_forces, calc_stress, istart, max_input_nodes, mecalc, &
         !$OMP                 my_cstress_t, my_force_t, nnp) &
         !$OMP          PRIVATE(i, i_com, ind, ie, il, j, n_input_nodes, tid, my_arc, denergydsym, stress)

         tid = 1
!$       tid = omp_get_thread_num() + 1

         ! Copy the networks for this thread. ALLOCATE with SOURCE= rather than
         ! plain assignment: allocate-on-assignment to an ALLOCATABLE is what
         ! -Werror=realloc-lhs rejects in the debug builds. SOURCE= copies the
         ! shape, the bounds and the values, so the copy is structurally identical
         ! to the original either way. %layer itself is a POINTER array and is
         ! allocated and freed explicitly.
         ALLOCATE (my_arc(nnp%n_ele))
         DO ie = 1, nnp%n_ele
            ALLOCATE (my_arc(ie)%n_nodes, SOURCE=nnp%arc(ie)%n_nodes)
            ALLOCATE (my_arc(ie)%layer(nnp%n_layer))
            DO il = 1, nnp%n_layer
               IF (ALLOCATED(nnp%arc(ie)%layer(il)%weights)) THEN
                  ALLOCATE (my_arc(ie)%layer(il)%weights, SOURCE=nnp%arc(ie)%layer(il)%weights)
               END IF
               IF (ALLOCATED(nnp%arc(ie)%layer(il)%bweights)) THEN
                  ALLOCATE (my_arc(ie)%layer(il)%bweights, SOURCE=nnp%arc(ie)%layer(il)%bweights)
               END IF
               IF (ALLOCATED(nnp%arc(ie)%layer(il)%node)) THEN
                  ALLOCATE (my_arc(ie)%layer(il)%node, SOURCE=nnp%arc(ie)%layer(il)%node)
               END IF
               IF (ALLOCATED(nnp%arc(ie)%layer(il)%node_grad)) THEN
                  ALLOCATE (my_arc(ie)%layer(il)%node_grad, SOURCE=nnp%arc(ie)%layer(il)%node_grad)
               END IF
               IF (ALLOCATED(nnp%arc(ie)%layer(il)%tmp_der)) THEN
                  ALLOCATE (my_arc(ie)%layer(il)%tmp_der, SOURCE=nnp%arc(ie)%layer(il)%tmp_der)
               END IF
            END DO
         END DO

         IF (calc_forces) THEN
            ALLOCATE (denergydsym(max_input_nodes))
            denergydsym(:) = 0.0_dp
            IF (calc_stress) THEN
               ALLOCATE (stress(3, 3, max_input_nodes))
               stress(:, :, :) = 0.0_dp
            END IF
         END IF

         ! calc atomic contribution to energy and force
         !$OMP DO SCHEDULE(STATIC)
         DO i = istart, istart + mecalc - 1

            ! determine index of atom type and offset
            ind = nnp%ele_ind(i)
            n_input_nodes = nnp%arc(ind)%n_nodes(1)

            ! reset input nodes of ele(ind):
            my_arc(ind)%layer(1)%node(:) = 0.0_dp

            ! compute sym fnct values
            IF (calc_forces) THEN
               !reset input grads of ele(ind):
               my_arc(ind)%layer(1)%node_grad(:) = 0.0_dp
               IF (calc_stress) THEN
                  stress(:, :, 1:n_input_nodes) = 0.0_dp
                  CALL nnp_calc_acsf(nnp, i, .TRUE., my_arc(ind), stress(:, :, 1:n_input_nodes))
               ELSE
                  CALL nnp_calc_acsf(nnp, i, .TRUE., my_arc(ind))
               END IF
            ELSE
               CALL nnp_calc_acsf(nnp, i, .FALSE., my_arc(ind))
            END IF

            DO i_com = 1, nnp%n_committee
               ! predict energy
               CALL nnp_predict(my_arc(ind), nnp, i_com)
               nnp%atomic_energy(i, i_com) = my_arc(ind)%layer(nnp%n_layer)%node(1) + &
                                             nnp%atom_energies(ind)

               ! predict forces
               IF (calc_forces) THEN
                  denergydsym(1:n_input_nodes) = 0.0_dp
                  CALL nnp_gradients(my_arc(ind), nnp, i_com, denergydsym(1:n_input_nodes))

                  ! Force scatter into this thread's private accumulator slab; see
                  ! nnp_scatter_dgdr_to_forces below, also reused by the helium-NNP
                  ! coupling in src/motion/helium_interactions.F.
                  CALL nnp_scatter_dgdr_to_forces(nnp, ind, i, denergydsym(1:n_input_nodes), &
                                                  my_force_t(:, :, i_com, tid - 1))

                  IF (calc_stress) THEN
                     DO j = 1, n_input_nodes
                        my_cstress_t(:, :, i_com, tid - 1) = my_cstress_t(:, :, i_com, tid - 1) - &
                                                             denergydsym(j)*stress(:, :, j)
                     END DO
                  END IF
               END IF
            END DO

         END DO ! loop over num_atoms
         !$OMP END DO

         IF (calc_forces) THEN
            DEALLOCATE (denergydsym)
            IF (calc_stress) DEALLOCATE (stress)
         END IF
         ! Free this thread's copy of the networks. %layer is a POINTER array, and
         ! deallocating a pointer array does NOT release the ALLOCATABLE components
         ! of its elements, so each one is released explicitly. Without this the
         ! whole per-thread network copy leaks once per thread per MD step; the
         ! LeakSanitizer in CP2K's pdbg CI build reports it. (%n_nodes needs no such
         ! treatment: my_arc is ALLOCATABLE, and deallocating an allocatable does
         ! cascade to its allocatable components.)
         DO ie = 1, nnp%n_ele
            DO il = 1, nnp%n_layer
               IF (ALLOCATED(my_arc(ie)%layer(il)%weights)) DEALLOCATE (my_arc(ie)%layer(il)%weights)
               IF (ALLOCATED(my_arc(ie)%layer(il)%bweights)) DEALLOCATE (my_arc(ie)%layer(il)%bweights)
               IF (ALLOCATED(my_arc(ie)%layer(il)%node)) DEALLOCATE (my_arc(ie)%layer(il)%node)
               IF (ALLOCATED(my_arc(ie)%layer(il)%node_grad)) DEALLOCATE (my_arc(ie)%layer(il)%node_grad)
               IF (ALLOCATED(my_arc(ie)%layer(il)%tmp_der)) DEALLOCATE (my_arc(ie)%layer(il)%tmp_der)
            END DO
            DEALLOCATE (my_arc(ie)%layer)
         END DO
         DEALLOCATE (my_arc)
         !$OMP END PARALLEL

         ! Sum the per-thread slabs in ascending thread order. Together with the
         ! static schedule above this keeps the summation order of the serial
         ! loop, so forces are bit-identical to serial for any thread count.
         IF (calc_forces) THEN
            DO t = 0, nthreads - 1
               nnp%myforce(:, :, :) = nnp%myforce(:, :, :) + my_force_t(:, :, :, t)
            END DO
            DEALLOCATE (my_force_t)
            IF (calc_stress) THEN
               DO t = 0, nthreads - 1
                  nnp%committee_stress(:, :, :) = nnp%committee_stress(:, :, :) + my_cstress_t(:, :, :, t)
               END DO
               DEALLOCATE (my_cstress_t)
            END IF
         END IF

      END IF

      CALL timestop(handle_loop)

      ! Compare the CPU reference built above against the device snapshot, then
      ! continue with the device results.
      IF (validate) THEN
         IF (calc_stress) THEN
            CALL nnp_gpu_validate(nnp, logger, val_energy, val_force, val_stress)
         ELSE
            CALL nnp_gpu_validate(nnp, logger, val_energy, val_force)
         END IF
      END IF

      ! calculate energy:
      CALL logger%para_env%sum(nnp%atomic_energy(:, :))
      nnp%committee_energy(:) = SUM(nnp%atomic_energy, 1)
      nnp%nnp_potential_energy = SUM(nnp%committee_energy)/REAL(nnp%n_committee, dp)

      IF (calc_forces) THEN
         ! bring myforce to force array
         DO j = 1, nnp%num_atoms
            DO k = 1, 3
               nnp%committee_forces(k, (nnp%sort(j)), :) = nnp%myforce(k, j, :)
            END DO
         END DO
         CALL logger%para_env%sum(nnp%committee_forces)
         nnp%nnp_forces(:, :) = SUM(nnp%committee_forces, DIM=3)/REAL(nnp%n_committee, dp)
         DO j = 1, nnp%num_atoms
            particle_set(j)%f(:) = nnp%nnp_forces(:, j)
         END DO
      END IF

      IF (calc_stress) THEN
         CALL logger%para_env%sum(nnp%committee_stress)
         virial%pv_virial = SUM(nnp%committee_stress, DIM=3)/REAL(nnp%n_committee, dp)
      END IF

      ! Bias the standard deviation of committee disagreement
      IF (nnp%bias) THEN
         CALL nnp_bias_sigma(nnp, calc_forces)
         nnp%nnp_potential_energy = nnp%nnp_potential_energy + nnp%bias_energy
         IF (calc_forces) THEN
            DO j = 1, nnp%num_atoms
               particle_set(j)%f(:) = particle_set(j)%f(:) + nnp%bias_forces(:, j)
            END DO
         END IF
         ! print properties if requested
         print_section => section_vals_get_subs_vals(nnp%nnp_input, "BIAS%PRINT")
         CALL nnp_print_bias(nnp, print_section)
      END IF

      ! print properties if requested
      print_section => section_vals_get_subs_vals(nnp%nnp_input, "PRINT")
      CALL nnp_print(nnp, print_section)

      DEALLOCATE (allcalc)

      CALL timestop(handle)

   END SUBROUTINE nnp_calc_energy_force

! **************************************************************************************************
!> \brief Compare the CPU reference results against the device results, keep
!>        the device results, and abort when the two disagree.
!>
!> Runs on the rank-local accumulators, before any parallel reduction: the
!> per-atom committee energies, the per-rank force contributions, and, when a
!> stress tensor is requested, the per-rank virial contributions. The metric is
!> the relative difference floored at one, so small values are compared
!> absolutely. The atomic additions of the device descriptor accumulation give
!> its results a scheduling-dependent summation order, which bounds the
!> agreement of the all-FP64 path; the FP32 angular symmetry functions of the
!> MIXED path perturb the results much further, so its tolerances are looser.
!>
!> \param nnp        NNP environment holding the CPU results; overwritten with
!>                   the device results on success.
!> \param logger     Default logger, for its parallel environment.
!> \param gpu_energy Device per-atom committee energies.
!> \param gpu_force  Device per-rank force contributions.
!> \param gpu_stress Device per-rank virial contributions; present exactly when
!>                   the evaluation computed a stress tensor.
!> \author Dhruv Sharma (ds2173@cam.ac.uk)
! **************************************************************************************************
   SUBROUTINE nnp_gpu_validate(nnp, logger, gpu_energy, gpu_force, gpu_stress)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      TYPE(cp_logger_type), POINTER                      :: logger
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: gpu_energy
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: gpu_force
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: gpu_stress

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'nnp_gpu_validate'

      CHARACTER(LEN=2*default_string_length)             :: message
      INTEGER                                            :: handle, unit_nr
      REAL(KIND=dp)                                      :: diff_energy, diff_force, diff_stress, &
                                                            tol_energy, tol_force

      CALL timeset(routineN, handle)

      IF (nnp%gpu_precision == nnp_gpu_prec_mixed) THEN
         tol_energy = 1.0E-5_dp
         tol_force = 1.0E-4_dp
      ELSE
         tol_energy = 1.0E-9_dp
         tol_force = 1.0E-8_dp
      END IF

      diff_energy = MAXVAL(ABS(nnp%atomic_energy - gpu_energy)/ &
                           MAX(1.0_dp, ABS(nnp%atomic_energy)))
      diff_force = MAXVAL(ABS(nnp%myforce - gpu_force)/ &
                          MAX(1.0_dp, ABS(nnp%myforce)))
      diff_stress = 0.0_dp
      IF (PRESENT(gpu_stress)) THEN
         diff_stress = MAXVAL(ABS(nnp%committee_stress - gpu_stress)/ &
                              MAX(1.0_dp, ABS(nnp%committee_stress)))
      END IF

      ! Reduce before deciding, so every rank reaches the same verdict.
      CALL logger%para_env%max(diff_energy)
      CALL logger%para_env%max(diff_force)
      CALL logger%para_env%max(diff_stress)

      IF (diff_energy > tol_energy .OR. diff_force > tol_force .OR. &
          diff_stress > tol_force) THEN
         WRITE (message, "(A,3ES11.3,A,2ES10.1)") &
            "NNP GPU validation failure. Max rel. diff (energies, forces, "// &
            "stress):", diff_energy, diff_force, diff_stress, &
            ", tolerances:", tol_energy, tol_force
         CPABORT(TRIM(message))
      END IF

      unit_nr = cp_logger_get_default_io_unit(logger)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, "(T2,A,3ES11.3)") &
            "NNP| Validated GPU force evaluation, max rel. diff: ", &
            diff_energy, diff_force, diff_stress
      END IF

      ! Keep the device results as the results of the run, matching an
      ! evaluation without validation.
      nnp%atomic_energy(:, :) = gpu_energy(:, :)
      nnp%myforce(:, :, :) = gpu_force(:, :, :)
      IF (PRESENT(gpu_stress)) nnp%committee_stress(:, :, :) = gpu_stress(:, :, :)

      CALL timestop(handle)

   END SUBROUTINE nnp_gpu_validate

! **************************************************************************************************
!> \brief Calculate bias potential and force based on standard deviation of committee disagreement
!> \param nnp ...
!> \param calc_forces ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_bias_sigma(nnp, calc_forces)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      LOGICAL, INTENT(IN)                                :: calc_forces

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'nnp_bias_sigma'

      INTEGER                                            :: handle, i
      REAL(KIND=dp)                                      :: avrg, pref, sigma

      CALL timeset(routineN, handle)

      ! init
      sigma = 0.0_dp
      nnp%bias_energy = 0.0_dp
      IF (calc_forces) nnp%bias_forces = 0.0_dp

      ! Subtract reference energy of each committee member, if requested
      IF (nnp%bias_align) THEN
         ! committee energy not used afterward, therefore overwritten
         nnp%committee_energy(:) = nnp%committee_energy(:) - nnp%bias_e_avrg(:)
      END IF

      ! <E> = 1/n sum(E_i)
      ! sigma = sqrt(1/n sum((E_i - <E>)**2))
      !       = sqrt(1/n sum(dE_i**2))
      avrg = SUM(nnp%committee_energy)/REAL(nnp%n_committee, dp)
      DO i = 1, nnp%n_committee
         sigma = sigma + (nnp%committee_energy(i) - avrg)**2
      END DO
      sigma = SQRT(sigma/REAL(nnp%n_committee, dp))
      nnp%bias_sigma = sigma

      IF (sigma > nnp%bias_sigma0) THEN
         ! E_b = 0.5 * kb * (sigma - sigma_0)**2
         nnp%bias_energy = 0.5_dp*nnp%bias_kb*(sigma - nnp%bias_sigma0)**2

         IF (calc_forces) THEN
            ! nabla(E_b) = kb*(sigma - sigma_0)*nabla(sigma)
            ! nabla(sigma) = 1/sigma * 1/n sum(dE_i* nabla(dE_i))
            ! nabla(dE_i) = nabla(E_i) - nabla(<E>)
            pref = nnp%bias_kb*(1.0_dp - nnp%bias_sigma0/sigma)
            DO i = 1, nnp%n_committee
               nnp%bias_forces(:, :) = nnp%bias_forces(:, :) + &
                                       (nnp%committee_energy(i) - avrg)* &
                                       (nnp%committee_forces(:, :, i) - nnp%nnp_forces(:, :))
            END DO
            pref = pref/REAL(nnp%n_committee, dp)
            nnp%bias_forces(:, :) = nnp%bias_forces(:, :)*pref
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE nnp_bias_sigma

! **************************************************************************************************
!> \brief Print properties according to the requests in input file
!> \param nnp ...
!> \param print_section ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print(nnp, print_section)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      TYPE(section_vals_type), INTENT(IN), POINTER       :: print_section

      INTEGER                                            :: unit_nr
      LOGICAL                                            :: explicit, file_is_new
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: print_key

      NULLIFY (logger, print_key)
      logger => cp_get_default_logger()

      print_key => section_vals_get_subs_vals(print_section, "ENERGIES")
      IF (BTEST(cp_print_key_should_output(logger%iter_info, print_key), cp_p_file)) THEN
         unit_nr = cp_print_key_unit_nr(logger, print_key, extension=".data", &
                                        middle_name="nnp-energies", is_new_file=file_is_new)
         IF (unit_nr > 0) CALL nnp_print_energies(nnp, unit_nr, file_is_new)
         CALL cp_print_key_finished_output(unit_nr, logger, print_key)
      END IF

      print_key => section_vals_get_subs_vals(print_section, "FORCES")
      IF (BTEST(cp_print_key_should_output(logger%iter_info, print_key), cp_p_file)) THEN
         CALL nnp_print_forces(nnp, print_key)
      END IF

      print_key => section_vals_get_subs_vals(print_section, "FORCES_SIGMA")
      IF (BTEST(cp_print_key_should_output(logger%iter_info, print_key), cp_p_file)) THEN
         unit_nr = cp_print_key_unit_nr(logger, print_key, extension=".xyz", &
                                        middle_name="nnp-forces-std")
         IF (unit_nr > 0) CALL nnp_print_force_sigma(nnp, unit_nr)
         CALL cp_print_key_finished_output(unit_nr, logger, print_key)
      END IF

      ! Output structures with extrapolation warning on any processor
      CALL logger%para_env%sum(nnp%output_expol)
      IF (nnp%output_expol) THEN
         print_key => section_vals_get_subs_vals(print_section, "EXTRAPOLATION")
         IF (BTEST(cp_print_key_should_output(logger%iter_info, print_key), cp_p_file)) THEN
            unit_nr = cp_print_key_unit_nr(logger, print_key, extension=".xyz", &
                                           middle_name="nnp-extrapolation")
            IF (unit_nr > 0) CALL nnp_print_expol(nnp, unit_nr)
            CALL cp_print_key_finished_output(unit_nr, logger, print_key)
         END IF
      END IF

      print_key => section_vals_get_subs_vals(print_section, "SUM_FORCE")

      CALL section_vals_val_get(print_section, "SUM_FORCE%ATOM_LIST", &
                                explicit=explicit)
      IF (explicit) THEN
         IF (BTEST(cp_print_key_should_output(logger%iter_info, print_key), cp_p_file)) THEN
            unit_nr = cp_print_key_unit_nr(logger, print_key, extension=".dat", &
                                           middle_name="nnp-sumforce", is_new_file=file_is_new)
            IF (unit_nr > 0) CALL nnp_print_sumforces(nnp, print_section, unit_nr, file_is_new)
            CALL cp_print_key_finished_output(unit_nr, logger, print_key)
         END IF
      END IF

   END SUBROUTINE nnp_print

! **************************************************************************************************
!> \brief Print NNP energies and standard deviation sigma
!> \param nnp ...
!> \param unit_nr ...
!> \param file_is_new ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print_energies(nnp, unit_nr, file_is_new)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      INTEGER, INTENT(IN)                                :: unit_nr
      LOGICAL, INTENT(IN)                                :: file_is_new

      CHARACTER(LEN=12)                                  :: fmt_string
      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: std

      IF (file_is_new) THEN
         WRITE (unit_nr, "(A1,1X,A20)", ADVANCE='no') "#", "NNP Average [a.u.],"
         WRITE (unit_nr, "(A20)", ADVANCE='no') "NNP sigma [a.u.]"
         DO i = 1, nnp%n_committee
            WRITE (unit_nr, "(A17,I3)", ADVANCE='no') "NNP", i
         END DO
         WRITE (unit_nr, "(A)") ""
      END IF

      fmt_string = "(2X,  F20.9)"
      WRITE (UNIT=fmt_string(5:6), FMT="(I2)") nnp%n_committee + 2
      std = SUM((SUM(nnp%atomic_energy, 1) - nnp%nnp_potential_energy)**2)
      std = std/REAL(nnp%n_committee, dp)
      std = SQRT(std)
      WRITE (unit_nr, fmt_string) nnp%nnp_potential_energy, std, SUM(nnp%atomic_energy, 1)

   END SUBROUTINE nnp_print_energies

! **************************************************************************************************
!> \brief Print nnp forces
!> \param nnp ...
!> \param print_key ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print_forces(nnp, print_key)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      TYPE(section_vals_type), INTENT(IN), POINTER       :: print_key

      CHARACTER(LEN=default_path_length)                 :: fmt_string, middle_name
      INTEGER                                            :: i, j, unit_nr
      TYPE(cp_logger_type), POINTER                      :: logger

      NULLIFY (logger)
      logger => cp_get_default_logger()

      DO i = 1, nnp%n_committee
         WRITE (fmt_string, *) i
         WRITE (middle_name, "(A,A)") "nnp-forces-", ADJUSTL(TRIM(fmt_string))
         unit_nr = cp_print_key_unit_nr(logger, print_key, extension=".xyz", &
                                        middle_name=TRIM(middle_name))
         IF (unit_nr > 0) THEN
            WRITE (unit_nr, *) nnp%num_atoms
            WRITE (unit_nr, "(A,1X,A,A,F20.9)") "NNP forces [a.u.] of committee member", &
               ADJUSTL(TRIM(fmt_string)), "energy [a.u.]=", nnp%committee_energy(i)

            fmt_string = "(A4,1X,3F20.10)"
            DO j = 1, nnp%num_atoms
               WRITE (unit_nr, fmt_string) nnp%atoms(nnp%sort_inv(j)), nnp%committee_forces(:, j, i)
            END DO
         END IF
         CALL cp_print_key_finished_output(unit_nr, logger, print_key)
      END DO

   END SUBROUTINE nnp_print_forces

! **************************************************************************************************
!> \brief Print standard deviation sigma of NNP forces
!> \param nnp ...
!> \param unit_nr ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print_force_sigma(nnp, unit_nr)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      INTEGER, INTENT(IN)                                :: unit_nr

      INTEGER                                            :: i, j
      REAL(KIND=dp), DIMENSION(3)                        :: var

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, *) nnp%num_atoms
         WRITE (unit_nr, "(A,1X,A)") "NNP sigma of forces [a.u.]"

         DO i = 1, nnp%num_atoms
            var = 0.0_dp
            DO j = 1, nnp%n_committee
               var = var + (nnp%committee_forces(:, i, j) - nnp%nnp_forces(:, i))**2
            END DO
            var = var/REAL(nnp%n_committee, dp)
            var = SQRT(var)
            WRITE (unit_nr, "(A4,1X,3F20.10)") nnp%atoms(nnp%sort_inv(i)), var
         END DO
      END IF

   END SUBROUTINE nnp_print_force_sigma

! **************************************************************************************************
!> \brief Print structures with extrapolation warning
!> \param nnp ...
!> \param unit_nr ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print_expol(nnp, unit_nr)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=default_path_length)                 :: fmt_string
      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: mass, unit_conv
      REAL(KIND=dp), DIMENSION(3)                        :: com

      nnp%expol = nnp%expol + 1
      WRITE (unit_nr, *) nnp%num_atoms
      WRITE (unit_nr, "(A,1X,I6)") "NNP extrapolation point N =", nnp%expol

      ! move to COM of solute and wrap the box
      ! coord not needed afterwards, therefore manipulation ok
      com = 0.0_dp
      mass = 0.0_dp
      DO i = 1, nnp%num_atoms
         CALL get_ptable_info(nnp%atoms(i) (1:2), amass=unit_conv)
         com(:) = com(:) + nnp%coord(:, i)*unit_conv
         mass = mass + unit_conv
      END DO
      com(:) = com(:)/mass

      DO i = 1, nnp%num_atoms
         nnp%coord(:, i) = nnp%coord(:, i) - com(:)
      END DO

      ! write out coordinates
      unit_conv = cp_unit_from_cp2k(1.0_dp, TRIM("angstrom"))
      fmt_string = "(A4,1X,3F20.10)"
      DO i = 1, nnp%num_atoms
         WRITE (unit_nr, fmt_string) &
            nnp%atoms(nnp%sort_inv(i)), &
            nnp%coord(1, nnp%sort_inv(i))*unit_conv, &
            nnp%coord(2, nnp%sort_inv(i))*unit_conv, &
            nnp%coord(3, nnp%sort_inv(i))*unit_conv
      END DO

   END SUBROUTINE nnp_print_expol

! **************************************************************************************************
!> \brief Print properties number according the requests in input file
!> \param nnp ...
!> \param print_section ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print_bias(nnp, print_section)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      TYPE(section_vals_type), INTENT(IN), POINTER       :: print_section

      INTEGER                                            :: unit_nr
      LOGICAL                                            :: file_is_new
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: print_key

      NULLIFY (logger, print_key)
      logger => cp_get_default_logger()

      print_key => section_vals_get_subs_vals(print_section, "BIAS_ENERGY")
      IF (BTEST(cp_print_key_should_output(logger%iter_info, print_key), cp_p_file)) THEN
         unit_nr = cp_print_key_unit_nr(logger, print_key, extension=".data", &
                                        middle_name="nnp-bias-energy", is_new_file=file_is_new)
         IF (unit_nr > 0) CALL nnp_print_bias_energy(nnp, unit_nr, file_is_new)
         CALL cp_print_key_finished_output(unit_nr, logger, print_key)
      END IF

      print_key => section_vals_get_subs_vals(print_section, "BIAS_FORCES")
      IF (BTEST(cp_print_key_should_output(logger%iter_info, print_key), cp_p_file)) THEN
         unit_nr = cp_print_key_unit_nr(logger, print_key, extension=".xyz", &
                                        middle_name="nnp-bias-forces")
         IF (unit_nr > 0) CALL nnp_print_bias_forces(nnp, unit_nr)
         CALL cp_print_key_finished_output(unit_nr, logger, print_key)
      END IF

   END SUBROUTINE nnp_print_bias

! **************************************************************************************************
!> \brief Print NNP bias energies
!> \param nnp ...
!> \param unit_nr ...
!> \param file_is_new ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print_bias_energy(nnp, unit_nr, file_is_new)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      INTEGER, INTENT(IN)                                :: unit_nr
      LOGICAL, INTENT(IN)                                :: file_is_new

      CHARACTER(LEN=default_path_length)                 :: fmt_string
      INTEGER                                            :: i

      IF (file_is_new) THEN
         WRITE (unit_nr, "(A1)", ADVANCE='no') "#"
         WRITE (unit_nr, "(2(2X,A19))", ADVANCE='no') "Sigma [a.u.]", "Bias energy [a.u.]"
         DO i = 1, nnp%n_committee
            IF (nnp%bias_align) THEN
               WRITE (unit_nr, "(2X,A16,I3)", ADVANCE='no') "shifted E_NNP", i
            ELSE
               WRITE (unit_nr, "(2X,A16,I3)", ADVANCE='no') "E_NNP", i
            END IF
         END DO
         WRITE (unit_nr, "(A)") ""

      END IF

      WRITE (fmt_string, "(A,I3,A)") "(2X,", nnp%n_committee + 2, "(F20.9,1X))"
      WRITE (unit_nr, fmt_string) nnp%bias_sigma, nnp%bias_energy, nnp%committee_energy

   END SUBROUTINE nnp_print_bias_energy

! **************************************************************************************************
!> \brief Print NNP bias forces
!> \param nnp ...
!> \param unit_nr ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print_bias_forces(nnp, unit_nr)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=default_path_length)                 :: fmt_string
      INTEGER                                            :: i

      WRITE (unit_nr, *) nnp%num_atoms
      WRITE (unit_nr, "(A,F20.9)") "NNP bias forces [a.u.] for bias energy [a.u]=", nnp%bias_energy

      fmt_string = "(A4,1X,3F20.10)"
      DO i = 1, nnp%num_atoms
         WRITE (unit_nr, fmt_string) nnp%atoms(nnp%sort_inv(i)), nnp%bias_forces(:, i)
      END DO

   END SUBROUTINE nnp_print_bias_forces

! **************************************************************************************************
!> \brief Print NNP summed forces
!> \param nnp ...
!> \param print_section ...
!> \param unit_nr ...
!> \param file_is_new ...
!> \date   2020-10-10
!> \author Christoph Schran (christoph.schran@rub.de)
! **************************************************************************************************
   SUBROUTINE nnp_print_sumforces(nnp, print_section, unit_nr, file_is_new)
      TYPE(nnp_type), INTENT(INOUT)                      :: nnp
      TYPE(section_vals_type), INTENT(IN), POINTER       :: print_section
      INTEGER, INTENT(IN)                                :: unit_nr
      LOGICAL, INTENT(IN)                                :: file_is_new

      CHARACTER(LEN=default_path_length)                 :: fmt_string
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: atomlist
      INTEGER                                            :: i, ig, j, n
      REAL(KIND=dp), DIMENSION(3)                        :: rvec

      NULLIFY (atomlist)
      IF (file_is_new) THEN
         WRITE (unit_nr, "(A)") "# Summed forces [a.u.]"
      END IF

      rvec = 0.0_dp

      ! get atoms to sum over:
      CALL section_vals_val_get(print_section, "SUM_FORCE%ATOM_LIST", &
                                c_vals=atomlist)
      IF (ASSOCIATED(atomlist)) THEN
         n = SIZE(atomlist)
         DO i = 1, nnp%num_atoms
            DO j = 1, n
               ig = nnp%sort_inv(i)
               IF (TRIM(ADJUSTL(atomlist(j))) == TRIM(ADJUSTL(nnp%atoms(ig)))) THEN
                  rvec(:) = rvec(:) + nnp%nnp_forces(:, i)
               END IF
            END DO
         END DO
      END IF

      fmt_string = "(3(F20.10,1X))"
      WRITE (unit_nr, fmt_string) rvec

   END SUBROUTINE nnp_print_sumforces

! **************************************************************************************************
!> \brief Scatter the per-neighbour dG/dr arrays held in the nnp_neighbor_workspace
!>        into a per-atom Cartesian force array. Three contributions per central
!>        atom i:
!>          1) self: self_dGdr(:, m)                          -> force_xyz(:, i)
!>          2) radial: walk neighbor%rad(s)%ind(j), read dGdr_rad(s)%data(:, sf, j)
!>          3) angular: walk neighbor%ang1(s)%ind / ang2(s)%ind, read dGdr_ang_jj/kk
!>        No global (n_sf, num_atoms) slab is touched. Reused by the helium-NNP
!>        coupling in helium_interactions.
!>
!>        Precondition: nnp_calc_acsf(nnp, i, calc_forces=.TRUE.[, stress]) must
!>        have run for this same atom i immediately before; the per-element
!>        workspace it fills is overwritten on every ACSF call.
!> \param nnp ...
!> \param ind central-atom element index
!> \param i central atom index (absolute)
!> \param denergydsym dE/dG_k for k = 1..n_input_nodes(ind)
!> \param force_xyz (3, num_atoms) destination -- accumulated, NOT overwritten
!> \author Dhruv Sharma (ds2173@cam.ac.uk)
! **************************************************************************************************
   SUBROUTINE nnp_scatter_dgdr_to_forces(nnp, ind, i, denergydsym, force_xyz)

      TYPE(nnp_type), INTENT(IN)                         :: nnp
      INTEGER, INTENT(IN)                                :: ind, i
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: denergydsym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: force_xyz

      INTEGER                                            :: j, k, k_atom, m, n_ang1_s, n_ang2_s, &
                                                            n_input_nodes, n_symf_s, off, s, sf, &
                                                            tid
      LOGICAL                                            :: homo_grp
      REAL(KIND=dp)                                      :: de

      tid = 1
!$    tid = omp_get_thread_num() + 1
      ASSOCIATE (workspace => nnp%neighbor_interface_state%workspace(ind, tid), &
                 neighbor => nnp%neighbor_interface_state%workspace(ind, tid)%neighbor, &
                 self_dGdr => nnp%neighbor_interface_state%workspace(ind, tid)%self_dGdr)

         n_input_nodes = workspace%n_input_nodes

         ! Self contribution
         DO j = 1, n_input_nodes
            de = denergydsym(j)
            force_xyz(1, i) = force_xyz(1, i) - de*self_dGdr(1, j)
            force_xyz(2, i) = force_xyz(2, i) - de*self_dGdr(2, j)
            force_xyz(3, i) = force_xyz(3, i) - de*self_dGdr(3, j)
         END DO

         ! Radial neighbours
         DO s = 1, nnp%rad(ind)%n_symfgrp
            n_symf_s = nnp%rad(ind)%symfgrp(s)%n_symf
            ASSOCIATE (rad_buf => workspace%dGdr_rad(s)%data)
            DO j = 1, neighbor%n_rad(s)
               k_atom = neighbor%rad(s)%ind(j)
               DO sf = 1, n_symf_s
                  m = nnp%rad(ind)%symfgrp(s)%symf(sf)
                  de = denergydsym(m)
                  force_xyz(1, k_atom) = force_xyz(1, k_atom) - de*rad_buf(1, sf, j)
                  force_xyz(2, k_atom) = force_xyz(2, k_atom) - de*rad_buf(2, sf, j)
                  force_xyz(3, k_atom) = force_xyz(3, k_atom) - de*rad_buf(3, sf, j)
               END DO
            END DO
            END ASSOCIATE
         END DO

         ! Angular neighbours
         off = nnp%n_rad(ind)
         DO s = 1, nnp%ang(ind)%n_symfgrp
            n_symf_s = nnp%ang(ind)%symfgrp(s)%n_symf
            n_ang1_s = neighbor%n_ang1(s)
            homo_grp = (nnp%ang(ind)%symfgrp(s)%ele(1) == nnp%ang(ind)%symfgrp(s)%ele(2))
            IF (homo_grp) THEN
               n_ang2_s = n_ang1_s   ! kk buffer is also indexed in ang1(s)%ind
            ELSE
               n_ang2_s = neighbor%n_ang2(s)
            END IF

            ASSOCIATE (jj_buf => workspace%dGdr_ang_jj(s)%data, &
                       kk_buf => workspace%dGdr_ang_kk(s)%data)
               ! jj-side
               DO j = 1, n_ang1_s
                  k_atom = neighbor%ang1(s)%ind(j)
                  DO sf = 1, n_symf_s
                     m = off + nnp%ang(ind)%symfgrp(s)%symf(sf)
                     de = denergydsym(m)
                     force_xyz(1, k_atom) = force_xyz(1, k_atom) - de*jj_buf(1, sf, j)
                     force_xyz(2, k_atom) = force_xyz(2, k_atom) - de*jj_buf(2, sf, j)
                     force_xyz(3, k_atom) = force_xyz(3, k_atom) - de*jj_buf(3, sf, j)
                  END DO
               END DO

               ! kk-side: homo reads ang1(s)%ind, hetero reads ang2(s)%ind
               IF (homo_grp) THEN
                  DO k = 1, n_ang2_s
                     k_atom = neighbor%ang1(s)%ind(k)
                     DO sf = 1, n_symf_s
                        m = off + nnp%ang(ind)%symfgrp(s)%symf(sf)
                        de = denergydsym(m)
                        force_xyz(1, k_atom) = force_xyz(1, k_atom) - de*kk_buf(1, sf, k)
                        force_xyz(2, k_atom) = force_xyz(2, k_atom) - de*kk_buf(2, sf, k)
                        force_xyz(3, k_atom) = force_xyz(3, k_atom) - de*kk_buf(3, sf, k)
                     END DO
                  END DO
               ELSE
                  DO k = 1, n_ang2_s
                     k_atom = neighbor%ang2(s)%ind(k)
                     DO sf = 1, n_symf_s
                        m = off + nnp%ang(ind)%symfgrp(s)%symf(sf)
                        de = denergydsym(m)
                        force_xyz(1, k_atom) = force_xyz(1, k_atom) - de*kk_buf(1, sf, k)
                        force_xyz(2, k_atom) = force_xyz(2, k_atom) - de*kk_buf(2, sf, k)
                        force_xyz(3, k_atom) = force_xyz(3, k_atom) - de*kk_buf(3, sf, k)
                     END DO
                  END DO
               END IF
            END ASSOCIATE
         END DO

      END ASSOCIATE

   END SUBROUTINE nnp_scatter_dgdr_to_forces

END MODULE nnp_force
