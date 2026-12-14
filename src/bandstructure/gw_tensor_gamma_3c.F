!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief 3-center integrals (µν|P) of the tensor-based large-cell Γ GW as DBT tensors (RI | AO AO)
!>        per atom range, optionally kept (compressed) for the time points of a phase
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE gw_tensor_Gamma_3c
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE dbt_api,                         ONLY: dbt_clear,&
                                              dbt_copy,&
                                              dbt_create,&
                                              dbt_destroy,&
                                              dbt_filter,&
                                              dbt_get_nze,&
                                              dbt_type
   USE hfx_types,                       ONLY: alloc_containers
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB
   USE particle_types,                  ONLY: particle_type
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type,&
                                              store_3c_release,&
                                              store_3c_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_tensors,                      ONLY: build_3c_integrals,&
                                              compress_tensor,&
                                              decompress_tensor
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_tensor_Gamma_3c'

   ! shares of memory that the kept 3-center integrals may take (estimated uncompressed): compressed
   ! below a share of MEMORY_PER_PROC, kept as tensors (used in place) only below a small share of
   ! MEMORY_PER_PROC and of the memory free at that time, since they add to the working set of the
   ! tensor contractions that the estimate does not cover
   REAL(KIND=dp), PARAMETER, PRIVATE :: store_3c_share_uncompressed = 0.1_dp, &
                                        store_3c_share_compressed = 0.5_dp
   ! compression stores multiples of EPS_FILTER times this (and drops smaller entries), as the
   ! default EPS_STORAGE_SCALING of low-scaling RPA/GW
   REAL(KIND=dp), PARAMETER, PRIVATE :: store_3c_eps_scaling = 1.0E-3_dp

   PUBLIC :: compute_3c_integrals, &
             get_3c_integrals, &
             store_3c_init, &
             store_3c_finish, &
             check_dist

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
!> \param t_3c ...
!> \param atoms_AO_1 ...
!> \param atoms_AO_2 ...
!> \param atoms_RI ...
! **************************************************************************************************
   SUBROUTINE compute_3c_integrals(qs_env, bs_env, t_3c, atoms_AO_1, atoms_AO_2, atoms_RI)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(dbt_type)                                     :: t_3c
      INTEGER, DIMENSION(2), OPTIONAL                    :: atoms_AO_1, atoms_AO_2, atoms_RI

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_3c_integrals'

      INTEGER                                            :: handle
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_array

      CALL timeset(routineN, handle)

      ! free memory (not clear whether memory has been freed previously)
      CALL dbt_clear(t_3c)

      ALLOCATE (t_3c_array(1, 1))
      CALL dbt_create(t_3c, t_3c_array(1, 1))

      CALL build_3c_integrals(t_3c_array, &
                              bs_env%eps_filter, &
                              qs_env, &
                              bs_env%nl_3c, &
                              int_eps=bs_env%eps_filter, &
                              basis_i=bs_env%basis_set_RI, &
                              basis_j=bs_env%basis_set_AO, &
                              basis_k=bs_env%basis_set_AO, &
                              potential_parameter=bs_env%ri_metric, &
                              bounds_i=atoms_RI, &
                              bounds_j=atoms_AO_1, &
                              bounds_k=atoms_AO_2, &
                              desymmetrize=.FALSE.)

      CALL dbt_filter(t_3c_array(1, 1), bs_env%eps_filter)

      CALL dbt_copy(t_3c_array(1, 1), t_3c, move_data=.TRUE.)

      CALL dbt_destroy(t_3c_array(1, 1))
      DEALLOCATE (t_3c_array)

      CALL timestop(handle)

   END SUBROUTINE compute_3c_integrals

! **************************************************************************************************
!> \brief Provides the 3-center integrals of the given atom ranges. If the store is in use, a set
!>        is computed at its first use and kept: as a tensor that every use takes in place, or
!>        compressed and decompressed into t_3c at every use (also the first), so that all uses
!>        see the same integrals. Otherwise, the integrals are computed into t_3c.
!> \param qs_env ...
!> \param bs_env ...
!> \param store integrals kept for the phase (store_3c_init)
!> \param t_3c work tensor
!> \param t_3c_use the integrals: t_3c or a kept tensor (to be read only)
!> \param atoms_AO_1 ...
!> \param atoms_AO_2 ...
!> \param atoms_RI ...
! **************************************************************************************************
   SUBROUTINE get_3c_integrals(qs_env, bs_env, store, t_3c, t_3c_use, atoms_AO_1, atoms_AO_2, &
                               atoms_RI)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(store_3c_type), INTENT(INOUT), TARGET         :: store
      TYPE(dbt_type), TARGET                             :: t_3c
      TYPE(dbt_type), POINTER                            :: t_3c_use
      INTEGER, DIMENSION(2), OPTIONAL                    :: atoms_AO_1, atoms_AO_2, atoms_RI

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_3c_integrals'

      INTEGER                                            :: handle, i, iset
      INTEGER, DIMENSION(2, 3)                           :: atoms

      CALL timeset(routineN, handle)

      atoms = 0
      IF (PRESENT(atoms_RI)) atoms(:, 1) = atoms_RI
      IF (PRESENT(atoms_AO_1)) atoms(:, 2) = atoms_AO_1
      IF (PRESENT(atoms_AO_2)) atoms(:, 3) = atoms_AO_2

      t_3c_use => t_3c
      iset = 0
      IF (ALLOCATED(store%sets)) THEN
         DO i = 1, store%nsets
            IF (ALL(store%sets(i)%atoms == atoms)) iset = i
         END DO
         IF (iset == 0 .AND. store%nsets < SIZE(store%sets)) THEN
            iset = store%nsets + 1
            store%nsets = iset
            store%sets(iset)%atoms = atoms
            IF (store%uncompressed) THEN
               CALL dbt_create(t_3c, store%sets(iset)%t_3c)
               CALL compute_3c_integrals(qs_env, bs_env, store%sets(iset)%t_3c, atoms_AO_1, &
                                         atoms_AO_2, atoms_RI)
               store%memory = store%memory + &
                              REAL(dbt_get_nze(store%sets(iset)%t_3c), KIND=dp)*8.0_dp/1024.0_dp**2
            ELSE
               CALL compute_3c_integrals(qs_env, bs_env, t_3c, atoms_AO_1, atoms_AO_2, atoms_RI)
               CALL alloc_containers(store%sets(iset)%compressed, 1)
               CALL compress_tensor(t_3c, store%sets(iset)%blk_indices, store%sets(iset)%compressed, &
                                    store_3c_eps_scaling*bs_env%eps_filter, store%memory)
            END IF
         END IF
      END IF

      IF (iset > 0) THEN
         IF (store%uncompressed) THEN
            t_3c_use => store%sets(iset)%t_3c
         ELSE
            CALL dbt_clear(t_3c)
            CALL decompress_tensor(t_3c, store%sets(iset)%blk_indices, store%sets(iset)%compressed, &
                                   store_3c_eps_scaling*bs_env%eps_filter)
         END IF
      ELSE
         CALL compute_3c_integrals(qs_env, bs_env, t_3c, atoms_AO_1, atoms_AO_2, atoms_RI)
      END IF

      CALL timestop(handle)

   END SUBROUTINE get_3c_integrals

! **************************************************************************************************
!> \brief Puts a store of 3-center integrals in use if the integrals of the group's i and j atoms
!>        (estimated uncompressed) fit into a share of memory: compressed into
!>        store_3c_share_compressed of MEMORY_PER_PROC, uncompressed into
!>        store_3c_share_uncompressed of MEMORY_PER_PROC and of the free memory.
!> \param bs_env ...
!> \param store ...
!> \param n_intervals number of atom intervals the integral sets are keyed by (besides the
!>        inner loop intervals)
! **************************************************************************************************
   SUBROUTINE store_3c_init(bs_env, store, n_intervals)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(store_3c_type), INTENT(INOUT)                 :: store
      INTEGER, INTENT(IN)                                :: n_intervals

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'store_3c_init'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: free_GB, memory_GB

      CALL timeset(routineN, handle)

      CALL store_3c_release(store)

      ! free memory per process (zero if not detected), the same on all processes
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, free_GB)

      ! non-zero (µν|P) of the group's i and j atoms per process
      memory_GB = 8.0E-9_dp*bs_env%occupation_3c_int*REAL(bs_env%n_RI, KIND=dp)* &
                  REAL(bs_env%n_ao, KIND=dp)**2*REAL(bs_env%n_atom_i + bs_env%n_atom_j, KIND=dp)/ &
                  REAL(bs_env%n_atom, KIND=dp)/REAL(bs_env%para_env_tensor%num_pe, KIND=dp)

      ! a negative estimate is an unknown occupation (not kept)
      IF (0.0_dp <= memory_GB .AND. memory_GB <= store_3c_share_compressed*bs_env%input_memory_per_proc_GB) THEN
         ALLOCATE (store%sets(n_intervals*bs_env%n_intervals_inner_loop_atoms))
         store%uncompressed = (memory_GB <= store_3c_share_uncompressed* &
                               MIN(bs_env%input_memory_per_proc_GB, free_GB))
      END IF

      CALL timestop(handle)

   END SUBROUTINE store_3c_init

! **************************************************************************************************
!> \brief Prints the memory the kept 3-center integrals took and releases them.
!> \param bs_env ...
!> \param store ...
!> \param store_2 a second store of the same phase
! **************************************************************************************************
   SUBROUTINE store_3c_finish(bs_env, store, store_2)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(store_3c_type), INTENT(INOUT)                 :: store
      TYPE(store_3c_type), INTENT(INOUT), OPTIONAL       :: store_2

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'store_3c_finish'

      INTEGER                                            :: handle
      LOGICAL                                            :: kept, uncompressed
      REAL(KIND=dp)                                      :: memory

      CALL timeset(routineN, handle)

      kept = ALLOCATED(store%sets)
      uncompressed = store%uncompressed
      memory = store%memory
      IF (PRESENT(store_2)) memory = memory + store_2%memory
      CALL bs_env%para_env%max(memory)

      IF (bs_env%unit_nr > 0) THEN
         IF (kept .AND. uncompressed) THEN
            WRITE (bs_env%unit_nr, '(T2,A,F19.1,A)') &
               'Kept 3-center integrals (µν|P), uncompressed, per process', memory/1024.0_dp, ' GB'
         ELSE IF (kept) THEN
            WRITE (bs_env%unit_nr, '(T2,A,F21.1,A)') &
               'Kept 3-center integrals (µν|P), compressed, per process', memory/1024.0_dp, ' GB'
         ELSE
            WRITE (bs_env%unit_nr, '(T2,A,A24)') &
               'Kept 3-center integrals (µν|P), compressed, per process', 'no'
         END IF
      END IF

      CALL store_3c_release(store)
      IF (PRESENT(store_2)) CALL store_3c_release(store_2)

      CALL timestop(handle)

   END SUBROUTINE store_3c_finish

! **************************************************************************************************
!> \brief ...
!> \param atoms_1 ...
!> \param atoms_2 ...
!> \param qs_env ...
!> \param bs_env ...
!> \param dist_too_long ...
! **************************************************************************************************
   SUBROUTINE check_dist(atoms_1, atoms_2, qs_env, bs_env, dist_too_long)
      INTEGER, DIMENSION(2)                              :: atoms_1, atoms_2
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL                                            :: dist_too_long

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'check_dist'

      INTEGER                                            :: atom_1, atom_2, handle
      REAL(dp)                                           :: abs_rab, min_dist_AO_atoms
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)

      min_dist_AO_atoms = HUGE(1.0_dp)
      DO atom_1 = atoms_1(1), atoms_1(2)
         DO atom_2 = atoms_2(1), atoms_2(2)
            rab = pbc(particle_set(atom_1)%r(1:3), particle_set(atom_2)%r(1:3), cell)

            abs_rab = SQRT(rab(1)**2 + rab(2)**2 + rab(3)**2)

            min_dist_AO_atoms = MIN(min_dist_AO_atoms, abs_rab)
         END DO
      END DO

      dist_too_long = (min_dist_AO_atoms > bs_env%max_dist_AO_atoms)

      CALL timestop(handle)

   END SUBROUTINE check_dist

END MODULE gw_tensor_Gamma_3c
