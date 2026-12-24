!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Forces and stress from the derivative of the three-centre integrals d_lP(q) of periodic
!>        RI-RS, with the lattice Fourier transforms and the indices of ri_rs_kp_compute_d_lP_fft.
!>
!>          E = Re Σ_q Σ_lP B_lP(q)* d_lP(q),   d_lP(q) = w Σ_g ρ_lg(q) V_gP(q)                 (1)
!>
!>        with B_lP(q) given: it contains the weight of q, also of q = 0 if q = 0 is not a point of
!>        the mesh. The chain rule goes backwards through the equations of that module. Eqs. (2)-(6)
!>        give the derivatives of E with respect to the values of the functions on the grid:
!>
!>          U_l(r_g+S)  = dE/d(f_l(r_g+S)²) = w Re Σ_q exp(iq·S) Σ_P B_lP(q)* V_gP(q)            (2)
!>          G_l(r_g+S)  = dE/df_l(r_g+S) = 2 U_l(r_g+S) f_l(r_g+S)                              (3)
!>          dE/dϕ_μ(r_g+S) = 1/N Σ_K exp(iK·S) Σ_l X_lμ(K)* G_lg(K)                             (4)
!>          dE/dϕ_μ(r_l-R) = 1/N Σ_K exp(iK·R) Σ_g G_lg(K) Y_μg(K)*                             (5)
!>          dE/dV_P(r_g-S) = w Re Σ_q exp(iq·S) Σ_l B_lP(q)* ρ_lg(q)                            (6)
!>
!>        with G_lg(K) = Σ_S exp(-iK·S) G_l(r_g+S). Then each of (4)-(6) is multiplied with the
!>        gradient of ϕ_μ or V_P. All three functions depend on the difference of two positions,
!>        which gives the forces on the atoms and the stress; w adds E to the diagonal of dE/dε. The
!>        points r_g do not move with the atoms.
!>
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_forces_stress_fft
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE fft_api,                         ONLY: fft_3d_c2r_local,&
                                              fft_3d_r2c_local
   USE fft_tools,                       ONLY: fft_allocate,&
                                              fft_deallocate
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_mem_avail_per_rank_GB
   USE omp_lib,                         ONLY: omp_destroy_lock,&
                                              omp_get_thread_num,&
                                              omp_init_lock,&
                                              omp_lock_kind,&
                                              omp_set_lock,&
                                              omp_unset_lock
   USE particle_types,                  ONLY: particle_type
   USE ri_rs_kp_ao_images,              ONLY: add_dE_dphi_of_ao_images,&
                                              add_gradient_of_ao_images,&
                                              evaluate_ao_images,&
                                              f_l_from_ao_images
   USE ri_rs_kp_compute_d_lP_fft,       ONLY: &
        cells_of_ri_potentials, evaluate_ao_at_r_l, f_l_on_translations, &
        lattice_transform_of_ao_at_r_g, mesh_slot, mesh_slots_of_nearest_translations, &
        phases_of_translations_of_l, points_of_batch, prepare_d_lP_fft, signed_mesh_slot, &
        signed_mesh_slots, split_ranks_into_groups_of_l, stride_between_batches, &
        transform_f_l_squared_to_q, transform_q_to_mesh, transform_ri_potentials_to_q
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: ri_potential_radii,&
                                              tabulate_ri_potentials,&
                                              weighted_ri_potential_gradients,&
                                              write_ri_rs_progress
   USE ri_rs_kp_types,                  ONLY: ao_images_type,&
                                              d_lP_fft_type,&
                                              radial_interpolation_type,&
                                              ri_rs_kp_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_forces_stress_fft'

   ! Largest number of elements of B_lP(q) in one broadcast. All broadcasts use the same buffer: the
   ! network adapter registers the memory of every new buffer, which takes much longer than sending
   INTEGER, PARAMETER :: elements_per_broadcast = 2**20

   PUBLIC :: forces_stress_from_d_lP_fft

CONTAINS

! **************************************************************************************************
!> \brief Adds prefactor Re Σ_q w_q Σ_lP B_lP(q)* dd_lP(q) to the forces and the stress.
!> \param ri_rs_kp RI-RS k-point data
!> \param B_lP_q B_lP(q) of the q points owned in para_env, indexed (l, P, q), released on return
!> \param owned_q indices of the q points of B_lP_q
!> \param weighted_q indices of all q points with w_q > 0; N_k + 1 is q = 0 on shifted q meshes
!> \param index_of_minus_q index of -q; w_q = 2 for q /= -q, w_q = 1 for q = -q
!> \param prefactor factor in front of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_d_lP_fft(ri_rs_kp, B_lP_q, owned_q, weighted_q, index_of_minus_q, &
                                          prefactor, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:), &
                                                            index_of_minus_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_d_lP_fft'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: B_group(:, :, :), dE_dX(:, :, :)
      INTEGER                                            :: first_group_l, half_shift(3), handle, &
                                                            last_group_l
      REAL(KIND=dp)                                      :: available_GB, start_time
      TYPE(d_lP_fft_type)                                :: fft
      TYPE(mp_comm_type)                                 :: group_comm
      TYPE(radial_interpolation_type), ALLOCATABLE       :: ri_potentials(:)

      CALL timeset(routineN, handle)

      start_time = m_walltime()
      ! q_i = (m_i + s_i/2)/N_i with the half shifts s_i = 0 or 1 of the mesh
      half_shift(:) = MODULO(NINT(2.0_dp*ri_rs_kp%kpoints%nkp_grid*ri_rs_kp%qpoints%xkp(:, 1)), 2)
      CALL prepare_d_lP_fft(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, ri_rs_kp%kpoints%nkp_grid, &
                            half_shift, &
                            ANY(half_shift /= 0), fft)
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      IF (available_GB <= 0.0_dp) available_GB = -1.0_dp
      CALL split_ranks_into_groups_of_l(ri_rs_kp, .TRUE., available_GB, fft, first_group_l, &
                                        last_group_l, &
                                        group_comm)

      ! w prefactor w_q B_lP(q) for the rows l of the group and one of each pair q, -q
      CALL collect_B_lP_q_of_group(ri_rs_kp, fft, B_lP_q, owned_q, weighted_q, index_of_minus_q, &
                                   prefactor*fft%points%weight, first_group_l, last_group_l, &
                                   B_group)
      DEALLOCATE (B_lP_q)

      CALL tabulate_ri_potentials(ri_rs_kp, fft%points, ri_potentials)
      CALL evaluate_ao_at_r_l(ri_rs_kp, fft, first_group_l, last_group_l)

      ! Eqs. (2)-(4) and (6), and Σ_g G_lg(K) Y_μg(K)* of Eq. (5)
      CALL integrate_d_lP_derivative(ri_rs_kp, fft, ri_potentials, B_group, first_group_l, &
                                     group_comm, start_time, dE_dX, dE_dR, virial)
      DEALLOCATE (B_group)

      ! Eq. (5) times ∇ϕ_μ(r_l - R)
      CALL add_gradient_of_ao_at_r_l(ri_rs_kp, fft, first_group_l, dE_dX, dE_dR, virial)
      DEALLOCATE (dE_dX)
      CALL group_comm%free()

      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
            'd_lP derivative on the uniform grid, Exec. time:', m_walltime() - start_time, ' s'
      END IF

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_d_lP_fft

! **************************************************************************************************
!> \brief Factor times w_q B_lP(q) of the rows l of a group of ranks, for the point q of every pair
!>        q, -q that fft%slot_of_q contains. The rank that owns a q point sends B_lP(q) to all
!>        ranks.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param B_lP_q B_lP(q) of the owned q points, indexed (l, P, q)
!> \param owned_q indices of the q points of B_lP_q
!> \param weighted_q indices of all q points with w_q > 0
!> \param index_of_minus_q index of -q
!> \param factor ...
!> \param first_group_l first row l of the group
!> \param last_group_l last row l of the group
!> \param B_group result, indexed (l, P, position of q in fft%slot_of_q)
! **************************************************************************************************
   SUBROUTINE collect_B_lP_q_of_group(ri_rs_kp, fft, B_lP_q, owned_q, weighted_q, &
                                      index_of_minus_q, factor, first_group_l, last_group_l, &
                                      B_group)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      COMPLEX(KIND=dp), INTENT(IN)                       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:), &
                                                            index_of_minus_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: factor
      INTEGER, INTENT(IN)                                :: first_group_l, last_group_l
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: B_group(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'collect_B_lP_q_of_group'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: B(:, :), phases(:)
      INTEGER                                            :: columns, first_P, handle, i_P, i_q, iq, &
                                                            last_P, m, owner, slot
      LOGICAL                                            :: minus_q
      REAL(KIND=dp)                                      :: q_weight

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(weighted_q) == fft%n_q)
      columns = MIN(ri_rs_kp%n_RI, MAX(1, elements_per_broadcast/ri_rs_kp%ri_rs%n_grid_points))
      ALLOCATE (B(ri_rs_kp%ri_rs%n_grid_points, columns))
      ALLOCATE (B_group(last_group_l - first_group_l + 1, ri_rs_kp%n_RI, fft%n_q), &
                phases(last_group_l - first_group_l + 1))
      DO m = 1, fft%n_q
         iq = weighted_q(m)
         owner = MODULO(iq, ri_rs_kp%ri_rs%para_env%num_pe)
         q_weight = MERGE(2.0_dp, 1.0_dp, index_of_minus_q(iq) > iq)
         IF (iq > ri_rs_kp%nkp) THEN
            slot = fft%n_stored
         ELSE
            slot = mesh_slot(NINT(fft%mesh*ri_rs_kp%qpoints%xkp(:, iq) - 0.5_dp*fft%half_shift), &
                             fft%mesh)
         END IF
         i_q = FINDLOC(fft%slot_of_q(1:fft%n_q), slot, DIM=1)
         ! d_lP(-q) = d_lP(q)*
         minus_q = i_q == 0
         IF (minus_q) i_q = FINDLOC(fft%slot_of_minus_q(1:fft%n_q), slot, DIM=1)
         ! From the points r_l + W_l of B to the points r_l next to their atom
         phases(:) = CONJG(phases_of_translations_of_l(fft, fft%slot_of_q(i_q), first_group_l, &
                                                       SIZE(phases)))
         DO first_P = 1, ri_rs_kp%n_RI, columns
            last_P = MIN(first_P + columns - 1, ri_rs_kp%n_RI)
            IF (owner == ri_rs_kp%ri_rs%para_env%mepos) THEN
               B(:, 1:last_P - first_P + 1) = B_lP_q(:, first_P:last_P, &
                                                     FINDLOC(owned_q, iq, DIM=1))
            END IF
            CALL ri_rs_kp%ri_rs%para_env%bcast(B, owner)
            IF (minus_q) B(:, :) = CONJG(B)
            DO i_P = first_P, last_P
               B_group(:, i_P, i_q) = factor*q_weight*phases*B(fft%l_of_row, i_P - first_P + 1)
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE collect_B_lP_q_of_group

! **************************************************************************************************
!> \brief Eqs. (2)-(6) of the module header for the points r_g of this rank: adds the terms with
!>        ∇ϕ_μ(r_g + S) and ∇V_P(r_g - S) to the forces and the stress and sums dE/dX_lμ(K).
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param ri_potentials radial tables of V_P
!> \param B B_lP(q) of collect_B_lP_q_of_group, which contains the weights w and w_q
!> \param first_group_l first row l of the group of ranks
!> \param group_comm ranks of the group, which share the points r_g
!> \param start_time start of the calculation for the progress lines
!> \param dE_dX Σ_g G_lg(K) Y_μg(K)*, indexed (l, μ, K)
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom)
!> \param virial -dE/dε
! **************************************************************************************************
   SUBROUTINE integrate_d_lP_derivative(ri_rs_kp, fft, ri_potentials, B, first_group_l, &
                                        group_comm, start_time, dE_dX, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(INOUT)                 :: fft
      TYPE(radial_interpolation_type), INTENT(IN)        :: ri_potentials(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: B(:, :, :)
      INTEGER, INTENT(IN)                                :: first_group_l
      TYPE(mp_comm_type), INTENT(IN)                     :: group_comm
      REAL(KIND=dp), INTENT(IN)                          :: start_time
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: dE_dX(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'integrate_d_lP_derivative'

      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:), &
         POINTER                                         :: dE_dV, dE_dY, F_K, rho_q, V_q, Y
      INTEGER                                            :: block, handle, i_K, n_locks, n_points, &
                                                            next_progress
      INTEGER(KIND=int_8)                                :: batch, i_done, n_done
      INTEGER(KIND=omp_lock_kind), ALLOCATABLE           :: locks(:, :)
      INTEGER, ALLOCATABLE                               :: signed_slots(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                         :: B_real_q(:, :, :), &
                                                            dE_dV_real_q(:, :, :), points(:, :), &
                                                            potential_radii(:), V_real_q(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:), POINTER   :: ao_values, f
      TYPE(ao_images_type)                               :: images

      CALL timeset(routineN, handle)

      CALL ri_potential_radii(ri_rs_kp, ri_potentials, fft%points%accuracy, potential_radii)
      ! Only the real part of B_lP(q) contributes for q = -q
      ALLOCATE (B_real_q, SOURCE=REAL(B(:, :, fft%n_q - fft%n_real_q + 1:fft%n_q), dp))
      ! dE/dX_lμ(K), or dE/dϕ_μ(r_l - R) in fft%images_of_block
      n_locks = MERGE(1, fft%n_frequencies, fft%sum_over_ao_images)
      ALLOCATE (dE_dX(SIZE(B, 1), ri_rs_kp%n_ao, &
                      MERGE(0, fft%n_frequencies, fft%sum_over_ao_images)))
      ALLOCATE (locks(n_locks, fft%n_blocks))
      DO block = 1, fft%n_blocks
         DO i_K = 1, n_locks
            CALL omp_init_lock(locks(i_K, block))
         END DO
      END DO
      n_done = 0
      next_progress = 1

      !$OMP PARALLEL DEFAULT(NONE) SHARED(ri_rs_kp, fft, ri_potentials, B, B_real_q, &
      !$OMP        first_group_l, group_comm, potential_radii, dE_dX, locks, n_done, next_progress, start_time) &
      !$OMP PRIVATE(ao_values, batch, block, dE_dV, dE_dV_real_q, dE_dY, f, F_K, i_done, i_K, &
      !$OMP         images, n_points, points, rho_q, signed_slots, V_q, V_real_q, Y) &
      !$OMP REDUCTION(+:dE_dR, virial)
      !$OMP DO SCHEDULE(STATIC)
      DO block = 1, fft%n_blocks
         IF (.NOT. fft%sum_over_ao_images) CYCLE
         ALLOCATE (fft%images_of_block(block)%dE_dphi, &
                   MOLD=fft%images_of_block(block)%values)
         fft%images_of_block(block)%dE_dphi(:, :) = 0.0_dp
      END DO
      !$OMP END DO
      !$OMP DO SCHEDULE(STATIC)
      DO i_K = 1, SIZE(dE_dX, 3)
         dE_dX(:, :, i_K) = z_zero
      END DO
      !$OMP END DO
      NULLIFY (ao_values, dE_dV, dE_dY, f, F_K, rho_q, V_q, Y)
      CALL fft_allocate(ao_values, [MAX(1, ri_rs_kp%n_ao*fft%points_per_batch*fft%n_translations)])
      CALL fft_allocate(Y, [MAX(1, ri_rs_kp%n_ao*fft%points_per_batch*fft%n_frequencies)])
      CALL fft_allocate(dE_dY, [MAX(1, ri_rs_kp%n_ao*fft%points_per_batch*fft%n_frequencies)])
      CALL fft_allocate(F_K, [MAX(1, fft%rows_per_block*fft%points_per_batch*fft%n_frequencies)])
      CALL fft_allocate(f, [MAX(1, fft%rows_per_block*fft%points_per_batch*fft%n_translations)])
      CALL fft_allocate(rho_q, [fft%rows_per_block*fft%points_per_batch*fft%n_stored])
      CALL fft_allocate(V_q, [fft%points_per_batch*ri_rs_kp%n_RI*fft%n_stored])
      CALL fft_allocate(dE_dV, [fft%points_per_batch*ri_rs_kp%n_RI*fft%n_stored])
      !$OMP DO SCHEDULE(DYNAMIC)
      DO batch = group_comm%mepos + 1, fft%n_batches, group_comm%num_pe
         CALL points_of_batch(fft, batch, points)
         n_points = SIZE(points, 2)
         CALL evaluate_ao_images(ri_rs_kp, points, images, ri_rs_kp%ri_rs%radius_ao_per_atom)
         ALLOCATE (images%dE_dphi, MOLD=images%values)
         images%dE_dphi(:, :) = 0.0_dp
         IF (.NOT. fft%sum_over_ao_images) THEN
            CALL mesh_slots_of_nearest_translations(ri_rs_kp, fft, points, signed_slots)
            CALL lattice_transform_of_ao_at_r_g(ri_rs_kp, fft, images, n_points, ao_values, Y)
            dE_dY(:) = z_zero
         END IF
         CALL transform_ri_potentials_to_q(ri_rs_kp, fft, ri_potentials, potential_radii, points, &
                                           n_points, V_q, V_real_q)
         dE_dV(:) = z_zero
         ALLOCATE (dE_dV_real_q, MOLD=V_real_q)
         dE_dV_real_q(:, :, :) = 0.0_dp
         DO block = 1, fft%n_blocks
            CALL add_derivatives_of_block_of_rows(ri_rs_kp, fft, B, B_real_q, block, &
                                                  first_group_l, batch, n_points, &
                                                  fft%first_l_of_block(block), &
                                                  fft%first_l_of_block(block + 1) - 1, &
                                                  signed_slots, Y, V_q, V_real_q, F_K, f, rho_q, &
                                                  locks(:, block), images, dE_dX, dE_dY, dE_dV, &
                                                  dE_dV_real_q, virial)
         END DO
         ! Eq. (4) times ∇ϕ_μ(r_g + S) and Eq. (6) times ∇V_P(r_g - S)
         IF (.NOT. fft%sum_over_ao_images) THEN
            CALL dE_dphi_from_dE_dY(ri_rs_kp, fft, n_points, dE_dY, ao_values, images)
         END IF
         CALL add_gradient_of_ao_images(ri_rs_kp, points, images, dE_dR, virial)
         CALL add_gradient_of_ri_potentials(ri_rs_kp, fft, ri_potentials, potential_radii, points, &
                                            n_points, dE_dV, dE_dV_real_q, dE_dR, virial)
         DEALLOCATE (dE_dV_real_q)

         !$OMP ATOMIC CAPTURE
         n_done = n_done + 1
         i_done = n_done
         !$OMP END ATOMIC
         IF (omp_get_thread_num() == 0) THEN
            CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP derivative, batch done', &
                                      i_done, &
                                      (fft%n_batches - 1)/group_comm%num_pe + 1, &
                                      next_progress, &
                                      start_time)
         END IF
      END DO
      !$OMP END DO
      CALL fft_deallocate(ao_values)
      CALL fft_deallocate(Y)
      CALL fft_deallocate(dE_dY)
      CALL fft_deallocate(F_K)
      CALL fft_deallocate(f)
      CALL fft_deallocate(rho_q)
      CALL fft_deallocate(V_q)
      CALL fft_deallocate(dE_dV)
      !$OMP END PARALLEL
      DO block = 1, fft%n_blocks
         DO i_K = 1, n_locks
            CALL omp_destroy_lock(locks(i_K, block))
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE integrate_d_lP_derivative

! **************************************************************************************************
!> \brief Eqs. (2), (3) and the sums over l and g of Eqs. (4)-(6) for a batch of points r_g and a
!>        block of rows l.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft X_lμ(K), or the images of the atomic orbitals at the points r_l, whose dE/dϕ is added
!> \param B B_lP(q), indexed (l, P, q)
!> \param B_real_q real part of B_lP(q) of the points q = -q
!> \param block number of the block
!> \param first_group_l first row l of B and dE_dX
!> \param batch number of the batch
!> \param n_points points r_g of the batch
!> \param first_l first row of the block
!> \param last_l last row of the block
!> \param signed_slots see mesh_slots_of_nearest_translations
!> \param Y Y_μg(K), indexed (μ, g, K)
!> \param V_q V_gP(q), indexed (g, P, slot of q)
!> \param V_real_q V_gP(q) of the points q = -q
!> \param F_K workspace
!> \param f workspace
!> \param rho_q workspace
!> \param locks locks of dE/dX_lμ(K) of the block for every K, or of dE/dϕ_μ(r_l - R)
!> \param images ϕ_μ(r_g - R); dE/dϕ_μ(r_g - R) is added for the direct sum over the images
!> \param dE_dX Σ_g G_lg(K) Y_μg(K)*, indexed (l, μ, K)
!> \param dE_dY Σ_l X_lμ(K)* G_lg(K), indexed (μ, g, K)
!> \param dE_dV Σ_l B_lP(q) ρ_lg(q)*, indexed (g, P, slot of q)
!> \param dE_dV_real_q the same for the points q = -q
!> \param virial -dE/dε
! **************************************************************************************************
   SUBROUTINE add_derivatives_of_block_of_rows(ri_rs_kp, fft, B, B_real_q, block, &
                                               first_group_l, batch, n_points, first_l, last_l, &
                                               signed_slots, Y, V_q, V_real_q, F_K, f, rho_q, &
                                               locks, images, dE_dX, dE_dY, dE_dV, dE_dV_real_q, &
                                               virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(INOUT)                 :: fft
      INTEGER, INTENT(IN)                                :: block, first_group_l
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: B_real_q(first_group_l:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: B(first_group_l:, :, :)
      INTEGER(KIND=int_8), INTENT(IN)                    :: batch
      INTEGER, INTENT(IN)                                :: n_points, first_l, last_l
      INTEGER, ALLOCATABLE, INTENT(IN)                   :: signed_slots(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN) :: Y(ri_rs_kp%n_ao, n_points, fft%n_frequencies), &
         V_q(n_points, ri_rs_kp%n_RI, fft%n_stored)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: V_real_q(:, :, :)
      COMPLEX(KIND=dp), INTENT(OUT) :: F_K(first_l:last_l, n_points, fft%n_frequencies)
      REAL(KIND=dp), INTENT(OUT) :: f(first_l:last_l, n_points, fft%n_translations)
      COMPLEX(KIND=dp), INTENT(OUT) :: rho_q(first_l:last_l, n_points, fft%n_stored)
      INTEGER(KIND=omp_lock_kind), INTENT(INOUT)         :: locks(:)
      TYPE(ao_images_type), INTENT(INOUT)                :: images
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: dE_dX(first_group_l:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT) :: dE_dY(ri_rs_kp%n_ao, n_points, fft%n_frequencies), &
         dE_dV(n_points, ri_rs_kp%n_RI, fft%n_stored)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: dE_dV_real_q(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: virial(3, 3)

      INTEGER                                            :: i_K, n_rows, shift
      INTEGER, ALLOCATABLE                               :: pairs(:, :), translations(:, :)
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dphi(:, :), f_of_images(:, :, :)

      n_rows = last_l - first_l + 1
      IF (fft%sum_over_ao_images) THEN
         CALL f_l_from_ao_images(fft%images_of_block(block), images, fft%points%accuracy, pairs, &
                                 translations, f_of_images)
         CALL f_l_to_dE_df_l(ri_rs_kp, fft, signed_mesh_slots(fft, translations, n_points), &
                             first_group_l, first_l, last_l, n_points, B, B_real_q, V_q, V_real_q, &
                             f_of_images, rho_q, dE_dV, dE_dV_real_q, virial)
         ! dE/dϕ_μ(r_l - R) and dE/dϕ_μ(r_g + S - R)
         ALLOCATE (dE_dphi, MOLD=fft%images_of_block(block)%values)
         dE_dphi(:, :) = 0.0_dp
         CALL add_dE_dphi_of_ao_images(fft%images_of_block(block), images, pairs, f_of_images, &
                                       dE_dphi)
         CALL omp_set_lock(locks(1))
         fft%images_of_block(block)%dE_dphi(:, :) = fft%images_of_block(block)%dE_dphi + dE_dphi
         CALL omp_unset_lock(locks(1))
      ELSE
         CALL f_l_on_translations(fft, first_l, last_l, n_points, Y, F_K, f)
         CALL f_l_to_dE_df_l(ri_rs_kp, fft, signed_slots(:, :, fft%nearest_atom(first_l)), &
                             first_group_l, first_l, last_l, n_points, B, B_real_q, V_q, V_real_q, &
                             f, rho_q, dE_dV, dE_dV_real_q, virial)
         ! G_lg(K) and its products with X_lμ(K)* and Y_μg(K)*
         CALL fft_3d_r2c_local(fft%n_cells, n_rows*n_points, .TRUE., .TRUE., f, F_K)
         DO shift = 1, fft%n_frequencies
            i_K = 1 + INT(MODULO(shift + batch*stride_between_batches, &
                                 INT(fft%n_frequencies, int_8)))
            CALL zgemm('C', 'N', ri_rs_kp%n_ao, n_points, n_rows, z_one, fft%X(first_l, 1, i_K), &
                       SIZE(fft%X, 1), F_K(first_l, 1, i_K), n_rows, z_one, dE_dY(1, 1, i_K), &
                       ri_rs_kp%n_ao)
            CALL omp_set_lock(locks(i_K))
            CALL zgemm('N', 'C', n_rows, ri_rs_kp%n_ao, n_points, z_one, F_K(first_l, 1, i_K), &
                       n_rows, Y(1, 1, i_K), ri_rs_kp%n_ao, z_one, dE_dX(first_l, 1, i_K), &
                       SIZE(dE_dX, 1))
            CALL omp_unset_lock(locks(i_K))
         END DO
      END IF

   END SUBROUTINE add_derivatives_of_block_of_rows

! **************************************************************************************************
!> \brief Replaces f_l(r_g+S) by G_l(r_g+S) = dE/df_l(r_g+S) of Eqs. (2), (3) and adds the sum
!>        over l of Eq. (6). The sum of U_l f_l² is the contribution to the energy, which the
!>        integration weight w adds to the diagonal of dE/dε.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param signed_slots positions of the translations on the mesh of q points, indexed (S, g)
!> \param first_group_l first row l of B
!> \param first_l first row of the block
!> \param last_l last row of the block
!> \param n_points number of the points r_g
!> \param B B_lP(q), indexed (l, P, q)
!> \param B_real_q real part of B_lP(q) of the points q = -q
!> \param V_q V_gP(q), indexed (g, P, slot of q)
!> \param V_real_q V_gP(q) of the points q = -q
!> \param f f_l(r_g+S) on input, G_l(r_g+S) on return, indexed (l, g, S)
!> \param rho_q workspace
!> \param dE_dV Σ_l B_lP(q) ρ_lg(q)*, indexed (g, P, slot of q)
!> \param dE_dV_real_q the same for the points q = -q
!> \param virial -dE/dε
! **************************************************************************************************
   SUBROUTINE f_l_to_dE_df_l(ri_rs_kp, fft, signed_slots, first_group_l, first_l, last_l, &
                             n_points, B, B_real_q, V_q, V_real_q, f, rho_q, dE_dV, dE_dV_real_q, &
                             virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: signed_slots(:, :), first_group_l, &
                                                            first_l, last_l, n_points
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: B(first_group_l:, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: B_real_q(first_group_l:, :, :)
      COMPLEX(KIND=dp), INTENT(IN) :: V_q(n_points, ri_rs_kp%n_RI, fft%n_stored)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: V_real_q(:, :, :)
      REAL(KIND=dp), INTENT(INOUT) :: f(first_l:last_l, n_points, SIZE(signed_slots, 1))
      COMPLEX(KIND=dp), INTENT(OUT) :: rho_q(first_l:last_l, n_points, fft%n_stored)
      COMPLEX(KIND=dp), INTENT(INOUT) :: dE_dV(n_points, ri_rs_kp%n_RI, fft%n_stored)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: dE_dV_real_q(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: virial(3, 3)

      INTEGER                                            :: i, i_point, i_q, i_real_q, i_S, n_rows, &
                                                            slot
      REAL(KIND=dp) :: energy, rho_real_q(first_l:last_l, n_points), U(first_l:last_l)

      n_rows = last_l - first_l + 1
      ! Σ_l B_lP(q) ρ_lg(q)*
      CALL transform_f_l_squared_to_q(fft, signed_slots, n_rows, n_points, f, rho_q)
      DO i_q = 1, fft%n_q - fft%n_real_q
         slot = fft%slot_of_q(i_q)
         CALL zgemm('C', 'N', n_points, ri_rs_kp%n_RI, n_rows, z_one, rho_q(first_l, 1, slot), &
                    n_rows, &
                    B(first_l, 1, i_q), SIZE(B, 1), z_one, dE_dV(1, 1, slot), n_points)
      END DO
      DO i_real_q = 1, fft%n_real_q
         rho_real_q(:, :) = REAL(rho_q(:, :, fft%slot_of_q(fft%n_q - fft%n_real_q + i_real_q)), dp)
         CALL dgemm('T', 'N', n_points, ri_rs_kp%n_RI, n_rows, 1.0_dp, &
                    rho_real_q(first_l, 1), n_rows, &
                    B_real_q(first_l, 1, i_real_q), SIZE(B_real_q, 1), 1.0_dp, &
                    dE_dV_real_q(1, 1, i_real_q), n_points)
      END DO

      ! Eq. (2): U_l(r_g+S) = Re Σ_q exp(-iq·S) Σ_P B_lP(q) V_gP(q)*
      rho_q(:, :, :) = z_zero
      DO i_q = 1, fft%n_q - fft%n_real_q
         slot = fft%slot_of_q(i_q)
         CALL zgemm('N', 'C', n_rows, n_points, ri_rs_kp%n_RI, z_one, B(first_l, 1, i_q), &
                    SIZE(B, 1), &
                    V_q(1, 1, slot), n_points, z_zero, rho_q(first_l, 1, slot), n_rows)
      END DO
      DO i_real_q = 1, fft%n_real_q
         CALL dgemm('N', 'T', n_rows, n_points, ri_rs_kp%n_RI, 1.0_dp, &
                    B_real_q(first_l, 1, i_real_q), SIZE(B_real_q, 1), V_real_q(1, 1, i_real_q), &
                    n_points, 0.0_dp, rho_real_q(first_l, 1), n_rows)
         rho_q(:, :, fft%slot_of_q(fft%n_q - fft%n_real_q + i_real_q)) = &
            CMPLX(rho_real_q, 0.0_dp, dp)
      END DO
      CALL transform_q_to_mesh(fft, n_rows*n_points, rho_q)

      ! Eq. (3): G_l(r_g+S) = 2 U_l(r_g+S) f_l(r_g+S)
      energy = 0.0_dp
      DO i_S = 1, SIZE(signed_slots, 1)
         DO i_point = 1, n_points
            slot = ABS(signed_slots(i_S, i_point))
            U(:) = SIGN(1, signed_slots(i_S, i_point))*REAL(rho_q(:, i_point, slot), dp)
            IF (fft%n_stored > fft%n_mesh_points) THEN
               U(:) = U + REAL(rho_q(:, i_point, fft%n_stored), dp)
            END IF
            U(:) = U*f(:, i_point, i_S)
            energy = energy + DOT_PRODUCT(U, f(:, i_point, i_S))
            f(:, i_point, i_S) = 2.0_dp*U
         END DO
      END DO
      DO i = 1, 3
         virial(i, i) = virial(i, i) - energy
      END DO

   END SUBROUTINE f_l_to_dE_df_l

! **************************************************************************************************
!> \brief dE/dϕ_μ(r_g - R) of the images R = -S, see Eq. (4).
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param n_points number of the points r_g
!> \param dE_dY Σ_l X_lμ(K)* G_lg(K), indexed (μ, g, K), destroyed on return
!> \param dE_dphi workspace of dE/dϕ_μ(r_g + S), indexed (μ, g, S)
!> \param images images%dE_dphi is set
! **************************************************************************************************
   SUBROUTINE dE_dphi_from_dE_dY(ri_rs_kp, fft, n_points, dE_dY, dE_dphi, images)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: n_points
      COMPLEX(KIND=dp), INTENT(INOUT) :: dE_dY(ri_rs_kp%n_ao, n_points, fft%n_frequencies)
      REAL(KIND=dp), INTENT(OUT) :: dE_dphi(ri_rs_kp%n_ao, n_points, fft%n_translations)
      TYPE(ao_images_type), INTENT(INOUT)                :: images

      INTEGER                                            :: first, first_ao, i_image, last, last_ao, &
                                                            slot

      CALL fft_3d_c2r_local(fft%n_cells, ri_rs_kp%n_ao*n_points, .TRUE., .TRUE., dE_dY, dE_dphi)
      DO i_image = 1, images%n_images
         first_ao = ri_rs_kp%i_ao_start_from_atom(images%atom(i_image))
         last_ao = ri_rs_kp%i_ao_end_from_atom(images%atom(i_image))
         first = images%first_ao(i_image)
         last = images%first_ao(i_image + 1) - 1
         slot = mesh_slot(-images%cell(:, i_image), fft%n_cells)
         images%dE_dphi(:, first:last) = TRANSPOSE(dE_dphi(first_ao:last_ao, :, slot))/ &
                                         fft%n_translations
      END DO

   END SUBROUTINE dE_dphi_from_dE_dY

! **************************************************************************************************
!> \brief Adds Σ_PgS dE/dV_P(r_g - S) ∇V_P(r_g - S) of the RI centres, see Eq. (6).
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param ri_potentials radial tables of V_P
!> \param potential_radii distance beyond which the V_P of an atom are zero
!> \param points r_g, indexed (Cartesian direction, g)
!> \param n_points number of the points r_g
!> \param dE_dV Σ_l B_lP(q) ρ_lg(q)*, indexed (g, P, slot of q), destroyed on return
!> \param dE_dV_real_q the same for the points q = -q
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom)
!> \param virial -dE/dε
! **************************************************************************************************
   SUBROUTINE add_gradient_of_ri_potentials(ri_rs_kp, fft, ri_potentials, potential_radii, points, &
                                            n_points, dE_dV, dE_dV_real_q, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      TYPE(radial_interpolation_type), INTENT(IN)        :: ri_potentials(:)
      REAL(KIND=dp), INTENT(IN)                          :: potential_radii(:), points(:, :)
      INTEGER, INTENT(IN)                                :: n_points
      COMPLEX(KIND=dp), INTENT(INOUT) :: dE_dV(n_points, ri_rs_kp%n_RI, fft%n_stored)
      REAL(KIND=dp), INTENT(IN)                          :: dE_dV_real_q(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      INTEGER                                            :: first_P, i, i_atom, i_cell, i_point, &
                                                            last_P, n_cells, signed_slot
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      REAL(KIND=dp)                                      :: center(3), image_center(3)
      REAL(KIND=dp), ALLOCATABLE                         :: gradients(:, :), weights(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      cell => ri_rs_kp%ri_rs%cell
      particle_set => ri_rs_kp%ri_rs%particle_set
      dE_dV(:, :, fft%slot_of_q(fft%n_q - fft%n_real_q + 1:fft%n_q)) = &
         CMPLX(dE_dV_real_q, 0.0_dp, dp)
      CALL transform_q_to_mesh(fft, n_points*ri_rs_kp%n_RI, dE_dV)
      ALLOCATE (gradients(3, n_points))
      DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
         first_P = ri_rs_kp%i_RI_start_from_atom(i_atom)
         last_P = ri_rs_kp%i_RI_end_from_atom(i_atom)
         ALLOCATE (weights(n_points, last_P - first_P + 1))
         center(:) = pbc(particle_set(i_atom)%r, cell)
         basis => ri_rs_kp%ri_rs%basis_set_RI(particle_set(i_atom)%atomic_kind%kind_number)% &
                  gto_basis_set
         CALL cells_of_ri_potentials(cell, center, potential_radii(i_atom), points, cells, n_cells)
         DO i_cell = 1, n_cells
            image_center(:) = center + MATMUL(cell%hmat, REAL(cells(:, i_cell), dp))
            signed_slot = signed_mesh_slot(fft, cells(:, i_cell))
            weights(:, :) = SIGN(1, signed_slot)*REAL(dE_dV(:, first_P:last_P, ABS(signed_slot)), &
                                                      dp)
            IF (fft%n_stored > fft%n_mesh_points) THEN
               weights(:, :) = weights + REAL(dE_dV(:, first_P:last_P, fft%n_stored), dp)
            END IF
            ! The same cutoff as in transform_ri_potentials_to_q
            DO i_point = 1, n_points
               IF (NORM2(points(:, i_point) - image_center) > potential_radii(i_atom)) &
                  weights(i_point, :) = 0.0_dp
            END DO
            CALL weighted_ri_potential_gradients(weights, points, basis, image_center, &
                                                 ri_potentials(i_atom), gradients)
            DO i_point = 1, n_points
               dE_dR(:, i_atom) = dE_dR(:, i_atom) - gradients(:, i_point)
               DO i = 1, 3
                  virial(:, i) = virial(:, i) - gradients(:, i_point)*(points(i, i_point) - &
                                                                       image_center(i))
               END DO
            END DO
         END DO
         DEALLOCATE (weights)
      END DO

   END SUBROUTINE add_gradient_of_ri_potentials

! **************************************************************************************************
!> \brief Adds Σ_lμR dE/dϕ_μ(r_l - R) ∇ϕ_μ(r_l - R), see Eq. (5). The point r_l moves with its atom.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param first_group_l first row l of dE_dX
!> \param dE_dX Σ_g G_lg(K) Y_μg(K)* of the points r_g of this rank, indexed (l, μ, K)
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom)
!> \param virial -dE/dε
! **************************************************************************************************
   SUBROUTINE add_gradient_of_ao_at_r_l(ri_rs_kp, fft, first_group_l, dE_dX, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: first_group_l
      COMPLEX(KIND=dp), INTENT(IN)                       :: dE_dX(first_group_l:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_gradient_of_ao_at_r_l'

      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: dE_dX_atom
      INTEGER                                            :: block, first_ao, first_l, handle, i, &
                                                            i_atom, i_image, i_mu, last_l, n_ao, &
                                                            n_rows, slot
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: dE_dphi_atom
      TYPE(ao_images_type)                               :: images

      CALL timeset(routineN, handle)

      !$OMP PARALLEL DO DEFAULT(NONE) SHARED(ri_rs_kp, fft, dE_dX) SCHEDULE(DYNAMIC) &
      !$OMP PRIVATE(block, dE_dphi_atom, dE_dX_atom, first_ao, first_l, i, i_atom, i_image, i_mu, &
      !$OMP         images, last_l, n_ao, n_rows, slot) &
      !$OMP REDUCTION(+:dE_dR, virial)
      DO block = 1, fft%n_blocks
         first_l = fft%first_l_of_block(block)
         last_l = fft%first_l_of_block(block + 1) - 1
         IF (fft%sum_over_ao_images) THEN
            CALL add_gradient_of_ao_images(ri_rs_kp, fft%points_l(:, first_l:last_l), &
                                           fft%images_of_block(block), dE_dR, virial, &
                                           fft%l_of_row(first_l:last_l))
            CYCLE
         END IF
         CALL evaluate_ao_images(ri_rs_kp, fft%points_l(:, first_l:last_l), images, &
                                 fft%ao_radius_at_r_l)
         ALLOCATE (images%dE_dphi, MOLD=images%values)
         n_rows = last_l - first_l + 1
         DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
            first_ao = ri_rs_kp%i_ao_start_from_atom(i_atom)
            n_ao = ri_rs_kp%i_ao_end_from_atom(i_atom) - first_ao + 1
            NULLIFY (dE_dX_atom, dE_dphi_atom)
            CALL fft_allocate(dE_dX_atom, [n_rows*n_ao, fft%n_frequencies])
            CALL fft_allocate(dE_dphi_atom, [n_rows*n_ao, fft%n_translations])
            DO i_mu = 1, n_ao
               i = (i_mu - 1)*n_rows
               dE_dX_atom(i + 1:i + n_rows, :) = dE_dX(first_l:last_l, first_ao + i_mu - 1, :)/ &
                                                 fft%n_translations
            END DO
            CALL fft_3d_c2r_local(fft%n_cells, n_rows*n_ao, .TRUE., .TRUE., dE_dX_atom, &
                                  dE_dphi_atom)
            DO i_image = images%first_image(i_atom), images%first_image(i_atom + 1) - 1
               slot = mesh_slot(images%cell(:, i_image), fft%n_cells)
               DO i_mu = 1, n_ao
                  i = (i_mu - 1)*n_rows
                  images%dE_dphi(:, images%first_ao(i_image) + i_mu - 1) = &
                     dE_dphi_atom(i + 1:i + n_rows, slot)
               END DO
            END DO
            CALL fft_deallocate(dE_dX_atom)
            CALL fft_deallocate(dE_dphi_atom)
         END DO
         CALL add_gradient_of_ao_images(ri_rs_kp, fft%points_l(:, first_l:last_l), images, dE_dR, &
                                        virial, fft%l_of_row(first_l:last_l))
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE add_gradient_of_ao_at_r_l

END MODULE ri_rs_kp_forces_stress_fft
