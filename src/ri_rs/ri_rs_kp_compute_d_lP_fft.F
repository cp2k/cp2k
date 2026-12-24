!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Three-centre integrals d_lP(T) of periodic RI-RS with k-points on a uniform real-space
!>        grid, with fast Fourier transforms over the lattice translations.
!>
!>        Indices: l RI-RS grid point r_l, μ atomic orbital ϕ_μ, P RI function with the potential
!>        V_P(r) = ∫ dr' v(r-r') φ_P(r') of the RI metric v, g integration point r_g of ONE unit
!>        cell, R, S, T lattice translations, q points of the k mesh. The finite superlattice of N
!>        translations S with its reciprocal vectors K is chosen independently of the k mesh, so
!>        large that f_l is zero at its boundary.
!>
!>          f_l(r_g + S) = Σ_μ Σ_R ϕ_μ(r_l - R) ϕ_μ(r_g + S - R)                                (1)
!>          d_lP(T)      = w Σ_g Σ_S f_l(r_g + S)² V_P(r_g + S - T)                             (2)
!>
!>        Both lattice sums are convolutions, i.e. products after a Fourier transform. The sum (1) is
!>        periodic in the superlattice; of all equivalent S, f_l is non-zero for the one with
!>        r_g + S nearest to r_l, which gives the phase in (6).
!>
!>          f_l(r_g + S) = 1/N Σ_K exp(iK·S) Σ_μ X_lμ(K) Y_μg(K)                                (3)
!>          X_lμ(K) = Σ_R exp(-iK·R) ϕ_μ(r_l - R),   Y_μg(K) = Σ_S exp(-iK·S) ϕ_μ(r_g + S)      (4)
!>          d_lP(q) = Σ_T exp(iq·T) d_lP(T) = w Σ_g ρ_lg(q) V_gP(q)                             (5)
!>          ρ_lg(q) = Σ_S exp(iq·S) f_l(r_g + S)²,   V_gP(q) = Σ_S exp(iq·S) V_P(r_g - S)       (6)
!>
!>        In large cells, few images of the atomic orbitals reach both points of (1), and
!>        ri_rs_kp_ao_images sums over them directly, without Eqs. (3) and (4).
!>
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_compute_d_lP_fft
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE fft_api,                         ONLY: fft_3d_c2r_local,&
                                              fft_3d_local_inplace,&
                                              fft_3d_r2c_local
   USE fft_tools,                       ONLY: BWFFT,&
                                              FFT_RADIX_NEXT,&
                                              FWFFT,&
                                              fft_allocate,&
                                              fft_deallocate,&
                                              fft_radix_operations
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: gaussi,&
                                              pi,&
                                              twopi,&
                                              z_zero
   USE mathlib,                         ONLY: inv_3x3
   USE message_passing,                 ONLY: mp_comm_type
   USE omp_lib,                         ONLY: omp_destroy_lock,&
                                              omp_get_max_threads,&
                                              omp_get_thread_num,&
                                              omp_init_lock,&
                                              omp_lock_kind,&
                                              omp_set_lock,&
                                              omp_unset_lock
   USE particle_types,                  ONLY: particle_type
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_kp_ao_images,              ONLY: cells_within_radius,&
                                              evaluate_ao_images,&
                                              f_l_from_ao_images,&
                                              number_of_ao_images
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: ao_exponent_range,&
                                              basis_exponent_range,&
                                              contract_selected_ri_potentials,&
                                              d_lP_integration_accuracy,&
                                              ri_potential_radii,&
                                              sum_d_lP_R_over_mpi_ranks,&
                                              tabulate_ri_potentials,&
                                              write_ri_rs_progress
   USE ri_rs_kp_types,                  ONLY: ao_images_type,&
                                              d_lP_fft_type,&
                                              radial_interpolation_type,&
                                              ri_rs_kp_type,&
                                              ri_rs_translation_map_type
   USE ri_rs_memory_budget,             ONLY: bytes_per_GB,&
                                              complex_bytes,&
                                              real_bytes
   USE ri_rs_types,                     ONLY: ri_rs_ao_radius,&
                                              rows_of_rank
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_compute_d_lP_fft'

   ! Pairs (l, g) that a thread transforms together, largest number of rows l
   INTEGER, PARAMETER :: lg_pairs_per_block = 1536, max_rows_per_block = 64
   ! Largest number of points r_g of a batch for the Fourier transform and for the direct sum
   INTEGER, PARAMETER :: max_points_fourier = 48, max_points_direct_sum = 216
   ! Largest number of values V_gP(q) of a batch, and of ϕ_μ(r_g + S) of a batch or a block of rows
   REAL(KIND=dp), PARAMETER :: max_values_of_V = 8.0E6_dp, max_ao_values = 1.0E9_dp
   ! Number of batches per thread for an even distribution of the work
   INTEGER, PARAMETER :: batches_per_thread = 4
   ! Threads add their contributions to the q points or reciprocal vectors in different order
   INTEGER, PARAMETER, PUBLIC :: stride_between_batches = 7
   ! Share of the free memory that X_lμ(K), d_lP(q) and the thread arrays may take
   REAL(KIND=dp), PARAMETER :: memory_share = 0.6_dp

   ! Core time [s] of a complex product l, μ, K or l, P, q of the matrix products, of a value of a
   ! Fourier transform per factor of 2 of its length and of a product ϕ_μ(r_l - R) ϕ_μ(r_g + S - R).
   ! The last is short because products of images far from one of the two points are neglected.
   REAL(KIND=dp), PARAMETER :: time_per_matrix_product = 2.0E-10_dp, &
                               time_per_fft_value = 5.0E-9_dp, time_per_image_product = 4.5E-11_dp
   ! Time of the derivative relative to d_lP
   REAL(KIND=dp), PARAMETER :: relative_time_of_derivative = 2.0_dp

   ! Lattice vectors Σ_i n_i b_i with n_i = -1, 0, 1
   INTEGER, PARAMETER, PRIVATE :: n_neighbours = 27

   PUBLIC :: cells_of_ri_potentials, compute_d_lP_R_fft, estimate_time_and_memory_of_d_lP_fft, &
             evaluate_ao_at_r_l, f_l_on_translations, lattice_transform_of_ao_at_r_g, mesh_slot, &
             mesh_slots_of_nearest_translations, phases_of_translations_of_l, points_of_batch, &
             prepare_d_lP_fft, signed_mesh_slot, signed_mesh_slots, split_ranks_into_groups_of_l, &
             transform_f_l_squared_to_q, transform_q_to_mesh, transform_ri_potentials_to_q

CONTAINS

! **************************************************************************************************
!> \brief d_lP(T) from Eqs. (3)-(6) of the module header and the charges Q_l = w Σ_gS f_l(r_g+S)².
!>        The ranks form groups of rows l. Every rank of a group integrates over its share of the
!>        points r_g; the group sums d_lP(q) and splits it into the rows l of its ranks.
!> \param ri_rs_kp RI-RS k-point data
!> \param grid_points RI-RS points r_l, indexed (Cartesian direction, l)
!> \param cells_R_d_lP cells T of d_lP(T), indexed (3, T)
!> \param d_lP_R d_lP(T), indexed (l of this rank, P, stored translation of map)
!> \param charge_lq Q_l at q = 0, indexed (l, 1)
!> \param map stored translation of every cell T
!> \param budget_GB free memory per rank, negative if unknown
! **************************************************************************************************
   SUBROUTINE compute_d_lP_R_fft(ri_rs_kp, grid_points, cells_R_d_lP, d_lP_R, charge_lq, map, &
                                 budget_GB)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: cells_R_d_lP(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: d_lP_R(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: charge_lq(:, :)
      TYPE(ri_rs_translation_map_type), INTENT(IN)       :: map
      REAL(KIND=dp), INTENT(IN)                          :: budget_GB

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_d_lP_R_fft'

      INTEGER                                            :: first_group_l, first_l, handle, i_T, &
                                                            last_group_l, last_l
      REAL(KIND=dp)                                      :: start_time
      REAL(KIND=dp), ALLOCATABLE                         :: charge(:), d_lP_group(:, :, :), &
                                                            d_lP_rows(:, :, :)
      TYPE(d_lP_fft_type)                                :: fft
      TYPE(mp_comm_type)                                 :: group_comm
      TYPE(radial_interpolation_type), ALLOCATABLE       :: ri_potentials(:)

      CALL timeset(routineN, handle)

      start_time = m_walltime()
      ! Integration points r_g, translations S and q points of the transforms
      CALL prepare_d_lP_fft_on_mesh_of_map(ri_rs_kp, grid_points, cells_R_d_lP, map, fft)
      CALL split_ranks_into_groups_of_l(ri_rs_kp, .FALSE., budget_GB, fft, first_group_l, &
                                        last_group_l, &
                                        group_comm)
      CALL tabulate_ri_potentials(ri_rs_kp, fft%points, ri_potentials)

      CALL evaluate_ao_at_r_l(ri_rs_kp, fft, first_group_l, last_group_l)

      ! d_lP(q) = w Σ_g ρ_lg(q) V_gP(q),   Q_l = w Σ_g ρ_lg(0)
      ALLOCATE (charge(ri_rs_kp%ri_rs%n_grid_points), SOURCE=0.0_dp)
      CALL integrate_d_lP_q(ri_rs_kp, fft, ri_potentials, first_group_l, last_group_l, &
                            group_comm, start_time, d_lP_group, charge(first_group_l:last_group_l))
      charge(fft%l_of_row) = charge(first_group_l:last_group_l)

      ! d_lP(T) = 1/N_q Σ_q exp(-iq·T) exp(iq·W_l) d_lP(q)
      CALL d_lP_q_to_T(fft, first_group_l, d_lP_group)

      ! Sum over the integration points of all ranks of the group
      CALL rows_of_rank(ri_rs_kp%ri_rs%n_grid_points, ri_rs_kp%ri_rs%para_env%mepos, &
                        ri_rs_kp%ri_rs%para_env%num_pe, first_l, last_l)
      CALL sum_d_lP_R_over_mpi_ranks(group_comm, d_lP_group, first_l - first_group_l + 1, &
                                     last_l - first_l + 1, d_lP_rows)
      DEALLOCATE (d_lP_group)
      CALL group_comm%free()
      CALL ri_rs_kp%ri_rs%para_env%sum(charge)
      ALLOCATE (charge_lq(ri_rs_kp%ri_rs%n_grid_points, 1))
      charge_lq(:, 1) = CMPLX(charge, 0.0_dp, dp)

      IF (ALLOCATED(map%cells)) THEN
         CALL MOVE_ALLOC(d_lP_rows, d_lP_R)
      ELSE
         ALLOCATE (d_lP_R(last_l - first_l + 1, ri_rs_kp%n_RI, map%n_stored))
         DO i_T = 1, map%n_stored
            d_lP_R(:, :, i_T) = d_lP_rows(:, :, mesh_slot(cells_R_d_lP(:, i_T), fft%mesh))
         END DO
         DEALLOCATE (d_lP_rows)
      END IF

      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
            'd_lP on the uniform grid, Exec. time:', m_walltime() - start_time, ' s'
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_d_lP_R_fft

! **************************************************************************************************
!> \brief prepare_d_lP_fft for the q mesh of the translation storage of d_lP(T).
!> \param ri_rs_kp RI-RS k-point data
!> \param grid_points RI-RS points r_l, indexed (Cartesian direction, l)
!> \param cells_R_d_lP cells T of d_lP(T), indexed (3, T)
!> \param map translation storage of d_lP(T) on the mesh of the q points
!> \param fft integration points, translations and q points
! **************************************************************************************************
   SUBROUTINE prepare_d_lP_fft_on_mesh_of_map(ri_rs_kp, grid_points, cells_R_d_lP, map, fft)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: cells_R_d_lP(:, :)
      TYPE(ri_rs_translation_map_type), INTENT(IN)       :: map
      TYPE(d_lP_fft_type), INTENT(OUT)                   :: fft

      INTEGER                                            :: mesh(3)

      IF (ALLOCATED(map%cells)) THEN
         mesh(:) = MAXVAL(map%cells, DIM=2) + 1
         CALL prepare_d_lP_fft(ri_rs_kp, grid_points, mesh, map%half_shift, map%separate_gamma, fft)
      ELSE
         ! No regular q mesh: a mesh on which all cells T are different
         mesh(:) = MAXVAL(cells_R_d_lP, DIM=2) - MINVAL(cells_R_d_lP, DIM=2) + 1
         CALL prepare_d_lP_fft(ri_rs_kp, grid_points, mesh, [0, 0, 0], .FALSE., fft)
      END IF

   END SUBROUTINE prepare_d_lP_fft_on_mesh_of_map

! **************************************************************************************************
!> \brief Integration points r_g of one unit cell, translations S of the superlattice and q points.
!>
!>        The points r_g fill the cell of the shortest vectors that generate the lattice. They form
!>        a lattice whose shortest reciprocal vector K_g is at least as long as the vector of
!>        largest_wave_vector_of_ao_products. In a direction without periodicity, the points cover the
!>        range of f_l² around all r_l.
!>        f_l² is negligible at distances from r_l larger than the radius a_l of decay_radius_of_f_l.
!>        The translation of the superlattice for the phase of f_l² is the one closest to the atom
!>        next to r_l. Therefore, half of the shortest vector of the superlattice is at least the
!>        sum of a_l and the distance between r_l and this atom.
!> \param ri_rs_kp RI-RS k-point data
!> \param grid_points RI-RS points r_l, indexed (Cartesian direction, l)
!> \param mesh q points along each reciprocal lattice vector
!> \param half_shift 1 in directions in which the q mesh is shifted by half a mesh step
!> \param separate_gamma add q = 0, which is not a point of the mesh
!> \param fft integration points, translations and q points
! **************************************************************************************************
   SUBROUTINE prepare_d_lP_fft(ri_rs_kp, grid_points, mesh, half_shift, separate_gamma, fft)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: mesh(3), half_shift(3)
      LOGICAL, INTENT(IN)                                :: separate_gamma
      TYPE(d_lP_fft_type), INTENT(OUT)                   :: fft

      INTEGER                                            :: i_atom, i_dir, i_S, minus_q(3), n_ao, &
                                                            pass, slot, slot_minus
      REAL(KIND=dp) :: exponent_max, exponent_min, lower, n_images_g, n_images_l, &
         products_of_ao_images, reciprocal(3, 3), short_cell(3, 3), short_cell_inverse(3, 3), &
         time_direct_sum, time_fourier, upper
      REAL(KIND=dp), ALLOCATABLE                         :: decay_radius(:), distance_to_atom(:), &
                                                            fractional(:, :)
      TYPE(cell_type), POINTER                           :: cell

      cell => ri_rs_kp%ri_rs%cell
      ! All ranks have to agree on the batches of points
      fft%n_threads = omp_get_max_threads()
      CALL ri_rs_kp%ri_rs%para_env%max(fft%n_threads)
      CALL translate_points_to_nearest_atoms(ri_rs_kp, grid_points, fft, distance_to_atom)
      ALLOCATE (fft%ao_radius_at_r_l(ri_rs_kp%ri_rs%n_atom))
      DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
         fft%ao_radius_at_r_l(i_atom) = ri_rs_ao_radius(ri_rs_kp%ri_rs, i_atom)
      END DO
      CALL evaluate_ao_norm_of_rows(ri_rs_kp, fft)
      CALL ao_exponent_range(ri_rs_kp, exponent_min, exponent_max)
      fft%points%accuracy = d_lP_integration_accuracy(ri_rs_kp)
      CALL decay_radius_of_f_l(ri_rs_kp, fft, exponent_min, decay_radius)

      ! Integration points r_g
      short_cell(:, :) = MATMUL(cell%hmat, REAL(short_generating_vectors(cell%hmat, cell%perd), dp))
      short_cell_inverse(:, :) = inv_3x3(short_cell)
      fft%points%subdivisions(:) = multiples_with_shortest_vector( &
                                   twopi*TRANSPOSE(short_cell_inverse), [1, 1, 1], &
                                   largest_wave_vector_of_ao_products(ri_rs_kp, exponent_max))
      fft%points%counts(:) = fft%points%subdivisions
      ALLOCATE (fractional(3, ri_rs_kp%ri_rs%n_grid_points))
      fractional(:, :) = MATMUL(short_cell_inverse, fft%points_l)
      DO i_dir = 1, 3
         fft%points%step(:, i_dir) = short_cell(:, i_dir)/REAL(fft%points%subdivisions(i_dir), dp)
         IF (cell%perd(i_dir) == 1) CYCLE
         lower = MINVAL(fractional(i_dir, :) - decay_radius*NORM2(short_cell_inverse(i_dir, :)))
         upper = MAXVAL(fractional(i_dir, :) + decay_radius*NORM2(short_cell_inverse(i_dir, :)))
         fft%points%lower(i_dir) = REAL(FLOOR(lower*fft%points%subdivisions(i_dir)), dp)
         fft%points%counts(i_dir) = CEILING(upper*fft%points%subdivisions(i_dir)) - &
                                    NINT(fft%points%lower(i_dir)) + 1
      END DO
      fft%points%weight = ABS(cell%deth)/PRODUCT(REAL(fft%points%subdivisions, dp))
      reciprocal(:, :) = twopi*TRANSPOSE(inv_3x3(fft%points%step))
      reciprocal(:, :) = MATMUL(reciprocal, &
                                REAL(short_generating_vectors(reciprocal, [1, 1, 1]), dp))
      fft%grid_cutoff = 0.25_dp*MINVAL(NORM2(reciprocal, DIM=1))**2

      ! Translations S and reciprocal vectors K; a real function needs half of the K
      fft%n_cells(:) = multiples_with_shortest_vector(cell%hmat, cell%perd, &
                                                      2.0_dp*MAXVAL(distance_to_atom + decay_radius))
      fft%n_translations = PRODUCT(fft%n_cells)
      fft%n_frequencies = (fft%n_cells(1)/2 + 1)*fft%n_cells(2)*fft%n_cells(3)
      DO i_dir = 1, 3
         short_cell(:, i_dir) = fft%n_cells(i_dir)*cell%hmat(:, i_dir)
      END DO
      fft%superlattice(:, :) = SPREAD(fft%n_cells, 2, 3)*short_generating_vectors(short_cell, &
                                                                                  cell%perd)

      ! Direct sum over the images of the atomic orbitals or Fourier transform, whichever is faster
      products_of_ao_images = 0.0_dp
      DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
         n_ao = ri_rs_kp%i_ao_end_from_atom(i_atom) - ri_rs_kp%i_ao_start_from_atom(i_atom) + 1
         n_images_l = number_of_ao_images(ri_rs_kp, i_atom, fft%ao_radius_at_r_l(i_atom))
         n_images_g = number_of_ao_images(ri_rs_kp, i_atom, ri_rs_kp%ri_rs%radius_ao_per_atom(i_atom))
         fft%ao_images_per_point = fft%ao_images_per_point + n_ao*MAX(n_images_l, n_images_g)
         products_of_ao_images = products_of_ao_images + n_ao*n_images_l*n_images_g
         fft%images_per_atom = MAX(fft%images_per_atom, n_images_l, n_images_g)
      END DO
      time_direct_sum = time_per_image_product*products_of_ao_images
      time_fourier = time_per_matrix_product*ri_rs_kp%n_ao*REAL(fft%n_frequencies, dp) + &
                     time_per_fft_value*fft%n_translations* &
                     LOG(REAL(fft%n_translations, dp))/LOG(2.0_dp)
      fft%sum_over_ao_images = time_direct_sum < time_fourier
      fft%time_of_f_l = MIN(time_direct_sum, time_fourier)
      IF (fft%sum_over_ao_images) THEN
         fft%n_translations = 0
         fft%n_frequencies = 0
      END IF
      ALLOCATE (fft%translations(3, fft%n_translations))
      DO i_S = 1, fft%n_translations
         fft%translations(:, i_S) = cell_of_slot(i_S, fft%n_cells)
      END DO

      ! One of each pair q, -q, q_i = (m_i + s_i/2)/N_i, s_i = 1 for a mesh shifted by half a step
      fft%mesh(:) = mesh
      fft%half_shift(:) = half_shift
      fft%n_mesh_points = PRODUCT(mesh)
      fft%n_stored = fft%n_mesh_points + MERGE(1, 0, separate_gamma)
      ALLOCATE (fft%slot_of_q(fft%n_stored), fft%slot_of_minus_q(fft%n_stored))
      fft%n_q = 0
      DO pass = 1, 2
         DO slot = 1, fft%n_mesh_points
            minus_q(:) = MODULO(-cell_of_slot(slot, mesh) - half_shift, mesh)
            slot_minus = mesh_slot(minus_q, mesh)
            IF (slot_minus < slot .OR. (slot_minus == slot .NEQV. pass == 2)) CYCLE
            fft%n_q = fft%n_q + 1
            fft%slot_of_q(fft%n_q) = slot
            fft%slot_of_minus_q(fft%n_q) = slot_minus
         END DO
      END DO
      IF (separate_gamma) THEN
         fft%n_q = fft%n_q + 1
         fft%slot_of_q(fft%n_q) = fft%n_stored
         fft%slot_of_minus_q(fft%n_q) = fft%n_stored
      END IF
      fft%n_real_q = COUNT(fft%slot_of_q(1:fft%n_q) == fft%slot_of_minus_q(1:fft%n_q))

   END SUBROUTINE prepare_d_lP_fft

! **************************************************************************************************
!> \brief Translates every point r_l to the atom that has an image nearest to r_l.
!> \param ri_rs_kp RI-RS k-point data
!> \param grid_points RI-RS points r_l, indexed (Cartesian direction, l)
!> \param fft points_l, translation_of_row and nearest_atom are set, in the order of grid_points
!> \param distance_to_atom distance between r_l and this atom
! **************************************************************************************************
   SUBROUTINE translate_points_to_nearest_atoms(ri_rs_kp, grid_points, fft, distance_to_atom)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :)
      TYPE(d_lP_fft_type), INTENT(INOUT)                 :: fft
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: distance_to_atom(:)

      INTEGER                                            :: generators(3, 3), i_atom, l, &
                                                            neighbours(3, n_neighbours), &
                                                            translation(3)
      REAL(KIND=dp)                                      :: center(3), distance, inverse(3, 3), &
                                                            vectors(3, n_neighbours)
      TYPE(cell_type), POINTER                           :: cell

      cell => ri_rs_kp%ri_rs%cell
      generators(:, :) = short_generating_vectors(cell%hmat, cell%perd)
      CALL neighbours_of_origin(cell, generators, neighbours, vectors, inverse)
      ALLOCATE (fft%points_l, SOURCE=grid_points)
      ALLOCATE (fft%translation_of_row(3, ri_rs_kp%ri_rs%n_grid_points), &
                fft%nearest_atom(ri_rs_kp%ri_rs%n_grid_points))
      ALLOCATE (distance_to_atom(ri_rs_kp%ri_rs%n_grid_points), SOURCE=HUGE(1.0_dp))
      DO l = 1, ri_rs_kp%ri_rs%n_grid_points
         DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
            center(:) = pbc(ri_rs_kp%ri_rs%particle_set(i_atom)%r, cell)
            translation(:) = shortest_translation(cell, generators, neighbours, vectors, inverse, &
                                                  grid_points(:, l) - center)
            distance = NORM2(grid_points(:, l) - center + MATMUL(cell%hmat, REAL(translation, dp)))
            IF (distance < distance_to_atom(l)) THEN
               distance_to_atom(l) = distance
               fft%nearest_atom(l) = i_atom
               fft%translation_of_row(:, l) = -translation
            END IF
         END DO
      END DO
      fft%points_l(:, :) = grid_points - MATMUL(cell%hmat, REAL(fft%translation_of_row, dp))

   END SUBROUTINE translate_points_to_nearest_atoms

! **************************************************************************************************
!> \brief Norm (Σ_μ Σ_R ϕ_μ(r_l - R)²)^1/2 of the atomic orbitals at the points r_l. Norms of points that
!>        the fit leaves out are replaced by the smallest norm of the others.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft ao_norm_of_row is set, in the order of points_l
! **************************************************************************************************
   SUBROUTINE evaluate_ao_norm_of_rows(ri_rs_kp, fft)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(INOUT)                 :: fft

      INTEGER                                            :: l
      TYPE(ao_images_type)                               :: images

      ALLOCATE (fft%ao_norm_of_row(ri_rs_kp%ri_rs%n_grid_points))
      !$OMP PARALLEL DO DEFAULT(NONE) SHARED(ri_rs_kp, fft) PRIVATE(images, l) SCHEDULE(DYNAMIC)
      DO l = 1, ri_rs_kp%ri_rs%n_grid_points
         CALL evaluate_ao_images(ri_rs_kp, fft%points_l(:, l:l), images, fft%ao_radius_at_r_l)
         fft%ao_norm_of_row(l) = NORM2(images%values)
      END DO
      !$OMP END PARALLEL DO
      ! The fit leaves out points whose norm of d_lP(q), which is proportional to the square of
      ! ao_norm_of_row, is below SQRT(EPSILON) times the largest norm
      fft%ao_norm_of_row(:) = MAX(fft%ao_norm_of_row, SQRT(SQRT(EPSILON(1.0_dp)))* &
                                  MAXVAL(fft%ao_norm_of_row))

   END SUBROUTINE evaluate_ao_norm_of_rows

! **************************************************************************************************
!> \brief Distance from r_l beyond which f_l(r) is negligible. The norm of the orbitals of atom a at the
!>        distance u, A_a(u) = (Σ_μ∈a ϕ_μ(u)²)^1/2, gives a conservative estimate of f_l,
!>
!>            |f_l(r)| ≲ B(d) = N MAX_a MAX_u A_a(u) A_a(d - u),   d = |r - r_l|.
!>
!>        The product for an atom at R decays as exp(-2α|R - (r_l+r)/2|²) with the smallest exponent α
!>        of the atomic orbitals. The sum over all atoms R is estimated by its largest value at the
!>        position R' of an atom,
!>
!>            N = MAX_R' Σ_R exp(-2α|R - R'|²).
!>
!>        The Fourier transform adds the overlaps ∫ f_l(r) f_l(r + L) dr of f_l with its images in the
!>        superlattice to Q_l = ∫ f_l(r)² dr. The shortest L are the most important, at most 12. With
!>        |L| = 2 a_l, the radius a_l has to fulfil
!>
!>            12 (π/α)^3/2 B(a_l)² ≤ EPS_FILTER min(1, n_l²),   n_l: norm of the orbitals at r_l.
!>
!>        The same estimate is used for the integral of f_l² at distances larger than a_l.
!>
!> \param ri_rs_kp RI-RS k-point data
!> \param fft ao_norm_of_row, ao_radius_at_r_l and the accuracy are used
!> \param exponent_min smallest exponent of the atomic orbitals
!> \param decay_radius indexed (l), in the order of points_l
! **************************************************************************************************
   SUBROUTINE decay_radius_of_f_l(ri_rs_kp, fft, exponent_min, decay_radius)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      REAL(KIND=dp), INTENT(IN)                          :: exponent_min
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: decay_radius(:)

      INTEGER, PARAMETER                                 :: n_shortest_vectors = 12
      REAL(KIND=dp), PARAMETER                           :: spacing = 0.1_dp

      INTEGER                                            :: i_atom, i_d, l, n_ao, n_d
      REAL(KIND=dp), ALLOCATABLE                         :: ao_norm(:), ao_values(:, :), &
                                                            integral_beyond(:), points(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis

! Largest number of shortest vectors of a lattice

      ! Distances u and d in steps of spacing [bohr]; f_l(r) is zero beyond the sum of the cutoff radii
      n_d = CEILING(MAXVAL(fft%ao_radius_at_r_l + ri_rs_kp%ri_rs%radius_ao_per_atom)/spacing)
      ALLOCATE (ao_norm(0:n_d), integral_beyond(0:n_d), points(3, 0:n_d), SOURCE=0.0_dp)
      points(1, :) = [(REAL(i_d, dp)*spacing, i_d=0, n_d)]
      DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
         n_ao = ri_rs_kp%i_ao_end_from_atom(i_atom) - ri_rs_kp%i_ao_start_from_atom(i_atom) + 1
         basis => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(i_atom)% &
                                              atomic_kind%kind_number)%gto_basis_set
         ALLOCATE (ao_values(n_d + 1, n_ao), SOURCE=0.0_dp)
         CALL evaluate_ao_basis_on_grid(ao_values, points, basis, [0.0_dp, 0.0_dp, 0.0_dp], &
                                        ri_rs_kp%ri_rs%cell, minimum_image=.FALSE.)
         ao_norm(:) = NORM2(ao_values, DIM=2)
         DEALLOCATE (ao_values)
         DO i_d = 0, n_d
            integral_beyond(i_d) = MAX(integral_beyond(i_d), MAXVAL(ao_norm(0:i_d)*ao_norm(i_d:0:-1)))
         END DO
      END DO
      integral_beyond(:) = n_shortest_vectors*(pi/exponent_min)**1.5_dp* &
                           (largest_sum_of_gaussians_at_atoms(ri_rs_kp, 2.0_dp*exponent_min)*integral_beyond)**2
      DO i_d = n_d - 1, 0, -1
         integral_beyond(i_d) = MAX(integral_beyond(i_d), integral_beyond(i_d + 1))
      END DO
      ALLOCATE (decay_radius(ri_rs_kp%ri_rs%n_grid_points))
      DO l = 1, ri_rs_kp%ri_rs%n_grid_points
         decay_radius(l) = spacing*COUNT(integral_beyond > &
                                         fft%points%accuracy*MIN(1.0_dp, fft%ao_norm_of_row(l)**2))
      END DO

   END SUBROUTINE decay_radius_of_f_l

! **************************************************************************************************
!> \brief Largest value of Σ_R exp(-γ|R - R'|²) at an atom R', where R runs over all atoms and images.
!> \param ri_rs_kp RI-RS k-point data
!> \param exponent γ
!> \return ...
! **************************************************************************************************
   FUNCTION largest_sum_of_gaussians_at_atoms(ri_rs_kp, exponent) RESULT(largest_sum)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: exponent
      REAL(KIND=dp)                                      :: largest_sum

      REAL(KIND=dp), PARAMETER                           :: smallest_gaussian = 1.0E-4_dp

      INTEGER                                            :: i_atom, i_cell, j_atom, n_cells
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      REAL(KIND=dp)                                      :: distance(3), sum_at_atom
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

! Gaussians smaller than this are neglected

      cell => ri_rs_kp%ri_rs%cell
      particle_set => ri_rs_kp%ri_rs%particle_set
      largest_sum = 0.0_dp
      DO j_atom = 1, ri_rs_kp%ri_rs%n_atom
         sum_at_atom = 0.0_dp
         DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
            distance(:) = pbc(particle_set(j_atom)%r, cell) - pbc(particle_set(i_atom)%r, cell)
            CALL cells_within_radius(cell, distance, SQRT(-LOG(smallest_gaussian)/exponent), cells, n_cells)
            DO i_cell = 1, n_cells
               sum_at_atom = sum_at_atom + &
                             EXP(-exponent*NORM2(distance - MATMUL(cell%hmat, REAL(cells(:, i_cell), dp)))**2)
            END DO
         END DO
         largest_sum = MAX(largest_sum, sum_at_atom)
      END DO

   END FUNCTION largest_sum_of_gaussians_at_atoms

! **************************************************************************************************
!> \brief Shortest reciprocal lattice vector K that the integration grid may have. A grid integrates
!>        f_l(r)² V_P(r) exactly except for its Fourier components at the reciprocal vectors of the
!>        grid. The largest components are those of the steep atomic orbitals. They are estimated from
!>
!>            W_μ(K) = ∫ ϕ_μ(r)² V_μ(r) sin(Kr)/(Kr) dr,   V_μ(r) = ∫ ϕ_μ(r')²/|r-r'| dr',
!>
!>        for the spherical average of ϕ_μ(r)², and from the same integral with the potential
!>        erf(√β r)/r of a charge with the largest exponent β of the RI functions instead of V_μ. Both
!>        are below their thresholds for all longer vectors K on a logarithmic mesh. With these
!>        thresholds, energies of 12 crystals with AUTO_RI basis sets agree with those of the
!>        analytic integrals within 0.002 meV; the second integral matters only for RI functions that
!>        are steeper than all products of two atomic orbitals.
!> \param ri_rs_kp RI-RS k-point data
!> \param exponent_max largest exponent of the atomic orbitals of all atoms
!> \return K in 1/bohr
! **************************************************************************************************
   FUNCTION largest_wave_vector_of_ao_products(ri_rs_kp, exponent_max) RESULT(wave_vector)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: exponent_max
      REAL(KIND=dp)                                      :: wave_vector

      INTEGER, PARAMETER                                 :: n_wave_vectors = 60
      REAL(KIND=dp), PARAMETER :: K2_max_per_exponent = 600.0_dp, K2_min_per_exponent = 40.0_dp, &
         max_points_searched = 1.0E9_dp, radial_extent = 6.0_dp, radial_spacing = 0.5_dp, &
         threshold_ao = 2.0E-9_dp, threshold_ri = 3.0E-7_dp

      INTEGER                                            :: i_K, i_kind, i_r, i_set, i_shell, l, n_r
      REAL(KIND=dp) :: charge_inside, exponent_kind_max, exponent_kind_min, K, K2_max, &
         potential_outside, ri_exponent_kind_max, ri_exponent_kind_min, ri_exponent_max, spacing
      REAL(KIND=dp), ALLOCATABLE                         :: charge(:), charge_times_potential(:), &
                                                            charge_times_ri_potential(:), &
                                                            oscillation(:), radii(:)
      TYPE(gto_basis_set_type), POINTER                  :: basis

! Largest W_μ(K) [Ha] with both potentials and the range in which K is searched: K²/α_max >= 40 and
! K²/(α_max + β/2) <= 600
! Number of integration points of the shortest K above which K is not searched
! Radial grid: spacing in units of the inverse of the longest K, extent in units of 1/SQRT(α_min)

      ri_exponent_max = 0.0_dp
      DO i_kind = 1, SIZE(ri_rs_kp%ri_rs%basis_set_RI)
         basis => ri_rs_kp%ri_rs%basis_set_RI(i_kind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis)) CYCLE
         CALL basis_exponent_range(basis, ri_exponent_kind_min, ri_exponent_kind_max)
         ri_exponent_max = MAX(ri_exponent_max, ri_exponent_kind_max)
      END DO
      K2_max = K2_max_per_exponent*(exponent_max + 0.5_dp*ri_exponent_max)
      spacing = radial_spacing/SQRT(K2_max)
      wave_vector = SQRT(K2_min_per_exponent*exponent_max)
      IF (ABS(ri_rs_kp%ri_rs%cell%deth)*(wave_vector/twopi)**3 > max_points_searched) THEN
         ! Steep all-electron orbitals: far more expensive than the analytic integrals for every K
         wave_vector = SQRT(K2_max)
         RETURN
      END IF
      DO i_kind = 1, SIZE(ri_rs_kp%ri_rs%basis_set_AO)
         basis => ri_rs_kp%ri_rs%basis_set_AO(i_kind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis)) CYCLE
         CALL basis_exponent_range(basis, exponent_kind_min, exponent_kind_max)
         n_r = CEILING(radial_extent/SQRT(exponent_kind_min)/spacing)
         ALLOCATE (charge(n_r), charge_times_potential(n_r), charge_times_ri_potential(n_r), &
                   oscillation(n_r), radii(n_r))
         radii(:) = [(spacing*(i_r - 0.5_dp), i_r=1, n_r)]
         DO i_set = 1, basis%nset
            DO i_shell = 1, basis%nshell(i_set)
               l = basis%l(i_shell, i_set)
               DO i_r = 1, n_r
                  charge(i_r) = (radii(i_r)**(l + 1)*SUM(basis%gcc(1:basis%npgf(i_set), i_shell, i_set)* &
                                                         EXP(-basis%zet(1:basis%npgf(i_set), i_set)* &
                                                             radii(i_r)**2)))**2
               END DO
               charge(:) = charge/SUM(charge)
               potential_outside = SUM(charge/radii)
               charge_inside = 0.0_dp
               DO i_r = 1, n_r
                  potential_outside = potential_outside - charge(i_r)/radii(i_r)
                  charge_inside = charge_inside + charge(i_r)
                  charge_times_potential(i_r) = charge(i_r)*(charge_inside/radii(i_r) + potential_outside)
               END DO
               charge_times_ri_potential(:) = charge*ERF(SQRT(ri_exponent_max)*radii)/radii
               ! From long to short vectors: W_μ(K) changes its sign
               DO i_K = n_wave_vectors, 1, -1
                  K = SQRT(exponent_max*K2_min_per_exponent)* &
                      SQRT(K2_max/(exponent_max*K2_min_per_exponent))**(REAL(i_K, dp)/n_wave_vectors)
                  IF (K <= wave_vector) EXIT
                  oscillation(:) = SIN(K*radii)/(K*radii)
                  IF (ABS(SUM(charge_times_potential*oscillation)) > threshold_ao .OR. &
                      ABS(SUM(charge_times_ri_potential*oscillation)) > threshold_ri) wave_vector = K
               END DO
            END DO
         END DO
         DEALLOCATE (charge, charge_times_potential, charge_times_ri_potential, oscillation, radii)
      END DO

   END FUNCTION largest_wave_vector_of_ao_products

! **************************************************************************************************
!> \brief The vectors Σ_i n_i b_i with n_i = -1, 0, 1 of a lattice with the short vectors b_i.
!> \param cell simulation cell
!> \param generators b_i in the columns, in units of the cell vectors
!> \param neighbours Σ_i n_i b_i in units of the cell vectors
!> \param vectors Σ_i n_i b_i
!> \param inverse gives the coefficients of a vector in the periodic b_i
! **************************************************************************************************
   SUBROUTINE neighbours_of_origin(cell, generators, neighbours, vectors, inverse)
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: generators(3, 3)
      INTEGER, INTENT(OUT)                               :: neighbours(3, n_neighbours)
      REAL(KIND=dp), INTENT(OUT)                         :: vectors(3, n_neighbours), inverse(3, 3)

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: metric(3, 3), periodic_vectors(3, 3)

      DO i = 1, n_neighbours
         neighbours(:, i) = MATMUL(generators, (cell_of_slot(i, [3, 3, 3]) - 1)*cell%perd)
      END DO
      vectors(:, :) = MATMUL(cell%hmat, REAL(neighbours, dp))
      ! Coefficients of the periodic b_i for the part of a vector in the plane or line that they span
      periodic_vectors(:, :) = MATMUL(cell%hmat, REAL(generators, dp))*SPREAD(cell%perd, 1, 3)
      metric(:, :) = MATMUL(TRANSPOSE(periodic_vectors), periodic_vectors)
      DO i = 1, 3
         IF (cell%perd(i) == 0) metric(i, i) = 1.0_dp
      END DO
      inverse(:, :) = MATMUL(inv_3x3(metric), TRANSPOSE(periodic_vectors))

   END SUBROUTINE neighbours_of_origin

! **************************************************************************************************
!> \brief The vector T of a lattice with the short vectors b_i for which |displacement + T| is
!>        smallest: the smallest one in units of the b_i or one of its neighbours.
!> \param cell simulation cell
!> \param generators see neighbours_of_origin
!> \param neighbours see neighbours_of_origin
!> \param vectors see neighbours_of_origin
!> \param inverse see neighbours_of_origin
!> \param displacement ...
!> \return T in units of the cell vectors
! **************************************************************************************************
   PURE FUNCTION shortest_translation(cell, generators, neighbours, vectors, inverse, &
                                      displacement) &
      RESULT(translation)
      TYPE(cell_type), INTENT(IN)                        :: cell
      INTEGER, INTENT(IN)                                :: generators(3, 3), &
                                                            neighbours(3, n_neighbours)
      REAL(KIND=dp), INTENT(IN)                          :: vectors(3, n_neighbours), inverse(3, 3), &
                                                            displacement(3)
      INTEGER                                            :: translation(3)

      REAL(KIND=dp)                                      :: distances(n_neighbours), translated(3)

      translation(:) = -MATMUL(generators, NINT(MATMUL(inverse, displacement)))
      translated(:) = displacement + MATMUL(cell%hmat, REAL(translation, dp))
      distances(:) = (translated(1) + vectors(1, :))**2 + (translated(2) + vectors(2, :))**2 + &
                     (translated(3) + vectors(3, :))**2
      translation(:) = translation + neighbours(:, MINLOC(distances, DIM=1))

   END FUNCTION shortest_translation

! **************************************************************************************************
!> \brief Smallest multiples N_i, products of small prime numbers, for which every vector
!>        Σ_i n_i N_i a_i ≠ 0 with integers n_i is at least as long as min_length.
!> \param vectors a_i in the columns
!> \param periodic 0 for a direction with N_i = 1 and n_i = 0
!> \param min_length ...
!> \return N_i
! **************************************************************************************************
   FUNCTION multiples_with_shortest_vector(vectors, periodic, min_length) RESULT(multiples)
      REAL(KIND=dp), INTENT(IN)                          :: vectors(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      REAL(KIND=dp), INTENT(IN)                          :: min_length
      INTEGER                                            :: multiples(3)

      INTEGER                                            :: coefficients(3, 3), i_dir, next, shortest
      REAL(KIND=dp)                                      :: multiple_vectors(3, 3)

      multiples(:) = 1
      IF (ALL(periodic == 0)) RETURN
      DO
         DO i_dir = 1, 3
            multiple_vectors(:, i_dir) = multiples(i_dir)*vectors(:, i_dir)
         END DO
         coefficients(:, :) = short_generating_vectors(multiple_vectors, periodic)
         multiple_vectors(:, :) = MATMUL(multiple_vectors, REAL(coefficients, dp))
         shortest = MINLOC(NORM2(multiple_vectors, DIM=1), DIM=1, MASK=periodic == 1)
         IF (NORM2(multiple_vectors(:, shortest)) >= min_length) EXIT
         ! Enlarge the directions that enter the shortest vector
         DO i_dir = 1, 3
            IF (coefficients(i_dir, shortest) == 0) CYCLE
            CALL fft_radix_operations(multiples(i_dir) + 1, next, FFT_RADIX_NEXT)
            multiples(i_dir) = next
         END DO
      END DO

   END FUNCTION multiples_with_shortest_vector

! **************************************************************************************************
!> \brief Short vectors that generate the same lattice as the vectors a_i: every vector is replaced
!>        by its sum or difference with the other vectors as long as this makes it shorter.
!> \param vectors a_i in the columns
!> \param periodic 0 for a direction whose vector is left out and unchanged
!> \return integers c_ij of the short vectors Σ_i a_i c_ij
! **************************************************************************************************
   PURE FUNCTION short_generating_vectors(vectors, periodic) RESULT(coefficients)
      REAL(KIND=dp), INTENT(IN)                          :: vectors(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      INTEGER                                            :: coefficients(3, 3)

      REAL(KIND=dp), PARAMETER                           :: length_tolerance = 1.0E-8_dp

      INTEGER                                            :: candidate(3), i, j, k, n_j, n_k
      LOGICAL                                            :: shorter

! Smallest relative change of a length that counts as shorter

      coefficients(:, :) = RESHAPE([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
      DO
         shorter = .FALSE.
         DO i = 1, 3
            IF (periodic(i) == 0) CYCLE
            j = MOD(i, 3) + 1
            k = MOD(i + 1, 3) + 1
            DO n_j = -periodic(j), periodic(j)
               DO n_k = -periodic(k), periodic(k)
                  candidate(:) = coefficients(:, i) + n_j*coefficients(:, j) + &
                                 n_k*coefficients(:, k)
                  IF (NORM2(MATMUL(vectors, REAL(candidate, dp))) < (1.0_dp - length_tolerance)* &
                      NORM2(MATMUL(vectors, REAL(coefficients(:, i), dp)))) THEN
                     coefficients(:, i) = candidate
                     shorter = .TRUE.
                  END IF
               END DO
            END DO
         END DO
         IF (.NOT. shorter) EXIT
      END DO

   END FUNCTION short_generating_vectors

! **************************************************************************************************
!> \brief Position 1, ..., N1 N2 N3 of a cell on a periodic mesh, the first direction runs fastest.
!> \param cell_index integer cell vector
!> \param mesh N1, N2, N3
!> \return ...
! **************************************************************************************************
   PURE FUNCTION mesh_slot(cell_index, mesh) RESULT(slot)
      INTEGER, INTENT(IN)                                :: cell_index(3), mesh(3)
      INTEGER                                            :: slot

      INTEGER                                            :: residue(3)

      residue(:) = MODULO(cell_index, mesh)
      slot = 1 + residue(1) + mesh(1)*(residue(2) + mesh(2)*residue(3))

   END FUNCTION mesh_slot

! **************************************************************************************************
!> \brief Cell 0 <= T_i < N_i at a position of the mesh, the inverse of mesh_slot.
!> \param slot position
!> \param mesh N1, N2, N3
!> \return ...
! **************************************************************************************************
   PURE FUNCTION cell_of_slot(slot, mesh) RESULT(cell_index)
      INTEGER, INTENT(IN)                                :: slot, mesh(3)
      INTEGER                                            :: cell_index(3)

      cell_index(:) = [MOD(slot - 1, mesh(1)), MOD((slot - 1)/mesh(1), mesh(2)), &
                       (slot - 1)/(mesh(1)*mesh(2))]

   END FUNCTION cell_of_slot

! **************************************************************************************************
!> \brief Splits the ranks into the smallest number of groups of consecutive ranks for which
!>        X_lμ(K), d_lP(q) of the rows l of a group and the thread arrays fit into the memory of a
!>        rank, and splits the points r_g into batches and the rows l into blocks.
!> \param ri_rs_kp RI-RS k-point data
!> \param derivatives memory for the derivatives with respect to X_lμ(K), Y_μg(K) and V_gP(q)
!> \param budget_GB free memory per rank, negative if unknown
!> \param fft integration points, translations and q points; batches and blocks are added
!> \param first_group_l first row l of the group of this rank
!> \param last_group_l last row l of the group of this rank
!> \param group_comm ranks of the group
! **************************************************************************************************
   SUBROUTINE split_ranks_into_groups_of_l(ri_rs_kp, derivatives, budget_GB, fft, first_group_l, &
                                           last_group_l, group_comm)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      LOGICAL, INTENT(IN)                                :: derivatives
      REAL(KIND=dp), INTENT(IN)                          :: budget_GB
      TYPE(d_lP_fft_type), INTENT(INOUT)                 :: fft
      INTEGER, INTENT(OUT)                               :: first_group_l, last_group_l
      TYPE(mp_comm_type), INTENT(OUT)                    :: group_comm

      INTEGER                                            :: i_atom, i_group, l, n_groups, num_pe, row
      REAL(KIND=dp)                                      :: required_GB

      num_pe = ri_rs_kp%ri_rs%para_env%num_pe
      DO n_groups = 1, num_pe
         IF (MODULO(num_pe, n_groups) /= 0) CYCLE
         required_GB = memory_of_groups_of_l_GB(ri_rs_kp, derivatives, n_groups, fft)
         IF (budget_GB < 0.0_dp .OR. required_GB <= memory_share*budget_GB .OR. &
             n_groups == num_pe) EXIT
      END DO
      IF (budget_GB >= 0.0_dp .AND. required_GB > budget_GB) THEN
         CPWARN("d_lP on the uniform grid may exceed the free memory")
      END IF
      i_group = ri_rs_kp%ri_rs%para_env%mepos/(num_pe/n_groups)
      CALL rows_of_rank(ri_rs_kp%ri_rs%n_grid_points, i_group, n_groups, first_group_l, &
                        last_group_l)
      CALL group_comm%from_split(ri_rs_kp%ri_rs%para_env, i_group, &
                                 key=ri_rs_kp%ri_rs%para_env%mepos)

      ! Rows of the group in the order of their nearest atom
      ALLOCATE (fft%l_of_row(first_group_l:last_group_l))
      row = first_group_l - 1
      DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
         DO l = first_group_l, last_group_l
            IF (fft%nearest_atom(l) /= i_atom) CYCLE
            row = row + 1
            fft%l_of_row(row) = l
         END DO
      END DO
      fft%points_l(:, first_group_l:last_group_l) = fft%points_l(:, fft%l_of_row)
      fft%translation_of_row(:, first_group_l:last_group_l) = fft%translation_of_row(:, &
                                                                                     fft%l_of_row)
      fft%nearest_atom(first_group_l:last_group_l) = fft%nearest_atom(fft%l_of_row)
      fft%ao_norm_of_row(first_group_l:last_group_l) = fft%ao_norm_of_row(fft%l_of_row)

      ! Blocks of consecutive rows with the same nearest atom
      ALLOCATE (fft%first_l_of_block(last_group_l - first_group_l + 2))
      fft%n_blocks = 0
      DO row = first_group_l, last_group_l
         IF (fft%n_blocks > 0) THEN
            IF (row - fft%first_l_of_block(fft%n_blocks) < fft%rows_per_block .AND. &
                fft%nearest_atom(row) == fft%nearest_atom(row - 1)) CYCLE
         END IF
         fft%n_blocks = fft%n_blocks + 1
         fft%first_l_of_block(fft%n_blocks) = row
      END DO
      fft%first_l_of_block(fft%n_blocks + 1) = last_group_l + 1

      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T66,3I5)') &
            'd_lP uniform grid, points in the unit cell:', fft%points%counts
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T71,F10.1)') &
            'd_lP uniform grid, plane-wave cutoff [Ry]:', fft%grid_cutoff
         IF (fft%sum_over_ao_images) THEN
            WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A)') &
               'd_lP direct sum over the lattice images of the atomic orbitals'
         ELSE
            WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T66,3I5)') &
               'd_lP lattice translations of the Fourier transform:', fft%n_cells
         END IF
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T71,I10)') 'd_lP groups of rows l:', n_groups
         WRITE (ri_rs_kp%ri_rs%unit_nr, &
                '(T2,A,T71,F10.2)') 'd_lP estimated memory per rank [GB]:', required_GB
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF

   END SUBROUTINE split_ranks_into_groups_of_l

! **************************************************************************************************
!> \brief Memory of a rank in GB if the ranks are split into n_groups groups with 1/n_groups of the
!>        rows l each. The points r_g are split into batches and the rows into blocks for this.
!> \param ri_rs_kp RI-RS k-point data
!> \param derivatives see split_ranks_into_groups_of_l
!> \param n_groups ...
!> \param fft points_per_batch, n_batches and rows_per_block are set
!> \return ...
! **************************************************************************************************
   FUNCTION memory_of_groups_of_l_GB(ri_rs_kp, derivatives, n_groups, fft) RESULT(memory_GB)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      LOGICAL, INTENT(IN)                                :: derivatives
      INTEGER, INTENT(IN)                                :: n_groups
      TYPE(d_lP_fft_type), INTENT(INOUT)                 :: fft
      REAL(KIND=dp)                                      :: memory_GB

      INTEGER                                            :: counts(3), i_dir, max_points, n_rows
      REAL(KIND=dp)                                      :: min_batches, n_batches, n_copies, &
                                                            n_points

      n_copies = MERGE(2.0_dp, 1.0_dp, derivatives)
      n_rows = (ri_rs_kp%ri_rs%n_grid_points + n_groups - 1)/n_groups
      ! Compact batches of points r_g: the longest edge is divided first
      max_points = MERGE(max_points_direct_sum, max_points_fourier, fft%sum_over_ao_images)
      max_points = MIN(max_points, INT(max_values_of_V/(REAL(ri_rs_kp%n_RI, dp)*fft%n_stored)))
      IF (.NOT. fft%sum_over_ao_images) THEN
         max_points = MIN(max_points, INT(max_ao_values/(REAL(ri_rs_kp%n_ao, dp)*fft%n_translations)))
      END IF
      max_points = MAX(1, max_points)
      min_batches = MIN(REAL(batches_per_thread*fft%n_threads, dp)* &
                        (ri_rs_kp%ri_rs%para_env%num_pe/n_groups), &
                        PRODUCT(REAL(fft%points%counts, dp)))
      fft%batches_along(:) = 1
      DO
         counts(:) = (fft%points%counts - 1)/fft%batches_along + 1
         n_points = PRODUCT(REAL(counts, dp))
         n_batches = PRODUCT(REAL(fft%batches_along, dp))
         IF (n_points <= max_points .AND. n_batches >= min_batches) EXIT
         i_dir = MAXLOC(counts*NORM2(fft%points%step, DIM=1), DIM=1, MASK=counts > 1)
         fft%batches_along(i_dir) = fft%batches_along(i_dir) + 1
      END DO
      ! The estimate for a grid of very steep orbitals can exceed the range of the integers
      fft%n_batches = INT(MIN(n_batches, 0.5_dp*REAL(HUGE(fft%n_batches), dp)), int_8)
      fft%points_per_batch = PRODUCT(counts)
      fft%rows_per_block = MIN(n_rows, max_rows_per_block, &
                               MAX(1, lg_pairs_per_block/fft%points_per_batch))
      IF (fft%sum_over_ao_images) THEN
         fft%rows_per_block = MIN(n_rows, max_rows_per_block)
      ELSE
         fft%rows_per_block = MAX(1, MIN(fft%rows_per_block, INT(max_ao_values/ &
                                                                 (REAL(ri_rs_kp%n_ao, dp)*fft%n_translations))))
      END IF
      ! ϕ_μ(r_l - R), and ϕ_μ(r_g - R), f of the threads, or X(K), and Y(K), ϕ, F(K), f of the threads;
      ! d_lP(q) and its copy in the sum over the ranks, or dE/dd_lP(q) and its real part, V(q), ρ(q) of
      ! the threads
      IF (fft%sum_over_ao_images) THEN
         memory_GB = n_copies*real_bytes*n_rows*fft%ao_images_per_point + &
                     fft%n_threads*real_bytes*REAL(fft%points_per_batch, dp)* &
                     (n_copies*fft%ao_images_per_point + fft%rows_per_block*fft%images_per_atom)
      ELSE
         memory_GB = n_copies*complex_bytes*n_rows*REAL(ri_rs_kp%n_ao, dp)*fft%n_frequencies + &
                     fft%n_threads*REAL(fft%points_per_batch, dp)*complex_bytes* &
                     (2.0_dp*fft%rows_per_block + (n_copies + 1.0_dp)* &
                      ri_rs_kp%n_ao)*fft%n_frequencies
      END IF
      memory_GB = (memory_GB + &
                   (1.0_dp + n_copies)*real_bytes*n_rows*REAL(ri_rs_kp%n_RI, dp)*fft%n_stored + &
                   fft%n_threads*REAL(fft%points_per_batch, dp)*complex_bytes* &
                   n_copies*(fft%rows_per_block + 1.5_dp*ri_rs_kp%n_RI)*fft%n_stored)/bytes_per_GB

   END FUNCTION memory_of_groups_of_l_GB

! **************************************************************************************************
!> \brief Atomic orbitals at the points r_l of the group: X_lμ(K) = Σ_R exp(-iK·R) ϕ_μ(r_l - R), or
!>        ϕ_μ(r_l - R) if f_l is a direct sum over the images R.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft X or images_of_block is set
!> \param first_group_l first row l of the group
!> \param last_group_l last row l of the group
! **************************************************************************************************
   SUBROUTINE evaluate_ao_at_r_l(ri_rs_kp, fft, first_group_l, last_group_l)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(INOUT)                 :: fft
      INTEGER, INTENT(IN)                                :: first_group_l, last_group_l

      CHARACTER(LEN=*), PARAMETER :: routineN = 'evaluate_ao_at_r_l'

      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: X_atom
      INTEGER                                            :: block, first_ao, first_l, handle, i, &
                                                            i_atom, i_image, i_mu, last_l, n_ao, &
                                                            n_rows, slot
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: values_atom
      TYPE(ao_images_type)                               :: images

      CALL timeset(routineN, handle)

      IF (fft%sum_over_ao_images) THEN
         ALLOCATE (fft%images_of_block(fft%n_blocks))
      ELSE
         ALLOCATE (fft%X(first_group_l:last_group_l, ri_rs_kp%n_ao, fft%n_frequencies))
      END IF
      !$OMP PARALLEL DO DEFAULT(NONE) SHARED(ri_rs_kp, fft) SCHEDULE(DYNAMIC) &
      !$OMP PRIVATE(block, first_ao, first_l, i, i_atom, i_image, i_mu, images, last_l, n_ao, &
      !$OMP         n_rows, slot, values_atom, X_atom)
      DO block = 1, fft%n_blocks
         first_l = fft%first_l_of_block(block)
         last_l = fft%first_l_of_block(block + 1) - 1
         IF (fft%sum_over_ao_images) THEN
            CALL evaluate_ao_images(ri_rs_kp, fft%points_l(:, first_l:last_l), &
                                    fft%images_of_block(block), fft%ao_radius_at_r_l, &
                                    fft%ao_norm_of_row(first_l:last_l))
            CYCLE
         END IF
         CALL evaluate_ao_images(ri_rs_kp, fft%points_l(:, first_l:last_l), images, &
                                 fft%ao_radius_at_r_l)
         n_rows = last_l - first_l + 1
         DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
            first_ao = ri_rs_kp%i_ao_start_from_atom(i_atom)
            n_ao = ri_rs_kp%i_ao_end_from_atom(i_atom) - first_ao + 1
            NULLIFY (values_atom, X_atom)
            CALL fft_allocate(values_atom, [n_rows*n_ao, fft%n_translations])
            CALL fft_allocate(X_atom, [n_rows*n_ao, fft%n_frequencies])
            values_atom(:, :) = 0.0_dp
            DO i_image = images%first_image(i_atom), images%first_image(i_atom + 1) - 1
               slot = mesh_slot(images%cell(:, i_image), fft%n_cells)
               DO i_mu = 1, n_ao
                  i = (i_mu - 1)*n_rows
                  values_atom(i + 1:i + n_rows, slot) = &
                     values_atom(i + 1:i + n_rows, slot) + &
                     images%values(:, images%first_ao(i_image) + i_mu - 1)
               END DO
            END DO
            CALL fft_3d_r2c_local(fft%n_cells, n_rows*n_ao, .TRUE., .TRUE., values_atom, X_atom)
            DO i_mu = 1, n_ao
               i = (i_mu - 1)*n_rows
               fft%X(first_l:last_l, first_ao + i_mu - 1, :) = X_atom(i + 1:i + n_rows, :)
            END DO
            CALL fft_deallocate(values_atom)
            CALL fft_deallocate(X_atom)
         END DO
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE evaluate_ao_at_r_l

! **************************************************************************************************
!> \brief Y_μg(K) = Σ_S exp(-iK·S) ϕ_μ(r_g + S).
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param images ϕ_μ(r_g - R) of the images R = -S
!> \param n_points number of the points r_g
!> \param values_on_translations workspace, indexed (μ, g, S)
!> \param Y Y_μg(K), indexed (μ, g, K)
! **************************************************************************************************
   SUBROUTINE lattice_transform_of_ao_at_r_g(ri_rs_kp, fft, images, n_points, &
                                             values_on_translations, Y)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      TYPE(ao_images_type), INTENT(IN)                   :: images
      INTEGER, INTENT(IN)                                :: n_points
      REAL(KIND=dp), INTENT(OUT) :: &
         values_on_translations(ri_rs_kp%n_ao, n_points, fft%n_translations)
      COMPLEX(KIND=dp), INTENT(OUT) :: Y(ri_rs_kp%n_ao, n_points, fft%n_frequencies)

      INTEGER                                            :: first, first_ao, i_image, i_point, last, &
                                                            last_ao, slot

      values_on_translations(:, :, :) = 0.0_dp
      DO i_image = 1, images%n_images
         first_ao = ri_rs_kp%i_ao_start_from_atom(images%atom(i_image))
         last_ao = ri_rs_kp%i_ao_end_from_atom(images%atom(i_image))
         first = images%first_ao(i_image)
         last = images%first_ao(i_image + 1) - 1
         slot = mesh_slot(-images%cell(:, i_image), fft%n_cells)
         DO i_point = 1, n_points
            values_on_translations(first_ao:last_ao, i_point, slot) = &
               values_on_translations(first_ao:last_ao, i_point, slot) + &
               images%values(i_point, first:last)
         END DO
      END DO
      CALL fft_3d_r2c_local(fft%n_cells, ri_rs_kp%n_ao*n_points, .TRUE., .TRUE., &
                            values_on_translations, Y)

   END SUBROUTINE lattice_transform_of_ao_at_r_g

! **************************************************************************************************
!> \brief d_lP(q) = w Σ_g ρ_lg(q) V_gP(q) and Q_l = w Σ_g ρ_lg(0) of the points r_g of this rank.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param ri_potentials radial tables of V_P
!> \param first_group_l first row l of the group of ranks
!> \param group_comm ranks of the group, which share the points r_g
!> \param start_time start of the calculation of d_lP for the progress lines
!> \param d_lP d_lP(q) of one of each pair q, -q, indexed (l, P, q): the real part at slot_of_q and
!>        the imaginary part at slot_of_minus_q, which are equal for a real d_lP(q)
!> \param charge Q_l of the rows l of the group
! **************************************************************************************************
   SUBROUTINE integrate_d_lP_q(ri_rs_kp, fft, ri_potentials, first_group_l, last_group_l, &
                               group_comm, start_time, d_lP, charge)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      TYPE(radial_interpolation_type), INTENT(IN)        :: ri_potentials(:)
      INTEGER, INTENT(IN)                                :: first_group_l, last_group_l
      TYPE(mp_comm_type), INTENT(IN)                     :: group_comm
      REAL(KIND=dp), INTENT(IN)                          :: start_time
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: d_lP(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: charge(:)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'integrate_d_lP_q'

      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:), &
         POINTER                                         :: F_K, rho_q, V_q, Y
      INTEGER                                            :: block, handle, i_P, i_q, n_points, &
                                                            next_progress
      INTEGER(KIND=int_8)                                :: batch, i_done, n_done
      INTEGER(KIND=omp_lock_kind), ALLOCATABLE           :: locks(:, :)
      INTEGER, ALLOCATABLE                               :: signed_slots(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                         :: points(:, :), potential_radii(:), &
                                                            V_real_q(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:), POINTER   :: ao_values, f
      TYPE(ao_images_type)                               :: images

      CALL timeset(routineN, handle)

      CALL ri_potential_radii(ri_rs_kp, ri_potentials, fft%points%accuracy, potential_radii)
      ALLOCATE (d_lP(last_group_l - first_group_l + 1, ri_rs_kp%n_RI, fft%n_stored))
      ALLOCATE (locks(fft%n_q, fft%n_blocks))
      DO block = 1, fft%n_blocks
         DO i_q = 1, fft%n_q
            CALL omp_init_lock(locks(i_q, block))
         END DO
      END DO
      n_done = 0
      next_progress = 1

      !$OMP PARALLEL DEFAULT(NONE) SHARED(ri_rs_kp, fft, ri_potentials, first_group_l, &
      !$OMP        group_comm, potential_radii, d_lP, locks, n_done, next_progress, start_time) &
      !$OMP PRIVATE(ao_values, batch, block, f, F_K, i_done, i_P, images, n_points, points, rho_q, &
      !$OMP         signed_slots, V_q, V_real_q, Y) &
      !$OMP REDUCTION(+:charge)
      !$OMP DO SCHEDULE(STATIC)
      DO i_P = 1, ri_rs_kp%n_RI
         d_lP(:, i_P, :) = 0.0_dp
      END DO
      !$OMP END DO
      NULLIFY (ao_values, f, F_K, rho_q, V_q, Y)
      CALL fft_allocate(ao_values, [MAX(1, ri_rs_kp%n_ao*fft%points_per_batch*fft%n_translations)])
      CALL fft_allocate(Y, [MAX(1, ri_rs_kp%n_ao*fft%points_per_batch*fft%n_frequencies)])
      CALL fft_allocate(F_K, [MAX(1, fft%rows_per_block*fft%points_per_batch*fft%n_frequencies)])
      CALL fft_allocate(f, [MAX(1, fft%rows_per_block*fft%points_per_batch*fft%n_translations)])
      CALL fft_allocate(rho_q, [fft%rows_per_block*fft%points_per_batch*fft%n_stored])
      CALL fft_allocate(V_q, [fft%points_per_batch*ri_rs_kp%n_RI*fft%n_stored])
      !$OMP DO SCHEDULE(DYNAMIC)
      DO batch = group_comm%mepos + 1, fft%n_batches, group_comm%num_pe
         CALL points_of_batch(fft, batch, points)
         n_points = SIZE(points, 2)
         CALL evaluate_ao_images(ri_rs_kp, points, images, ri_rs_kp%ri_rs%radius_ao_per_atom)
         IF (.NOT. fft%sum_over_ao_images) THEN
            CALL mesh_slots_of_nearest_translations(ri_rs_kp, fft, points, signed_slots)
            ! Y_μg(K) = Σ_S exp(-iK·S) ϕ_μ(r_g + S)
            CALL lattice_transform_of_ao_at_r_g(ri_rs_kp, fft, images, n_points, ao_values, Y)
         END IF
         ! V_gP(q) = Σ_S exp(iq·S) V_P(r_g - S)
         CALL transform_ri_potentials_to_q(ri_rs_kp, fft, ri_potentials, potential_radii, points, &
                                           n_points, V_q, V_real_q)
         DO block = 1, fft%n_blocks
            CALL add_block_of_rows_to_d_lP_q(ri_rs_kp, fft, block, first_group_l, batch, n_points, &
                                             fft%first_l_of_block(block), &
                                             fft%first_l_of_block(block + 1) - 1, images, &
                                             signed_slots, Y, V_q, V_real_q, F_K, f, rho_q, &
                                             locks(:, block), d_lP, charge)
         END DO

         !$OMP ATOMIC CAPTURE
         n_done = n_done + 1
         i_done = n_done
         !$OMP END ATOMIC
         IF (omp_get_thread_num() == 0) THEN
            CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP integration batch done', &
                                      i_done, &
                                      (fft%n_batches - 1)/group_comm%num_pe + 1, &
                                      next_progress, &
                                      start_time)
         END IF
      END DO
      !$OMP END DO
      CALL fft_deallocate(ao_values)
      CALL fft_deallocate(Y)
      CALL fft_deallocate(F_K)
      CALL fft_deallocate(f)
      CALL fft_deallocate(rho_q)
      CALL fft_deallocate(V_q)
      !$OMP END PARALLEL
      DO block = 1, fft%n_blocks
         DO i_q = 1, fft%n_q
            CALL omp_destroy_lock(locks(i_q, block))
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE integrate_d_lP_q

! **************************************************************************************************
!> \brief Adds w Σ_g ρ_lg(q) V_gP(q) of a batch of points r_g to the rows l of a block.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param block number of the block
!> \param first_group_l first row l of d_lP and charge
!> \param batch number of the batch
!> \param n_points points r_g of the batch
!> \param first_l first row of the block
!> \param last_l last row of the block
!> \param images ϕ_μ(r_g - R)
!> \param signed_slots see mesh_slots_of_nearest_translations
!> \param Y Y_μg(K), indexed (μ, g, K)
!> \param V_q V_gP(q), indexed (g, P, slot of q)
!> \param V_real_q see transform_ri_potentials_to_q
!> \param F_K workspace
!> \param f workspace
!> \param rho_q workspace
!> \param locks lock of the rows of the block for every q point
!> \param d_lP d_lP(q), see integrate_d_lP_q
!> \param charge Q_l
! **************************************************************************************************
   SUBROUTINE add_block_of_rows_to_d_lP_q(ri_rs_kp, fft, block, first_group_l, batch, n_points, &
                                          first_l, last_l, images, signed_slots, Y, V_q, &
                                          V_real_q, F_K, f, rho_q, locks, d_lP, charge)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: block, first_group_l
      INTEGER(KIND=int_8), INTENT(IN)                    :: batch
      INTEGER, INTENT(IN)                                :: n_points, first_l, last_l
      TYPE(ao_images_type), INTENT(IN)                   :: images
      INTEGER, ALLOCATABLE, INTENT(IN)                   :: signed_slots(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN) :: Y(ri_rs_kp%n_ao, n_points, fft%n_frequencies), &
         V_q(n_points, ri_rs_kp%n_RI, fft%n_stored)
      REAL(KIND=dp), INTENT(IN) :: V_real_q(n_points, ri_rs_kp%n_RI, fft%n_real_q)
      COMPLEX(KIND=dp), INTENT(OUT) :: F_K(first_l:last_l, n_points, fft%n_frequencies)
      REAL(KIND=dp), INTENT(OUT) :: f(first_l:last_l, n_points, fft%n_translations)
      COMPLEX(KIND=dp), INTENT(OUT) :: rho_q(first_l:last_l, n_points, fft%n_stored)
      INTEGER(KIND=omp_lock_kind), INTENT(INOUT)         :: locks(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: d_lP(first_group_l:, :, :), &
                                                            charge(first_group_l:)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: d_lP_block(:, :)
      INTEGER                                            :: i_q, i_real_q, n_rows, shift, slot, &
                                                            slot_minus
      INTEGER, ALLOCATABLE                               :: pairs(:, :), translations(:, :)
      REAL(KIND=dp) :: rho_real_q(first_l:last_l, n_points)
      REAL(KIND=dp), ALLOCATABLE                         :: d_lP_block_real(:, :), &
                                                            f_of_images(:, :, :)

      n_rows = last_l - first_l + 1
      ALLOCATE (d_lP_block(first_l:last_l, ri_rs_kp%n_RI), &
                d_lP_block_real(first_l:last_l, ri_rs_kp%n_RI))
      ! ρ_lg(q) = Σ_S exp(iq·S) f_l(r_g + S)²
      IF (fft%sum_over_ao_images) THEN
         ! f_l(r_g + S) = Σ_μ Σ_R ϕ_μ(r_l - R) ϕ_μ(r_g + S - R)
         CALL f_l_from_ao_images(fft%images_of_block(block), images, fft%points%accuracy, pairs, &
                                 translations, f_of_images)
         CALL transform_f_l_squared_to_q(fft, signed_mesh_slots(fft, translations, n_points), &
                                         n_rows, n_points, f_of_images, rho_q)
         charge(first_l:last_l) = charge(first_l:last_l) + &
                                  fft%points%weight*SUM(SUM(f_of_images**2, DIM=3), DIM=2)
      ELSE
         ! f_l(r_g + S) = 1/N Σ_K exp(iK·S) Σ_μ X_lμ(K) Y_μg(K)
         CALL f_l_on_translations(fft, first_l, last_l, n_points, Y, F_K, f)
         CALL transform_f_l_squared_to_q(fft, signed_slots(:, :, fft%nearest_atom(first_l)), &
                                         n_rows, n_points, f, rho_q)
         charge(first_l:last_l) = charge(first_l:last_l) + &
                                  fft%points%weight*SUM(SUM(f**2, DIM=3), DIM=2)
      END IF
      ! d_lP(q) = w Σ_g ρ_lg(q) V_gP(q)
      DO shift = 1, fft%n_q
         i_q = 1 + INT(MODULO(shift + batch*stride_between_batches, INT(fft%n_q, int_8)))
         slot = fft%slot_of_q(i_q)
         slot_minus = fft%slot_of_minus_q(i_q)
         i_real_q = i_q - (fft%n_q - fft%n_real_q)
         IF (i_real_q > 0) THEN
            rho_real_q(:, :) = REAL(rho_q(:, :, slot), dp)
            CALL dgemm('N', 'N', n_rows, ri_rs_kp%n_RI, n_points, fft%points%weight, &
                       rho_real_q(first_l, 1), &
                       n_rows, V_real_q(1, 1, i_real_q), n_points, 0.0_dp, &
                       d_lP_block_real(first_l, 1), n_rows)
            CALL omp_set_lock(locks(i_q))
            d_lP(first_l:last_l, :, slot) = d_lP(first_l:last_l, :, slot) + d_lP_block_real
         ELSE
            CALL zgemm('N', 'N', n_rows, ri_rs_kp%n_RI, n_points, &
                       CMPLX(fft%points%weight, 0.0_dp, dp), rho_q(first_l, 1, slot), n_rows, &
                       V_q(1, 1, slot), n_points, z_zero, d_lP_block, n_rows)
            CALL omp_set_lock(locks(i_q))
            d_lP(first_l:last_l, :, slot) = d_lP(first_l:last_l, :, slot) + REAL(d_lP_block, dp)
            d_lP(first_l:last_l, :, slot_minus) = d_lP(first_l:last_l, :, slot_minus) + &
                                                  AIMAG(d_lP_block)
         END IF
         CALL omp_unset_lock(locks(i_q))
      END DO

   END SUBROUTINE add_block_of_rows_to_d_lP_q

! **************************************************************************************************
!> \brief Integration points r_g of a batch; the last batch of a grid line may hold fewer points.
!> \param fft integration points, translations and q points
!> \param batch number of the batch
!> \param points r_g, indexed (Cartesian direction, g)
! **************************************************************************************************
   SUBROUTINE points_of_batch(fft, batch, points)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER(KIND=int_8), INTENT(IN)                    :: batch
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: points(:, :)

      INTEGER                                            :: first(3), i_dir, i_point, i_x, i_y, i_z, &
                                                            last(3), position(3)
      INTEGER(KIND=int_8)                                :: i

      i = batch - 1
      DO i_dir = 1, 3
         position(i_dir) = INT(MOD(i, INT(fft%batches_along(i_dir), int_8)))
         i = i/fft%batches_along(i_dir)
      END DO
      first(:) = INT(INT(position, int_8)*fft%points%counts/fft%batches_along)
      last(:) = INT(INT(position + 1, int_8)*fft%points%counts/fft%batches_along) - 1
      ALLOCATE (points(3, PRODUCT(last - first + 1)))
      i_point = 0
      DO i_z = first(3), last(3)
         DO i_y = first(2), last(2)
            DO i_x = first(1), last(1)
               i_point = i_point + 1
               points(:, i_point) = MATMUL(fft%points%step, &
                                           fft%points%lower + REAL([i_x, i_y, i_z], dp))
            END DO
         END DO
      END DO

   END SUBROUTINE points_of_batch

! **************************************************************************************************
!> \brief f_l(r_g + S) = 1/N Σ_K exp(iK·S) Σ_μ X_lμ(K) Y_μg(K) of a block of rows l.
!> \param fft integration points, translations and q points
!> \param first_l first row of the block
!> \param last_l last row of the block
!> \param n_points number of the points r_g
!> \param Y Y_μg(K), indexed (μ, g, K)
!> \param F_K workspace of the products, indexed (l, g, K)
!> \param f f_l(r_g + S), indexed (l, g, S)
! **************************************************************************************************
   SUBROUTINE f_l_on_translations(fft, first_l, last_l, n_points, Y, F_K, f)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: first_l, last_l, n_points
      COMPLEX(KIND=dp), INTENT(IN) :: Y(SIZE(fft%X, 2), n_points, fft%n_frequencies)
      COMPLEX(KIND=dp), INTENT(OUT) :: F_K(first_l:last_l, n_points, fft%n_frequencies)
      REAL(KIND=dp), INTENT(OUT) :: f(first_l:last_l, n_points, fft%n_translations)

      INTEGER                                            :: i_K, n_rows

      n_rows = last_l - first_l + 1
      DO i_K = 1, fft%n_frequencies
         CALL zgemm('N', 'N', n_rows, n_points, SIZE(fft%X, 2), &
                    CMPLX(1.0_dp/fft%n_translations, 0.0_dp, dp), fft%X(first_l, 1, i_K), &
                    SIZE(fft%X, 1), &
                    Y(1, 1, i_K), SIZE(fft%X, 2), z_zero, F_K(first_l, 1, i_K), n_rows)
      END DO
      CALL fft_3d_c2r_local(fft%n_cells, n_rows*n_points, .TRUE., .TRUE., F_K, f)

   END SUBROUTINE f_l_on_translations

! **************************************************************************************************
!> \brief ρ_lg(q) = Σ_S exp(iq·S) f_l(r_g + S)² for rows l with the same nearest atom.
!> \param fft integration points, translations and q points
!> \param signed_slots positions of the translations on the mesh of q points, indexed (S, g)
!> \param n_rows number of rows l
!> \param n_points number of the points r_g
!> \param f f_l(r_g + S), indexed (l, g, S)
!> \param rho_q ρ_lg(q), indexed (l, g, slot of q)
! **************************************************************************************************
   SUBROUTINE transform_f_l_squared_to_q(fft, signed_slots, n_rows, n_points, f, rho_q)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: signed_slots(:, :), n_rows, n_points
      REAL(KIND=dp), INTENT(IN) :: f(n_rows, n_points, SIZE(signed_slots, 1))
      COMPLEX(KIND=dp), INTENT(OUT) :: rho_q(n_rows, n_points, fft%n_stored)

      INTEGER                                            :: i_point, i_S, slot

      rho_q(:, :, :) = z_zero
      DO i_S = 1, SIZE(signed_slots, 1)
         DO i_point = 1, n_points
            slot = ABS(signed_slots(i_S, i_point))
            rho_q(:, i_point, slot) = rho_q(:, i_point, slot) + &
                                      SIGN(1, signed_slots(i_S, i_point))*f(:, i_point, i_S)**2
         END DO
      END DO
      IF (fft%n_stored > fft%n_mesh_points) THEN
         ! q = 0 besides the mesh
         rho_q(:, :, fft%n_stored) = SUM(f**2, DIM=3)
      END IF
      CALL transform_mesh_to_q(fft, n_rows*n_points, rho_q)

   END SUBROUTINE transform_f_l_squared_to_q

! **************************************************************************************************
!> \brief Position s(S) slot(S) of the translations S on the mesh of N_q cells. S is replaced by the
!>        translation S + N n of the superlattice for which r_g + S + N n is closest to an atom,
!>        where f_l of the points r_l next to this atom is largest.
!>        exp(iq·(slot + N_q w)) = s exp(iq·slot), s = -1 for odd w along a half-shifted direction.
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param points r_g, indexed (Cartesian direction, g)
!> \param signed_slots s(S) slot(S), indexed (S, g, atom)
! **************************************************************************************************
   SUBROUTINE mesh_slots_of_nearest_translations(ri_rs_kp, fft, points, signed_slots)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      REAL(KIND=dp), INTENT(IN)                          :: points(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: signed_slots(:, :, :)

      INTEGER                                            :: i_atom, i_point, i_S, &
                                                            neighbours(3, n_neighbours), &
                                                            translation(3)
      REAL(KIND=dp)                                      :: center(3), displacement(3), &
                                                            inverse(3, 3), vectors(3, n_neighbours)
      TYPE(cell_type), POINTER                           :: cell

      cell => ri_rs_kp%ri_rs%cell
      CALL neighbours_of_origin(cell, fft%superlattice, neighbours, vectors, inverse)
      ALLOCATE (signed_slots(fft%n_translations, SIZE(points, 2), ri_rs_kp%ri_rs%n_atom))
      DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
         center(:) = pbc(ri_rs_kp%ri_rs%particle_set(i_atom)%r, cell)
         DO i_point = 1, SIZE(points, 2)
            DO i_S = 1, fft%n_translations
               displacement(:) = points(:, i_point) - center + &
                                 MATMUL(cell%hmat, REAL(fft%translations(:, i_S), dp))
               translation(:) = fft%translations(:, i_S) + &
                                shortest_translation(cell, fft%superlattice, neighbours, vectors, &
                                                     inverse, &
                                                     displacement)
               signed_slots(i_S, i_point, i_atom) = signed_mesh_slot(fft, translation)
            END DO
         END DO
      END DO

   END SUBROUTINE mesh_slots_of_nearest_translations

! **************************************************************************************************
!> \brief s(T) slot(T) of a cell T with exp(iq·T) = s(T) exp(iq·slot(T)) for all q of the mesh.
!> \param fft integration points, translations and q points
!> \param cell_index T
!> \return ...
! **************************************************************************************************
   PURE FUNCTION signed_mesh_slot(fft, cell_index) RESULT(signed_slot)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: cell_index(3)
      INTEGER                                            :: signed_slot

      INTEGER                                            :: wrap(3)

      wrap(:) = (cell_index - MODULO(cell_index, fft%mesh))/fft%mesh
      signed_slot = mesh_slot(cell_index, fft%mesh)
      IF (MODULO(DOT_PRODUCT(fft%half_shift, wrap), 2) == 1) signed_slot = -signed_slot

   END FUNCTION signed_mesh_slot

! **************************************************************************************************
!> \brief signed_mesh_slot of translations S for all points r_g of a batch.
!> \param fft integration points, translations and q points
!> \param translations S, indexed (3, S)
!> \param n_points number of the points r_g
!> \return s(S) slot(S), indexed (S, g)
! **************************************************************************************************
   PURE FUNCTION signed_mesh_slots(fft, translations, n_points) RESULT(signed_slots)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: translations(:, :), n_points
      INTEGER :: signed_slots(SIZE(translations, 2), n_points)

      INTEGER                                            :: i_S

      DO i_S = 1, SIZE(translations, 2)
         signed_slots(i_S, :) = signed_mesh_slot(fft, translations(:, i_S))
      END DO

   END FUNCTION signed_mesh_slots

! **************************************************************************************************
!> \brief Σ_T exp(iq·T) a(T), q_i = 2π (m_i + s_i/2)/N_i, in place of a(T) on the mesh of N_q cells.
!> \param fft integration points, translations and q points
!> \param n_values number of transforms
!> \param values a(T) on input, its transform at the slot of m on return, indexed (:, slot)
! **************************************************************************************************
   SUBROUTINE transform_mesh_to_q(fft, n_values, values)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: n_values
      COMPLEX(KIND=dp), INTENT(INOUT) :: values(n_values, fft%n_mesh_points)

      INTEGER                                            :: slot

      IF (ANY(fft%half_shift /= 0)) THEN
         DO slot = 1, fft%n_mesh_points
            values(:, slot) = values(:, slot)*half_shift_phase(fft, slot)
         END DO
      END IF
      CALL fft_3d_local_inplace(BWFFT, fft%mesh, n_values, .TRUE., values)

   END SUBROUTINE transform_mesh_to_q

! **************************************************************************************************
!> \brief exp(iπ Σ_i s_i T_i/N_i) of a cell T of the mesh.
!> \param fft integration points, translations and q points
!> \param slot position of T
!> \return ...
! **************************************************************************************************
   PURE FUNCTION half_shift_phase(fft, slot) RESULT(phase)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: slot
      COMPLEX(KIND=dp)                                   :: phase

      phase = EXP(gaussi*pi*SUM(REAL(fft%half_shift*cell_of_slot(slot, fft%mesh), dp)/fft%mesh))

   END FUNCTION half_shift_phase

! **************************************************************************************************
!> \brief V_gP(q) = Σ_S exp(iq·S) V_P(r_g - S).
!> \param ri_rs_kp RI-RS k-point data
!> \param fft integration points, translations and q points
!> \param ri_potentials radial tables of V_P
!> \param potential_radii distance beyond which the V_P of an atom are zero
!> \param points r_g, indexed (Cartesian direction, g)
!> \param n_points number of the points r_g
!> \param V_q V_gP(q), indexed (g, P, slot of q)
!> \param V_real_q the same for the fft%n_real_q points q = -q, in their order in fft%slot_of_q
! **************************************************************************************************
   SUBROUTINE transform_ri_potentials_to_q(ri_rs_kp, fft, ri_potentials, potential_radii, points, &
                                           n_points, V_q, V_real_q)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      TYPE(radial_interpolation_type), INTENT(IN)        :: ri_potentials(:)
      REAL(KIND=dp), INTENT(IN)                          :: potential_radii(:), points(:, :)
      INTEGER, INTENT(IN)                                :: n_points
      COMPLEX(KIND=dp), INTENT(OUT) :: V_q(n_points, ri_rs_kp%n_RI, fft%n_stored)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: V_real_q(:, :, :)

      INTEGER                                            :: first_P, i_atom, i_cell, i_point, &
                                                            last_P, n_cells, signed_slot, slot
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      REAL(KIND=dp)                                      :: center(3), image_center(3)
      REAL(KIND=dp), ALLOCATABLE                         :: potential(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      cell => ri_rs_kp%ri_rs%cell
      particle_set => ri_rs_kp%ri_rs%particle_set
      V_q(:, :, :) = z_zero
      DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
         first_P = ri_rs_kp%i_RI_start_from_atom(i_atom)
         last_P = ri_rs_kp%i_RI_end_from_atom(i_atom)
         ALLOCATE (potential(n_points, last_P - first_P + 1))
         center(:) = pbc(particle_set(i_atom)%r, cell)
         basis => ri_rs_kp%ri_rs%basis_set_RI(particle_set(i_atom)%atomic_kind%kind_number)% &
                  gto_basis_set
         CALL cells_of_ri_potentials(cell, center, potential_radii(i_atom), points, cells, n_cells)
         DO i_cell = 1, n_cells
            image_center(:) = center + MATMUL(cell%hmat, REAL(cells(:, i_cell), dp))
            CALL contract_selected_ri_potentials(potential, points, basis, image_center, &
                                                 ri_potentials(i_atom))
            ! The same cutoff for every point, independent of the batch
            DO i_point = 1, n_points
               IF (NORM2(points(:, i_point) - image_center) > potential_radii(i_atom)) &
                  potential(i_point, :) = 0.0_dp
            END DO
            signed_slot = signed_mesh_slot(fft, cells(:, i_cell))
            slot = ABS(signed_slot)
            V_q(:, first_P:last_P, slot) = V_q(:, first_P:last_P, slot) + &
                                           SIGN(1, signed_slot)*potential
            IF (fft%n_stored > fft%n_mesh_points) THEN
               V_q(:, first_P:last_P, fft%n_stored) = &
                  V_q(:, first_P:last_P, fft%n_stored) + potential
            END IF
         END DO
         DEALLOCATE (potential)
      END DO
      CALL transform_mesh_to_q(fft, n_points*ri_rs_kp%n_RI, V_q)
      ALLOCATE (V_real_q(n_points, ri_rs_kp%n_RI, fft%n_real_q))
      V_real_q(:, :, :) = REAL(V_q(:, :, fft%slot_of_q(fft%n_q - fft%n_real_q + 1:fft%n_q)), dp)

   END SUBROUTINE transform_ri_potentials_to_q

! **************************************************************************************************
!> \brief Cells S for which V_P(r_g - S) of an atom is not zero at a point r_g of a batch.
!> \param cell simulation cell
!> \param center position of the atom
!> \param potential_radius distance beyond which the V_P of the atom are zero
!> \param points r_g, indexed (Cartesian direction, g)
!> \param cells S in the first n_cells columns
!> \param n_cells number of the cells
! **************************************************************************************************
   SUBROUTINE cells_of_ri_potentials(cell, center, potential_radius, points, cells, n_cells)
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), INTENT(IN)                          :: center(3), potential_radius, points(:, :)
      INTEGER, ALLOCATABLE, INTENT(INOUT)                :: cells(:, :)
      INTEGER, INTENT(OUT)                               :: n_cells

      INTEGER                                            :: n_points
      REAL(KIND=dp)                                      :: batch_center(3), batch_radius

      n_points = SIZE(points, 2)
      batch_center(:) = 0.5_dp*(points(:, 1) + points(:, n_points))
      batch_radius = MAXVAL(NORM2(points - SPREAD(batch_center, 2, n_points), DIM=1))
      CALL cells_within_radius(cell, batch_center - center, batch_radius + potential_radius, &
                               cells, n_cells)

   END SUBROUTINE cells_of_ri_potentials

! **************************************************************************************************
!> \brief Σ_q exp(-iq·T) a(q), q_i = 2π (m_i + s_i/2)/N_i, in place of a(q) on the mesh of N_q
!>        points.
!> \param fft integration points, translations and q points
!> \param n_values number of transforms
!> \param values a(q) at the slot of m on input, its transform at the slot of T on return
! **************************************************************************************************
   SUBROUTINE transform_q_to_mesh(fft, n_values, values)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: n_values
      COMPLEX(KIND=dp), INTENT(INOUT) :: values(n_values, fft%n_mesh_points)

      INTEGER                                            :: slot

      CALL fft_3d_local_inplace(FWFFT, fft%mesh, n_values, .TRUE., values)
      IF (ANY(fft%half_shift /= 0)) THEN
         DO slot = 1, fft%n_mesh_points
            values(:, slot) = values(:, slot)*CONJG(half_shift_phase(fft, slot))
         END DO
      END IF

   END SUBROUTINE transform_q_to_mesh

! **************************************************************************************************
!> \brief d_lP(T) = 1/N_q Σ_q exp(-iq·T) exp(iq·W_l) d_lP(q), a real matrix, in place. The factor
!>        exp(iq·W_l) changes from r_l to the point r_l + W_l of ri_rs%grid_points. The rows are in
!>        the order of fft%l_of_row on input and in the order of ri_rs%grid_points on return.
!> \param fft integration points, translations and q points
!> \param first_group_l first row l of d_lP
!> \param d_lP on input the real part of d_lP(q) at slot_of_q and the imaginary part at
!>        slot_of_minus_q, on return d_lP(T), indexed (l, P, slot)
! **************************************************************************************************
   SUBROUTINE d_lP_q_to_T(fft, first_group_l, d_lP)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: first_group_l
      REAL(KIND=dp), INTENT(INOUT)                       :: d_lP(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'd_lP_q_to_T'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: values
      INTEGER                                            :: handle, i_P, i_q, slot, slot_minus

      CALL timeset(routineN, handle)

      ALLOCATE (phases(SIZE(d_lP, 1), fft%n_q))
      DO i_q = 1, fft%n_q
         phases(:, i_q) = phases_of_translations_of_l(fft, fft%slot_of_q(i_q), first_group_l, &
                                                      SIZE(d_lP, 1))
      END DO

      !$OMP PARALLEL DEFAULT(NONE) SHARED(fft, d_lP, first_group_l, phases) PRIVATE(i_P, i_q, &
      !$OMP    slot, slot_minus, values)
      NULLIFY (values)
      CALL fft_allocate(values, [SIZE(d_lP, 1), fft%n_mesh_points])
      !$OMP DO SCHEDULE(STATIC)
      DO i_P = 1, SIZE(d_lP, 2)
         DO i_q = 1, fft%n_q
            slot = fft%slot_of_q(i_q)
            slot_minus = fft%slot_of_minus_q(i_q)
            IF (slot > fft%n_mesh_points) CYCLE
            IF (slot == slot_minus) THEN
               values(:, slot) = d_lP(:, i_P, slot)*phases(:, i_q)
            ELSE
               values(:, slot) = CMPLX(d_lP(:, i_P, slot), d_lP(:, i_P, slot_minus), dp)* &
                                 phases(:, i_q)
               values(:, slot_minus) = CONJG(values(:, slot))
            END IF
         END DO
         IF (fft%n_stored > fft%n_mesh_points) THEN
            ! q = 0 besides the mesh
            d_lP(fft%l_of_row - first_group_l + 1, i_P, fft%n_stored) = d_lP(:, i_P, fft%n_stored)
         END IF
         CALL transform_q_to_mesh(fft, SIZE(d_lP, 1), values)
         DO slot = 1, fft%n_mesh_points
            d_lP(fft%l_of_row - first_group_l + 1, i_P, slot) = &
               REAL(values(:, slot), dp)/fft%n_mesh_points
         END DO
      END DO
      !$OMP END DO
      CALL fft_deallocate(values)
      !$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE d_lP_q_to_T

! **************************************************************************************************
!> \brief exp(iq·W_l) of the translations W_l from r_l to the points of ri_rs%grid_points.
!> \param fft integration points, translations and q points
!> \param slot position of q; the last one is q = 0 if q = 0 is not a point of the mesh
!> \param first_l first row l
!> \param n_rows number of rows l
!> \return ...
! **************************************************************************************************
   PURE FUNCTION phases_of_translations_of_l(fft, slot, first_l, n_rows) RESULT(phases)
      TYPE(d_lP_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: slot, first_l, n_rows
      COMPLEX(KIND=dp)                                   :: phases(n_rows)

      REAL(KIND=dp)                                      :: q(3)

      q(:) = 0.0_dp
      IF (slot <= fft%n_mesh_points) q(:) = (cell_of_slot(slot, fft%mesh) + &
                                             0.5_dp*fft%half_shift)/fft%mesh
      phases(:) = EXP(gaussi*twopi*MATMUL(q, REAL(fft%translation_of_row(:, first_l:first_l + &
                                                                         n_rows - 1), dp)))

   END FUNCTION phases_of_translations_of_l

! **************************************************************************************************
!> \brief Estimated wall time of d_lP on the uniform grid and, for RPA forces and stress, of its
!>        derivative, and the smallest possible memory per rank. The matrix products of every point
!>        r_g and the Fourier transforms of f_l(r_g + S) and ρ_lg(q) take most of the time.
!> \param ri_rs_kp RI-RS k-point data
!> \param grid_points RI-RS points r_l, indexed (Cartesian direction, l)
!> \param cells_R_d_lP cells T of d_lP(T), indexed (3, T)
!> \param map translation storage of d_lP(T) on the mesh of the q points
!> \param time wall time in seconds on all ranks and threads
!> \param memory_GB ...
! **************************************************************************************************
   SUBROUTINE estimate_time_and_memory_of_d_lP_fft(ri_rs_kp, grid_points, cells_R_d_lP, map, time, &
                                                   memory_GB)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: cells_R_d_lP(:, :)
      TYPE(ri_rs_translation_map_type), INTENT(IN)       :: map
      REAL(KIND=dp), INTENT(OUT)                         :: time, memory_GB

      TYPE(d_lP_fft_type)                                :: fft

      CALL prepare_d_lP_fft_on_mesh_of_map(ri_rs_kp, grid_points, cells_R_d_lP, map, fft)
      memory_GB = memory_of_groups_of_l_GB(ri_rs_kp, ri_rs_kp%keep_derivative_intermediates, &
                                           ri_rs_kp%ri_rs%para_env%num_pe, fft)
      ! A real product takes a quarter of the time of a complex product
      time = PRODUCT(REAL(fft%points%counts, dp))*ri_rs_kp%ri_rs%n_grid_points* &
             (fft%time_of_f_l + &
              time_per_matrix_product*ri_rs_kp%n_RI*(fft%n_q - 0.75_dp*fft%n_real_q) + &
              time_per_fft_value*2.0_dp*fft%n_stored*LOG(REAL(fft%n_stored, dp))/LOG(2.0_dp))/ &
             REAL(ri_rs_kp%ri_rs%para_env%num_pe*fft%n_threads, dp)
      IF (ri_rs_kp%keep_derivative_intermediates) time = (1.0_dp + relative_time_of_derivative)*time
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
            'd_lP estimated time on the uniform grid', time, ' s'
      END IF

   END SUBROUTINE estimate_time_and_memory_of_d_lP_fft

END MODULE ri_rs_kp_compute_d_lP_fft
