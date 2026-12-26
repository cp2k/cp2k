!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Analytic d_lP computation for periodic RI-RS with k-points.
!>
!> d_lP^T = Σ_(μR,νS) ϕ_μR(r_l) ϕ_νS(r_l) (μR νS|P T) with the erfc RI metric.
!> Translation invariance (μR νS|PT) = (μ0 ν(S-R)|P(T-R)) lets every unique integral block
!> (μ0 νS'|P T') be computed once and contracted for all image cells R and all points r_l.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_compute_d_lP_analytic
   USE ai_moments,                      ONLY: contract_expikr,&
                                              expikr
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              real_to_scaled
   USE cryssym,                         ONLY: crys_sym_gen,&
                                              csym_type,&
                                              kpoint_gen,&
                                              release_csym_type
   USE input_constants,                 ONLY: ri_rs_d_lP_auto
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: gaussi,&
                                              pi,&
                                              rootpi,&
                                              twopi,&
                                              z_zero
   USE message_passing,                 ONLY: mp_comm_split_type_shared,&
                                              mp_comm_type,&
                                              mp_mem_avail_per_rank_GB
   USE omp_lib,                         ONLY: omp_destroy_lock,&
                                              omp_get_max_threads,&
                                              omp_get_thread_num,&
                                              omp_init_lock,&
                                              omp_lock_kind,&
                                              omp_set_lock,&
                                              omp_unset_lock
   USE orbital_pointers,                ONLY: indco,&
                                              ncoset,&
                                              nso
   USE orbital_transformation_matrices, ONLY: calculate_rotmat,&
                                              orbrotmat_type,&
                                              release_rotmat
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: compute_d_lP_cutoffs,&
                                              d_lP_integration_accuracy,&
                                              d_lP_quadrature_plan_type,&
                                              estimated_d_lP_quadrature_time,&
                                              plan_d_lP_quadrature,&
                                              prepare_ao_images,&
                                              write_ri_rs_progress
   USE ri_rs_kp_d_lP_analytic_types,    ONLY: contraction_batch_type,&
                                              max_batch_rows,&
                                              pair_lookup_type,&
                                              ri_projection_type,&
                                              rotation_type
   USE ri_rs_kp_types,                  ONLY: analytic_pair_type,&
                                              ao_image_type,&
                                              ri_rs_kp_type,&
                                              ri_rs_translation_map_type,&
                                              space_group_type
   USE ri_rs_memory_budget,             ONLY: budget_after_reserve,&
                                              bytes_per_GB,&
                                              complex_bytes,&
                                              real_bytes
   USE ri_rs_three_centre_integrals,    ONLY: three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_integrals_of_atom_triple,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release
   USE ri_rs_types,                     ONLY: rows_of_rank,&
                                              three_centre_context_type,&
                                              three_centre_workspace_type
   USE spglib_f08,                      ONLY: spg_get_major_version
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   INTEGER, PARAMETER :: min_chunk_rows = 32
   INTEGER, PARAMETER :: mask_bits = INT(BIT_SIZE(0_int_8))

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_compute_d_lP_analytic'

   ! A product ϕ_μ ϕ_ν (μ0 νS'|P T') is skipped below this fraction of the d_lP accuracy. The fit
   ! Z_lP = Σ_l' [D⁻¹]_ll' d_l'P amplifies the skipped products, in energies (MgO with 1e-3:
   ! SCF of HFX diverges) as in forces and stress.
   REAL(dp), PARAMETER :: screening_fraction = 1.0E-8_dp
   ! ∂d_lP/∂R_A takes the blocks (μ0 νS'|P T') above this fraction of the screening threshold.
   REAL(dp), PARAMETER :: derivative_block_fraction = 1.0E-2_dp
   ! Target maximum size of a message in the redistribution of grid rows.
   REAL(dp), PARAMETER :: message_chunk_GB = 0.25_dp
   ! Primitive bounds |x^n exp(-a x²)| <= C exp(-envelope_fraction a x²).
   REAL(dp), PARAMETER :: envelope_fraction = 0.75_dp
   ! Tolerance of the space-group search in fractional coordinates.
   REAL(dp), PARAMETER :: eps_symmetry = 1.0E-6_dp
   ! Discard the same small rotation elements in the forward fit and its adjoint.
   REAL(dp), PARAMETER :: eps_rotation = 1.0E-14_dp
   ! Cost of the integrals (μ ν|p) of one pair of AO primitives for one reference RI function p, in units of the
   ! cost of contracting one integral at one grid row (used by flops_of_integral_block).
   REAL(dp), PARAMETER :: integral_cost_per_primitive_pair = 10.0_dp
   ! Estimated time of the d_lP blocks of a reference RI set with n functions and radius r (bohr)
   ! relative to one function: n + set_cost_offset + (r/set_cost_radius)², fitted to the measured
   ! time per set of Si8, GaAs8 and MgO8 with aug-DZVP-MOLOPT-GTH (used by
   ! reference_ri_sets_of_rank_in_group).
   REAL(dp), PARAMETER :: set_cost_offset = 19.0_dp, set_cost_radius = 2.26_dp
   ! Below this distance*ρ, envelope_bound uses the distance -> 0 limit of the erf difference.
   REAL(dp), PARAMETER :: eps_rho_distance = 1.0E-6_dp
   REAL(dp), PARAMETER :: integer_bytes = 4.0_dp

   PUBLIC :: compute_d_lP_R_analytic, plane_wave_integrals_of_squared_grid_functions

   PUBLIC :: inverse_operations, &
             cell_bounds, &
             flops_of_integral_block, &
             contracted_ri_coefficients, &
             crystal_space_group, &
             d_lP_chunk_rows, &
             decode_integral_block, &
             distinct_integral_blocks_of_orbit, &
             eps_rotation, &
             function_ranges_of_l_blocks, &
             message_chunk_GB, &
             nsgf_ri, &
             order_ao_products_by_rows_needing_them, &
             rank_group_size_for_ri_columns, &
             reference_ri_sets_of_block, &
             reference_ri_sets_of_rank_in_group, &
             rotate_solid_harmonic_index, &
             screening_fraction, &
             unique_integral_blocks_of_rank, &
             unique_integral_blocks_of_rank_group

CONTAINS

! **************************************************************************************************
!> \brief Analytic d_lP(T), folded onto the Born-von Karman cells of the q mesh.
!> d_lP^T enters only through Σ_T exp(iq·T) d_lP^T at the q of the mesh and at q = 0, so it is never stored for all
!> cells T: the blocks are added to the accumulator in the signed mesh slots of the translation map
!> (map_cells_under_lattice_translations), d_lP^slot = Σ_(T in slot) s(T) d_lP^T, and, if the map keeps it
!> separate, to Σ_T d_lP^T.
!> Translation, exchange of μ and ν and the space group of the crystal map every integral block
!> (μ0 νS'|c T') onto a symmetry-unique block. The integrals of a symmetry-unique block are computed once per
!> rank needing the block; for every block of its orbit the RI index is rotated and multiplied by U_pP of the
!> RI atom, the AO values ϕ_μ(r_l), ϕ_ν(r_l) are rotated instead of the AO indices, and the block is contracted
!> at once; integrals are neither kept nor sent. The accumulator d_lP(P, slot, l) in the
!> contracted RI basis P is held in full by a rank group, the smallest group of ranks whose share fits into
!> memory (one rank if the full accumulator fits). The flops of every symmetry-unique block are estimated
!> (flops_of_integral_block); the blocks are dealt to the rank groups with the same flops per rank group
!> (unique_integral_blocks_of_rank_group). Within a rank group, every rank holds all RI columns of a range of grid rows l
!> with an equal share of the estimated cost (rank_group_size_and_grid_rows_per_rank): every rank of the group
!> screens the blocks for its own grid rows before computing integrals and contracting them. Pair data
!> ϕ_μ(r_l) ϕ_ν(r_l) of all pairs are on every rank.
!> Finally the rank groups are summed and the rows gathered onto the ranks of the l rows of d_lP.
!> \param ri_rs_kp ...
!> \param grid_points ...
!> \param cells_R_d_lP Integer cell vectors T of d_lP^T, indexed (3,T).
!> \param d_lP_R d_lP indexed by local point l, RI function P and stored translation slot of map.
!> \param map Translation storage: signed slot s(T) slot(T) of every cell T and the separate Γ-point sum.
!> \param budget_GB Per-rank budget after the RI-RS reserve, negative if unknown.
!> \param computed False if AUTO selects quadrature.
!> \param quadrature Quadrature layout if AUTO selects the numerical method.
! **************************************************************************************************
   SUBROUTINE compute_d_lP_R_analytic(ri_rs_kp, grid_points, cells_R_d_lP, d_lP_R, map, &
                                      budget_GB, computed, quadrature)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: cells_R_d_lP(:, :)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: d_lP_R(:, :, :)
      TYPE(ri_rs_translation_map_type), INTENT(IN)       :: map
      REAL(dp), INTENT(IN)                               :: budget_GB
      LOGICAL, INTENT(OUT)                               :: computed
      TYPE(d_lP_quadrature_plan_type), INTENT(OUT)       :: quadrature

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_d_lP_R_analytic'
      REAL(dp), PARAMETER :: time_per_product_ri = 2.7E-12_dp, &
         time_per_product_ri_derivative = 3.9E-11_dp, time_per_row_ri = 3.3E-10_dp, &
         time_per_row_ri_derivative = 1.2E-10_dp

      INTEGER :: accumulator_rows(2), block(9), cell_shift(3), handle, i_block, i_pair, i_slot, &
         i_thread, i_unique, iatom, iimage, il, it, max_ao, max_shells, mepos, my_rank_group, &
         n_done, n_folded, n_kept, n_l, n_mask_words, n_pairs, n_pairs_with_segments, &
         n_projections, n_ranks_per_group, n_RI, n_shells, n_slots, n_T, n_unique_of_rank, &
         n_unique_of_rank_group, next_progress, num_pe, op, rank_in_group
      INTEGER(int_8)                                     :: n_blocks, n_blocks_contracted, &
                                                            n_integral_evaluations, n_rows_kept, &
                                                            n_unique
      INTEGER(int_8), ALLOCATABLE                        :: codes(:), codes_of_rank_group(:)
      INTEGER(KIND=omp_lock_kind), ALLOCATABLE           :: locks(:)
      INTEGER, ALLOCATABLE :: ao_first(:), cell_of_T(:, :, :), image_of(:, :, :, :), inverse(:), &
         kept_block(:, :), kept_pair(:), largest_first(:), pair_atoms_and_cell(:, :), ri_first(:), &
         row_bounds(:), row_of(:, :)
      LOGICAL                                            :: auto_select, rpa_derivative
      LOGICAL, ALLOCATABLE                               :: block_of_derivative(:)
      REAL(dp) :: accuracy, buffer_GB, image_GB, pair_GB, peak_GB, products_ri, rotation_GB, &
         rows_ri, setup_GB, start_time, t_loop, threshold, time_analytic, time_quadrature, &
         workspace_bytes(2)
      REAL(dp), ALLOCATABLE :: accumulator(:, :), ao_envelope(:, :), ao_max(:, :), ao_norm(:, :), &
         atom_position(:, :), cutoffs(:), estimated_cost_of_row(:), flops(:), &
         max_ao_product_of_kept_block(:), max_column_sum_abs_U(:), norm_bytes(:), &
         position_in_rank_group(:), ri_bound(:), ri_centers(:, :, :), ri_envelope(:, :), &
         U_atom(:, :, :)
      TYPE(analytic_pair_type), ALLOCATABLE              :: pairs(:)
      TYPE(ao_image_type), ALLOCATABLE                   :: images(:)
      TYPE(contraction_batch_type), ALLOCATABLE          :: batch(:)
      TYPE(mp_comm_type)                                 :: rank_group_comm, &
                                                            same_rank_in_all_groups_comm
      TYPE(pair_lookup_type)                             :: pair_code
      TYPE(ri_projection_type), ALLOCATABLE              :: projection(:, :)
      TYPE(rotation_type), ALLOCATABLE                   :: rotation(:)
      TYPE(space_group_type)                             :: group
      TYPE(three_centre_context_type)                    :: ctx
      TYPE(three_centre_workspace_type), ALLOCATABLE     :: ws(:)

      ! time_per_*: core times of the analytic d_lP per grid row times RI function and per AO
      ! product times grid row times RI function, and the same for ∂d_lP/∂R_A, fitted to the
      ! measured times of 74 (d_lP) and 59 (∂d_lP/∂R_A) HSE06 runs of 2-atom cells with DZVP to
      ! aug-TZVP-MOLOPT-GTH basis sets; estimated_d_lP_quadrature_time is fitted to the same runs

      auto_select = ri_rs_kp%ri_rs%d_lP_computation == ri_rs_d_lP_auto
      IF (auto_select) time_quadrature = estimated_d_lP_quadrature_time(ri_rs_kp, grid_points, cells_R_d_lP)
      CALL timeset(routineN, handle)

      start_time = m_walltime()
      n_l = ri_rs_kp%ri_rs%n_grid_points
      n_RI = ri_rs_kp%n_RI
      n_T = SIZE(cells_R_d_lP, 2)
      n_slots = MAXVAL(ABS(map%slot))
      n_folded = map%n_stored
      num_pe = ri_rs_kp%ri_rs%para_env%num_pe
      mepos = ri_rs_kp%ri_rs%para_env%mepos

      accuracy = d_lP_integration_accuracy(ri_rs_kp)
      rpa_derivative = ri_rs_kp%keep_derivative_intermediates
      threshold = screening_fraction*accuracy
      CALL prepare_ao_images(ri_rs_kp, grid_points, images)
      ! Each local row has a full AO norm per image. Count shell norms only on
      ! rows stored by the image, which can be packed in primary_l order.
      ALLOCATE (norm_bytes(n_l), SOURCE=real_bytes*SIZE(images))
      max_shells = 0
      image_GB = 0.0_dp
      DO iimage = 1, SIZE(images)
         IF (.NOT. ALLOCATED(images(iimage)%primary)) CYCLE
         image_GB = image_GB + real_bytes*REAL(SIZE(images(iimage)%primary, KIND=int_8), dp)/bytes_per_GB
         ASSOCIATE (basis => images(iimage)%basis)
            n_shells = SUM(basis%nshell(1:basis%nset))
            max_shells = MAX(max_shells, n_shells)
         END ASSOCIATE
         IF (ALLOCATED(images(iimage)%primary_l)) THEN
            ASSOCIATE (rows => images(iimage)%primary_l)
               norm_bytes(rows) = norm_bytes(rows) + real_bytes*n_shells
            END ASSOCIATE
         ELSE
            norm_bytes(:) = norm_bytes + real_bytes*n_shells
         END IF
      END DO
      IF (auto_select) CALL plan_d_lP_quadrature(ri_rs_kp, map, budget_GB, quadrature, image_GB)
      CALL compute_d_lP_cutoffs(ri_rs_kp, cutoffs)
      CALL index_images_and_cells(ri_rs_kp, images, cells_R_d_lP, image_of, row_of, cell_of_T)
      cell_shift = MINVAL(cells_R_d_lP, DIM=2) - 1
      CALL contracted_ri_coefficients(ri_rs_kp, U_atom)
      CALL integral_bounds(ri_rs_kp, U_atom, ao_max, ri_bound, max_column_sum_abs_U)
      CALL primitive_envelopes(ri_rs_kp, U_atom, ao_envelope, ao_first, ri_envelope, ri_first)
      CALL crystal_space_group(ri_rs_kp, cells_R_d_lP, group)
      ALLOCATE (atom_position(3, ri_rs_kp%ri_rs%n_atom), ri_centers(3, ri_rs_kp%ri_rs%n_atom, n_T))
      DO iatom = 1, ri_rs_kp%ri_rs%n_atom
         atom_position(:, iatom) = pbc(ri_rs_kp%ri_rs%particle_set(iatom)%r, ri_rs_kp%ri_rs%cell)
      END DO
      DO it = 1, n_T
         DO iatom = 1, ri_rs_kp%ri_rs%n_atom
            ri_centers(:, iatom, it) = atom_position(:, iatom) + &
                                       MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(cells_R_d_lP(:, it), dp))
         END DO
      END DO

      ! Pair data of all pairs (μ0 νS') on every rank; this rank keeps its share of the candidate
      ! blocks (c, T') to find the symmetry-unique blocks.
      CALL list_unique_ao_pairs(ri_rs_kp, images, image_of, pair_atoms_and_cell)
      n_pairs = SIZE(pair_atoms_and_cell, 2)
      ALLOCATE (pairs(n_pairs))
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(ri_rs_kp, grid_points, images, image_of, row_of, cells_R_d_lP, ri_centers, cutoffs, ao_max, &
      !$OMP ri_bound, ao_envelope, ao_first, ri_envelope, ri_first, atom_position, pair_atoms_and_cell, n_pairs, &
      !$OMP mepos, num_pe, threshold, &
      !$OMP pairs) &
      !$OMP PRIVATE(i_pair)
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_pair = 1, n_pairs
         CALL prepare_ao_pair(ri_rs_kp, grid_points, images, image_of, row_of, cells_R_d_lP, ri_centers, &
                              cutoffs, ao_max, ri_bound, ao_envelope, ao_first, ri_envelope, ri_first, atom_position, &
                              pair_atoms_and_cell(:, i_pair), mepos, num_pe, threshold, pairs(i_pair))
      END DO
      !$OMP END DO
      !$OMP END PARALLEL
      ! Keep the pair data in place and look up the sorted codes by binary search.
      ALLOCATE (pair_code%code(n_pairs), pair_code%index(n_pairs))
      pair_code%code(:) = -1_int_8
      n_pairs_with_segments = 0
      pair_GB = 0.0_dp
      DO i_pair = 1, n_pairs
         IF (pairs(i_pair)%n_seg == 0) CYCLE
         n_pairs_with_segments = n_pairs_with_segments + 1
         pair_code%code(i_pair) = block_code(group, [pair_atoms_and_cell(:, i_pair), 1, 0, 0, 0])
         pair_GB = pair_GB + integer_bytes*REAL(6*pairs(i_pair)%n_seg, dp)/bytes_per_GB + &
                   real_bytes*REAL(SIZE(pairs(i_pair)%amax_a) + SIZE(pairs(i_pair)%amax_b) + &
                                   SIZE(pairs(i_pair)%pair_envelope) + 6*pairs(i_pair)%n_seg, dp)/bytes_per_GB
      END DO

      IF (n_pairs > 0) CALL sort(pair_code%code, n_pairs, pair_code%index)

      ! Symmetry-unique blocks with their estimated flops per reference RI function; the blocks are dealt to
      ! the rank groups with the same flops per rank group.
      CALL unique_integral_blocks_of_rank(ri_rs_kp, group, pairs, codes)
      n_unique_of_rank = SIZE(codes)
      rows_ri = 0.0_dp
      products_ri = 0.0_dp
      ALLOCATE (flops(n_unique_of_rank), block_of_derivative(n_unique_of_rank))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
      !$OMP SHARED(ri_rs_kp, group, codes, flops, pairs, pair_code, n_unique_of_rank, cell_of_T, cell_shift, &
      !$OMP ri_centers, cutoffs, ri_bound, ri_envelope, ri_first, atom_position, threshold, &
      !$OMP rpa_derivative, block_of_derivative) &
      !$OMP PRIVATE(i_unique, block, n_kept, kept_block, kept_pair, max_ao_product_of_kept_block, &
      !$OMP n_rows_kept) &
      !$OMP REDUCTION(+:rows_ri, products_ri)
      DO i_unique = 1, n_unique_of_rank
         ! Blocks of the derivative of d_lP: unique blocks with a kept block at the lower threshold
         block_of_derivative(i_unique) = .FALSE.
         IF (rpa_derivative) THEN
            CALL kept_blocks_of_orbit(ri_rs_kp, group, codes(i_unique), pairs, pair_code, cell_of_T, &
                                      cell_shift, ri_centers, cutoffs, ri_bound, ri_envelope, &
                                      ri_first, atom_position, &
                                      derivative_block_fraction*threshold, n_kept, kept_block, &
                                      kept_pair, max_ao_product_of_kept_block, n_rows_kept)
            block_of_derivative(i_unique) = n_kept > 0
         END IF
         CALL kept_blocks_of_orbit(ri_rs_kp, group, codes(i_unique), pairs, pair_code, cell_of_T, cell_shift, &
                                   ri_centers, cutoffs, ri_bound, ri_envelope, ri_first, atom_position, threshold, &
                                   n_kept, kept_block, kept_pair, max_ao_product_of_kept_block, n_rows_kept)
         block = decode_integral_block(group, codes(i_unique))
         flops(i_unique) = 0.0_dp
         IF (n_kept > 0) THEN
            flops(i_unique) = flops_of_integral_block(ri_rs_kp, block(1), block(2), n_rows_kept)
            rows_ri = rows_ri + REAL(n_rows_kept, dp)*REAL(nsgf_ri(ri_rs_kp, block(6)), dp)
            products_ri = products_ri + &
                          REAL(nsgf_atom(ri_rs_kp, block(1))*nsgf_atom(ri_rs_kp, block(2)), dp)* &
                          REAL(n_rows_kept, dp)*REAL(nsgf_ri(ri_rs_kp, block(6)), dp)
         END IF
      END DO
      !$OMP END PARALLEL DO
      ! Estimated cost of a grid row: the square of the number of AO images with values at the row (their pairs)
      ALLOCATE (estimated_cost_of_row(n_l))
      DO il = 1, n_l
         estimated_cost_of_row(il) = REAL(MAX(1, COUNT(row_of(il, :) /= 0)), dp)**2
      END DO
      ! Each thread holds the unique, contracted and selected integrals. Bound the AUTO_RI
      ! cache by the maximum number of point-group operations, even for supercells.
      n_projections = 0
      IF (ri_rs_kp%auto_ri%enabled .AND. ANY(.NOT. group%is_pure_translation)) n_projections = MIN(48, group%n_op)
      max_ao = MAXVAL(ri_rs_kp%i_ao_end_from_atom - ri_rs_kp%i_ao_start_from_atom + 1)
      workspace_bytes(1) = real_bytes*(SIZE(U_atom, 1) + 2.0_dp*SIZE(U_atom, 2))*REAL(max_ao, dp)**2
      ! Fixed batch storage per thread. Charge the two norm panels and row indices
      ! to the actual row range of each candidate rank group.
      n_mask_words = (max_shells**2 + mask_bits - 1)/mask_bits
      workspace_bytes(1) = workspace_bytes(1) + &
                           real_bytes*max_batch_rows*(REAL(max_ao, dp)**2 + 3*max_ao + SIZE(U_atom, 2)) + &
                           integer_bytes*(3*max_ao**2 + 3*max_shells**2 + 6*max_batch_rows + 3) + &
                           REAL(mask_bits/8, dp)*n_mask_words*(2*max_batch_rows + 1)
      workspace_bytes(2) = 2*real_bytes*max_shells + 5*integer_bytes + REAL(mask_bits/8, dp)*n_mask_words
      IF (n_projections > 0) THEN
         workspace_bytes(1) = workspace_bytes(1) + real_bytes*SIZE(U_atom, 1)*SIZE(U_atom, 2)*(n_projections + 1)
      END IF
      ! Count the arrays already allocated against the same budget as quadrature. Pairs and
      ! thread buffers are live during contraction but released before reduction and gather.
      setup_GB = image_GB + (integer_bytes*REAL(SIZE(row_of, KIND=int_8), dp) + &
                             real_bytes*REAL(SIZE(U_atom, KIND=int_8), dp))/bytes_per_GB
      n_unique = SIZE(codes, KIND=int_8)
      CALL ri_rs_kp%ri_rs%para_env%sum(n_unique)
      ! Use the same fixed and per-row costs on all ranks when choosing the group size.
      workspace_bytes(:) = omp_get_max_threads()*workspace_bytes
      CALL ri_rs_kp%ri_rs%para_env%max(workspace_bytes)
      buffer_GB = workspace_bytes(1)/bytes_per_GB
      norm_bytes(:) = norm_bytes + workspace_bytes(2)
      ! All threads share one adjoint per nontrivial rotation during contraction.
      rotation_GB = real_bytes*REAL(SIZE(group%sph_rot(:, :, :, 1), KIND=int_8), dp)* &
                    COUNT(.NOT. group%is_pure_translation)/bytes_per_GB
      CALL rank_group_size_and_grid_rows_per_rank(ri_rs_kp, estimated_cost_of_row, n_folded, norm_bytes, &
                                                  pair_GB + buffer_GB + rotation_GB, budget_GB - setup_GB, &
                                                  n_ranks_per_group, row_bounds, peak_GB)
      ! Before allocating the accumulator each rank sorts the global block costs and indices.
      peak_GB = setup_GB + MAX(peak_GB, pair_GB + (2*real_bytes + 3*integer_bytes)*REAL(n_unique, dp)/bytes_per_GB)
      DEALLOCATE (estimated_cost_of_row, norm_bytes)

      ! Estimated time from the grid rows and AO products times RI functions of all blocks.
      CALL ri_rs_kp%ri_rs%para_env%sum(rows_ri)
      CALL ri_rs_kp%ri_rs%para_env%sum(products_ri)
      time_analytic = time_per_row_ri*rows_ri + time_per_product_ri*products_ri
      IF (rpa_derivative) THEN
         time_analytic = time_analytic + time_per_row_ri_derivative*rows_ri + &
                         time_per_product_ri_derivative*products_ri
      END IF
      time_analytic = time_analytic/REAL(num_pe*omp_get_max_threads(), dp)
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,ES9.1E2)') &
            'd_lP analytic grid rows times RI functions', rows_ri
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,ES9.1E2)') &
            'd_lP analytic AO products times rows times RI functions', products_ri
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
            'd_lP estimated time of the analytic integrals', time_analytic, ' s'
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F9.3,A)') 'd_lP estimated analytic peak per rank:', peak_GB, ' GB'
      END IF
      computed = .TRUE.
      IF (auto_select) THEN
         ! When either method exceeds the budget, the lower peak wins even if neither fits.
         IF (budget_GB >= 0.0_dp .AND. MAX(peak_GB, quadrature%peak_GB) > budget_GB) THEN
            computed = peak_GB <= quadrature%peak_GB
         ELSE
            computed = time_analytic < time_quadrature
         END IF
      END IF
      IF (.NOT. computed) THEN
         CALL timestop(handle)
         RETURN
      END IF
      IF (budget_GB >= 0.0_dp .AND. peak_GB > budget_GB) THEN
         CPWARN("Estimated analytic d_lP peak exceeds the per-rank memory budget")
      END IF
      IF (rpa_derivative) ALLOCATE (ri_rs_kp%d_lP_derivative_blocks, &
                                    SOURCE=PACK(codes, block_of_derivative))
      DEALLOCATE (block_of_derivative)
      my_rank_group = mepos/n_ranks_per_group
      rank_in_group = MODULO(mepos, n_ranks_per_group)
      CALL rank_group_comm%from_split(ri_rs_kp%ri_rs%para_env, my_rank_group, key=rank_in_group)
      CALL same_rank_in_all_groups_comm%from_split(ri_rs_kp%ri_rs%para_env, rank_in_group, &
                                                   key=my_rank_group)
      accumulator_rows(:) = [row_bounds(rank_in_group) + 1, row_bounds(rank_in_group + 1)]
      CALL unique_integral_blocks_of_rank_group(ri_rs_kp, group, n_ranks_per_group, codes, flops, &
                                                codes_of_rank_group, position_in_rank_group, largest_first)
      DEALLOCATE (codes, flops)
      n_unique_of_rank_group = SIZE(codes_of_rank_group)
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') 'd_lP analytic space-group operations:', &
            group%n_op
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') "d_lP analytic pairs (mu0 nuS'):", &
            n_pairs_with_segments
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,F9.2)') &
            'd_lP analytic pair data per rank [GB]:', pair_GB
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') &
            'd_lP analytic ranks per group holding d_lP:', n_ranks_per_group
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,F9.2)') &
            'd_lP analytic accumulator of rank 0 [GB]:', &
            real_bytes*REAL(n_RI, dp)*REAL(n_folded, dp)*REAL(accumulator_rows(2) - accumulator_rows(1) + 1, dp)/ &
            bytes_per_GB
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,F9.2)') &
            'd_lP analytic integral buffers of the threads per rank [GB]:', buffer_GB
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') &
            'd_lP analytic symmetry-unique blocks of rank 0:', &
            n_unique_of_rank_group
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF

      ! Only rows on this rank can contribute to its accumulator. Bound products on
      ! the same row after distributing the work, leaving the cost and derivative
      ! estimates above unchanged.
      CALL local_pair_bounds(pairs, images, row_of, accumulator_rows, ao_norm)
      ! Reuse the adjoint for the AO values and for the AUTO_RI coefficients.
      ALLOCATE (rotation(group%n_op))
      DO op = 1, group%n_op
         IF (group%is_pure_translation(op)) CYCLE
         ASSOCIATE (D => group%sph_rot(:, :, :, op))
            ALLOCATE (rotation(op)%adjoint, SOURCE=RESHAPE(D, SHAPE(D), ORDER=[2, 1, 3]))
         END ASSOCIATE
      END DO
      ALLOCATE (accumulator(n_RI*n_folded, accumulator_rows(1):accumulator_rows(2)), &
                locks(n_slots + MERGE(ri_rs_kp%ri_rs%n_atom, 0, map%separate_gamma)))
      accumulator = 0.0_dp
      DO i_slot = 1, SIZE(locks)
         CALL omp_init_lock(locks(i_slot))
      END DO
      CALL three_centre_context_create(ctx, ri_rs_kp%ri_rs%ri_metric, ri_rs_kp%ri_rs%basis_set_AO, &
                                       ri_rs_kp%ri_rs%basis_set_AO, ri_rs_kp%ri_rs%basis_set_RI, &
                                       ri_rs_kp%ri_rs%atomic_kind_set, ri_rs_kp%ri_rs%cell, &
                                       ri_rs_kp%ri_rs%n_atom, ri_rs_kp%ri_rs%para_env, &
                                       ri_rs_kp%ri_rs%particle_set)
      n_blocks = 0
      n_integral_evaluations = 0
      n_blocks_contracted = 0
      ALLOCATE (batch(0:omp_get_max_threads() - 1))
      DO i_thread = 0, UBOUND(batch, 1)
         CALL create_contraction_batch(batch(i_thread), accumulator_rows(2) - accumulator_rows(1) + 1, &
                                       max_ao, max_shells, SIZE(U_atom, 2))
      END DO
      ALLOCATE (ws(0:omp_get_max_threads() - 1), projection(n_projections, 0:omp_get_max_threads() - 1))
      !$OMP PARALLEL DEFAULT(NONE) SHARED(ctx, ws)
      CALL three_centre_workspace_create(ws(omp_get_thread_num()), ctx)
      !$OMP END PARALLEL
      next_progress = 1
      n_done = 0
      t_loop = m_walltime()
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
            'd_lP analytic setup before the first block, time:', &
            t_loop - start_time, ' s'
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF
      CALL inverse_operations(group, inverse)
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
      !$OMP SHARED(ri_rs_kp, ctx, ws, batch, group, rotation, projection, codes_of_rank_group, pairs, pair_code, &
      !$OMP inverse, images, row_of, ao_norm, &
      !$OMP grid_points, cell_of_T, cell_shift, map, ri_centers, cutoffs, ri_bound, ri_envelope, ri_first, &
      !$OMP atom_position, threshold, U_atom, max_column_sum_abs_U, accumulator_rows, locks, accumulator, &
      !$OMP n_slots, n_done, n_unique_of_rank_group, next_progress, t_loop, largest_first) &
      !$OMP PRIVATE(i_block, i_thread) &
      !$OMP REDUCTION(+:n_blocks, n_integral_evaluations, n_blocks_contracted)
      DO i_block = 1, n_unique_of_rank_group
         i_thread = omp_get_thread_num()
         CALL contract_orbit_of_unique_block(ri_rs_kp, ctx, ws(i_thread), group, inverse, rotation, &
                                             projection(:, i_thread), &
                                             codes_of_rank_group(largest_first(i_block)), pairs, pair_code, images, &
                                             row_of, ao_norm, grid_points, cell_of_T, cell_shift, map%slot, ri_centers, cutoffs, &
                                             ri_bound, ri_envelope, ri_first, atom_position, threshold, U_atom, &
                                             max_column_sum_abs_U, accumulator_rows, locks, accumulator, &
                                             n_slots, batch(i_thread), n_blocks, n_integral_evaluations, &
                                             n_blocks_contracted)
         !$OMP ATOMIC UPDATE
         n_done = n_done + 1
         ! Progress of rank 0, printed by its master thread.
         IF (omp_get_thread_num() == 0 .AND. ri_rs_kp%ri_rs%unit_nr > 0) THEN
            CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP unique blocks done (rank 0)', &
                                      INT(n_done, int_8), INT(n_unique_of_rank_group, int_8), next_progress, t_loop)
         END IF
      END DO
      !$OMP END PARALLEL DO
      CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP unique blocks done (rank 0)', &
                                INT(n_unique_of_rank_group, int_8), INT(n_unique_of_rank_group, int_8), &
                                next_progress, t_loop)
      !$OMP PARALLEL DEFAULT(NONE) SHARED(ws)
      CALL three_centre_workspace_release(ws(omp_get_thread_num()))
      !$OMP END PARALLEL
      CALL three_centre_context_release(ctx)
      DO i_slot = 1, SIZE(locks)
         CALL omp_destroy_lock(locks(i_slot))
      END DO
      DEALLOCATE (pairs, images, ao_norm, projection, rotation, batch)

      CALL sum_accumulator_over_rank_groups(ri_rs_kp, same_rank_in_all_groups_comm, n_ranks_per_group, n_folded, &
                                            accumulator_rows, accumulator)
      CALL same_rank_in_all_groups_comm%free()
      CALL gather_d_lP_rows_within_rank_group(ri_rs_kp, rank_group_comm, my_rank_group, row_bounds, n_folded, &
                                              accumulator_rows, accumulator, d_lP_R)
      CALL rank_group_comm%free()
      DEALLOCATE (accumulator)

      CALL ri_rs_kp%ri_rs%para_env%sum(n_blocks)
      CALL ri_rs_kp%ri_rs%para_env%sum(n_integral_evaluations)
      CALL ri_rs_kp%ri_rs%para_env%sum(n_blocks_contracted)
      start_time = m_walltime() - start_time
      CALL ri_rs_kp%ri_rs%para_env%max(start_time)
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,ES9.1E2)') &
            'd_lP analytic unique-block integral evaluations (all ranks):', &
            REAL(n_integral_evaluations, dp)
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,ES9.1E2)') &
            "d_lP analytic integral blocks (a b S'|c T'):", &
            REAL(n_blocks, dp)
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,ES9.1E2)') &
            'd_lP analytic integral blocks contracted:', &
            REAL(n_blocks_contracted, dp)
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
            'd_lP completed analytic integration, Exec. time:', start_time, ' s'
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_d_lP_R_analytic

! **************************************************************************************************
!> \brief Pair data of (a 0, b S'): segments, i.e. the image cells R with AO rows r_l shared by the
!> images (a, R) and (b, R+S'), their AO values and screening data, the candidate integral
!> blocks (c, T') of this rank and the contribution to Q_l.
!> \param ri_rs_kp ...
!> \param grid_points ...
!> \param images ...
!> \param image_of ...
!> \param row_of ...
!> \param cells_R_d_lP ...
!> \param ri_centers Centers of RI atom c in cell T, ri_centers(:, c, T).
!> \param cutoffs ...
!> \param ao_max ...
!> \param ri_bound ...
!> \param ao_envelope ...
!> \param ao_first ...
!> \param ri_envelope ...
!> \param ri_first ...
!> \param atom_position ...
!> \param key (a, b, S')
!> \param part Only the candidate blocks with MOD(block - 1, n_parts) = part are kept.
!> \param n_parts ...
!> \param threshold ...
!> \param pair ...
! **************************************************************************************************
   SUBROUTINE prepare_ao_pair(ri_rs_kp, grid_points, images, image_of, row_of, cells_R_d_lP, ri_centers, &
                              cutoffs, ao_max, ri_bound, ao_envelope, ao_first, ri_envelope, ri_first, atom_position, key, part, &
                              n_parts, threshold, pair)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: grid_points(:, :)
      TYPE(ao_image_type), INTENT(IN)                    :: images(:)
      INTEGER, INTENT(IN)                                :: image_of(:, :, :, :), row_of(:, :), &
                                                            cells_R_d_lP(:, :)
      REAL(dp), INTENT(IN)                               :: ri_centers(:, :, :), cutoffs(:), &
                                                            ao_max(:, :), ri_bound(:), &
                                                            ao_envelope(:, :)
      INTEGER, INTENT(IN)                                :: ao_first(:)
      REAL(dp), INTENT(IN)                               :: ri_envelope(:, :)
      INTEGER, INTENT(IN)                                :: ri_first(:)
      REAL(dp), INTENT(IN)                               :: atom_position(:, :)
      INTEGER, INTENT(IN)                                :: key(5), part, n_parts
      REAL(dp), INTENT(IN)                               :: threshold
      TYPE(analytic_pair_type), INTENT(OUT)              :: pair

      INTEGER :: block_cell(3), c, i, index_3d(3), iseg, it, j, k, lower_T(3), mu, n_a, n_b, &
         n_candidate, n_pair, n_rows, n_seg, nu, seg_high(3), seg_low(3), shift(3), upper(3), &
         upper_T(3)
      INTEGER, ALLOCATABLE                               :: block_of(:, :, :, :), grown(:, :), &
                                                            kept_cell(:, :), kept_image(:, :), &
                                                            row_l(:), rows_a(:), rows_b(:)
      REAL(dp)                                           :: alpha, beta, center(3), distance_AB(3), &
                                                            p, q, scale, shift_center(3), weight, &
                                                            radius_sq(SIZE(ri_bound))

      pair%atom_a = key(1)
      pair%atom_b = key(2)
      pair%cell = key(3:5)
      n_a = nsgf_atom(ri_rs_kp, pair%atom_a)
      n_b = nsgf_atom(ri_rs_kp, pair%atom_b)
      pair%n_a = n_a
      pair%n_b = n_b
      pair%fac = 2.0_dp
      IF (pair%atom_a == pair%atom_b .AND. ALL(pair%cell == 0)) pair%fac = 1.0_dp
      upper = [SIZE(image_of, 2), SIZE(image_of, 3), SIZE(image_of, 4)]
      shift = MINVAL(ri_rs_kp%ao_image_cells, DIM=2) - 1

      ! Segments: image cells R whose images (a, R) and (b, R + S') share grid rows.
      n_seg = COUNT(images(:)%atom == pair%atom_a)
      ALLOCATE (pair%seg_cell(3, n_seg), pair%seg_image(2, n_seg))
      n_seg = 0
      DO i = 1, SIZE(images)
         IF (images(i)%atom /= pair%atom_a) CYCLE
         index_3d = images(i)%cell + pair%cell - shift
         IF (ANY(index_3d < 1) .OR. ANY(index_3d > upper)) CYCLE
         j = image_of(pair%atom_b, index_3d(1), index_3d(2), index_3d(3))
         IF (j == 0) CYCLE
         IF (.NOT. ANY(row_of(:, i) /= 0 .AND. row_of(:, j) /= 0)) CYCLE
         n_seg = n_seg + 1
         pair%seg_image(:, n_seg) = [i, j]
         pair%seg_cell(:, n_seg) = images(i)%cell
      END DO
      pair%n_seg = n_seg
      ALLOCATE (kept_cell(3, n_seg), kept_image(2, n_seg))
      kept_cell(:, :) = pair%seg_cell(:, 1:n_seg)
      kept_image(:, :) = pair%seg_image(:, 1:n_seg)
      CALL MOVE_ALLOC(kept_cell, pair%seg_cell)
      CALL MOVE_ALLOC(kept_image, pair%seg_image)
      IF (n_seg == 0) RETURN

      ! Bounding spheres of the segment rows, the largest AO coefficients per function.
      ! The rows are not kept.
      ALLOCATE (pair%seg_center(3, n_seg), pair%seg_radius(n_seg), pair%seg_weight(n_seg), &
                pair%seg_amax(n_seg), pair%amax_a(n_a, n_seg), pair%amax_b(n_b, n_seg), pair%seg_n_rows(n_seg))
      DO iseg = 1, n_seg
         CALL shared_grid_rows(images, row_of, pair%seg_image(1, iseg), pair%seg_image(2, iseg), n_rows, &
                               row_l, rows_a, rows_b)
         pair%seg_n_rows(iseg) = n_rows
         pair%seg_center(:, iseg) = SUM(grid_points(:, row_l(1:n_rows)), DIM=2)/REAL(n_rows, dp)
         pair%seg_radius(iseg) = 0.0_dp
         DO k = 1, n_rows
            pair%seg_radius(iseg) = MAX(pair%seg_radius(iseg), &
                                        NORM2(grid_points(:, row_l(k)) - pair%seg_center(:, iseg)))
         END DO
         ASSOCIATE (primary_a => images(pair%seg_image(1, iseg))%primary(rows_a(1:n_rows), 1:n_a), &
                    primary_b => images(pair%seg_image(2, iseg))%primary(rows_b(1:n_rows), 1:n_b))
            pair%amax_a(:, iseg) = MAXVAL(ABS(primary_a), DIM=1)
            pair%amax_b(:, iseg) = MAXVAL(ABS(primary_b), DIM=1)
         END ASSOCIATE
         pair%seg_amax(iseg) = pair%fac*MAXVAL(pair%amax_a(:, iseg))*MAXVAL(pair%amax_b(:, iseg))
         ! |ϕ_μ ϕ_ν (μ ν|P)| <= amax_a amax_b min(|μ|_inf, |ν|_inf) ri_bound
         pair%seg_weight(iseg) = 0.0_dp
         DO nu = 1, n_b
            DO mu = 1, n_a
               pair%seg_weight(iseg) = MAX(pair%seg_weight(iseg), pair%amax_a(mu, iseg)*pair%amax_b(nu, iseg)* &
                                           MIN(ao_max(mu, pair%atom_a), ao_max(nu, pair%atom_b)))
            END DO
         END DO
      END DO

      ! Bound all primitive envelopes of each atom by a single Gaussian with the slowest
      ! decay and the sum of the prefactors. For the product centre and the RI centre
      ! separated by r, (erf(rho*r)-erf(rho_omega*r))/r <= 2*rho/rootpi * exp(-(rho_omega*r)**2).
      distance_AB = atom_position(:, pair%atom_b) + MATMUL(ri_rs_kp%ri_rs%cell%hmat, &
                                                           REAL(pair%cell, dp)) - &
                    atom_position(:, pair%atom_a)
      ASSOCIATE (a => ao_envelope(:, ao_first(pair%atom_a):ao_first(pair%atom_a + 1) - 1), &
                 b => ao_envelope(:, ao_first(pair%atom_b):ao_first(pair%atom_b + 1) - 1))
         alpha = MINVAL(a(1, :))
         beta = MINVAL(b(1, :))
         p = alpha + beta
         center = atom_position(:, pair%atom_a) + beta/p*distance_AB
         weight = SUM(a(2, :))*SUM(b(2, :))*EXP(-alpha*beta/p*SUM(distance_AB**2))*MAXVAL(pair%seg_amax)
      END ASSOCIATE
      DO c = 1, SIZE(ri_bound)
         ASSOCIATE (r => ri_envelope(:, ri_first(c):ri_first(c + 1) - 1))
            q = MINVAL(r(1, :))
            scale = weight*SUM(r(2, :))*(pi*pi/(p*q))**1.5_dp*2.0_dp/rootpi*SQRT(p*q/(p + q))
         END ASSOCIATE
         ! Include the lower threshold for derivative blocks and leave a margin for roundoff.
         IF (ri_rs_kp%keep_derivative_intermediates) scale = scale/derivative_block_fraction
         radius_sq(c) = (1.0_dp/p + 1.0_dp/q + 1.0_dp/ri_rs_kp%ri_rs%ri_metric%omega**2)* &
                        (LOG(MAX(TINY(1.0_dp), scale)) - LOG(0.5_dp*threshold))
      END DO

      ! Blocks (c, T') with T' = T - R whose RI center T lies within the d_lP cutoff of a segment.
      CALL cell_bounds(cells_R_d_lP, lower_T, upper_T)
      CALL cell_bounds(pair%seg_cell, seg_low, seg_high)
      lower_T = lower_T - seg_high
      upper_T = upper_T - seg_low
      ALLOCATE (block_of(ri_rs_kp%ri_rs%n_atom, lower_T(1):upper_T(1), lower_T(2):upper_T(2), &
                         lower_T(3):upper_T(3)))
      block_of = 0
      n_candidate = 0
      ALLOCATE (pair%block_list(4, 64))
      DO iseg = 1, n_seg
         shift_center = center + MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(pair%seg_cell(:, iseg), dp))
         DO it = 1, SIZE(cells_R_d_lP, 2)
            block_cell = cells_R_d_lP(:, it) - pair%seg_cell(:, iseg)
            DO c = 1, ri_rs_kp%ri_rs%n_atom
               IF (pair%fac*ri_bound(c)*pair%seg_weight(iseg) <= threshold) CYCLE
               IF (block_of(c, block_cell(1), block_cell(2), block_cell(3)) /= 0) CYCLE
               IF (SUM((ri_centers(:, c, it) - shift_center)**2) > radius_sq(c)) CYCLE
               IF (NORM2(ri_centers(:, c, it) - pair%seg_center(:, iseg)) - pair%seg_radius(iseg) > cutoffs(c)) CYCLE
               block_of(c, block_cell(1), block_cell(2), block_cell(3)) = 1
               n_candidate = n_candidate + 1
               IF (MODULO(n_candidate - 1, n_parts) /= part) CYCLE
               pair%n_block = pair%n_block + 1
               IF (pair%n_block > SIZE(pair%block_list, 2)) THEN
                  ALLOCATE (grown(4, 2*SIZE(pair%block_list, 2)))
                  grown(:, 1:pair%n_block - 1) = pair%block_list(:, 1:pair%n_block - 1)
                  CALL MOVE_ALLOC(grown, pair%block_list)
               END IF
               pair%block_list(:, pair%n_block) = [c, block_cell]
            END DO
         END DO
      END DO

      ! Gaussian product envelopes of the primitive pairs: exponent, center, prefactor.
      ALLOCATE (pair%pair_envelope(5, (ao_first(pair%atom_a + 1) - ao_first(pair%atom_a))* &
                                   (ao_first(pair%atom_b + 1) - ao_first(pair%atom_b))))
      n_pair = 0
      DO i = ao_first(pair%atom_a), ao_first(pair%atom_a + 1) - 1
         DO j = ao_first(pair%atom_b), ao_first(pair%atom_b + 1) - 1
            n_pair = n_pair + 1
            pair%pair_envelope(1, n_pair) = ao_envelope(1, i) + ao_envelope(1, j)
            pair%pair_envelope(2:4, n_pair) = atom_position(:, pair%atom_a) + &
                                              ao_envelope(1, j)*distance_AB/pair%pair_envelope(1, n_pair)
            pair%pair_envelope(5, n_pair) = ao_envelope(2, i)*ao_envelope(2, j)* &
                                            EXP(-ao_envelope(1, i)*ao_envelope(1, j)/ &
                                                pair%pair_envelope(1, n_pair)*SUM(distance_AB**2))
         END DO
      END DO

   END SUBROUTINE prepare_ao_pair

! **************************************************************************************************
!> \brief Symmetry-unique blocks whose flops this rank estimates: the candidate blocks (c, T') this rank
!> keeps in its pairs are mapped onto their symmetry-unique blocks, and every symmetry-unique block is
!> sent to one rank (rank_listing_unique_block), so that each one is listed on exactly one rank.
!> \param ri_rs_kp ...
!> \param group Space group of the crystal.
!> \param pairs Candidate blocks are released on output.
!> \param codes Sorted codes of the symmetry-unique blocks of this rank.
! **************************************************************************************************
   SUBROUTINE unique_integral_blocks_of_rank(ri_rs_kp, group, pairs, codes)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: group
      TYPE(analytic_pair_type), INTENT(INOUT)            :: pairs(:)
      INTEGER(int_8), ALLOCATABLE, INTENT(OUT)           :: codes(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'unique_integral_blocks_of_rank'

      INTEGER                                            :: handle, i, i_pair, n, n_ops, op
      INTEGER(int_8), ALLOCATABLE                        :: code(:), received(:)
      INTEGER, ALLOCATABLE                               :: first_code(:), listing_rank(:)
      INTEGER                                            :: ops(2*group%n_op)

      CALL timeset(routineN, handle)

      ALLOCATE (code(MAX(1, SUM(pairs(:)%n_block))), first_code(SIZE(pairs)))
      n = 0
      DO i_pair = 1, SIZE(pairs)
         first_code(i_pair) = n
         n = n + pairs(i_pair)%n_block
      END DO
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(group, pairs, code, first_code) PRIVATE(i_pair, i, op, ops, n_ops)
      DO i_pair = 1, SIZE(pairs)
         IF (pairs(i_pair)%n_block > 0) THEN
            CALL minimal_pair_operations(group, pairs(i_pair)%atom_a, pairs(i_pair)%atom_b, ops, n_ops)
         END IF
         DO i = 1, pairs(i_pair)%n_block
            CALL minimal_block_code(group, [pairs(i_pair)%atom_a, pairs(i_pair)%atom_b, pairs(i_pair)%cell, &
                                            pairs(i_pair)%block_list(:, i)], ops(:n_ops), code(first_code(i_pair) + i), op)
         END DO
         IF (ALLOCATED(pairs(i_pair)%block_list)) DEALLOCATE (pairs(i_pair)%block_list)
         pairs(i_pair)%n_block = 0
      END DO
      !$OMP END PARALLEL DO
      CALL unique_sorted(code, n)

      ALLOCATE (listing_rank(n))
      DO i = 1, n
         listing_rank(i) = rank_listing_unique_block(code(i), ri_rs_kp%ri_rs%para_env%num_pe)
      END DO
      CALL send_block_codes_to_ranks(ri_rs_kp, code(1:n), listing_rank, 1, received)
      n = SIZE(received)
      CALL unique_sorted(received, n)
      ALLOCATE (codes(n))
      codes(:) = received(1:n)

      CALL timestop(handle)

   END SUBROUTINE unique_integral_blocks_of_rank

! **************************************************************************************************
!> \brief Sorts the first n block codes and removes repeated codes; n is the new number of codes.
!> \param codes Block codes; on output the first n are sorted and distinct.
!> \param n Number of codes, on output the number of distinct codes.
! **************************************************************************************************
   SUBROUTINE unique_sorted(codes, n)
      INTEGER(int_8), INTENT(INOUT)                      :: codes(:)
      INTEGER, INTENT(INOUT)                             :: n

      INTEGER                                            :: i, n_unique
      INTEGER, ALLOCATABLE                               :: order(:)

      IF (n == 0) RETURN
      ALLOCATE (order(n))
      CALL sort(codes, n, order)
      n_unique = 1
      DO i = 2, n
         IF (codes(i) == codes(n_unique)) CYCLE
         n_unique = n_unique + 1
         codes(n_unique) = codes(i)
      END DO
      n = n_unique

   END SUBROUTINE unique_sorted

! **************************************************************************************************
!> \brief Contracts all blocks (a 0, b S'|c T') of the orbit of one symmetry-unique block that pass the screening
!> (kept_blocks_of_orbit): the integrals of the unique block in the reference RI basis are computed once; for each
!> of these blocks their RI index is rotated, (μ' ν'|p) = Σ_p' D(p', p) (μ' ν'|p'), and carried to the contracted
!> RI functions of the RI atom c of the block, (μ' ν'|P) = Σ_p (μ' ν'|p) U_pP(c), before the contraction with the
!> AO values (contract_block). A block is the integer array (a, b, S'(1:3), c, T'(1:3)).
!> \param ri_rs_kp ...
!> \param ctx Data of the three-centre integrals shared by all threads.
!> \param ws Integral workspace of the calling thread.
!> \param group Space group of the crystal.
!> \param inverse Index of each inverse space-group operation.
!> \param rotation Adjoint rotations for the symmetry operations.
!> \param projection Thread-local transposed AUTO_RI contractions in the unique frame.
!> \param code Code of the symmetry-unique block.
!> \param pairs Pair data of all pairs (a 0, b S').
!> \param pair_code Sorted codes of the AO pairs and their original indices.
!> \param images AO images with their values at the grid points.
!> \param row_of Row of point l in the primary array of an image, zero if absent.
!> \param ao_norm Norms on the local grid rows.
!> \param grid_points ...
!> \param cell_of_T Index of cell T in cells_R_d_lP, zero if absent.
!> \param cell_shift cell_of_T(T - cell_shift) is the index of cell T.
!> \param slot_of_T Signed mesh slot s(T) slot(T) of every cell T (map_cells_under_lattice_translations), s(T) = ±1.
!> \param ri_centers Centers of RI atom c in cell T, ri_centers(:, c, T).
!> \param cutoffs d_lP cutoff radius of every RI atom.
!> \param ri_bound Kmax times the largest column sum of |U| of every atom (integral_bounds).
!> \param ri_envelope (exponent, prefactor) of the RI primitives of all atoms (primitive_envelopes).
!> \param ri_first First RI primitive of each atom.
!> \param atom_position Atom positions in cell 0.
!> \param threshold Products ϕ_μ ϕ_ν (μ0 νS'|P T') below it are skipped.
!> \param U_atom U_atom(reference function, contracted function, atom).
!> \param max_column_sum_abs_U Largest Σ_p |U_pP| over the contracted RI functions P of every atom.
!> \param accumulator_rows First and last grid row of the accumulator of this rank.
!> \param locks Locks for mesh slots followed by optional locks for RI atoms.
!> \param accumulator d_lP(P and slot, l) of the grid rows of this rank.
!> \param n_slots Number of mesh slots.
!> \param batch Thread workspace for grouping and contracting grid rows.
!> \param n_blocks Blocks of the orbits that pass the envelope screening.
!> \param n_integral_evaluations Unique blocks whose integrals were computed.
!> \param n_blocks_contracted Blocks that were added to d_lP at one grid row or more.
! **************************************************************************************************
   SUBROUTINE contract_orbit_of_unique_block(ri_rs_kp, ctx, ws, group, inverse, rotation, projection, code, pairs, pair_code, &
                                             images, row_of, ao_norm, &
                                             grid_points, cell_of_T, cell_shift, slot_of_T, ri_centers, cutoffs, ri_bound, &
                                             ri_envelope, ri_first, atom_position, threshold, U_atom, &
                                             max_column_sum_abs_U, accumulator_rows, locks, accumulator, n_slots, &
                                             batch, n_blocks, &
                                             n_integral_evaluations, n_blocks_contracted)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER, INTENT(IN)                                :: inverse(:)
      TYPE(rotation_type), INTENT(IN)                    :: rotation(:)
      TYPE(ri_projection_type), INTENT(INOUT)            :: projection(:)
      INTEGER(int_8), INTENT(IN)                         :: code
      TYPE(analytic_pair_type), INTENT(IN)               :: pairs(:)
      TYPE(pair_lookup_type), INTENT(IN)                 :: pair_code
      TYPE(ao_image_type), INTENT(IN)                    :: images(:)
      INTEGER, INTENT(IN)                                :: row_of(:, :)
      REAL(dp), INTENT(IN)                               :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: cell_of_T(:, :, :), cell_shift(3), &
                                                            slot_of_T(:)
      REAL(dp), INTENT(IN)                               :: ri_centers(:, :, :), cutoffs(:), &
                                                            ri_bound(:), ri_envelope(:, :)
      INTEGER, INTENT(IN)                                :: ri_first(:)
      REAL(dp), INTENT(IN)                               :: atom_position(:, :), threshold, &
                                                            U_atom(:, :, :), &
                                                            max_column_sum_abs_U(:)
      INTEGER, INTENT(IN)                                :: accumulator_rows(2)
      REAL(dp), INTENT(IN) :: ao_norm(accumulator_rows(1):, :)
      INTEGER(KIND=omp_lock_kind), INTENT(INOUT)         :: locks(:)
      REAL(dp), INTENT(INOUT) :: accumulator(:, accumulator_rows(1):)
      INTEGER, INTENT(IN)                                :: n_slots
      TYPE(contraction_batch_type), INTENT(INOUT)        :: batch
      INTEGER(int_8), INTENT(INOUT)                      :: n_blocks, n_integral_evaluations, &
                                                            n_blocks_contracted

      INTEGER                                            :: i, i_l_block_a, i_l_block_b, &
                                                            i_l_block_c, n_ab, n_kept, n_P, n_ref, &
                                                            op, slot, unique(9)
      INTEGER(int_8)                                     :: n_rows
      INTEGER, ALLOCATABLE :: kept_block(:, :), kept_op(:), kept_pair(:), l_block_range_a(:, :), &
         l_block_range_b(:, :), l_block_range_c(:, :)
      LOGICAL                                            :: s_only, screened
      REAL(dp)                                           :: max_norm_of_l_block_triple
      REAL(dp), ALLOCATABLE :: max_ao_product_of_kept_block(:), U_transposed(:, :)
      REAL(dp), ALLOCATABLE, TARGET :: integrals_unique_block(:, :, :), transformed(:)
      REAL(dp), CONTIGUOUS, POINTER                      :: contracted(:)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b, basis_c

      unique = decode_integral_block(group, code)
      CALL kept_blocks_of_orbit(ri_rs_kp, group, code, pairs, pair_code, cell_of_T, cell_shift, ri_centers, &
                                cutoffs, ri_bound, ri_envelope, ri_first, atom_position, threshold, n_kept, kept_block, &
                                kept_pair, max_ao_product_of_kept_block, n_rows, inverse, kept_op)
      IF (n_kept == 0) RETURN

      basis_a => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(unique(1))%atomic_kind% &
                                             kind_number)%gto_basis_set
      basis_b => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(unique(2))%atomic_kind% &
                                             kind_number)%gto_basis_set
      basis_c => ri_rs_kp%ri_rs%basis_set_RI(ri_rs_kp%ri_rs%particle_set(unique(6))%atomic_kind% &
                                             kind_number)%gto_basis_set
      ALLOCATE (integrals_unique_block(basis_a%nsgf, basis_b%nsgf, basis_c%nsgf))
      integrals_unique_block = 0.0_dp
      CALL three_centre_integrals_of_atom_triple(integrals_unique_block, ctx, ws, unique(1), &
                                                 unique(2), unique(6), cell_j=[0, 0, 0], &
                                                 cell_k=unique(3:5), cell_i=unique(7:9), &
                                                 screened=screened)
      n_integral_evaluations = n_integral_evaluations + 1
      IF (screened) RETURN
      n_ab = basis_a%nsgf*basis_b%nsgf
      n_ref = basis_c%nsgf
      s_only = MAXVAL(basis_c%lmax) == 0

      ! The largest norm of the integrals of a triple of angular-momentum blocks bounds every integral of every block
      ! of the orbit in the reference RI basis (the rotation of the real solid harmonics of an angular-momentum block
      ! is orthogonal).
      CALL function_ranges_of_l_blocks(basis_a, l_block_range_a)
      CALL function_ranges_of_l_blocks(basis_b, l_block_range_b)
      CALL function_ranges_of_l_blocks(basis_c, l_block_range_c)
      max_norm_of_l_block_triple = 0.0_dp
      DO i_l_block_c = 1, SIZE(l_block_range_c, 2)
         DO i_l_block_b = 1, SIZE(l_block_range_b, 2)
            DO i_l_block_a = 1, SIZE(l_block_range_a, 2)
               max_norm_of_l_block_triple = &
                  MAX(max_norm_of_l_block_triple, &
                      NORM2(integrals_unique_block(l_block_range_a(1, i_l_block_a):l_block_range_a(2, i_l_block_a), &
                                                   l_block_range_b(1, i_l_block_b):l_block_range_b(2, i_l_block_b), &
                                                   l_block_range_c(1, i_l_block_c):l_block_range_c(2, i_l_block_c))))
            END DO
         END DO
      END DO

      ALLOCATE (transformed(n_ab*SIZE(U_atom, 2)))
      DO i = 1, n_kept
         ASSOCIATE (block => kept_block(:, i), ri_atom => kept_block(6, i))
            op = kept_op(i)
            n_blocks = n_blocks + 1
            IF (max_ao_product_of_kept_block(i)*max_column_sum_abs_U(ri_atom)*max_norm_of_l_block_triple <= threshold) CYCLE
            ! (μ' ν'|P) = Σ_pp' D(p', p) (μ' ν'|p') U_pP(c) for the RI atom c of the block
            n_P = ri_rs_kp%i_RI_end_from_atom(ri_atom) - ri_rs_kp%i_RI_start_from_atom(ri_atom) + 1
            contracted => transformed
            IF (.NOT. ri_rs_kp%auto_ri%enabled) THEN
               ! U is the identity in an explicit RI basis.
               IF (s_only .OR. group%is_pure_translation(ABS(op))) THEN
                  contracted(1:n_ab*n_P) => integrals_unique_block
               ELSE
                  CALL rotate_solid_harmonic_index(basis_c, [1, basis_c%nset], group%sph_rot(:, :, :, ABS(op)), &
                                                   n_ab, n_ref, integrals_unique_block, transformed)
               END IF
            ELSE IF (s_only .OR. group%is_pure_translation(ABS(op))) THEN
               CALL dgemm('N', 'N', n_ab, n_P, n_ref, 1.0_dp, integrals_unique_block, n_ab, &
                          U_atom(:, :, ri_atom), SIZE(U_atom, 1), 0.0_dp, transformed, n_ab)
            ELSE
               ! (I D) U = I (U^T D^T)^T. The small right factor depends only on the RI atom
               ! and the rotation. The sign of op exchanges the two AO indices only.
               slot = MODULO(ABS(op) - 1, SIZE(projection)) + 1
               ASSOCIATE (p => projection(slot))
                  IF (p%atom /= ri_atom .OR. p%op /= ABS(op)) THEN
                     IF (.NOT. ALLOCATED(U_transposed)) ALLOCATE (U_transposed(SIZE(U_atom, 2), n_ref))
                     U_transposed(:, :) = TRANSPOSE(U_atom(:n_ref, :, ri_atom))
                     IF (.NOT. ALLOCATED(p%coefficients)) ALLOCATE (p%coefficients(SIZE(U_atom, 2), SIZE(U_atom, 1)))
                     CALL rotate_solid_harmonic_index(basis_c, [1, basis_c%nset], rotation(ABS(op))%adjoint, &
                                                      SIZE(U_atom, 2), n_ref, U_transposed, p%coefficients)
                     p%atom = ri_atom
                     p%op = ABS(op)
                  END IF
                  CALL dgemm('N', 'T', n_ab, n_P, n_ref, 1.0_dp, integrals_unique_block, n_ab, &
                             p%coefficients, SIZE(U_atom, 2), 0.0_dp, transformed, n_ab)
               END ASSOCIATE
            END IF
            CALL contract_block(rotation(ABS(op))%adjoint, op, basis_a, basis_b, l_block_range_a, l_block_range_b, &
                                pairs(kept_pair(i)), images, row_of, ao_norm, ri_atom, block(7:9), &
                                ri_rs_kp%i_RI_start_from_atom(ri_atom), n_P, ri_rs_kp%n_RI, contracted(1:n_ab*n_P), &
                                grid_points, cell_of_T, cell_shift, slot_of_T, ri_centers, cutoffs, ri_bound, threshold, &
                                accumulator_rows, locks, accumulator, MERGE(n_slots + ri_atom, 0, SIZE(locks) > n_slots), &
                                batch, n_blocks_contracted)
         END ASSOCIATE
      END DO

   END SUBROUTINE contract_orbit_of_unique_block

! **************************************************************************************************
!> \brief Segments of a pair that need the block (c, T'), with the index of their cell T = T' + R.
!> \param pair The pair (a 0, b S').
!> \param ri_atom RI atom c of the block.
!> \param block_cell T'
!> \param cell_of_T Index of cell T in cells_R_d_lP, zero if absent.
!> \param cell_shift cell_of_T(T - cell_shift) is the index of cell T.
!> \param ri_centers Centers of RI atom c in cell T, ri_centers(:, c, T).
!> \param cutoffs d_lP cutoff radius of every RI atom.
!> \param ri_bound Kmax times the largest column sum of |U| of every atom (integral_bounds).
!> \param threshold Products ϕ_μ ϕ_ν (μ0 νS'|P T') below it are skipped.
!> \param n_seg_needing Number of segments needing the block.
!> \param seg_needing Their indices in the segments of the pair, seg_needing(1:n_seg_needing).
!> \param cell_T_of_seg Index of their cell T = T' + R, cell_T_of_seg(1:n_seg_needing).
! **************************************************************************************************
   SUBROUTINE segments_needing_block(pair, ri_atom, block_cell, cell_of_T, cell_shift, ri_centers, cutoffs, ri_bound, &
                                     threshold, n_seg_needing, seg_needing, cell_T_of_seg)
      TYPE(analytic_pair_type), INTENT(IN)               :: pair
      INTEGER, INTENT(IN)                                :: ri_atom, block_cell(3), &
                                                            cell_of_T(:, :, :), cell_shift(3)
      REAL(dp), INTENT(IN)                               :: ri_centers(:, :, :), cutoffs(:), &
                                                            ri_bound(:), threshold
      INTEGER, INTENT(OUT)                               :: n_seg_needing
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: seg_needing(:), cell_T_of_seg(:)

      INTEGER                                            :: index_3d(3), iseg, it

      ALLOCATE (seg_needing(pair%n_seg), cell_T_of_seg(pair%n_seg))
      n_seg_needing = 0
      IF (pair%fac*ri_bound(ri_atom)*MAXVAL(pair%seg_weight) <= threshold) RETURN
      DO iseg = 1, pair%n_seg
         index_3d = block_cell + pair%seg_cell(:, iseg) - cell_shift
         IF (ANY(index_3d < 1) .OR. ANY(index_3d > SHAPE(cell_of_T))) CYCLE
         it = cell_of_T(index_3d(1), index_3d(2), index_3d(3))
         IF (it == 0) CYCLE
         IF (NORM2(ri_centers(:, ri_atom, it) - pair%seg_center(:, iseg)) - pair%seg_radius(iseg) > cutoffs(ri_atom)) CYCLE
         IF (pair%fac*ri_bound(ri_atom)*pair%seg_weight(iseg) <= threshold) CYCLE
         n_seg_needing = n_seg_needing + 1
         seg_needing(n_seg_needing) = iseg
         cell_T_of_seg(n_seg_needing) = it
      END DO

   END SUBROUTINE segments_needing_block

! **************************************************************************************************
!> \brief Grid rows shared by the AO images i and j: point l and the rows of the AO values in
!> their primary arrays.
!> \param images AO images with their values at the grid points.
!> \param row_of Row of point l in the primary array of an image, zero if absent.
!> \param i First AO image.
!> \param j Second AO image.
!> \param n_rows Number of shared grid rows.
!> \param row_l Grid point l of every shared row, row_l(1:n_rows).
!> \param rows_a Rows in the primary array of image i.
!> \param rows_b Rows in the primary array of image j.
! **************************************************************************************************
   SUBROUTINE shared_grid_rows(images, row_of, i, j, n_rows, row_l, rows_a, rows_b)
      TYPE(ao_image_type), INTENT(IN)                    :: images(:)
      INTEGER, INTENT(IN)                                :: row_of(:, :), i, j
      INTEGER, INTENT(OUT)                               :: n_rows
      INTEGER, ALLOCATABLE, INTENT(INOUT)                :: row_l(:), rows_a(:), rows_b(:)

      INTEGER                                            :: il, k, n

      ! Rows of image i: packed rows of primary_l, or all rows when the image is not packed.
      IF (ALLOCATED(images(i)%primary_l)) THEN
         n = SIZE(images(i)%primary_l)
      ELSE
         n = SIZE(row_of, 1)
      END IF
      IF (ALLOCATED(row_l)) THEN
         IF (SIZE(row_l) < n) DEALLOCATE (row_l, rows_a, rows_b)
      END IF
      IF (.NOT. ALLOCATED(row_l)) ALLOCATE (row_l(n), rows_a(n), rows_b(n))
      n_rows = 0
      DO k = 1, n
         il = k
         IF (ALLOCATED(images(i)%primary_l)) il = images(i)%primary_l(k)
         IF (row_of(il, i) == 0 .OR. row_of(il, j) == 0) CYCLE
         n_rows = n_rows + 1
         row_l(n_rows) = il
         rows_a(n_rows) = row_of(il, i)
         rows_b(n_rows) = row_of(il, j)
      END DO

   END SUBROUTINE shared_grid_rows

! **************************************************************************************************
!> \brief Bound products of rotated AO values on the rows owned by this rank.
!> \param pairs AO pairs with their original segment bounds.
!> \param images AO image values and their shell norms on local rows.
!> \param row_of ...
!> \param rows Local grid row range.
!> \param norms Norm of each image at each local row, zero outside its support.
! **************************************************************************************************
   SUBROUTINE local_pair_bounds(pairs, images, row_of, rows, norms)
      TYPE(analytic_pair_type), INTENT(INOUT)            :: pairs(:)
      TYPE(ao_image_type), INTENT(INOUT)                 :: images(:)
      INTEGER, INTENT(IN)                                :: row_of(:, :), rows(2)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: norms(:, :)

      INTEGER                                            :: first, i, j, k, l, last, s
      INTEGER, ALLOCATABLE                               :: ranges(:, :)
      REAL(dp)                                           :: bound

      ! Rotations preserve the norm within each angular momentum shell.
      ALLOCATE (norms(rows(1):rows(2), SIZE(images)))
      IF (rows(1) > rows(2)) RETURN
      !$OMP PARALLEL DEFAULT(NONE) SHARED(pairs, images, row_of, rows, norms) &
      !$OMP PRIVATE(i, j, k, l, s, bound, first, last, ranges)
      !$OMP DO
      DO i = 1, SIZE(images)
         first = HUGE(1)
         last = 0
         norms(:, i) = 0.0_dp
         DO l = rows(1), rows(2)
            k = row_of(l, i)
            IF (k == 0) CYCLE
            norms(l, i) = NORM2(images(i)%primary(k, :))
            first = MIN(first, k)
            last = MAX(last, k)
         END DO
         IF (last == 0) CYCLE
         ! Keep the indices of primary, including when the nonzero rows are packed.
         CALL function_ranges_of_l_blocks(images(i)%basis, ranges)
         ALLOCATE (images(i)%shell_norm(first:last, SIZE(ranges, 2)))
         DO s = 1, SIZE(ranges, 2)
            images(i)%shell_norm(:, s) = NORM2(images(i)%primary(first:last, ranges(1, s):ranges(2, s)), DIM=2)
         END DO
      END DO
      !$OMP END DO
      !$OMP DO SCHEDULE(DYNAMIC)
      DO k = 1, SIZE(pairs)
         DO s = 1, pairs(k)%n_seg
            i = pairs(k)%seg_image(1, s)
            j = pairs(k)%seg_image(2, s)
            bound = MAXVAL(norms(:, i)*norms(:, j))
            ! The product of the two rotation columns' 1-norms is at most sqrt(n_a*n_b).
            ! Keep the original bound if it is tighter.
            pairs(k)%seg_amax(s) = MIN(pairs(k)%seg_amax(s), &
                                       SQRT(REAL(pairs(k)%n_a, dp)*pairs(k)%n_b)*pairs(k)%fac*bound)
         END DO
      END DO
      !$OMP END DO
      !$OMP END PARALLEL
   END SUBROUTINE local_pair_bounds

! **************************************************************************************************
!> \brief Adds Σ_(μ ν) fac ϕ_μ(r_l) ϕ_ν(r_l) (μ0 νS'|P T') with T = T' + R, times s(T), to d_lP(P, slot(T), l)
!> (one lock per slot) and optionally to the separate Gamma slot, for the contracted RI functions P of the RI
!> atom of a block of the orbit of a unique block, all segments R and all grid rows r_l of this rank inside the d_lP
!> cutoff. The block is the unique block rotated by the operation op, (μ ν|P) = Σ_μ'ν' D(μ', μ) D(ν', ν) (μ' ν'|P)
!> with the two AO indices exchanged for op < 0 and D the rotation of the real solid harmonics (group%sph_rot); its
!> RI index is already rotated and contracted (contract_orbit_of_unique_block). Instead of the AO indices of the
!> integrals, the AO values of the rows are rotated into the frame of the unique block, ϕ'_μ' = Σ_μ D(μ', μ) ϕ_μ
!> (contract_row_batch).
!> \param sph_rot_adjoint Adjoint rotation of the solid harmonics, unallocated for a translation.
!> \param op Signed operation mapping this block to its representative.
!> \param basis_unique_1 AO basis of the first atom of the unique block.
!> \param basis_unique_2 AO basis of the second atom of the unique block.
!> \param l_block_range_1 Shell boundaries of the first atom of the unique block.
!> \param l_block_range_2 Shell boundaries of the second atom of the unique block.
!> \param pair The pair (a 0, b S') of this block.
!> \param images AO images with their values at the grid points.
!> \param row_of Row of point l in the primary array of an image, zero if absent.
!> \param ao_norm Norms on the local grid rows.
!> \param ri_atom RI atom c of this block.
!> \param block_cell T'
!> \param first_col First accumulator column, the first contracted RI function of the RI atom.
!> \param n_P Number of contracted RI functions of the RI atom.
!> \param n_RI Number of contracted RI functions of all atoms.
!> \param integrals Integrals (μ' ν', P) of the block with the AO indices in the frame of the unique block.
!> \param grid_points ...
!> \param cell_of_T Index of cell T in cells_R_d_lP, zero if absent.
!> \param cell_shift cell_of_T(T - cell_shift) is the index of cell T.
!> \param slot_of_T Signed mesh slot s(T) slot(T) of every cell T (map_cells_under_lattice_translations), s(T) = ±1.
!> \param ri_centers Centers of RI atom c in cell T, ri_centers(:, c, T).
!> \param cutoffs d_lP cutoff radius of every RI atom.
!> \param ri_bound Kmax times the largest column sum of |U| of every atom (integral_bounds).
!> \param threshold Products ϕ_μ ϕ_ν (μ0 νS'|P T') below it are skipped.
!> \param accumulator_rows First and last grid row of the accumulator of this rank.
!> \param locks Locks for mesh slots followed by optional locks for RI atoms.
!> \param accumulator d_lP(P and slot, l) of the grid rows of this rank.
!> \param gamma_lock Lock index for this RI atom in the separate Gamma slot, or zero.
!> \param batch Thread workspace for grouping and contracting grid rows.
!> \param n_blocks_contracted Blocks that were added to d_lP at one grid row or more.
! **************************************************************************************************
   SUBROUTINE contract_block(sph_rot_adjoint, op, basis_unique_1, basis_unique_2, l_block_range_1, l_block_range_2, &
                             pair, images, row_of, ao_norm, ri_atom, block_cell, &
                             first_col, n_P, n_RI, integrals, grid_points, cell_of_T, cell_shift, slot_of_T, ri_centers, &
                             cutoffs, ri_bound, threshold, accumulator_rows, locks, accumulator, gamma_lock, &
                             batch, n_blocks_contracted)
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: sph_rot_adjoint(:, :, :)
      INTEGER, INTENT(IN)                                :: op
      TYPE(gto_basis_set_type), POINTER                  :: basis_unique_1, basis_unique_2
      INTEGER, INTENT(IN)                                :: l_block_range_1(:, :), &
                                                            l_block_range_2(:, :)
      TYPE(analytic_pair_type), INTENT(IN)               :: pair
      TYPE(ao_image_type), INTENT(IN)                    :: images(:)
      INTEGER, INTENT(IN)                                :: row_of(:, :), ri_atom, block_cell(3), &
                                                            first_col, n_P, n_RI
      REAL(dp), INTENT(IN) :: integrals(basis_unique_1%nsgf*basis_unique_2%nsgf, n_P), &
         grid_points(:, :)
      INTEGER, INTENT(IN)                                :: cell_of_T(:, :, :), cell_shift(3), &
                                                            slot_of_T(:)
      REAL(dp), INTENT(IN)                               :: ri_centers(:, :, :), cutoffs(:), &
                                                            ri_bound(:), threshold
      INTEGER, INTENT(IN)                                :: accumulator_rows(2)
      REAL(dp), INTENT(IN) :: ao_norm(accumulator_rows(1):, :)
      INTEGER(KIND=omp_lock_kind), INTENT(INOUT)         :: locks(:)
      REAL(dp), INTENT(INOUT) :: accumulator(:, accumulator_rows(1):)
      INTEGER, INTENT(IN)                                :: gamma_lock
      TYPE(contraction_batch_type), INTENT(INOUT)        :: batch
      INTEGER(int_8), INTENT(INOUT)                      :: n_blocks_contracted

      INTEGER :: first, i_l_block_1, i_l_block_2, i_l_block_pair, i_row, i_seg_needing, image_1, &
         image_2, iseg, it, n_ab, n_active, n_ao_unique_1, n_chunk, n_l_blocks_1, n_l_blocks_2, &
         n_rows, n_rows_in_cutoff, n_seg_needing, nu
      INTEGER, ALLOCATABLE                               :: cell_T_of_seg(:), row_l(:), rows_1(:), &
                                                            rows_2(:), seg_needing(:)
      LOGICAL                                            :: block_contributed
      REAL(dp)                                           :: max_integral_of_block
      REAL(dp), ALLOCATABLE                              :: l_block_pair_bound(:), &
                                                            max_integral_of_ao_product(:)

      CALL segments_needing_block(pair, ri_atom, block_cell, cell_of_T, cell_shift, ri_centers, cutoffs, ri_bound, &
                                  threshold, n_seg_needing, seg_needing, cell_T_of_seg)
      IF (n_seg_needing == 0) RETURN
      ! Index 1 of the unique block runs over the functions of a for op > 0 and of b for op < 0
      n_ao_unique_1 = basis_unique_1%nsgf
      n_ab = n_ao_unique_1*basis_unique_2%nsgf
      ! Largest |(μ' ν'|P)| over P of every AO product μ' ν'
      ALLOCATE (max_integral_of_ao_product(n_ab))
      max_integral_of_ao_product(:) = MAXVAL(ABS(integrals), DIM=2)
      max_integral_of_block = MAXVAL(max_integral_of_ao_product)
      ! Bound fac |(μ' ν'|P)| of the integrals of every pair of angular-momentum blocks of the two atoms of the unique
      ! block, index i_l_block_1 + (i_l_block_2 - 1) n_l_blocks_1
      n_l_blocks_1 = SIZE(l_block_range_1, 2)
      n_l_blocks_2 = SIZE(l_block_range_2, 2)
      ALLOCATE (l_block_pair_bound(n_l_blocks_1*n_l_blocks_2), SOURCE=0.0_dp)
      DO i_l_block_2 = 1, n_l_blocks_2
         DO i_l_block_1 = 1, n_l_blocks_1
            i_l_block_pair = i_l_block_1 + (i_l_block_2 - 1)*n_l_blocks_1
            DO nu = l_block_range_2(1, i_l_block_2), l_block_range_2(2, i_l_block_2)
               l_block_pair_bound(i_l_block_pair) = &
                  MAX(l_block_pair_bound(i_l_block_pair), &
                      MAXVAL(max_integral_of_ao_product((nu - 1)*n_ao_unique_1 + l_block_range_1(1, i_l_block_1): &
                                                        (nu - 1)*n_ao_unique_1 + l_block_range_1(2, i_l_block_1))))
            END DO
         END DO
      END DO
      l_block_pair_bound(:) = pair%fac*l_block_pair_bound

      n_rows = MAX(0, accumulator_rows(2) - accumulator_rows(1) + 1)
      ALLOCATE (row_l(n_rows), rows_1(n_rows), rows_2(n_rows))
      ! Grow the two largest buffers only for AO pairs encountered by this thread.
      CALL ensure_buffer_size(batch%products, max_batch_rows*n_ab)
      CALL ensure_buffer_size(batch%packed, n_ab*n_P)
      block_contributed = .FALSE.
      DO i_seg_needing = 1, n_seg_needing
         iseg = seg_needing(i_seg_needing)
         it = cell_T_of_seg(i_seg_needing)
         IF (pair%seg_amax(iseg)*max_integral_of_block <= threshold) CYCLE
         image_1 = pair%seg_image(MERGE(1, 2, op > 0), iseg)
         image_2 = pair%seg_image(MERGE(2, 1, op > 0), iseg)
         ! The full AO norms bound every product of shell norms in screen_segment.
         ! Leave a factor of two for roundoff in the rotation.
         n_rows_in_cutoff = 0
         DO i_row = accumulator_rows(1), accumulator_rows(2)
            IF (ao_norm(i_row, image_1)*ao_norm(i_row, image_2)* &
                (pair%fac*max_integral_of_block) <= 0.5_dp*threshold) CYCLE
            IF (SUM((grid_points(:, i_row) - ri_centers(:, ri_atom, it))**2) > cutoffs(ri_atom)**2) CYCLE
            n_rows_in_cutoff = n_rows_in_cutoff + 1
            row_l(n_rows_in_cutoff) = i_row
            rows_1(n_rows_in_cutoff) = row_of(i_row, image_1)
            rows_2(n_rows_in_cutoff) = row_of(i_row, image_2)
         END DO
         IF (n_rows_in_cutoff == 0) CYCLE
         CALL screen_segment(batch, images(image_1), images(image_2), rows_1(:n_rows_in_cutoff), &
                             rows_2(:n_rows_in_cutoff), l_block_range_1, l_block_range_2, l_block_pair_bound, &
                             threshold, n_active)
         IF (n_active == 0) CYCLE
         block_contributed = .TRUE.
         first = 1
         DO WHILE (first <= n_active)
            n_chunk = n_active
            IF (n_rows_in_cutoff > min_chunk_rows) CALL select_row_chunk(batch, first, n_active, n_chunk)
            IF (batch%n_rows + n_chunk > max_batch_rows) THEN
               CALL contract_row_batch(batch, basis_unique_1, basis_unique_2, sph_rot_adjoint, l_block_range_1, &
                                       l_block_range_2, pair%fac, integrals, n_RI, first_col, accumulator_rows(1), &
                                       locks, accumulator, gamma_lock)
            END IF
            CALL append_row_chunk(batch, images(image_1), images(image_2), row_l, rows_1, rows_2, &
                                  batch%row_order(first:first + n_chunk - 1), slot_of_T(it))
            first = first + n_chunk
         END DO
      END DO
      CALL contract_row_batch(batch, basis_unique_1, basis_unique_2, sph_rot_adjoint, l_block_range_1, &
                              l_block_range_2, pair%fac, integrals, n_RI, first_col, accumulator_rows(1), &
                              locks, accumulator, gamma_lock)
      IF (block_contributed) n_blocks_contracted = n_blocks_contracted + 1

   END SUBROUTINE contract_block

! **************************************************************************************************
!> \brief Space group of the crystal: point-group rotations with fractional translations from K290
!> (as for the k-point symmetry), combined with the pure lattice translations of a supercell.
!> For every operation the atom permutation, the lattice cells of the mapped atoms, the integer
!> rotation of lattice vectors and the rotation matrices of the real solid harmonics.
!> \param ri_rs_kp ...
!> \param cells_R_d_lP Cells T of d_lP, bound the cell components of the block codes.
!> \param group Space group of the crystal.
! **************************************************************************************************
   SUBROUTINE crystal_space_group(ri_rs_kp, cells_R_d_lP, group)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: cells_R_d_lP(:, :)
      TYPE(space_group_type), INTENT(OUT)                :: group

      CHARACTER(LEN=*), PARAMETER :: routineN = 'crystal_space_group'

      INTEGER                                            :: a, b, cell_max, g, handle, ikind, it, k, &
                                                            l, lmax, n_atom, n_rot, n_trans, op
      INTEGER, ALLOCATABLE                               :: kinds(:)
      LOGICAL                                            :: from_spglib
      REAL(dp)                                           :: cartesian(3, 3), frac(3, 3), shift(3)
      REAL(dp), ALLOCATABLE                              :: rotations(:, :, :), scaled(:, :), &
                                                            shifts(:, :), translations(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(csym_type)                                    :: csym
      TYPE(orbrotmat_type), DIMENSION(:), POINTER        :: orbrot

      CALL timeset(routineN, handle)

      n_atom = ri_rs_kp%ri_rs%n_atom
      cell => ri_rs_kp%ri_rs%cell
      ALLOCATE (scaled(3, n_atom), kinds(n_atom))
      ! Atoms at pbc(r), as in the three-center integrals.
      DO a = 1, n_atom
         CALL real_to_scaled(scaled(:, a), pbc(ri_rs_kp%ri_rs%particle_set(a)%r, cell), cell)
         kinds(a) = ri_rs_kp%ri_rs%particle_set(a)%atomic_kind%kind_number
      END DO
      ! Space group from SPGLIB if linked (all operations, also the pure lattice translations of a
      ! supercell), otherwise point-group rotations with fractional translations from K290.
      CALL crys_sym_gen(csym, scaled, kinds, cell%hmat, delta=eps_symmetry, &
                        use_spglib=spg_get_major_version() > 0)
      IF (csym%symlib) THEN
         n_rot = csym%n_operations
         ALLOCATE (rotations(3, 3, n_rot), shifts(3, n_rot))
         DO g = 1, n_rot
            rotations(:, :, g) = MATMUL(cell%hmat, MATMUL(TRANSPOSE(REAL(csym%rotations(:, :, g), dp)), &
                                                          cell%h_inv))
         END DO
         shifts(:, :) = csym%translations(:, 1:n_rot)
      ELSE
         CALL kpoint_gen(csym, [1, 1, 1], symm=.TRUE., shift=[0.0_dp, 0.0_dp, 0.0_dp])
         n_rot = MAX(csym%nrtot, 1)
         ALLOCATE (rotations(3, 3, n_rot), shifts(3, n_rot))
         rotations = 0.0_dp
         shifts = 0.0_dp
         IF (csym%nrtot > 0) THEN
            ! K290 can return primitive-cell rotations that do not preserve the supercell lattice.
            n_rot = 0
            DO g = 1, csym%nrtot
               frac = MATMUL(cell%h_inv, MATMUL(csym%rt(:, :, g), cell%hmat))
               IF (MAXVAL(ABS(frac - ANINT(frac))) >= SQRT(eps_symmetry)) CYCLE
               n_rot = n_rot + 1
               rotations(:, :, n_rot) = csym%rt(:, :, g)
               shifts(:, n_rot) = csym%vt(:, g)
            END DO
            CPASSERT(n_rot > 0)
         ELSE
            DO k = 1, 3
               rotations(k, k, 1) = 1.0_dp
            END DO
         END IF
      END IF
      from_spglib = csym%symlib
      CALL release_csym_type(csym)

      ! Pure lattice translations that map the crystal onto itself (more than one in a supercell).
      ALLOCATE (translations(3, n_atom))
      n_trans = 0
      frac = 0.0_dp
      DO k = 1, 3
         frac(k, k) = 1.0_dp
      END DO
      DO b = 1, n_atom
         IF (kinds(b) /= kinds(1) .OR. (from_spglib .AND. b > 1)) CYCLE
         shift = scaled(:, b) - scaled(:, 1)
         shift = shift - ANINT(shift)
         IF (.NOT. maps_crystal(scaled, kinds, frac, shift)) CYCLE
         n_trans = n_trans + 1
         translations(:, n_trans) = shift
      END DO

      lmax = 0
      DO ikind = 1, SIZE(ri_rs_kp%ri_rs%basis_set_AO)
         lmax = MAX(lmax, MAXVAL(ri_rs_kp%ri_rs%basis_set_AO(ikind)%gto_basis_set%lmax), &
                    MAXVAL(ri_rs_kp%ri_rs%basis_set_RI(ikind)%gto_basis_set%lmax))
      END DO
      group%n_atom = n_atom
      group%n_op = n_rot*n_trans
      ALLOCATE (group%atom_map(n_atom, group%n_op), group%atom_cell(3, n_atom, group%n_op), &
                group%frac_rot(3, 3, group%n_op), group%sph_rot(nso(lmax), nso(lmax), 0:lmax, group%n_op), &
                group%is_pure_translation(group%n_op))
      group%sph_rot = 0.0_dp
      NULLIFY (orbrot)
      op = 0
      DO g = 1, n_rot
         frac = MATMUL(cell%h_inv, MATMUL(rotations(:, :, g), cell%hmat))
         CPASSERT(MAXVAL(ABS(frac - ANINT(frac))) < SQRT(eps_symmetry))
         frac = ANINT(frac)
         ! Cartesian rotation of the lattice operation, exact for the integer matrix frac.
         cartesian = MATMUL(cell%hmat, MATMUL(frac, cell%h_inv))
         CALL calculate_rotmat(orbrot, cartesian, lmax)
         DO it = 1, n_trans
            op = op + 1
            group%frac_rot(:, :, op) = NINT(frac)
            DO l = 0, lmax
               group%sph_rot(1:nso(l), 1:nso(l), l, op) = orbrot(l)%mat(1:nso(l), 1:nso(l))
            END DO
            DO a = 1, n_atom
               CALL image_of_atom(scaled, kinds, a, frac, shifts(:, g) + translations(:, it), &
                                  group%atom_map(a, op), group%atom_cell(:, a, op))
               CPASSERT(group%atom_map(a, op) > 0)
            END DO
            ! Pure lattice translation: the functions keep their orientation.
            group%is_pure_translation(op) = ALL(group%frac_rot(:, :, op) == RESHAPE([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3]))
            IF (group%is_pure_translation(op) .AND. ALL(group%atom_cell(:, :, op) == 0) .AND. &
                ALL(group%atom_map(:, op) == [(a, a=1, n_atom)])) THEN
               group%identity = op
            END IF
         END DO
      END DO
      CALL release_rotmat(orbrot)
      CPASSERT(group%identity > 0)

      ! Cell components of transformed blocks: |S'|, |T'| of a pair and its exchange, rotated.
      cell_max = MAX(MAXVAL(ABS(cells_R_d_lP)), MAXVAL(ABS(ri_rs_kp%ao_image_cells)))
      group%cell_range = 0
      DO op = 1, group%n_op
         group%cell_range = MAX(group%cell_range, 4*cell_max*MAXVAL(SUM(ABS(group%frac_rot(:, :, op)), DIM=2)) + &
                                2*MAXVAL(ABS(group%atom_cell(:, :, op))))
      END DO
      IF (3.0_dp*LOG(REAL(n_atom, dp)) + 6.0_dp*LOG(REAL(2*group%cell_range + 1, dp)) >= &
          LOG(REAL(HUGE(0_int_8), dp))) THEN
         CPABORT("Block codes of the analytic d_lP exceed 64-bit integers")
      END IF

      CALL timestop(handle)

   END SUBROUTINE crystal_space_group

! **************************************************************************************************
!> \brief Atom b and lattice cell L with frac s_a + shift = s_b + L for an atom b of the kind of a.
!> \param scaled Fractional atom positions.
!> \param kinds ...
!> \param a ...
!> \param frac Rotation in fractional coordinates.
!> \param shift Fractional translation.
!> \param b Zero if no atom matches.
!> \param cell ...
! **************************************************************************************************
   PURE SUBROUTINE image_of_atom(scaled, kinds, a, frac, shift, b, cell)
      REAL(dp), INTENT(IN)                               :: scaled(:, :)
      INTEGER, INTENT(IN)                                :: kinds(:), a
      REAL(dp), INTENT(IN)                               :: frac(3, 3), shift(3)
      INTEGER, INTENT(OUT)                               :: b, cell(3)

      INTEGER                                            :: j
      REAL(dp)                                           :: image(3)

      image = MATMUL(frac, scaled(:, a)) + shift
      b = 0
      cell = 0
      DO j = 1, SIZE(kinds)
         IF (kinds(j) /= kinds(a)) CYCLE
         IF (MAXVAL(ABS(image - scaled(:, j) - ANINT(image - scaled(:, j)))) > SQRT(eps_symmetry)) CYCLE
         b = j
         cell = NINT(image - scaled(:, j))
         RETURN
      END DO

   END SUBROUTINE image_of_atom

! **************************************************************************************************
!> \brief Whether s -> frac s + shift maps every atom onto an atom of the same kind.
!> \param scaled ...
!> \param kinds ...
!> \param frac ...
!> \param shift ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION maps_crystal(scaled, kinds, frac, shift) RESULT(maps)
      REAL(dp), INTENT(IN)                               :: scaled(:, :)
      INTEGER, INTENT(IN)                                :: kinds(:)
      REAL(dp), INTENT(IN)                               :: frac(3, 3), shift(3)
      LOGICAL                                            :: maps

      INTEGER                                            :: a, b, cell(3)

      maps = .TRUE.
      DO a = 1, SIZE(kinds)
         CALL image_of_atom(scaled, kinds, a, frac, shift, b, cell)
         IF (b == 0) THEN
            maps = .FALSE.
            RETURN
         END IF
      END DO

   END FUNCTION maps_crystal

! **************************************************************************************************
!> \brief A rotation and the image of one atom fix an operation modulo lattice translations.
!> \param group Space group of the crystal.
!> \param inverse Operation undoing each group element.
! **************************************************************************************************
   SUBROUTINE inverse_operations(group, inverse)
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: inverse(:)

      INTEGER                                            :: g, h

      ALLOCATE (inverse(group%n_op))
      DO g = 1, group%n_op
         DO h = 1, group%n_op
            IF (group%atom_map(group%atom_map(1, g), h) /= 1) CYCLE
            IF (ALL(MATMUL(group%frac_rot(:, :, h), group%frac_rot(:, :, g)) == &
                    group%frac_rot(:, :, group%identity))) EXIT
         END DO
         CPASSERT(h <= group%n_op)
         inverse(g) = h
      END DO
   END SUBROUTINE inverse_operations

! **************************************************************************************************
!> \brief Keep all operations minimizing the leading two digits of the block code, in orbit order.
!> \param group Space group of the crystal.
!> \param a First AO atom.
!> \param b Second AO atom.
!> \param ops Signed operations, negative for exchanged AO atoms.
!> \param n_ops Number of minimizing operations.
! **************************************************************************************************
   PURE SUBROUTINE minimal_pair_operations(group, a, b, ops, n_ops)
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER, INTENT(IN)                                :: a, b
      INTEGER, INTENT(OUT)                               :: ops(:), n_ops

      INTEGER                                            :: first, g, second, sgn
      INTEGER(int_8)                                     :: atoms_ab, best_atoms_ab

      best_atoms_ab = HUGE(best_atoms_ab)
      n_ops = 0
      DO sgn = 1, -1, -2
         first = MERGE(a, b, sgn > 0)
         second = MERGE(b, a, sgn > 0)
         DO g = 1, group%n_op
            atoms_ab = INT(group%atom_map(first, g) - 1, int_8)*group%n_atom + group%atom_map(second, g) - 1
            IF (atoms_ab > best_atoms_ab) CYCLE
            IF (atoms_ab < best_atoms_ab) THEN
               n_ops = 0
               best_atoms_ab = atoms_ab
            END IF
            n_ops = n_ops + 1
            ops(n_ops) = sgn*g
         END DO
      END DO

   END SUBROUTINE minimal_pair_operations

! **************************************************************************************************
!> \brief Resolve ties using the full code, since the RI atom precedes the lattice offsets.
!> \param group Space group of the crystal.
!> \param block Integral block.
!> \param ops Signed operations minimizing the AO atom pair.
!> \param code Smallest block code.
!> \param op First operation giving this code.
! **************************************************************************************************
   PURE SUBROUTINE minimal_block_code(group, block, ops, code, op)
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER, INTENT(IN)                                :: block(9), ops(:)
      INTEGER(int_8), INTENT(OUT)                        :: code
      INTEGER, INTENT(OUT)                               :: op

      INTEGER                                            :: i, source(9)
      INTEGER(int_8)                                     :: trial

      code = HUGE(code)
      op = 0
      source = block
      DO i = 1, SIZE(ops)
         IF (ops(i) < 0) source = block_with_exchanged_ao_atoms(block)
         trial = block_code(group, transformed_block(group, ABS(ops(i)), source))
         IF (trial < code) THEN
            code = trial
            op = ops(i)
         END IF
      END DO

   END SUBROUTINE minimal_block_code

! **************************************************************************************************
!> \brief Block g(a 0, b S'|c T') shifted back so that its first atom lies in cell 0.
!> \param group ...
!> \param g ...
!> \param block ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION transformed_block(group, g, block) RESULT(image)
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER, INTENT(IN)                                :: g, block(9)
      INTEGER                                            :: image(9)

      image(1) = group%atom_map(block(1), g)
      image(2) = group%atom_map(block(2), g)
      image(6) = group%atom_map(block(6), g)
      image(3:5) = group%atom_cell(:, block(2), g) + MATMUL(group%frac_rot(:, :, g), block(3:5)) - &
                   group%atom_cell(:, block(1), g)
      image(7:9) = group%atom_cell(:, block(6), g) + MATMUL(group%frac_rot(:, :, g), block(7:9)) - &
                   group%atom_cell(:, block(1), g)

   END FUNCTION transformed_block

! **************************************************************************************************
!> \brief One integer for the block (a, b, S', c, T'); the inverse is decode_integral_block.
!> \param group ...
!> \param block ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION block_code(group, block) RESULT(code)
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER, INTENT(IN)                                :: block(9)
      INTEGER(int_8)                                     :: code

      INTEGER                                            :: i

      code = INT(block(1) - 1, int_8)*group%n_atom + block(2) - 1
      code = code*group%n_atom + block(6) - 1
      DO i = 3, 9
         IF (i == 6) CYCLE
         code = code*(2*group%cell_range + 1) + block(i) + group%cell_range
      END DO

   END FUNCTION block_code

! **************************************************************************************************
!> \brief Block (a, b, S', c, T') of a code from block_code.
!> \param group ...
!> \param code ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION decode_integral_block(group, code) RESULT(block)
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER(int_8), INTENT(IN)                         :: code
      INTEGER                                            :: block(9)

      INTEGER                                            :: i
      INTEGER(int_8)                                     :: rest

      rest = code
      DO i = 9, 3, -1
         IF (i == 6) CYCLE
         block(i) = INT(MODULO(rest, INT(2*group%cell_range + 1, int_8))) - group%cell_range
         rest = rest/(2*group%cell_range + 1)
      END DO
      block(6) = INT(MODULO(rest, INT(group%n_atom, int_8))) + 1
      rest = rest/group%n_atom
      block(2) = INT(MODULO(rest, INT(group%n_atom, int_8))) + 1
      block(1) = INT(rest/group%n_atom) + 1

   END FUNCTION decode_integral_block

! **************************************************************************************************
!> \brief Rank that lists a symmetry-unique block and estimates its flops (scrambled code, so that the blocks
!> are spread evenly over the ranks).
!> \param code Code of the symmetry-unique block.
!> \param n_ranks Number of MPI ranks.
!> \return Rank, counted from zero.
! **************************************************************************************************
   PURE FUNCTION rank_listing_unique_block(code, n_ranks) RESULT(rank)
      INTEGER(int_8), INTENT(IN)                         :: code
      INTEGER, INTENT(IN)                                :: n_ranks
      INTEGER                                            :: rank

      INTEGER(int_8), PARAMETER                          :: modulus = 2147483647_int_8, &
                                                            multiplier = 48271_int_8

      rank = INT(MODULO(MODULO(MODULO(code, modulus)*multiplier, modulus), INT(n_ranks, int_8)))

   END FUNCTION rank_listing_unique_block

! **************************************************************************************************
!> \brief rotated(i, μ) = Σ_μ' D(μ', μ) source(i, μ') with the block-diagonal rotation D of the real solid
!> harmonics of the angular-momentum blocks of the sets sets(1), ..., sets(2) of a basis
!> (calculate_rotmat of the operation); the index μ counts from the first function of set sets(1).
!> \param basis Basis set whose functions are the rotated index.
!> \param sets First and last set of the basis.
!> \param sph_rot Rotation matrices per angular momentum.
!> \param n_before Size of the index i in front of the rotated index.
!> \param n_index Number of functions of these sets.
!> \param source Array before the rotation, indexed (i, μ').
!> \param rotated Array after the rotation, indexed (i, μ).
! **************************************************************************************************
   SUBROUTINE rotate_solid_harmonic_index(basis, sets, sph_rot, n_before, n_index, source, rotated)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      INTEGER, INTENT(IN)                                :: sets(2)
      REAL(dp), INTENT(IN)                               :: sph_rot(:, :, 0:)
      INTEGER, INTENT(IN)                                :: n_before, n_index
      REAL(dp), INTENT(IN)                               :: source(n_before, n_index)
      REAL(dp), INTENT(OUT)                              :: rotated(n_before, n_index)

      INTEGER                                            :: i_l_block, iset, l, m, m_source, &
                                                            n_functions_before
      REAL(dp)                                           :: d

      ! Rotations of crystal symmetry are mostly signed permutations: zero entries are skipped.
      rotated = 0.0_dp
      DO iset = sets(1), sets(2)
         DO i_l_block = 1, basis%nshell(iset)
            l = basis%l(i_l_block, iset)
            n_functions_before = basis%first_sgf(i_l_block, iset) - basis%first_sgf(1, sets(1))
            DO m = 1, nso(l)
               DO m_source = 1, nso(l)
                  d = sph_rot(m_source, m, l)
                  IF (ABS(d) < eps_rotation) CYCLE
                  rotated(:, n_functions_before + m) = rotated(:, n_functions_before + m) + &
                                                       d*source(:, n_functions_before + m_source)
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE rotate_solid_harmonic_index

! **************************************************************************************************
!> \brief Bounds of the integer cell coordinates along each lattice axis.
!> \param cells Cell coordinates, one column per cell.
!> \param low Minimum coordinates.
!> \param up Maximum coordinates.
! **************************************************************************************************
   PURE SUBROUTINE cell_bounds(cells, low, up)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      INTEGER, INTENT(OUT)                               :: low(3), up(3)

      INTEGER                                            :: i

      ! ifx 2025.2 miscompiles the DIM=2 reductions used for these allocation bounds.
      DO i = 1, 3
         low(i) = MINVAL(cells(i, :))
         up(i) = MAXVAL(cells(i, :))
      END DO
   END SUBROUTINE cell_bounds

! **************************************************************************************************
!> \brief Lookup tables: image index of (atom, cell), packed AO row of (l, image), index of cell T.
!> \param ri_rs_kp ...
!> \param images ...
!> \param cells_R_d_lP ...
!> \param image_of Image of atom a in cell R, image_of(a, R1, R2, R3), zero if absent.
!> \param row_of Row of r_l in images(i)%primary, row_of(l, i), zero if the AO values vanish.
!> \param cell_of_T Index of T in cells_R_d_lP, zero if absent.
! **************************************************************************************************
   SUBROUTINE index_images_and_cells(ri_rs_kp, images, cells_R_d_lP, image_of, row_of, cell_of_T)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(ao_image_type), INTENT(IN)                    :: images(:)
      INTEGER, INTENT(IN)                                :: cells_R_d_lP(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: image_of(:, :, :, :), row_of(:, :), &
                                                            cell_of_T(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'index_images_and_cells'

      INTEGER                                            :: handle, i, il, it, low(3), up(3)

      CALL timeset(routineN, handle)

      CALL cell_bounds(ri_rs_kp%ao_image_cells, low, up)
      ALLOCATE (image_of(ri_rs_kp%ri_rs%n_atom, low(1):up(1), low(2):up(2), low(3):up(3)))
      ALLOCATE (row_of(ri_rs_kp%ri_rs%n_grid_points, SIZE(images)))
      image_of = 0
      row_of = 0
      DO i = 1, SIZE(images)
         ! prepare_ao_images leaves the slots of vanishing images empty (atom 0).
         IF (images(i)%atom == 0) CYCLE
         image_of(images(i)%atom, images(i)%cell(1), images(i)%cell(2), images(i)%cell(3)) = i
         IF (ALLOCATED(images(i)%primary_l)) THEN
            DO il = 1, SIZE(images(i)%primary_l)
               row_of(images(i)%primary_l(il), i) = il
            END DO
         ELSE
            DO il = 1, SIZE(images(i)%primary, 1)
               IF (ANY(images(i)%primary(il, :) /= 0.0_dp)) row_of(il, i) = il
            END DO
         END IF
      END DO
      CALL cell_bounds(cells_R_d_lP, low, up)
      ALLOCATE (cell_of_T(low(1):up(1), low(2):up(2), low(3):up(3)))
      cell_of_T = 0
      DO it = 1, SIZE(cells_R_d_lP, 2)
         cell_of_T(cells_R_d_lP(1, it), cells_R_d_lP(2, it), cells_R_d_lP(3, it)) = it
      END DO

      CALL timestop(handle)

   END SUBROUTINE index_images_and_cells

! **************************************************************************************************
!> \brief AUTO_RI contraction U_Pp of every atom, identity without AUTO_RI.
!> \param ri_rs_kp ...
!> \param U_atom U_atom(reference function, contracted function, atom).
! **************************************************************************************************
   SUBROUTINE contracted_ri_coefficients(ri_rs_kp, U_atom)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: U_atom(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'contracted_ri_coefficients'

      INTEGER                                            :: handle, iatom, ip, max_ref, np, nref
      REAL(dp), ALLOCATABLE                              :: U_Pp(:, :)

      CALL timeset(routineN, handle)

      max_ref = 0
      DO iatom = 1, ri_rs_kp%ri_rs%n_atom
         max_ref = MAX(max_ref, nsgf_ri(ri_rs_kp, iatom))
      END DO
      ALLOCATE (U_atom(max_ref, MAXVAL(ri_rs_kp%i_RI_end_from_atom - ri_rs_kp%i_RI_start_from_atom + 1), &
                       ri_rs_kp%ri_rs%n_atom))
      U_atom = 0.0_dp
      DO iatom = 1, ri_rs_kp%ri_rs%n_atom
         nref = nsgf_ri(ri_rs_kp, iatom)
         np = ri_rs_kp%i_RI_end_from_atom(iatom) - ri_rs_kp%i_RI_start_from_atom(iatom) + 1
         IF (ri_rs_kp%auto_ri%enabled) THEN
            CPASSERT(ri_rs_kp%auto_ri%sizes_ref_RI(iatom) == nref)
            CPASSERT(ri_rs_kp%auto_ri%sizes_opt_RI(iatom) == np)
            CALL auto_ri_contraction_of_atom(ri_rs_kp%auto_ri, iatom, U_Pp)
            U_atom(1:nref, 1:np, iatom) = U_Pp
         ELSE
            CPASSERT(nref == np)
            DO ip = 1, np
               U_atom(ip, ip, iatom) = 1.0_dp
            END DO
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE contracted_ri_coefficients

! **************************************************************************************************
!> \brief The two terms of the bound |(μ ν|P)| <= Kmax ||μ ν||_2 ||P||_2 <= min(|μ|_inf, |ν|_inf)
!>        ri_bound.
!> Cauchy-Schwarz with the positive erfc kernel, whose Fourier transform is at most
!> Kmax = π/ω²; the AOs and reference RI functions are normalized.
!> \param ri_rs_kp ...
!> \param U_atom U_atom(reference function, contracted function, atom).
!> \param ao_max Bound of |ϕ_μ(r)| for every AO function, ao_max(μ, atom).
!> \param ri_bound Kmax max_P Σ_p |U_pP| of every atom.
!> \param max_column_sum_abs_U max_P Σ_p |U_pP| of every atom: |Σ_p (μν|p) U_pP| <= max_column_sum_abs_U max_p |(μν|p)|,
!>                             so a bound of the integrals in the reference RI basis bounds the integrals of the
!>                             contracted RI functions.
! **************************************************************************************************
   SUBROUTINE integral_bounds(ri_rs_kp, U_atom, ao_max, ri_bound, max_column_sum_abs_U)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: U_atom(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: ao_max(:, :), ri_bound(:), &
                                                            max_column_sum_abs_U(:)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'integral_bounds'

      INTEGER                                            :: handle, iatom, ico, idir, ipgf, iset, &
                                                            isgf, n, power
      REAL(dp)                                           :: monomial_maximum
      TYPE(gto_basis_set_type), POINTER                  :: basis

      CALL timeset(routineN, handle)

      ALLOCATE (ao_max(MAXVAL(ri_rs_kp%i_ao_end_from_atom - ri_rs_kp%i_ao_start_from_atom + 1), &
                       ri_rs_kp%ri_rs%n_atom), &
                ri_bound(ri_rs_kp%ri_rs%n_atom), max_column_sum_abs_U(ri_rs_kp%ri_rs%n_atom))
      ao_max = 0.0_dp
      DO iatom = 1, ri_rs_kp%ri_rs%n_atom
         basis => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(iatom)%atomic_kind% &
                                              kind_number)%gto_basis_set
         ! |x^n exp(-ζ r²)| <= PRODUCT_d (n_d/(2 ζ e))^(n_d/2)
         DO iset = 1, basis%nset
            n = ncoset(basis%lmax(iset))
            DO ipgf = 1, basis%npgf(iset)
               DO ico = 1, n
                  monomial_maximum = 1.0_dp
                  DO idir = 1, 3
                     power = indco(idir, ico)
                     IF (power > 0) monomial_maximum = &
                        monomial_maximum*(REAL(power, dp)/(2.0_dp*basis%zet(ipgf, iset)*EXP(1.0_dp)))** &
                        (0.5_dp*REAL(power, dp))
                  END DO
                  DO isgf = basis%first_sgf(1, iset), basis%last_sgf(basis%nshell(iset), iset)
                     ao_max(isgf, iatom) = ao_max(isgf, iatom) + ABS(basis%sphi((ipgf - 1)*n + ico, isgf))*monomial_maximum
                  END DO
               END DO
            END DO
         END DO
         max_column_sum_abs_U(iatom) = MAXVAL(SUM(ABS(U_atom(:, :, iatom)), DIM=1))
         ri_bound(iatom) = pi/ri_rs_kp%ri_rs%ri_metric%omega**2*max_column_sum_abs_U(iatom)
      END DO

      CALL timestop(handle)

   END SUBROUTINE integral_bounds

! **************************************************************************************************
!> \brief Gaussian envelopes C exp(-e |r-A|²) bounding every primitive of the AO and RI functions.
!> C is the largest sum of |sphi| times the polynomial bound over the functions of a primitive;
!> for the RI functions the AUTO_RI coefficients |U| are included.
!> \param ri_rs_kp ...
!> \param U_atom ...
!> \param ao_envelope (exponent e, prefactor C) of the AO primitives of all atoms.
!> \param ao_first First AO primitive of each atom, ao_first(n_atom + 1) = end + 1.
!> \param ri_envelope (exponent e, prefactor C) of the RI primitives of all atoms.
!> \param ri_first First RI primitive of each atom.
! **************************************************************************************************
   SUBROUTINE primitive_envelopes(ri_rs_kp, U_atom, ao_envelope, ao_first, ri_envelope, ri_first)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: U_atom(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: ao_envelope(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: ao_first(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: ri_envelope(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: ri_first(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'primitive_envelopes'

      INTEGER                                            :: first_sgf, handle, iatom, ikind, ilist, &
                                                            ipgf, iset, isgf, jatom, last_sgf, n, &
                                                            n_prim
      REAL(dp), ALLOCATABLE                              :: function_bound(:), work(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis

      CALL timeset(routineN, handle)

      DO ilist = 1, 2
         ALLOCATE (work(2, 0))
         n_prim = 0
         IF (ilist == 1) ALLOCATE (ao_first(ri_rs_kp%ri_rs%n_atom + 1))
         IF (ilist == 2) ALLOCATE (ri_first(ri_rs_kp%ri_rs%n_atom + 1))
         DO iatom = 1, ri_rs_kp%ri_rs%n_atom
            ikind = ri_rs_kp%ri_rs%particle_set(iatom)%atomic_kind%kind_number
            IF (ilist == 1) THEN
               basis => ri_rs_kp%ri_rs%basis_set_AO(ikind)%gto_basis_set
               ao_first(iatom) = n_prim + 1
            ELSE
               basis => ri_rs_kp%ri_rs%basis_set_RI(ikind)%gto_basis_set
               ri_first(iatom) = n_prim + 1
            END IF
            CALL grow_envelopes(work, n_prim + SUM(basis%npgf(1:basis%nset)))
            ALLOCATE (function_bound(basis%nsgf))
            DO iset = 1, basis%nset
               n = ncoset(basis%lmax(iset))
               first_sgf = basis%first_sgf(1, iset)
               last_sgf = basis%last_sgf(basis%nshell(iset), iset)
               DO ipgf = 1, basis%npgf(iset)
                  function_bound = 0.0_dp
                  DO isgf = first_sgf, last_sgf
                     function_bound(isgf) = polynomial_bound(basis%sphi((ipgf - 1)*n + 1:ipgf*n, isgf), &
                                                             basis%zet(ipgf, iset))
                  END DO
                  n_prim = n_prim + 1
                  work(1, n_prim) = envelope_fraction*basis%zet(ipgf, iset)
                  IF (ilist == 1) THEN
                     work(2, n_prim) = MAXVAL(function_bound(first_sgf:last_sgf))
                  ELSE
                     work(2, n_prim) = MAXVAL(MATMUL(function_bound, ABS(U_atom(1:basis%nsgf, :, iatom))))
                  END IF
               END DO
            END DO
            DEALLOCATE (function_bound)
         END DO
         IF (ilist == 1) THEN
            ao_first(ri_rs_kp%ri_rs%n_atom + 1) = n_prim + 1
            ALLOCATE (ao_envelope(2, n_prim), SOURCE=work(:, 1:n_prim))
         ELSE
            ri_first(ri_rs_kp%ri_rs%n_atom + 1) = n_prim + 1
            ! Largest prefactor over the atoms of a kind, so that the envelope bound is the same
            ! for symmetry-equivalent blocks.
            DO iatom = 1, ri_rs_kp%ri_rs%n_atom
               DO jatom = 1, ri_rs_kp%ri_rs%n_atom
                  IF (ri_rs_kp%ri_rs%particle_set(jatom)%atomic_kind%kind_number /= &
                      ri_rs_kp%ri_rs%particle_set(iatom)%atomic_kind%kind_number) CYCLE
                  work(2, ri_first(iatom):ri_first(iatom + 1) - 1) = &
                     MAX(work(2, ri_first(iatom):ri_first(iatom + 1) - 1), work(2, ri_first(jatom):ri_first(jatom + 1) - 1))
               END DO
            END DO
            ALLOCATE (ri_envelope(2, n_prim), SOURCE=work(:, 1:n_prim))
         END IF
         DEALLOCATE (work)
      END DO

      CALL timestop(handle)

   END SUBROUTINE primitive_envelopes

! **************************************************************************************************
!> \brief Enlarge the envelope work list to at least n entries.
!> \param work ...
!> \param n ...
! **************************************************************************************************
   SUBROUTINE grow_envelopes(work, n)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: work(:, :)
      INTEGER, INTENT(IN)                                :: n

      REAL(dp), ALLOCATABLE                              :: grown(:, :)

      IF (n <= SIZE(work, 2)) RETURN
      ALLOCATE (grown(2, n))
      grown(:, 1:SIZE(work, 2)) = work
      CALL MOVE_ALLOC(grown, work)

   END SUBROUTINE grow_envelopes

! **************************************************************************************************
!> \brief Σ_ico |coefficient(ico)| max_x |x^i y^j z^k exp(-(1-f) ζ r²)| of one primitive.
!> \param coefficients sphi rows of the Cartesian components of the primitive.
!> \param zeta ...
!> \return ...
! **************************************************************************************************
   FUNCTION polynomial_bound(coefficients, zeta) RESULT(bound)
      REAL(dp), INTENT(IN)                               :: coefficients(:), zeta
      REAL(dp)                                           :: bound

      INTEGER                                            :: ico, idir, power
      REAL(dp)                                           :: monomial_maximum

      bound = 0.0_dp
      DO ico = 1, SIZE(coefficients)
         monomial_maximum = 1.0_dp
         DO idir = 1, 3
            power = indco(idir, ico)
            IF (power > 0) monomial_maximum = monomial_maximum*(REAL(power, dp)/(2.0_dp*(1.0_dp - envelope_fraction)*zeta* &
                                                                                 EXP(1.0_dp)))**(0.5_dp*REAL(power, dp))
         END DO
         bound = bound + ABS(coefficients(ico))*monomial_maximum
      END DO

   END FUNCTION polynomial_bound

! **************************************************************************************************
!> \brief Upper bound of |(μ ν|P)| for all functions of a block from Gaussian envelopes.
!> Two s Gaussians exp(-p|r-Q|²), exp(-q|r-C|²) interact through erfc(ω r)/r as
!> (π²/(p q))^(3/2) [erf(sqrt(ρ) D) - erf(sqrt(ρ') D)]/D, ρ = pq/(p+q),
!> 1/ρ' = 1/p + 1/q + 1/ω², D = |Q - C|.
!> \param pair_envelope (p, Q, prefactor) of the AO primitive pairs.
!> \param ri_envelope (q, prefactor) of the RI primitives.
!> \param center_C RI center.
!> \param omega ...
!> \return ...
! **************************************************************************************************
   FUNCTION envelope_bound(pair_envelope, ri_envelope, center_C, omega) RESULT(bound)
      REAL(dp), INTENT(IN)                               :: pair_envelope(:, :), ri_envelope(:, :), &
                                                            center_C(3), omega
      REAL(dp)                                           :: bound

      INTEGER                                            :: ipair, iri
      REAL(dp)                                           :: distance, p, q, rho, rho_omega

      bound = 0.0_dp
      DO ipair = 1, SIZE(pair_envelope, 2)
         p = pair_envelope(1, ipair)
         distance = NORM2(pair_envelope(2:4, ipair) - center_C)
         DO iri = 1, SIZE(ri_envelope, 2)
            q = ri_envelope(1, iri)
            rho = SQRT(p*q/(p + q))
            rho_omega = SQRT(1.0_dp/(1.0_dp/p + 1.0_dp/q + 1.0_dp/omega**2))
            IF (distance*rho < eps_rho_distance) THEN
               bound = bound + pair_envelope(5, ipair)*ri_envelope(2, iri)*(pi*pi/(p*q))**1.5_dp* &
                       2.0_dp/rootpi*(rho - rho_omega)
            ELSE
               ! erf(x) - erf(y) = erfc(y) - erfc(x) avoids cancellation at large distances.
               bound = bound + pair_envelope(5, ipair)*ri_envelope(2, iri)*(pi*pi/(p*q))**1.5_dp* &
                       (ERFC(rho_omega*distance) - ERFC(rho*distance))/distance
            END IF
         END DO
      END DO

   END FUNCTION envelope_bound

! **************************************************************************************************
!> \brief List the unique AO image pairs (a 0, b S').
!> Only a <= b is kept; for a = b only S' >= 0 (lexicographic). A pair needs two images whose
!> AO cutoff spheres overlap.
!> \param ri_rs_kp ...
!> \param images ...
!> \param image_of ...
!> \param pair_atoms_and_cell pair_atoms_and_cell(1:5, pair) = (a, b, S').
! **************************************************************************************************
   SUBROUTINE list_unique_ao_pairs(ri_rs_kp, images, image_of, pair_atoms_and_cell)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(ao_image_type), INTENT(IN)                    :: images(:)
      INTEGER, INTENT(IN)                                :: image_of(:, :, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: pair_atoms_and_cell(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'list_unique_ao_pairs'

      INTEGER                                            :: a, atom_a, atom_b, handle, i, &
                                                            index_3d(3), n_pairs, s(3), s1, s2, &
                                                            s3, shift(3), span(3), upper(3)
      INTEGER, ALLOCATABLE                               :: grown(:, :)
      REAL(dp), ALLOCATABLE                              :: ao_radius(:), position(:, :)

      CALL timeset(routineN, handle)

      ! AO cutoff sphere of every atom; CUTOFF_RADIUS_RL_AO replaces the automatic radius
      ALLOCATE (ao_radius(ri_rs_kp%ri_rs%n_atom), position(3, ri_rs_kp%ri_rs%n_atom))
      DO a = 1, ri_rs_kp%ri_rs%n_atom
         ao_radius(a) = ri_rs_kp%ri_rs%radius_ao_per_atom(a)
         IF (ri_rs_kp%ri_rs%cutoff_radius_ri_ao > 0.0_dp) ao_radius(a) = ri_rs_kp%ri_rs%cutoff_radius_ri_ao
         position(:, a) = pbc(ri_rs_kp%ri_rs%particle_set(a)%r, ri_rs_kp%ri_rs%cell)
      END DO

      ! image_of is indexed from 1; shift maps it back to the cell vector.
      upper = [SIZE(image_of, 2), SIZE(image_of, 3), SIZE(image_of, 4)]
      shift = MINVAL(ri_rs_kp%ao_image_cells, DIM=2) - 1
      span = upper - 1
      n_pairs = 0
      ALLOCATE (pair_atoms_and_cell(5, 1024))
      DO atom_a = 1, ri_rs_kp%ri_rs%n_atom
         DO atom_b = atom_a, ri_rs_kp%ri_rs%n_atom
            DO s3 = -span(3), span(3)
               DO s2 = -span(2), span(2)
                  DO s1 = -span(1), span(1)
                     s = [s1, s2, s3]
                     ! (a 0, a S') and (a 0, a -S') are the same pair: keep S' >= 0 (lexicographic)
                     IF (atom_a == atom_b .AND. (s1 < 0 .OR. (s1 == 0 .AND. (s2 < 0 .OR. (s2 == 0 .AND. s3 < 0))))) CYCLE
                     IF (NORM2(position(:, atom_b) + MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(s, dp)) - &
                               position(:, atom_a)) > ao_radius(atom_a) + ao_radius(atom_b)) CYCLE
                     DO i = 1, SIZE(images)
                        IF (images(i)%atom /= atom_a) CYCLE
                        index_3d = images(i)%cell + s - shift
                        IF (ANY(index_3d < 1) .OR. ANY(index_3d > upper)) CYCLE
                        IF (image_of(atom_b, index_3d(1), index_3d(2), index_3d(3)) == 0) CYCLE
                        n_pairs = n_pairs + 1
                        IF (n_pairs > SIZE(pair_atoms_and_cell, 2)) THEN
                           ALLOCATE (grown(5, 2*SIZE(pair_atoms_and_cell, 2)))
                           grown(:, 1:n_pairs - 1) = pair_atoms_and_cell(:, 1:n_pairs - 1)
                           CALL MOVE_ALLOC(grown, pair_atoms_and_cell)
                        END IF
                        pair_atoms_and_cell(:, n_pairs) = [atom_a, atom_b, s]
                        EXIT
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
      ALLOCATE (grown(5, n_pairs), SOURCE=pair_atoms_and_cell(:, 1:n_pairs))
      CALL MOVE_ALLOC(grown, pair_atoms_and_cell)
      DEALLOCATE (ao_radius, position)

      CALL timestop(handle)

   END SUBROUTINE list_unique_ao_pairs

! **************************************************************************************************
!> \brief Makes sure that a work buffer holds at least n values.
!> \param buffer ...
!> \param n ...
! **************************************************************************************************
   SUBROUTINE ensure_buffer_size(buffer, n)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: buffer(:)
      INTEGER, INTENT(IN)                                :: n

      IF (ALLOCATED(buffer)) THEN
         IF (SIZE(buffer) >= n) RETURN
         DEALLOCATE (buffer)
      END IF
      ALLOCATE (buffer(n))

   END SUBROUTINE ensure_buffer_size

! **************************************************************************************************
!> \brief Q_l(q) = ∫ dr exp(iq·r) f_l(r)² with f_l(r) = Σ_μR ϕ_μ(r_l - R) ϕ_μ(r - R), i.e. the sum over the AO pairs
!>          Σ_μν Σ_RS ϕ_μ(r_l - R) ϕ_ν(r_l - R - S) exp(iq·R) ∫ dr ϕ_μ(r) exp(iq·r) ϕ_ν(r - S) .
!> \param ri_rs_kp AO basis, atoms, cell and ranks
!> \param grid_points r_l
!> \param qpoints q in reciprocal fractional coordinates, indexed (direction, q)
!> \param needed_q q points for which Q_l(q) is computed; the others are zero
!> \param charge_rhs_q Q_l(q), indexed (l, q), on all ranks
! **************************************************************************************************
   SUBROUTINE plane_wave_integrals_of_squared_grid_functions(ri_rs_kp, grid_points, qpoints, needed_q, charge_rhs_q)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: grid_points(:, :), qpoints(:, :)
      LOGICAL, INTENT(IN)                                :: needed_q(:)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: charge_rhs_q(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'plane_wave_integrals_of_squared_grid_functions'

      COMPLEX(dp), ALLOCATABLE                           :: integrals_thread(:, :), phase(:)
      INTEGER                                            :: a, b, cell_b(3), handle, i, i_pair, iq, &
                                                            j, lower(4), n_a, n_b, n_l, n_q, &
                                                            n_rows, upper(4)
      INTEGER, ALLOCATABLE :: cell_of_T(:, :, :), image_of(:, :, :, :), pair_atoms_and_cell(:, :), &
         q_index(:), row_l(:), row_of(:, :), rows_a(:), rows_b(:)
      REAL(dp)                                           :: pair_weight
      REAL(dp), ALLOCATABLE                              :: pair_integrals(:, :, :), &
                                                            projected(:, :), q_vectors(:, :), &
                                                            work(:, :)
      TYPE(ao_image_type), ALLOCATABLE                   :: images(:)

      CALL timeset(routineN, handle)

      n_l = SIZE(grid_points, 2)
      ALLOCATE (q_index, SOURCE=PACK([(iq, iq=1, SIZE(qpoints, 2))], needed_q))
      n_q = SIZE(q_index)
      ALLOCATE (q_vectors, SOURCE=twopi*MATMUL(TRANSPOSE(ri_rs_kp%ri_rs%cell%h_inv), qpoints(:, q_index)))
      CALL prepare_ao_images(ri_rs_kp, grid_points, images)
      CALL index_images_and_cells(ri_rs_kp, images, RESHAPE([0, 0, 0], [3, 1]), image_of, row_of, cell_of_T)
      lower = LBOUND(image_of)
      upper = UBOUND(image_of)
      CALL list_unique_ao_pairs(ri_rs_kp, images, image_of, pair_atoms_and_cell)
      ALLOCATE (charge_rhs_q(n_l, SIZE(qpoints, 2)), SOURCE=z_zero)
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(ri_rs_kp, images, image_of, row_of, pair_atoms_and_cell, qpoints, q_index, q_vectors, n_l, n_q, &
      !$OMP        lower, upper, charge_rhs_q) &
      !$OMP PRIVATE(integrals_thread, phase, i_pair, A, b, cell_b, n_a, n_b, pair_weight, pair_integrals, i, j, &
      !$OMP         n_rows, row_l, rows_a, rows_b, projected, work, iq)
      ALLOCATE (integrals_thread(n_l, n_q), SOURCE=z_zero)
      ALLOCATE (phase(n_q))
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_pair = ri_rs_kp%ri_rs%para_env%mepos + 1, SIZE(pair_atoms_and_cell, 2), ri_rs_kp%ri_rs%para_env%num_pe
         a = pair_atoms_and_cell(1, i_pair)
         b = pair_atoms_and_cell(2, i_pair)
         ! a pair (a in cell 0, b in cell S) also stands for (b in cell 0, a in cell -S)
         pair_weight = 2.0_dp
         IF (a == b .AND. ALL(pair_atoms_and_cell(3:5, i_pair) == 0)) pair_weight = 1.0_dp
         ! I_μν(q) = ∫ dr ϕ_μ(r) exp(iq·r) ϕ_ν(r - S)
         CALL plane_wave_integrals_of_ao_pair(ri_rs_kp, a, b, pair_atoms_and_cell(3:5, i_pair), q_vectors, pair_integrals)
         n_a = SIZE(pair_integrals, 1)
         n_b = SIZE(pair_integrals, 2)
         ! all cells R of atom a
         DO i = 1, SIZE(images)
            IF (images(i)%atom /= a) CYCLE
            cell_b = images(i)%cell + pair_atoms_and_cell(3:5, i_pair)
            IF (ANY(cell_b < lower(2:4)) .OR. ANY(cell_b > upper(2:4))) CYCLE
            j = image_of(b, cell_b(1), cell_b(2), cell_b(3))
            IF (j == 0) CYCLE
            CALL shared_grid_rows(images, row_of, i, j, n_rows, row_l, rows_a, rows_b)
            IF (n_rows == 0) CYCLE
            ! Σ_μν ϕ_μ(r_l - R) I_μν(q) ϕ_ν(r_l - R - S) exp(iq·R)
            ALLOCATE (work(n_rows, n_b), projected(n_rows, 2*n_q))
            ASSOCIATE (phi_a => images(i)%primary(rows_a(1:n_rows), 1:n_a), &
                       phi_b => images(j)%primary(rows_b(1:n_rows), 1:n_b))
               DO iq = 1, 2*n_q
                  CALL dgemm('N', 'N', n_rows, n_b, n_a, pair_weight, phi_a, n_rows, pair_integrals(:, :, iq), n_a, &
                             0.0_dp, work, n_rows)
                  projected(:, iq) = SUM(work*phi_b, DIM=2)
               END DO
            END ASSOCIATE
            phase(:) = EXP(gaussi*twopi*MATMUL(REAL(images(i)%cell, dp), qpoints(:, q_index)))
            DO iq = 1, n_q
               integrals_thread(row_l(1:n_rows), iq) = integrals_thread(row_l(1:n_rows), iq) + &
                                                       phase(iq)*CMPLX(projected(:, iq), projected(:, n_q + iq), dp)
            END DO
            DEALLOCATE (work, projected)
         END DO
      END DO
      !$OMP END DO
      !$OMP CRITICAL(plane_wave_integral_sum)
      charge_rhs_q(:, q_index) = charge_rhs_q(:, q_index) + integrals_thread
      !$OMP END CRITICAL(plane_wave_integral_sum)
      DEALLOCATE (integrals_thread, phase)
      !$OMP END PARALLEL
      CALL ri_rs_kp%ri_rs%para_env%sum(charge_rhs_q)

      CALL timestop(handle)

   END SUBROUTINE plane_wave_integrals_of_squared_grid_functions

! **************************************************************************************************
!> \brief ∫ dr ϕ_μ(r) exp(iq·r) ϕ_ν(r - S) of all AOs μ of atom a and ν of atom b.
!> \param ri_rs_kp AO basis, atoms and cell
!> \param a first atom
!> \param b second atom
!> \param s cell S of the second atom
!> \param q_vectors q (Cartesian), indexed (direction, q)
!> \param pair_integrals integrals, indexed (μ, ν, q): real parts of all q, then imaginary parts of all q
! **************************************************************************************************
   SUBROUTINE plane_wave_integrals_of_ao_pair(ri_rs_kp, a, b, s, q_vectors, pair_integrals)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: a, b, s(3)
      REAL(dp), INTENT(IN)                               :: q_vectors(:, :)
      REAL(dp), ALLOCATABLE, INTENT(OUT), TARGET         :: pair_integrals(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: primitive(:, :)
      INTEGER                                            :: iq, iset, jset, n_q, nco_a, nco_b
      REAL(dp)                                           :: distance_ab, position_a(3), position_b(3)
      REAL(dp), ALLOCATABLE                              :: work(:, :)
      REAL(dp), DIMENSION(:, :), POINTER                 :: cos_block, sin_block
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b

      ASSOCIATE (ri_rs => ri_rs_kp%ri_rs)
         basis_a => ri_rs%basis_set_AO(ri_rs%particle_set(a)%atomic_kind%kind_number)%gto_basis_set
         basis_b => ri_rs%basis_set_AO(ri_rs%particle_set(b)%atomic_kind%kind_number)%gto_basis_set
         position_a = pbc(ri_rs%particle_set(a)%r, ri_rs%cell)
         position_b = pbc(ri_rs%particle_set(b)%r, ri_rs%cell) + MATMUL(ri_rs%cell%hmat, REAL(s, dp))
      END ASSOCIATE
      distance_ab = NORM2(position_b - position_a)
      n_q = SIZE(q_vectors, 2)
      ALLOCATE (pair_integrals(basis_a%nsgf, basis_b%nsgf, 2*n_q), SOURCE=0.0_dp)
      DO iset = 1, basis_a%nset
         nco_a = ncoset(basis_a%lmax(iset))*basis_a%npgf(iset)
         DO jset = 1, basis_b%nset
            IF (basis_a%set_radius(iset) + basis_b%set_radius(jset) < distance_ab) CYCLE
            nco_b = ncoset(basis_b%lmax(jset))*basis_b%npgf(jset)
            ALLOCATE (primitive(nco_a, nco_b), work(nco_a, basis_b%nsgf_set(jset)))
            DO iq = 1, n_q
               CALL expikr(basis_a%lmax(iset), basis_a%npgf(iset), basis_a%zet(:, iset), basis_a%pgf_radius(:, iset), &
                           basis_a%lmin(iset), basis_b%lmax(jset), basis_b%npgf(jset), basis_b%zet(:, jset), &
                           basis_b%pgf_radius(:, jset), basis_b%lmin(jset), position_a, position_b, q_vectors(:, iq), &
                           primitive)
               cos_block => pair_integrals(:, :, iq)
               sin_block => pair_integrals(:, :, n_q + iq)
               CALL contract_expikr(cos_block, sin_block, &
                                    a, nco_a, basis_a%nsgf_set(iset), basis_a%first_sgf(1, iset), basis_a%sphi, &
                                    SIZE(basis_a%sphi, 1), &
                                    b, nco_b, basis_b%nsgf_set(jset), basis_b%first_sgf(1, jset), basis_b%sphi, &
                                    SIZE(basis_b%sphi, 1), primitive, work, nco_a, ordered=.TRUE.)
            END DO
            DEALLOCATE (primitive, work)
         END DO
      END DO

   END SUBROUTINE plane_wave_integrals_of_ao_pair

! **************************************************************************************************
!> \brief Number of AO functions of an atom.
!> \param ri_rs_kp ...
!> \param iatom ...
!> \return ...
! **************************************************************************************************
   FUNCTION nsgf_atom(ri_rs_kp, iatom) RESULT(n)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: iatom
      INTEGER                                            :: n

      n = ri_rs_kp%i_ao_end_from_atom(iatom) - ri_rs_kp%i_ao_start_from_atom(iatom) + 1

   END FUNCTION nsgf_atom

! **************************************************************************************************
!> \brief Number of reference RI functions of an atom.
!> \param ri_rs_kp ...
!> \param iatom ...
!> \return ...
! **************************************************************************************************
   FUNCTION nsgf_ri(ri_rs_kp, iatom) RESULT(n)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: iatom
      INTEGER                                            :: n

      n = ri_rs_kp%ri_rs%basis_set_RI(ri_rs_kp%ri_rs%particle_set(iatom)%atomic_kind%kind_number)% &
          gto_basis_set%nsgf

   END FUNCTION nsgf_ri

! **************************************************************************************************
!> \brief Estimated flops of a block (a 0, b S'|c T') per reference RI function, in units of the flops of
!> the contraction of one integral over one grid row: n_a n_b (f p_a p_b + n_rows), with n_a, n_b the AO
!> functions of a and b, p_a, p_b their mean number of primitives, f = integral_cost_per_primitive_pair
!> and n_rows the grid rows of all blocks of the orbit that are contracted.
!> \param ri_rs_kp ...
!> \param a First AO atom of the block.
!> \param b Second AO atom of the block.
!> \param n_rows Grid rows that are contracted, summed over all kept blocks of the orbit.
!> \return ...
! **************************************************************************************************
   FUNCTION flops_of_integral_block(ri_rs_kp, a, b, n_rows) RESULT(flops)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: a, b
      INTEGER(int_8), INTENT(IN)                         :: n_rows
      REAL(dp)                                           :: flops

      INTEGER                                            :: atom, i
      REAL(dp)                                           :: primitives(2)

      DO i = 1, 2
         atom = MERGE(a, b, i == 1)
         ASSOCIATE (basis => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(atom)% &
                                                         atomic_kind%kind_number)%gto_basis_set)
            primitives(i) = REAL(SUM(basis%npgf(1:basis%nset)*basis%nsgf_set(1:basis%nset)), dp)/REAL(basis%nsgf, dp)
         END ASSOCIATE
      END DO
      flops = REAL(nsgf_atom(ri_rs_kp, a)*nsgf_atom(ri_rs_kp, b), dp)* &
              (integral_cost_per_primitive_pair*primitives(1)*primitives(2) + REAL(n_rows, dp))

   END FUNCTION flops_of_integral_block

! **************************************************************************************************
!> \brief Number of whole grid rows per message, including at least one row even if it exceeds the target.
!> \param n_rows Maximum number of rows to transfer.
!> \param row_bytes Bytes per row across all destinations.
!> \return Number of rows per chunk.
! **************************************************************************************************
   PURE INTEGER FUNCTION d_lP_chunk_rows(n_rows, row_bytes) RESULT(rows)
      INTEGER, INTENT(IN)                                :: n_rows
      REAL(dp), INTENT(IN)                               :: row_bytes

      rows = MAX(1, MIN(n_rows, INT(message_chunk_GB*bytes_per_GB/MAX(1.0_dp, row_bytes))))
   END FUNCTION d_lP_chunk_rows

! **************************************************************************************************
!> \brief The smallest rank group (consecutive ranks) whose largest range of grid rows fits into the
!>        available memory after the RI-RS reserve.
!>        The rank at position t of the group holds the grid rows row_bounds(t) + 1, ...,
!>        row_bounds(t + 1), consecutive rows with an equal share of the estimated cost, and in
!>        every OpenMP thread the integral buffers of one RI atom. If no group fits, the group
!>        with the least memory per rank is taken.
!> \param ri_rs_kp ...
!> \param estimated_cost_of_row Estimated cost of every grid row.
!> \param n_folded Number of stored translation slots.
!> \param norm_bytes Storage of AO and shell norms and thread workspace per grid row, in bytes.
!> \param buffer_GB Pair data, shared rotations and fixed thread buffers per rank [GB].
!> \param budget_GB Per-rank budget left after setup [GB].
!> \param n_ranks_per_group Ranks per rank group.
!> \param row_bounds Grid rows of the ranks of a group, indexed 0, ..., n_ranks_per_group.
!> \param peak_GB Estimated peak workspace for the selected group [GB].
! **************************************************************************************************
   SUBROUTINE rank_group_size_and_grid_rows_per_rank(ri_rs_kp, estimated_cost_of_row, n_folded, norm_bytes, buffer_GB, &
                                                     budget_GB, n_ranks_per_group, row_bounds, peak_GB)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: estimated_cost_of_row(:)
      INTEGER, INTENT(IN)                                :: n_folded
      REAL(dp), INTENT(IN)                               :: norm_bytes(:), buffer_GB, budget_GB
      INTEGER, INTENT(OUT)                               :: n_ranks_per_group
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: row_bounds(:)
      REAL(dp), INTENT(OUT)                              :: peak_GB

      INTEGER                                            :: chunk_rows, first, il, last, max_rows, &
                                                            n_l, n_trial, num_pe, output_rows, t
      INTEGER, ALLOCATABLE                               :: trial_row_bounds(:)
      REAL(dp)                                           :: cost_of_all_rows, cost_up_to_row, &
                                                            gather_GB, rank_GB, reduction_GB, &
                                                            row_bytes, scratch_GB

      num_pe = ri_rs_kp%ri_rs%para_env%num_pe
      n_l = ri_rs_kp%ri_rs%n_grid_points
      output_rows = (n_l + num_pe - 1)/num_pe
      row_bytes = real_bytes*REAL(ri_rs_kp%n_RI, dp)*n_folded
      cost_of_all_rows = SUM(estimated_cost_of_row)
      peak_GB = HUGE(1.0_dp)
      DO n_trial = 1, num_pe
         IF (MODULO(num_pe, n_trial) /= 0) CYCLE
         ! The rank at position t - 1 ends at the first row where the cost up to the row reaches t/n_trial of the
         ! cost of all rows
         ALLOCATE (trial_row_bounds(0:n_trial))
         trial_row_bounds(:) = n_l
         trial_row_bounds(0) = 0
         cost_up_to_row = 0.0_dp
         t = 1
         DO il = 1, n_l
            cost_up_to_row = cost_up_to_row + estimated_cost_of_row(il)
            DO WHILE (t < n_trial)
               IF (cost_up_to_row < cost_of_all_rows*REAL(t, dp)/REAL(n_trial, dp)) EXIT
               trial_row_bounds(t) = il
               t = t + 1
            END DO
         END DO
         ! The AO norms and thread buffers are released before the reduction and gather.
         ! The gather holds the output rows, one send chunk per peer and one receive chunk.
         ! The widest row range need not have the largest shell cache.
         max_rows = 0
         scratch_GB = 0.0_dp
         DO t = 1, n_trial
            first = trial_row_bounds(t - 1) + 1
            last = trial_row_bounds(t)
            max_rows = MAX(max_rows, last - first + 1)
            scratch_GB = MAX(scratch_GB, (row_bytes*(last - first + 1) + SUM(norm_bytes(first:last)))/bytes_per_GB)
         END DO
         reduction_GB = 0.0_dp
         IF (n_trial < num_pe) THEN
            reduction_GB = row_bytes*d_lP_chunk_rows(MIN(max_rows, output_rows*n_trial), row_bytes)/bytes_per_GB
         END IF
         chunk_rows = d_lP_chunk_rows(output_rows, row_bytes*n_trial)
         gather_GB = row_bytes*(output_rows + REAL(n_trial + 1, dp)*chunk_rows)/bytes_per_GB
         rank_GB = MAX(buffer_GB + scratch_GB, row_bytes*max_rows/bytes_per_GB + MAX(reduction_GB, gather_GB))
         IF (rank_GB < peak_GB) THEN
            peak_GB = rank_GB
            n_ranks_per_group = n_trial
            CALL MOVE_ALLOC(trial_row_bounds, row_bounds)
         ELSE
            DEALLOCATE (trial_row_bounds)
         END IF
         IF (rank_GB <= budget_GB) RETURN
      END DO

   END SUBROUTINE rank_group_size_and_grid_rows_per_rank

! **************************************************************************************************
!> \brief Symmetry-unique blocks of this rank group and their positions in it. All ranks assign the
!>        blocks of all ranks in the same way: the blocks of each RI-atom kind in the order of
!>        decreasing flops, each to the rank group with the smallest flops of the kind so far (the
!>        first such group), so every rank group gets the same flops of every kind up to about one
!>        block; blocks without flops are dropped. All ranks of a rank group receive the blocks of
!>        the rank group. The position of a block is the fraction of the flops of its kind in the
!>        rank group, in the order of the codes, up to the middle of the block
!>        (reference_ri_sets_of_block).
!> \param ri_rs_kp ...
!> \param group Space group of the crystal.
!> \param n_ranks_per_group Ranks per rank group, consecutive ranks.
!> \param codes Symmetry-unique blocks of this rank (unique_integral_blocks_of_rank).
!> \param flops Estimated flops of these blocks (flops_of_integral_block).
!> \param codes_of_rank_group Sorted codes of the blocks of the rank group of this rank.
!> \param position_in_rank_group Position of every block, in [0, 1).
!> \param largest_first Indices of the blocks in the order of decreasing flops, the order of the
!>        loop over the blocks.
! **************************************************************************************************
   SUBROUTINE unique_integral_blocks_of_rank_group(ri_rs_kp, group, n_ranks_per_group, codes, flops, &
                                                   codes_of_rank_group, position_in_rank_group, &
                                                   largest_first)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER, INTENT(IN)                                :: n_ranks_per_group
      INTEGER(int_8), INTENT(IN)                         :: codes(:)
      REAL(dp), INTENT(IN)                               :: flops(:)
      INTEGER(int_8), ALLOCATABLE, INTENT(OUT)           :: codes_of_rank_group(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: position_in_rank_group(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: largest_first(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'unique_integral_blocks_of_rank_group'

      INTEGER                                            :: block(9), handle, i, i_order, ikind, &
                                                            n_all, n_of_rank, n_of_rank_group, &
                                                            n_rank_groups, offset_of_rank
      INTEGER, ALLOCATABLE :: all_largest_first(:), block_count(:), block_offset(:), &
         code_order(:), group_of_all_blocks(:), kind_of_all_blocks(:), kind_of_block(:), &
         kind_of_received_block(:), rank_group_of_block(:)
      REAL(dp), ALLOCATABLE :: flops_of_all_blocks(:), flops_of_group(:, :), flops_of_kind(:), &
         flops_of_kind_before_block(:), flops_received(:), minus_flops(:)

      CALL timeset(routineN, handle)

      n_rank_groups = ri_rs_kp%ri_rs%para_env%num_pe/n_ranks_per_group
      n_of_rank = SIZE(codes)
      ALLOCATE (kind_of_block(n_of_rank), rank_group_of_block(n_of_rank))
      DO i = 1, n_of_rank
         block = decode_integral_block(group, codes(i))
         kind_of_block(i) = ri_rs_kp%ri_rs%particle_set(block(6))%atomic_kind%kind_number
      END DO
      ALLOCATE (block_count(ri_rs_kp%ri_rs%para_env%num_pe), &
                block_offset(ri_rs_kp%ri_rs%para_env%num_pe))
      CALL ri_rs_kp%ri_rs%para_env%allgather(n_of_rank, block_count)
      block_offset(1) = 0
      DO i = 2, SIZE(block_count)
         block_offset(i) = block_offset(i - 1) + block_count(i - 1)
      END DO
      n_all = SUM(block_count)
      ALLOCATE (flops_of_all_blocks(n_all), kind_of_all_blocks(n_all), minus_flops(n_all), &
                all_largest_first(n_all), group_of_all_blocks(n_all), &
                flops_of_group(0:n_rank_groups - 1, SIZE(ri_rs_kp%ri_rs%basis_set_RI)))
      CALL ri_rs_kp%ri_rs%para_env%allgatherv(flops, flops_of_all_blocks, block_count, block_offset)
      CALL ri_rs_kp%ri_rs%para_env%allgatherv(kind_of_block, kind_of_all_blocks, block_count, &
                                              block_offset)
      minus_flops(:) = -flops_of_all_blocks
      IF (n_all > 0) CALL sort(minus_flops, n_all, all_largest_first)
      flops_of_group(:, :) = 0.0_dp
      DO i_order = 1, n_all
         i = all_largest_first(i_order)
         ikind = kind_of_all_blocks(i)
         group_of_all_blocks(i) = MINLOC(flops_of_group(:, ikind), DIM=1) - 1
         flops_of_group(group_of_all_blocks(i), ikind) = &
            flops_of_group(group_of_all_blocks(i), ikind) + flops_of_all_blocks(i)
      END DO
      offset_of_rank = block_offset(ri_rs_kp%ri_rs%para_env%mepos + 1)
      rank_group_of_block(:) = group_of_all_blocks(offset_of_rank + 1:offset_of_rank + n_of_rank)

      ! Every block with flops goes to all ranks of its rank group
      CALL send_block_codes_to_ranks(ri_rs_kp, PACK(codes, flops > 0.0_dp), &
                                     PACK(rank_group_of_block*n_ranks_per_group, flops > 0.0_dp), n_ranks_per_group, &
                                     codes_of_rank_group, PACK(flops, flops > 0.0_dp), flops_received)

      n_of_rank_group = SIZE(codes_of_rank_group)
      DEALLOCATE (minus_flops)
      ALLOCATE (code_order(n_of_rank_group), minus_flops(n_of_rank_group), largest_first(n_of_rank_group))
      IF (n_of_rank_group > 0) CALL sort(codes_of_rank_group, n_of_rank_group, code_order)
      ALLOCATE (position_in_rank_group(n_of_rank_group), kind_of_received_block(n_of_rank_group), &
                flops_of_kind(SIZE(ri_rs_kp%ri_rs%basis_set_RI)), &
                flops_of_kind_before_block(SIZE(ri_rs_kp%ri_rs%basis_set_RI)))
      flops_of_kind(:) = 0.0_dp
      DO i = 1, n_of_rank_group
         block = decode_integral_block(group, codes_of_rank_group(i))
         kind_of_received_block(i) = ri_rs_kp%ri_rs%particle_set(block(6))%atomic_kind%kind_number
         flops_of_kind(kind_of_received_block(i)) = flops_of_kind(kind_of_received_block(i)) + &
                                                    flops_received(code_order(i))
      END DO
      flops_of_kind_before_block(:) = 0.0_dp
      DO i = 1, n_of_rank_group
         ikind = kind_of_received_block(i)
         position_in_rank_group(i) = (flops_of_kind_before_block(ikind) + &
                                      0.5_dp*flops_received(code_order(i)))/flops_of_kind(ikind)
         flops_of_kind_before_block(ikind) = flops_of_kind_before_block(ikind) + &
                                             flops_received(code_order(i))
      END DO
      minus_flops(:) = -flops_received(code_order)
      IF (n_of_rank_group > 0) CALL sort(minus_flops, n_of_rank_group, largest_first)

      CALL timestop(handle)

   END SUBROUTINE unique_integral_blocks_of_rank_group

! **************************************************************************************************
!> \brief The distinct blocks of the orbit of a symmetry-unique block: g(block) and g(block) with exchanged AO
!> atoms (block_with_exchanged_ao_atoms) for all space-group operations g, sorted by their codes.
!> \param group Space group of the crystal.
!> \param code Code of the symmetry-unique block.
!> \param n_orbit_blocks Number of distinct blocks.
!> \param orbit_block The blocks, orbit_block(:, 1:n_orbit_blocks).
!> \param inverse Inverse operations for callers requiring return maps.
!> \param maps First operation back to the representative before and after AO exchange.
! **************************************************************************************************
   SUBROUTINE distinct_integral_blocks_of_orbit(group, code, n_orbit_blocks, orbit_block, inverse, maps)
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER(int_8), INTENT(IN)                         :: code
      INTEGER, INTENT(OUT)                               :: n_orbit_blocks
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: orbit_block(:, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: inverse(:)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: maps(:, :)

      INTEGER                                            :: first, g, i, j, n, op, sgn, unique(9)
      INTEGER, DIMENSION(9, 2*group%n_op)                :: transformed
      INTEGER, DIMENSION(2*group%n_op)                   :: order
      INTEGER(int_8), DIMENSION(2*group%n_op)            :: transformed_code

      unique = decode_integral_block(group, code)
      n = 0
      DO sgn = 1, -1, -2
         DO g = 1, group%n_op
            n = n + 1
            transformed(:, n) = transformed_block(group, g, unique)
            IF (sgn < 0) transformed(:, n) = block_with_exchanged_ao_atoms(transformed(:, n))
            transformed_code(n) = block_code(group, transformed(:, n))
         END DO
      END DO
      CALL sort(transformed_code, n, order)
      ALLOCATE (orbit_block(9, n))
      IF (PRESENT(maps)) ALLOCATE (maps(2, n))
      n_orbit_blocks = 0
      first = 1
      DO i = 1, n
         IF (i < n) THEN
            IF (transformed_code(i) == transformed_code(i + 1)) CYCLE
         END IF
         n_orbit_blocks = n_orbit_blocks + 1
         orbit_block(:, n_orbit_blocks) = transformed(:, order(first))
         IF (PRESENT(maps)) THEN
            ! Exchange commutes with the group action. Among equal images take
            ! the earliest inverse of each sign, independent of the sort order.
            maps(:, n_orbit_blocks) = HUGE(0)
            DO j = first, i
               g = order(j)
               op = 1 + (g - 1)/group%n_op
               maps(op, n_orbit_blocks) = MIN(maps(op, n_orbit_blocks), inverse(g - (op - 1)*group%n_op))
            END DO
            ASSOCIATE (direct => maps(1, n_orbit_blocks), exchanged => maps(2, n_orbit_blocks))
               IF (direct == HUGE(0)) direct = -exchanged
               IF (exchanged == HUGE(0)) exchanged = -direct
            END ASSOCIATE
         END IF
         first = i + 1
      END DO

   END SUBROUTINE distinct_integral_blocks_of_orbit

! **************************************************************************************************
!> \brief Blocks of the orbit of a symmetry-unique block (distinct_integral_blocks_of_orbit) with a pair that has segments
!> within the cutoff of the RI centre and an envelope bound above the threshold; the bound depends only on the
!> geometry and is the same for all blocks of the orbit.
!> \param ri_rs_kp ...
!> \param group Space group of the crystal.
!> \param code Code of the symmetry-unique block.
!> \param pairs Pair data of all pairs (a 0, b S').
!> \param pair_code Sorted codes of the AO pairs and their original indices.
!> \param cell_of_T Index of cell T in cells_R_d_lP, zero if absent.
!> \param cell_shift cell_of_T(T - cell_shift) is the index of cell T.
!> \param ri_centers Centers of RI atom c in cell T, ri_centers(:, c, T).
!> \param cutoffs d_lP cutoff radius of every RI atom.
!> \param ri_bound Kmax times the largest column sum of |U| of every atom (integral_bounds).
!> \param ri_envelope (exponent, prefactor) of the RI primitives of all atoms (primitive_envelopes).
!> \param ri_first First RI primitive of each atom.
!> \param atom_position Atom positions in cell 0.
!> \param threshold Products ϕ_μ ϕ_ν (μ0 νS'|P T') below it are skipped.
!> \param n_kept Number of blocks kept.
!> \param kept_block The blocks (a, b, S', c, T'), kept_block(:, 1:n_kept).
!> \param kept_pair Index in pairs of the pair (a 0, b S') of each kept block.
!> \param max_ao_product_of_kept_block Largest AO product of the segments needing each kept block.
!> \param n_rows Grid rows of these segments, summed over the kept blocks.
!> \param inverse Inverse space-group operations.
!> \param kept_op Signed return operation of each kept block.
! **************************************************************************************************
   SUBROUTINE kept_blocks_of_orbit(ri_rs_kp, group, code, pairs, pair_code, cell_of_T, cell_shift, ri_centers, &
                                   cutoffs, ri_bound, ri_envelope, ri_first, atom_position, threshold, n_kept, &
                                   kept_block, kept_pair, max_ao_product_of_kept_block, n_rows, inverse, kept_op)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER(int_8), INTENT(IN)                         :: code
      TYPE(analytic_pair_type), INTENT(IN)               :: pairs(:)
      TYPE(pair_lookup_type), INTENT(IN)                 :: pair_code
      INTEGER, INTENT(IN)                                :: cell_of_T(:, :, :), cell_shift(3)
      REAL(dp), INTENT(IN)                               :: ri_centers(:, :, :), cutoffs(:), &
                                                            ri_bound(:), ri_envelope(:, :)
      INTEGER, INTENT(IN)                                :: ri_first(:)
      REAL(dp), INTENT(IN)                               :: atom_position(:, :), threshold
      INTEGER, INTENT(OUT)                               :: n_kept
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: kept_block(:, :), kept_pair(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT) :: max_ao_product_of_kept_block(:)
      INTEGER(int_8), INTENT(OUT)                        :: n_rows
      INTEGER, INTENT(IN), OPTIONAL                      :: inverse(:)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: kept_op(:)

      INTEGER                                            :: hi, i, i_pair, lo, n_orbit_blocks, &
                                                            n_seg_needing
      INTEGER(int_8)                                     :: key
      INTEGER, ALLOCATABLE                               :: cell_T_of_seg(:), maps(:, :), &
                                                            orbit_block(:, :), seg_needing(:)
      REAL(dp)                                           :: envelope_bound_of_orbit, max_ao_product

      IF (PRESENT(kept_op)) THEN
         CALL distinct_integral_blocks_of_orbit(group, code, n_orbit_blocks, orbit_block, inverse, maps)
         ALLOCATE (kept_op(n_orbit_blocks))
      ELSE
         CALL distinct_integral_blocks_of_orbit(group, code, n_orbit_blocks, orbit_block)
      END IF
      ALLOCATE (kept_block(9, n_orbit_blocks), kept_pair(n_orbit_blocks), max_ao_product_of_kept_block(n_orbit_blocks))
      n_kept = 0
      n_rows = 0
      ! Negative until it is computed for the first block with segments
      envelope_bound_of_orbit = -1.0_dp
      DO i = 1, n_orbit_blocks
         ASSOCIATE (block => orbit_block(:, i), ri_atom => orbit_block(6, i))
            ! Pair (a 0, b S') of the block: the pair code is the block code with c = 1 and T' = 0
            key = block_code(group, [block(1:5), 1, 0, 0, 0])
            lo = 1
            hi = SIZE(pairs)
            DO WHILE (lo <= hi)
               i_pair = lo + (hi - lo)/2
               IF (pair_code%code(i_pair) == key) EXIT
               IF (pair_code%code(i_pair) < key) THEN
                  lo = i_pair + 1
               ELSE
                  hi = i_pair - 1
               END IF
            END DO
            IF (lo > hi) CYCLE
            i_pair = pair_code%index(i_pair)
            CALL segments_needing_block(pairs(i_pair), ri_atom, block(7:9), cell_of_T, cell_shift, ri_centers, cutoffs, &
                                        ri_bound, threshold, n_seg_needing, seg_needing, cell_T_of_seg)
            IF (n_seg_needing == 0) CYCLE
            IF (envelope_bound_of_orbit < 0.0_dp) THEN
               envelope_bound_of_orbit = envelope_bound(pairs(i_pair)%pair_envelope, &
                                                        ri_envelope(:, ri_first(ri_atom):ri_first(ri_atom + 1) - 1), &
                                                        atom_position(:, ri_atom) + &
                                                        MATMUL(ri_rs_kp%ri_rs%cell%hmat, &
                                                               REAL(block(7:9), dp)), &
                                                        ri_rs_kp%ri_rs%ri_metric%omega)
            END IF
            max_ao_product = MAXVAL(pairs(i_pair)%seg_amax(seg_needing(1:n_seg_needing)))
            IF (envelope_bound_of_orbit*max_ao_product <= threshold) CYCLE
            n_kept = n_kept + 1
            kept_block(:, n_kept) = block
            kept_pair(n_kept) = i_pair
            IF (PRESENT(kept_op)) kept_op(n_kept) = maps(1, i)
            max_ao_product_of_kept_block(n_kept) = max_ao_product
            n_rows = n_rows + SUM(pairs(i_pair)%seg_n_rows(seg_needing(1:n_seg_needing)))
         END ASSOCIATE
      END DO

   END SUBROUTINE kept_blocks_of_orbit

! **************************************************************************************************
!> \brief First and last function of every angular-momentum block of the basis of an atom, in the order of the
!> functions of the atom.
!> \param basis Basis set of the atom.
!> \param l_block_range l_block_range(1:2, i): first and last function of angular-momentum block i.
! **************************************************************************************************
   SUBROUTINE function_ranges_of_l_blocks(basis, l_block_range)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: l_block_range(:, :)

      INTEGER                                            :: i, i_l_block, iset

      ALLOCATE (l_block_range(2, SUM(basis%nshell(1:basis%nset))))
      i = 0
      DO iset = 1, basis%nset
         DO i_l_block = 1, basis%nshell(iset)
            i = i + 1
            l_block_range(:, i) = [basis%first_sgf(i_l_block, iset), basis%last_sgf(i_l_block, iset)]
         END DO
      END DO

   END SUBROUTINE function_ranges_of_l_blocks

! **************************************************************************************************
!> \brief Allocate reusable screening and contraction buffers for one thread.
!> \param batch Thread workspace.
!> \param n_rows Number of grid rows on this rank.
!> \param n_ao Maximum number of AOs per atom.
!> \param n_shells Maximum number of shells per atom.
!> \param n_P Maximum number of contracted RI functions per atom.
! **************************************************************************************************
   SUBROUTINE create_contraction_batch(batch, n_rows, n_ao, n_shells, n_P)
      TYPE(contraction_batch_type), INTENT(OUT)          :: batch
      INTEGER, INTENT(IN)                                :: n_rows, n_ao, n_shells, n_P

      INTEGER                                            :: n_pairs, n_words

      n_pairs = n_shells**2
      n_words = (n_pairs + mask_bits - 1)/mask_bits
      ALLOCATE (batch%mask(n_words), batch%group_mask(n_words, max_batch_rows), &
                batch%row_order(n_rows), batch%last_pair(n_rows), batch%pair_order(n_pairs), &
                batch%product_end(0:n_pairs), batch%counts(0:n_pairs), &
                batch%norm_1(n_rows, n_shells), batch%norm_2(n_rows, n_shells), &
                batch%row_mask(n_words, n_rows), batch%batch_row_mask(n_words, max_batch_rows), &
                batch%mu(n_ao**2), batch%nu(n_ao**2), batch%product_index(n_ao**2), &
                batch%ao_1(max_batch_rows*n_ao), batch%ao_2(max_batch_rows*n_ao), &
                batch%rotated(max_batch_rows*n_ao), batch%values(n_P, max_batch_rows))
   END SUBROUTINE create_contraction_batch

! **************************************************************************************************
!> \brief Screen a segment before combining its rows with other segments.
!> \param batch Thread workspace, returns the row order and the retained shell pairs.
!> \param image_1 First AO image.
!> \param image_2 Second AO image.
!> \param rows_1 Rows in the first image.
!> \param rows_2 Rows in the second image.
!> \param range_1 AO ranges of the first atom's shells.
!> \param range_2 AO ranges of the second atom's shells.
!> \param bound Integral bound for each shell pair.
!> \param threshold Screening threshold.
!> \param n_active Number of rows that need at least one shell pair.
! **************************************************************************************************
   SUBROUTINE screen_segment(batch, image_1, image_2, rows_1, rows_2, range_1, range_2, bound, threshold, n_active)
      TYPE(contraction_batch_type), INTENT(INOUT)        :: batch
      TYPE(ao_image_type), INTENT(IN)                    :: image_1, image_2
      INTEGER, INTENT(IN)                                :: rows_1(:), rows_2(:), range_1(:, :), &
                                                            range_2(:, :)
      REAL(dp), INTENT(IN)                               :: bound(:), threshold
      INTEGER, INTENT(OUT)                               :: n_active

      INTEGER                                            :: i, j, n, pair, row, word
      LOGICAL                                            :: needed

      n = SIZE(rows_1)
      DO i = 1, SIZE(range_1, 2)
         DO row = 1, n
            batch%norm_1(row, i) = image_1%shell_norm(rows_1(row), i)
         END DO
      END DO
      DO j = 1, SIZE(range_2, 2)
         DO row = 1, n
            batch%norm_2(row, j) = image_2%shell_norm(rows_2(row), j)
         END DO
      END DO

      batch%row_mask(:, :n) = 0_int_8
      IF (n > min_chunk_rows) THEN
         CALL order_shell_pairs(batch%norm_1(:n, :SIZE(range_1, 2)), batch%norm_2(:n, :SIZE(range_2, 2)), &
                                range_1, range_2, bound, threshold, batch%counts, batch%pair_order, batch%product_end, &
                                batch%last_pair, batch%row_order, n_active, batch%row_mask)
         RETURN
      END IF

      ! A short segment always forms one chunk. The DGEMM of its active rows holds the union of the shell
      ! pairs needed anywhere in this segment; every row contributes only the pairs of its own row mask.
      batch%mask(:) = 0_int_8
      batch%row_order(:n) = 0
      pair = 0
      DO j = 1, SIZE(range_2, 2)
         DO i = 1, SIZE(range_1, 2)
            pair = pair + 1
            needed = .FALSE.
            word = (pair - 1)/mask_bits + 1
            DO row = 1, n
               IF (batch%norm_1(row, i)*batch%norm_2(row, j)*bound(pair) > threshold) THEN
                  batch%row_order(row) = 1
                  batch%row_mask(word, row) = IBSET(batch%row_mask(word, row), MOD(pair - 1, mask_bits))
                  needed = .TRUE.
               END IF
            END DO
            IF (needed) batch%mask(word) = IBSET(batch%mask(word), MOD(pair - 1, mask_bits))
         END DO
      END DO
      n_active = 0
      DO row = 1, n
         IF (batch%row_order(row) == 0) CYCLE
         n_active = n_active + 1
         batch%row_order(n_active) = row
      END DO
   END SUBROUTINE screen_segment

! **************************************************************************************************
!> \brief Select a prefix of the sorted shell pairs for one chunk of a long segment.
!> \param batch Screening data and the resulting shell pair mask.
!> \param first First row in the sorted list.
!> \param n_active Number of retained rows in this segment.
!> \param n_chunk Number of rows sharing this prefix.
! **************************************************************************************************
   SUBROUTINE select_row_chunk(batch, first, n_active, n_chunk)
      TYPE(contraction_batch_type), INTENT(INOUT)        :: batch
      INTEGER, INTENT(IN)                                :: first, n_active
      INTEGER, INTENT(OUT)                               :: n_chunk

      INTEGER                                            :: i, last, n_products, pair, word

      ! Keep the original chunk boundaries, including the minimum length and
      ! the three-quarter test on AO product counts, before grouping chunks.
      last = batch%last_pair(batch%row_order(first))
      n_products = batch%product_end(last)
      n_chunk = MIN(min_chunk_rows, n_active - first + 1)
      DO WHILE (n_chunk < max_batch_rows .AND. first + n_chunk <= n_active)
         i = batch%row_order(first + n_chunk)
         IF (4*batch%product_end(batch%last_pair(i)) < 3*n_products) EXIT
         n_chunk = n_chunk + 1
      END DO
      batch%mask(:) = 0_int_8
      DO i = 1, last
         pair = batch%pair_order(i) - 1
         word = pair/mask_bits + 1
         batch%mask(word) = IBSET(batch%mask(word), MOD(pair, mask_bits))
      END DO
   END SUBROUTINE select_row_chunk

! **************************************************************************************************
!> \brief Gather rows and record which chunks can share a packed integral matrix.
!> \param batch Current batch.
!> \param image_1 First AO image.
!> \param image_2 Second AO image.
!> \param grid Grid points of the segment.
!> \param rows_1 Corresponding rows in the first image.
!> \param rows_2 Corresponding rows in the second image.
!> \param rows Selected row indices in this chunk.
!> \param slot Signed translation slot.
! **************************************************************************************************
   SUBROUTINE append_row_chunk(batch, image_1, image_2, grid, rows_1, rows_2, rows, slot)
      TYPE(contraction_batch_type), INTENT(INOUT)        :: batch
      TYPE(ao_image_type), INTENT(IN)                    :: image_1, image_2
      INTEGER, INTENT(IN)                                :: grid(:), rows_1(:), rows_2(:), rows(:), &
                                                            slot

      INTEGER                                            :: chunk, group, i, offset, row

      DO group = 1, batch%n_groups
         IF (ALL(batch%group_mask(:, group) == batch%mask)) EXIT
      END DO
      IF (group > batch%n_groups) THEN
         batch%n_groups = group
         batch%group_mask(:, group) = batch%mask
      END IF
      chunk = batch%n_chunks + 1
      batch%n_chunks = chunk
      batch%group(chunk) = group
      batch%slot(chunk) = slot
      offset = batch%n_rows
      batch%n_rows = offset + SIZE(rows)
      batch%chunk_end(chunk) = batch%n_rows
      batch%grid_row(offset + 1:batch%n_rows) = grid(rows)
      DO i = 1, SIZE(image_1%primary, 2)
         DO row = 1, SIZE(rows)
            batch%ao_1((i - 1)*max_batch_rows + offset + row) = image_1%primary(rows_1(rows(row)), i)
         END DO
      END DO
      batch%batch_row_mask(:, offset + 1:batch%n_rows) = batch%row_mask(:, rows)
      DO i = 1, SIZE(image_2%primary, 2)
         DO row = 1, SIZE(rows)
            batch%ao_2((i - 1)*max_batch_rows + offset + row) = image_2%primary(rows_2(rows(row)), i)
         END DO
      END DO
   END SUBROUTINE append_row_chunk

! **************************************************************************************************
!> \brief Add Σ_(μ' ν') fac ϕ'_μ'(r_l) ϕ'_ν'(r_l) (μ' ν'|P) to d_lP at the selected grid rows.
!> Rows of one integral block with the same retained shell pairs share one DGEMM.
!> Each row contributes with its translation sign to the slot and without it to the separate Γ sum, if present.
!> \param batch Per-thread workspace, emptied on return.
!> \param basis_1 First AO basis.
!> \param basis_2 Second AO basis.
!> \param rotation Adjoint rotation into the reference frame, absent for translations.
!> \param range_1 AO ranges of the first atom's shells.
!> \param range_2 AO ranges of the second atom's shells.
!> \param fac Exchange multiplicity of the AO pair.
!> \param integrals Integrals indexed by AO product and contracted RI function.
!> \param n_RI Total number of RI functions.
!> \param first_col First RI function of this atom.
!> \param first_row First grid row owned by this rank.
!> \param locks Locks for translation slots and optional Gamma contributions.
!> \param accumulator Contributions indexed by RI function within slot and grid row.
!> \param gamma_lock Lock for this RI atom in the separate Gamma sum, or zero.
! **************************************************************************************************
   SUBROUTINE contract_row_batch(batch, basis_1, basis_2, rotation, range_1, range_2, fac, integrals, n_RI, &
                                 first_col, first_row, locks, accumulator, gamma_lock)
      TYPE(contraction_batch_type), INTENT(INOUT), &
         TARGET                                          :: batch
      TYPE(gto_basis_set_type), POINTER                  :: basis_1, basis_2
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: rotation(:, :, :)
      INTEGER, INTENT(IN)                                :: range_1(:, :), range_2(:, :)
      REAL(dp), INTENT(IN)                               :: fac
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: integrals(:, :)
      INTEGER, INTENT(IN)                                :: n_RI, first_col, first_row
      INTEGER(omp_lock_kind), INTENT(INOUT)              :: locks(:)
      REAL(dp), INTENT(INOUT)                            :: accumulator(:, first_row:)
      INTEGER, INTENT(IN)                                :: gamma_lock

      INTEGER :: chunk, group, group_rows(max_batch_rows), i, i_product, j, k, l, mu, n, n_1, n_2, &
         n_group, n_P, n_pair_products, nu, offset, pair, row, slot, start
      REAL(dp)                                           :: slot_sign
      REAL(dp), CONTIGUOUS, POINTER                      :: left(:, :), right(:, :)

      n = batch%n_rows
      IF (n == 0) RETURN
      n_1 = basis_1%nsgf
      n_2 = basis_2%nsgf
      n_P = SIZE(integrals, 2)

      ! Compact the columns to the leading dimension of the rotation. After
      ! rotating the first image its buffer is free for the second result.
      DO i = 2, n_1
         batch%ao_1((i - 1)*n + 1:i*n) = batch%ao_1((i - 1)*max_batch_rows + 1:(i - 1)*max_batch_rows + n)
      END DO
      DO i = 2, n_2
         batch%ao_2((i - 1)*n + 1:i*n) = batch%ao_2((i - 1)*max_batch_rows + 1:(i - 1)*max_batch_rows + n)
      END DO
      IF (ALLOCATED(rotation)) THEN
         CALL rotate_solid_harmonic_index(basis_1, [1, basis_1%nset], rotation, n, n_1, batch%ao_1, batch%rotated)
         CALL rotate_solid_harmonic_index(basis_2, [1, basis_2%nset], rotation, n, n_2, batch%ao_2, batch%ao_1)
         left(1:n, 1:n_1) => batch%rotated(:n*n_1)
         right(1:n, 1:n_2) => batch%ao_1(:n*n_2)
      ELSE
         left(1:n, 1:n_1) => batch%ao_1(:n*n_1)
         right(1:n, 1:n_2) => batch%ao_2(:n*n_2)
      END IF

      start = 1
      DO group = 1, batch%n_groups
         n_group = 0
         DO chunk = 1, batch%n_chunks
            IF (batch%group(chunk) /= group) CYCLE
            DO row = batch%chunk_end(chunk - 1) + 1, batch%chunk_end(chunk)
               n_group = n_group + 1
               group_rows(n_group) = row
               batch%result_row(row) = start + n_group - 1
            END DO
         END DO
         ! Expand the common set in a fixed order, independent of segment frequencies.
         k = 0
         DO j = 1, SIZE(range_2, 2)
            DO i = 1, SIZE(range_1, 2)
               pair = i - 1 + (j - 1)*SIZE(range_1, 2)
               IF (.NOT. BTEST(batch%group_mask(pair/mask_bits + 1, group), MOD(pair, mask_bits))) CYCLE
               DO nu = range_2(1, j), range_2(2, j)
                  DO mu = range_1(1, i), range_1(2, i)
                     k = k + 1
                     batch%mu(k) = mu
                     batch%nu(k) = nu
                     batch%product_index(k) = mu + (nu - 1)*n_1
                  END DO
               END DO
            END DO
         END DO
         IF (k == n_1*n_2) THEN
            ! All products are present. Match the native order of the integrals.
            offset = 0
            DO l = 1, n_group
               row = group_rows(l)
               DO nu = 1, n_2
                  DO mu = 1, n_1
                     batch%products(offset + mu) = fac*left(row, mu)*right(row, nu)
                  END DO
                  offset = offset + n_1
               END DO
            END DO
         ELSE
            DO j = 1, n_P
               DO i = 1, k
                  batch%packed((j - 1)*k + i) = integrals(batch%product_index(i), j)
               END DO
            END DO
            DO l = 1, n_group
               row = group_rows(l)
               DO i = 1, k
                  batch%products((l - 1)*k + i) = fac*left(row, batch%mu(i))*right(row, batch%nu(i))
               END DO
            END DO
         END IF
         ! A shell pair enters a row only if it passes the screening at that row itself, so the result of a row
         ! does not depend on which other rows share its DGEMM.
         i_product = 0
         DO j = 1, SIZE(range_2, 2)
            DO i = 1, SIZE(range_1, 2)
               pair = i - 1 + (j - 1)*SIZE(range_1, 2)
               IF (.NOT. BTEST(batch%group_mask(pair/mask_bits + 1, group), MOD(pair, mask_bits))) CYCLE
               n_pair_products = (range_1(2, i) - range_1(1, i) + 1)*(range_2(2, j) - range_2(1, j) + 1)
               DO l = 1, n_group
                  IF (BTEST(batch%batch_row_mask(pair/mask_bits + 1, group_rows(l)), MOD(pair, mask_bits))) CYCLE
                  IF (k == n_1*n_2) THEN
                     DO nu = range_2(1, j), range_2(2, j)
                        batch%products((l - 1)*k + (nu - 1)*n_1 + range_1(1, i): &
                                       (l - 1)*k + (nu - 1)*n_1 + range_1(2, i)) = 0.0_dp
                     END DO
                  ELSE
                     batch%products((l - 1)*k + i_product + 1:(l - 1)*k + i_product + n_pair_products) = 0.0_dp
                  END IF
               END DO
               i_product = i_product + n_pair_products
            END DO
         END DO
         IF (k == n_1*n_2) THEN
            CALL dgemm('T', 'N', n_P, n_group, k, 1.0_dp, integrals, k, batch%products, k, &
                       0.0_dp, batch%values(1, start), SIZE(batch%values, 1))
         ELSE
            CALL dgemm('T', 'N', n_P, n_group, k, 1.0_dp, batch%packed, k, batch%products, k, &
                       0.0_dp, batch%values(1, start), SIZE(batch%values, 1))
         END IF
         start = start + n_group
      END DO

      ! Restore segment order before adding signed slots. Gamma needs the
      ! unsigned sum of all segments and a single lock per batch.
      DO chunk = 1, batch%n_chunks
         slot = ABS(batch%slot(chunk))
         offset = (slot - 1)*n_RI + first_col - 1
         slot_sign = SIGN(1.0_dp, REAL(batch%slot(chunk), dp))
         CALL omp_set_lock(locks(slot))
         DO row = batch%chunk_end(chunk - 1) + 1, batch%chunk_end(chunk)
            l = batch%grid_row(row)
            accumulator(offset + 1:offset + n_P, l) = accumulator(offset + 1:offset + n_P, l) + &
                                                      slot_sign*batch%values(:n_P, batch%result_row(row))
         END DO
         CALL omp_unset_lock(locks(slot))
      END DO
      IF (gamma_lock > 0) THEN
         offset = SIZE(accumulator, 1) - n_RI + first_col - 1
         CALL omp_set_lock(locks(gamma_lock))
         DO row = 1, n
            l = batch%grid_row(row)
            accumulator(offset + 1:offset + n_P, l) = accumulator(offset + 1:offset + n_P, l) + &
                                                      batch%values(:n_P, batch%result_row(row))
         END DO
         CALL omp_unset_lock(locks(gamma_lock))
      END IF
      batch%n_rows = 0
      batch%n_groups = 0
      batch%n_chunks = 0
   END SUBROUTINE contract_row_batch

! **************************************************************************************************
!> \brief Expand the ordered shell pairs into AO products for derivative contractions.
!> A pair of angular-momentum blocks (one of each atom of the unique block) is needed
!> at a grid row if fac |ϕ'_1(r_l)| |ϕ'_2(r_l)| times the bound of its integrals is above the threshold, with the
!> norms |ϕ'| over the functions of an angular-momentum block. For the derivative of d_lP they include the
!> AO gradients. Order the products by pairs of angular-momentum blocks, the pairs needed at most rows first.
!> Each row contracts products 1, ..., last_product_needed_at_row(row). The rows are ordered by decreasing
!> last_product_needed_at_row.
!> \param norm_1 Norms of the first atom, indexed (row, angular-momentum block).
!> \param norm_2 Norms of the second atom, indexed (row, angular-momentum block).
!> \param l_block_range_1 First and last function of every angular-momentum block of the first atom.
!> \param l_block_range_2 First and last function of every angular-momentum block of the second atom.
!> \param l_block_pair_bound Bound fac |(μ' ν'|P)| of every pair of angular-momentum blocks, index
!>                           i_l_block_1 + (i_l_block_2 - 1) n_l_blocks_1.
!> \param threshold Products ϕ_μ ϕ_ν (μ0 νS'|P T') below it are skipped.
!> \param n_products_kept Number of AO products of the pairs of angular-momentum blocks needed at any row.
!> \param mu_of_product Function μ' of every kept product.
!> \param nu_of_product Function ν' of every kept product.
!> \param last_product_needed_at_row Last kept product needed at every row, zero if the row needs none.
!> \param rows_most_products_first Rows in the order of decreasing last_product_needed_at_row.
!> \param n_rows_with_products Number of rows that need one product or more.
! **************************************************************************************************
   SUBROUTINE order_ao_products_by_rows_needing_them(norm_1, norm_2, l_block_range_1, &
                                                     l_block_range_2, l_block_pair_bound, threshold, n_products_kept, &
                                                     mu_of_product, nu_of_product, last_product_needed_at_row, &
                                                     rows_most_products_first, n_rows_with_products)
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: norm_1(:, :), norm_2(:, :)
      INTEGER, INTENT(IN)                                :: l_block_range_1(:, :), &
                                                            l_block_range_2(:, :)
      REAL(dp), INTENT(IN)                               :: l_block_pair_bound(:), threshold
      INTEGER, INTENT(OUT)                               :: n_products_kept
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: mu_of_product(:), nu_of_product(:), &
                                                            last_product_needed_at_row(:), &
                                                            rows_most_products_first(:)
      INTEGER, INTENT(OUT)                               :: n_rows_with_products

      INTEGER                                            :: i, j, mu, n_pairs, n_products, n_rows, &
                                                            nu, pair, pos
      INTEGER, ALLOCATABLE                               :: counts(:), last_pair(:), pair_order(:), &
                                                            product_end(:)

      n_rows = SIZE(norm_1, 1)
      n_pairs = SIZE(l_block_pair_bound)
      n_products = SUM(l_block_range_1(2, :) - l_block_range_1(1, :) + 1)* &
                   SUM(l_block_range_2(2, :) - l_block_range_2(1, :) + 1)
      ALLOCATE (counts(0:n_pairs), pair_order(n_pairs), product_end(0:n_pairs), last_pair(n_rows), &
                mu_of_product(n_products), nu_of_product(n_products), &
                last_product_needed_at_row(n_rows), rows_most_products_first(n_rows))
      CALL order_shell_pairs(norm_1, norm_2, l_block_range_1, l_block_range_2, l_block_pair_bound, threshold, &
                             counts, pair_order, product_end, last_pair, rows_most_products_first, n_rows_with_products)
      last_product_needed_at_row(:) = product_end(last_pair)
      n_products_kept = 0
      IF (n_rows_with_products == 0) RETURN
      DO pos = 1, last_pair(rows_most_products_first(1))
         pair = pair_order(pos) - 1
         i = MOD(pair, SIZE(norm_1, 2)) + 1
         j = pair/SIZE(norm_1, 2) + 1
         DO nu = l_block_range_2(1, j), l_block_range_2(2, j)
            DO mu = l_block_range_1(1, i), l_block_range_1(2, i)
               n_products_kept = n_products_kept + 1
               mu_of_product(n_products_kept) = mu
               nu_of_product(n_products_kept) = nu
            END DO
         END DO
      END DO
   END SUBROUTINE order_ao_products_by_rows_needing_them

! **************************************************************************************************
!> \brief Order shell pairs by decreasing row count and rows by decreasing required prefix.
!> \param norm_1 First image norms indexed by row and shell.
!> \param norm_2 Second image norms indexed by row and shell.
!> \param range_1 AO ranges of the first atom's shells.
!> \param range_2 AO ranges of the second atom's shells.
!> \param bound Integral bound for each shell pair.
!> \param threshold Screening threshold.
!> \param counts Workspace for shell pair frequencies and row offsets.
!> \param pair_order Shell pairs ordered by decreasing frequency.
!> \param product_end Number of AO products through each retained shell pair.
!> \param last_pair Position of the last shell pair needed by each row, zero for inactive rows.
!> \param row_order Rows ordered by decreasing last pair.
!> \param n_active Number of active rows.
!> \param row_mask For every row, the shell pairs that pass the screening at that row, one bit per pair.
! **************************************************************************************************
   SUBROUTINE order_shell_pairs(norm_1, norm_2, range_1, range_2, bound, threshold, counts, pair_order, &
                                product_end, last_pair, row_order, n_active, row_mask)
      REAL(dp), INTENT(IN)                               :: norm_1(:, :), norm_2(:, :)
      INTEGER, INTENT(IN)                                :: range_1(:, :), range_2(:, :)
      REAL(dp), INTENT(IN)                               :: bound(:), threshold
      INTEGER, CONTIGUOUS, INTENT(OUT)                   :: counts(0:), pair_order(:), &
                                                            product_end(0:), last_pair(:), &
                                                            row_order(:)
      INTEGER, INTENT(OUT)                               :: n_active
      INTEGER(int_8), INTENT(INOUT), OPTIONAL            :: row_mask(:, :)

      INTEGER                                            :: i, j, n_pairs, n_rows, pair, pos, row, &
                                                            word

      n_rows = SIZE(norm_1, 1)
      n_pairs = SIZE(norm_1, 2)*SIZE(norm_2, 2)
      DO j = 1, SIZE(norm_2, 2)
         DO i = 1, SIZE(norm_1, 2)
            pair = i + (j - 1)*SIZE(norm_1, 2)
            counts(pair) = -COUNT(norm_1(:, i)*norm_2(:, j)*bound(pair) > threshold)
         END DO
      END DO
      CALL sort(counts(1:n_pairs), n_pairs, pair_order(:n_pairs))
      last_pair(:n_rows) = 0
      product_end(0) = 0
      DO pos = 1, COUNT(counts(1:n_pairs) < 0)
         pair = pair_order(pos)
         i = MOD(pair - 1, SIZE(norm_1, 2)) + 1
         j = (pair - 1)/SIZE(norm_1, 2) + 1
         word = (pair - 1)/mask_bits + 1
         DO row = 1, n_rows
            IF (norm_1(row, i)*norm_2(row, j)*bound(pair) > threshold) THEN
               last_pair(row) = pos
               IF (PRESENT(row_mask)) row_mask(word, row) = IBSET(row_mask(word, row), MOD(pair - 1, mask_bits))
            END IF
         END DO
         product_end(pos) = product_end(pos - 1) + (range_1(2, i) - range_1(1, i) + 1)*(range_2(2, j) - range_2(1, j) + 1)
      END DO

      ! Count rows by their last pair and fill backwards to preserve ties.
      counts(0:n_pairs) = 0
      DO row = 1, n_rows
         pos = last_pair(row)
         counts(pos) = counts(pos) + 1
      END DO
      n_active = n_rows - counts(0)
      DO pos = n_pairs - 1, 0, -1
         counts(pos) = counts(pos) + counts(pos + 1)
      END DO
      DO row = n_rows, 1, -1
         pos = last_pair(row)
         row_order(counts(pos)) = row
         counts(pos) = counts(pos) - 1
      END DO
   END SUBROUTINE order_shell_pairs

! **************************************************************************************************
!> \brief Sum of the accumulator over the rank groups: the rank that owns a range of the l rows of d_lP receives
!> these rows from the ranks with the same position in the other rank groups, at most message_chunk_GB per
!> reduction. With the same number of these ranks on every node, the rows are first summed on each node and these
!> partial sums are then summed across the nodes: only the part 1/(ranks per node) of the accumulator of a rank
!> leaves its node, instead of all of it.
!> \param ri_rs_kp ...
!> \param same_rank_in_all_groups_comm The ranks with the position of this rank in all rank groups, in the order
!>                                     of the rank groups.
!> \param n_ranks_per_group Ranks per rank group.
!> \param n_folded Number of stored translation slots of d_lP.
!> \param accumulator_rows First and last grid row of the accumulator of this rank.
!> \param accumulator d_lP(P and slot, l); on output summed over the rank groups on the rank that owns row l.
! **************************************************************************************************
   SUBROUTINE sum_accumulator_over_rank_groups(ri_rs_kp, same_rank_in_all_groups_comm, n_ranks_per_group, n_folded, &
                                               accumulator_rows, accumulator)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(mp_comm_type), INTENT(IN)                     :: same_rank_in_all_groups_comm
      INTEGER, INTENT(IN)                                :: n_ranks_per_group, n_folded, &
                                                            accumulator_rows(2)
      REAL(dp), INTENT(INOUT) :: accumulator(:, accumulator_rows(1):)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sum_accumulator_over_rank_groups'

      INTEGER :: first_row, first_row_of_last_rank, handle, i_rank_group, il, last_row, &
         last_row_of_first_rank, last_row_of_reduction, n_l, n_rank_groups, num_pe, &
         ranks_on_node_max, ranks_on_node_min, rows_per_reduction
      INTEGER, ALLOCATABLE                               :: node_index(:), node_leader_index(:)
      TYPE(mp_comm_type)                                 :: node_comm, node_leader_comm

      CALL timeset(routineN, handle)

      n_rank_groups = same_rank_in_all_groups_comm%num_pe
      IF (n_rank_groups > 1) THEN
         n_l = ri_rs_kp%ri_rs%n_grid_points
         num_pe = ri_rs_kp%ri_rs%para_env%num_pe
         ! node_comm: the ranks of same_rank_in_all_groups_comm on the node of this rank; node_leader_comm: the ranks
         ! with the same position on their nodes. node_index and node_leader_index of rank group j are the positions
         ! of its rank in the two communicators.
         CALL node_comm%from_split_type(same_rank_in_all_groups_comm, mp_comm_split_type_shared, &
                                        key=same_rank_in_all_groups_comm%mepos)
         CALL node_leader_comm%from_split(same_rank_in_all_groups_comm, node_comm%mepos, &
                                          key=same_rank_in_all_groups_comm%mepos)
         ALLOCATE (node_index(0:n_rank_groups - 1), node_leader_index(0:n_rank_groups - 1), SOURCE=0)
         node_index(same_rank_in_all_groups_comm%mepos) = node_comm%mepos
         node_leader_index(same_rank_in_all_groups_comm%mepos) = node_leader_comm%mepos
         CALL same_rank_in_all_groups_comm%sum(node_index)
         CALL same_rank_in_all_groups_comm%sum(node_leader_index)
         ranks_on_node_min = node_comm%num_pe
         ranks_on_node_max = node_comm%num_pe
         CALL same_rank_in_all_groups_comm%min(ranks_on_node_min)
         CALL same_rank_in_all_groups_comm%max(ranks_on_node_max)
         rows_per_reduction = d_lP_chunk_rows(n_l, real_bytes*REAL(ri_rs_kp%n_RI, dp)*n_folded)
         DO i_rank_group = 0, n_rank_groups - 1
            ! Rows of d_lP of the ranks of rank group i_rank_group (first row of its first rank to last row of its
            ! last rank) among the rows of the accumulator of this rank
            CALL rows_of_rank(n_l, i_rank_group*n_ranks_per_group, num_pe, first_row, &
                              last_row_of_first_rank)
            CALL rows_of_rank(n_l, (i_rank_group + 1)*n_ranks_per_group - 1, num_pe, &
                              first_row_of_last_rank, last_row)
            first_row = MAX(first_row, accumulator_rows(1))
            last_row = MIN(last_row, accumulator_rows(2))
            DO il = first_row, last_row, rows_per_reduction
               last_row_of_reduction = MIN(last_row, il + rows_per_reduction - 1)
               IF (ranks_on_node_min == ranks_on_node_max) THEN
                  CALL node_comm%sum(accumulator(:, il:last_row_of_reduction), node_index(i_rank_group))
                  IF (node_comm%mepos == node_index(i_rank_group)) THEN
                     CALL node_leader_comm%sum(accumulator(:, il:last_row_of_reduction), &
                                               node_leader_index(i_rank_group))
                  END IF
               ELSE
                  CALL same_rank_in_all_groups_comm%sum(accumulator(:, il:last_row_of_reduction), i_rank_group)
               END IF
            END DO
         END DO
         DEALLOCATE (node_index, node_leader_index)
         CALL node_leader_comm%free()
         CALL node_comm%free()
      END IF

      CALL timestop(handle)

   END SUBROUTINE sum_accumulator_over_rank_groups

! **************************************************************************************************
!> \brief Within the rank group, every rank receives its l rows of d_lP from the ranks of the group that have
!> accumulated them, in the order of the rows, in rounds of at most rows_per_round rows of d_lP per rank, so that
!> no message exceeds message_chunk_GB.
!> \param ri_rs_kp ...
!> \param rank_group_comm The ranks of the rank group of this rank.
!> \param my_rank_group Rank group of this rank, counted from zero.
!> \param row_bounds The rank at position t of the group has accumulated the rows row_bounds(t) + 1, ...,
!>                   row_bounds(t + 1).
!> \param n_folded Number of stored translation slots of d_lP.
!> \param accumulator_rows First and last grid row of the accumulator of this rank.
!> \param accumulator d_lP(P and slot, l), summed over the rank groups.
!> \param d_lP_R d_lP indexed by local point l, RI function P and stored translation slot.
! **************************************************************************************************
   SUBROUTINE gather_d_lP_rows_within_rank_group(ri_rs_kp, rank_group_comm, my_rank_group, row_bounds, n_folded, &
                                                 accumulator_rows, accumulator, d_lP_R)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(mp_comm_type), INTENT(IN)                     :: rank_group_comm
      INTEGER, INTENT(IN)                                :: my_rank_group, row_bounds(0:), n_folded, &
                                                            accumulator_rows(2)
      REAL(dp), INTENT(IN) :: accumulator(:, accumulator_rows(1):)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: d_lP_R(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gather_d_lP_rows_within_rank_group'

      INTEGER :: first_l, first_l_of_round, handle, i_round, i_slot, il, irank, last_l, n_l, &
         n_ranks_per_group, n_RI, n_rounds, n_rows_of_round, n_values_per_row, num_pe, recv_first, &
         recv_last, rows_per_round, send_first, send_last
      INTEGER, ALLOCATABLE                               :: d_lP_rows_of_rank(:, :), recv_counts(:), &
                                                            recv_displ(:), send_counts(:), &
                                                            send_displ(:)
      REAL(dp), ALLOCATABLE                              :: received_rows(:), sent_rows(:)

      CALL timeset(routineN, handle)

      n_l = ri_rs_kp%ri_rs%n_grid_points
      n_RI = ri_rs_kp%n_RI
      num_pe = ri_rs_kp%ri_rs%para_env%num_pe
      n_ranks_per_group = rank_group_comm%num_pe
      n_values_per_row = n_RI*n_folded
      CALL rows_of_rank(n_l, ri_rs_kp%ri_rs%para_env%mepos, num_pe, first_l, last_l)
      ALLOCATE (d_lP_rows_of_rank(2, 0:n_ranks_per_group - 1))
      DO irank = 0, n_ranks_per_group - 1
         CALL rows_of_rank(n_l, my_rank_group*n_ranks_per_group + irank, num_pe, &
                           d_lP_rows_of_rank(1, irank), d_lP_rows_of_rank(2, irank))
      END DO
      rows_per_round = d_lP_chunk_rows((n_l + num_pe - 1)/num_pe, real_bytes*n_values_per_row*n_ranks_per_group)
      ! Number of rounds: the largest number of rows of d_lP of a rank, divided by rows_per_round and rounded up
      n_rounds = (MAXVAL(d_lP_rows_of_rank(2, :) - d_lP_rows_of_rank(1, :)) + rows_per_round)/rows_per_round
      ALLOCATE (send_counts(n_ranks_per_group), send_displ(n_ranks_per_group), recv_displ(n_ranks_per_group), &
                recv_counts(n_ranks_per_group), &
                sent_rows(MAX(1, n_values_per_row*n_ranks_per_group*rows_per_round)), &
                received_rows(MAX(1, n_values_per_row*rows_per_round)))
      ALLOCATE (d_lP_R(last_l - first_l + 1, n_RI, n_folded))
      DO i_round = 0, n_rounds - 1
         first_l_of_round = first_l + i_round*rows_per_round
         n_rows_of_round = MAX(0, MIN(last_l, first_l_of_round + rows_per_round - 1) - first_l_of_round + 1)
         DO irank = 0, n_ranks_per_group - 1
            ! Rows of d_lP of the rank at position irank in this round that this rank has accumulated
            send_first = MAX(d_lP_rows_of_rank(1, irank) + i_round*rows_per_round, accumulator_rows(1))
            send_last = MIN(d_lP_rows_of_rank(1, irank) + (i_round + 1)*rows_per_round - 1, &
                            d_lP_rows_of_rank(2, irank), accumulator_rows(2))
            send_counts(irank + 1) = n_values_per_row*MAX(0, send_last - send_first + 1)
            send_displ(irank + 1) = n_values_per_row*rows_per_round*irank
            DO il = send_first, send_last
               sent_rows(send_displ(irank + 1) + n_values_per_row*(il - send_first) + 1: &
                         send_displ(irank + 1) + n_values_per_row*(il - send_first + 1)) = accumulator(:, il)
            END DO
            ! Rows of d_lP of this rank in this round that the rank at position irank has accumulated
            recv_first = MAX(first_l_of_round, row_bounds(irank) + 1)
            recv_last = MIN(first_l_of_round + rows_per_round - 1, last_l, row_bounds(irank + 1))
            recv_counts(irank + 1) = n_values_per_row*MAX(0, recv_last - recv_first + 1)
            recv_displ(irank + 1) = n_values_per_row*MAX(0, recv_first - first_l_of_round)
         END DO
         CALL rank_group_comm%alltoall(sent_rows, send_counts, send_displ, received_rows, recv_counts, recv_displ)
         ! received_rows holds (P, slot, l) of the rows of this round
         DO il = 1, n_rows_of_round
            DO i_slot = 1, n_folded
               d_lP_R(i_round*rows_per_round + il, :, i_slot) = &
                  received_rows(((il - 1)*n_folded + i_slot - 1)*n_RI + 1:((il - 1)*n_folded + i_slot)*n_RI)
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE gather_d_lP_rows_within_rank_group

! **************************************************************************************************
!> \brief The block (a 0, b S'|c T') with its two AO atoms exchanged: (a 0, b S'|c T') = (b 0, a -S'|c T' - S')
!> by the exchange of μ and ν and the translation by -S'.
!> \param block (a, b, S', c, T')
!> \return (b, a, -S', c, T' - S')
! **************************************************************************************************
   PURE FUNCTION block_with_exchanged_ao_atoms(block) RESULT(exchanged)
      INTEGER, INTENT(IN)                                :: block(9)
      INTEGER                                            :: exchanged(9)

      exchanged = [block(2), block(1), -block(3:5), block(6), block(7:9) - block(3:5)]

   END FUNCTION block_with_exchanged_ao_atoms

! **************************************************************************************************
!> \brief Sends every block code to n_ranks_each consecutive ranks, starting at first_rank of the code, and returns
!> the codes this rank receives from all ranks (in the order of the sending ranks); the flops of the blocks are
!> sent along if given.
!> \param ri_rs_kp ...
!> \param codes Block codes of this rank.
!> \param first_rank First rank (counted from zero) that receives each code.
!> \param n_ranks_each Number of consecutive ranks that receive each code.
!> \param received_codes Codes received by this rank.
!> \param flops Estimated flops of the blocks of codes.
!> \param received_flops Estimated flops of the blocks of received_codes.
! **************************************************************************************************
   SUBROUTINE send_block_codes_to_ranks(ri_rs_kp, codes, first_rank, n_ranks_each, received_codes, flops, &
                                        received_flops)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER(int_8), INTENT(IN)                         :: codes(:)
      INTEGER, INTENT(IN)                                :: first_rank(:), n_ranks_each
      INTEGER(int_8), ALLOCATABLE, INTENT(OUT)           :: received_codes(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: flops(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL       :: received_flops(:)

      INTEGER                                            :: i, irank, n_received, num_pe
      INTEGER(int_8), ALLOCATABLE                        :: codes_received(:), codes_sent(:)
      INTEGER, ALLOCATABLE                               :: n_filled_for_rank(:), recv_count(:), &
                                                            recv_displ(:), send_count(:), &
                                                            send_displ(:)
      REAL(dp), ALLOCATABLE                              :: flops_received(:), flops_sent(:)

      num_pe = ri_rs_kp%ri_rs%para_env%num_pe
      ALLOCATE (send_count(num_pe), recv_count(num_pe), send_displ(num_pe), recv_displ(num_pe), &
                n_filled_for_rank(num_pe))
      send_count = 0
      DO i = 1, SIZE(codes)
         DO irank = first_rank(i) + 1, first_rank(i) + n_ranks_each
            send_count(irank) = send_count(irank) + 1
         END DO
      END DO
      CALL ri_rs_kp%ri_rs%para_env%alltoall(send_count, recv_count, 1)
      send_displ(1) = 0
      recv_displ(1) = 0
      DO irank = 2, num_pe
         send_displ(irank) = send_displ(irank - 1) + send_count(irank - 1)
         recv_displ(irank) = recv_displ(irank - 1) + recv_count(irank - 1)
      END DO
      n_received = SUM(recv_count)
      ALLOCATE (codes_sent(MAX(1, SUM(send_count))), flops_sent(MAX(1, SUM(send_count))), &
                codes_received(MAX(1, n_received)), flops_received(MAX(1, n_received)))
      n_filled_for_rank(:) = send_displ(:)
      DO i = 1, SIZE(codes)
         DO irank = first_rank(i) + 1, first_rank(i) + n_ranks_each
            n_filled_for_rank(irank) = n_filled_for_rank(irank) + 1
            codes_sent(n_filled_for_rank(irank)) = codes(i)
            IF (PRESENT(flops)) flops_sent(n_filled_for_rank(irank)) = flops(i)
         END DO
      END DO
      CALL ri_rs_kp%ri_rs%para_env%alltoall(codes_sent, send_count, send_displ, codes_received, &
                                            recv_count, recv_displ)
      ALLOCATE (received_codes(n_received))
      received_codes(:) = codes_received(1:n_received)
      IF (PRESENT(flops)) THEN
         CALL ri_rs_kp%ri_rs%para_env%alltoall(flops_sent, send_count, send_displ, flops_received, &
                                               recv_count, recv_displ)
         ALLOCATE (received_flops(n_received))
         received_flops(:) = flops_received(1:n_received)
      END IF

   END SUBROUTINE send_block_codes_to_ranks

! **************************************************************************************************
!> \brief Reference RI sets held by the rank at position rank_in_group of a rank group of
!> n_ranks_per_group ranks. The sets of all RI-atom kinds lie on one line, kind after kind and set
!> after set; set s of kind K has the length kind_flops(K) c(s), its estimated time for all
!> blocks with an RI atom of kind K, with c(s) = nsgf(s) + set_cost_offset +
!> (set_radius(s)/set_cost_radius)²: the integrals of a set cost more than its number of functions
!> says, the more the larger its radius. The rank at position t gets the part
!> [t L/n_ranks_per_group, (t + 1) L/n_ranks_per_group) of the line of length L and holds every
!> set that overlaps this part, the same sets on all atoms of the kind. A space-group operation
!> maps an atom onto an atom of the same kind and rotates only within angular-momentum blocks, so
!> it maps the columns of a rank onto its own. A set held by two or more ranks is split by the
!> blocks: the rank computes its first set for the blocks with a position
!> (unique_integral_blocks_of_rank_group) in [set_share(1), 1) and its last set for those in
!> [0, set_share(2)) (reference_ri_sets_of_block).
!> \param ri_rs_kp RI-RS k-point data: RI basis sets, atoms and their kinds
!> \param n_ranks_per_group Ranks per rank group.
!> \param rank_in_group Position of the rank in its rank group, counted from zero.
!> \param kind_flops Estimated flops per reference RI function of all blocks of every RI-atom kind.
!> \param sets First and last set of every atom, sets(1, c) > sets(2, c) if none.
!> \param functions First and last reference RI function of these sets within the atom, (1, 0) if
!> none.
!> \param col_offset Columns of atom c are col_offset(c) + 1, ..., col_offset(c + 1).
!> \param set_share Fractions of the blocks of the first and last set of every atom.
! **************************************************************************************************
   SUBROUTINE reference_ri_sets_of_rank_in_group(ri_rs_kp, n_ranks_per_group, rank_in_group, &
                                                 kind_flops, sets, functions, col_offset, set_share)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: n_ranks_per_group, rank_in_group
      REAL(dp), INTENT(IN)                               :: kind_flops(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: sets(:, :), functions(:, :), &
                                                            col_offset(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: set_share(:, :)

      INTEGER                                            :: c, ikind, iset
      REAL(dp)                                           :: first, last, length, lower, upper
      REAL(dp), ALLOCATABLE                              :: kind_start(:), set_length(:)

      ALLOCATE (kind_start(SIZE(kind_flops)))
      length = 0.0_dp
      DO ikind = 1, SIZE(kind_flops)
         kind_start(ikind) = length
         ASSOCIATE (basis => ri_rs_kp%ri_rs%basis_set_RI(ikind)%gto_basis_set)
            length = length + &
                     kind_flops(ikind)*SUM(REAL(basis%nsgf_set(1:basis%nset), dp) + &
                                           set_cost_offset + &
                                           (basis%set_radius(1:basis%nset)/set_cost_radius)**2)
         END ASSOCIATE
      END DO
      lower = length*REAL(rank_in_group, dp)/REAL(n_ranks_per_group, dp)
      upper = length*REAL(rank_in_group + 1, dp)/REAL(n_ranks_per_group, dp)
      IF (rank_in_group == n_ranks_per_group - 1) upper = length

      ALLOCATE (sets(2, ri_rs_kp%ri_rs%n_atom), functions(2, ri_rs_kp%ri_rs%n_atom), &
                col_offset(ri_rs_kp%ri_rs%n_atom + 1), set_share(2, ri_rs_kp%ri_rs%n_atom))
      col_offset(1) = 0
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         ikind = ri_rs_kp%ri_rs%particle_set(c)%atomic_kind%kind_number
         ASSOCIATE (basis => ri_rs_kp%ri_rs%basis_set_RI(ikind)%gto_basis_set)
            sets(:, c) = [basis%nset + 1, basis%nset]
            set_share(:, c) = [0.0_dp, 1.0_dp]
            ALLOCATE (set_length(basis%nset))
            set_length(:) = kind_flops(ikind)* &
                            (REAL(basis%nsgf_set(1:basis%nset), dp) + set_cost_offset + &
                             (basis%set_radius(1:basis%nset)/set_cost_radius)**2)
            last = kind_start(ikind)
            DO iset = 1, basis%nset
               first = last
               last = first + set_length(iset)
               IF (last > first) THEN
                  IF (MIN(last, upper) <= MAX(first, lower)) CYCLE
               ELSE
                  ! A set without flops goes to the rank whose part contains its position.
                  IF (first < lower .OR. &
                      (first >= upper .AND. rank_in_group < n_ranks_per_group - 1)) CYCLE
               END IF
               IF (sets(1, c) > sets(2, c)) THEN
                  sets(1, c) = iset
                  IF (last > first) set_share(1, c) = (MAX(first, lower) - first)/(last - first)
               END IF
               sets(2, c) = iset
               set_share(2, c) = 1.0_dp
               IF (last > first) set_share(2, c) = (MIN(last, upper) - first)/(last - first)
            END DO
            functions(:, c) = [1, 0]
            IF (sets(1, c) <= sets(2, c)) THEN
               functions(:, c) = [basis%first_sgf(1, sets(1, c)), &
                                  basis%first_sgf(1, sets(2, c)) + basis%nsgf_set(sets(2, c)) - 1]
            END IF
            DEALLOCATE (set_length)
         END ASSOCIATE
         col_offset(c + 1) = col_offset(c) + functions(2, c) - functions(1, c) + 1
      END DO

   END SUBROUTINE reference_ri_sets_of_rank_in_group

! **************************************************************************************************
!> \brief Reference RI sets of a rank of a rank group for one symmetry-unique block: the sets held
!> for its RI atom (reference_ri_sets_of_rank_in_group) without a first or last set whose share of
!> the blocks does not contain the position of the block.
!> \param basis Reference RI basis of the kind of the RI atom.
!> \param sets First and last set held for the RI atom.
!> \param set_share Fractions of the blocks of these two sets held.
!> \param position Position of the block (unique_integral_blocks_of_rank_group).
!> \param block_sets First and last set for the block, block_sets(1) > block_sets(2) if none.
!> \param block_functions First and last reference RI function of these sets within the atom.
!> \param first_column Column of block_functions(1) among the columns of the RI atom held by the
!> rank.
! **************************************************************************************************
   PURE SUBROUTINE reference_ri_sets_of_block(basis, sets, set_share, position, block_sets, &
                                              block_functions, first_column)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      INTEGER, INTENT(IN)                                :: sets(2)
      REAL(dp), INTENT(IN)                               :: set_share(2), position
      INTEGER, INTENT(OUT)                               :: block_sets(2), block_functions(2), &
                                                            first_column

      block_sets(:) = sets(:)
      block_functions(:) = [1, 0]
      first_column = 1
      IF (sets(1) > sets(2)) RETURN
      IF (position < set_share(1)) block_sets(1) = block_sets(1) + 1
      IF (position >= set_share(2)) block_sets(2) = block_sets(2) - 1
      IF (block_sets(1) > block_sets(2)) RETURN
      block_functions(:) = [basis%first_sgf(1, block_sets(1)), &
                            basis%first_sgf(1, block_sets(2)) + basis%nsgf_set(block_sets(2)) - 1]
      first_column = block_functions(1) - basis%first_sgf(1, sets(1)) + 1

   END SUBROUTINE reference_ri_sets_of_block

! **************************************************************************************************
!> \brief Flops of every RI-atom kind and the smallest rank group (consecutive ranks, every divisor
!> of the number of ranks) whose memory per rank fits after the RI-RS reserve. B(T) remains
!> allocated across the redistribution of B(q) and the subsequent integral derivatives.
!> If no rank group fits, take the one with the least memory per rank and issue a warning.
!> \param ri_rs_kp RI-RS k-point data: RI basis sets, atoms, para_env, output unit
!> \param group Space group of the crystal.
!> \param codes Symmetry-unique blocks of this rank (unique_integral_blocks_of_rank).
!> \param flops Estimated flops of these blocks (flops_of_integral_block).
!> \param GB_per_column Memory of one reference RI column of the array held by the rank group [GB].
!> \param GB_per_thread_column Memory of the integral buffers of one OpenMP thread per reference RI
!> column [GB].
!> \param n_owned_of_rank Number of weighted q points owned by each rank.
!> \param n_ranks_per_group Ranks per rank group.
!> \param kind_flops Estimated flops per reference RI function of all blocks of every RI-atom kind.
!> \param rows_per_chunk Grid rows exchanged at once when forming B(T).
! **************************************************************************************************
   SUBROUTINE rank_group_size_for_ri_columns(ri_rs_kp, group, codes, flops, GB_per_column, &
                                             GB_per_thread_column, n_owned_of_rank, &
                                             n_ranks_per_group, kind_flops, rows_per_chunk)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: group
      INTEGER(int_8), INTENT(IN)                         :: codes(:)
      REAL(dp), INTENT(IN)                               :: flops(:), GB_per_column, &
                                                            GB_per_thread_column
      INTEGER, INTENT(IN)                                :: n_owned_of_rank(:)
      INTEGER, INTENT(OUT)                               :: n_ranks_per_group
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: kind_flops(:)
      INTEGER, INTENT(OUT)                               :: rows_per_chunk

      CHARACTER(LEN=200)                                 :: message
      INTEGER                                            :: block(9), i, ikind, n_max, n_max_atom, &
                                                            n_total, n_trial, num_pe, &
                                                            rank_in_group, trial_rows
      INTEGER, ALLOCATABLE                               :: col_offset(:), functions(:, :), &
                                                            sets(:, :)
      REAL(dp)                                           :: available_GB, budget_GB, exchange_GB, &
                                                            least_GB, rank_GB, recv_bytes, &
                                                            send_bytes
      REAL(dp), ALLOCATABLE                              :: set_share(:, :)
      TYPE(mp_comm_type)                                 :: node_comm

      ALLOCATE (kind_flops(SIZE(ri_rs_kp%ri_rs%basis_set_RI)))
      kind_flops(:) = 0.0_dp
      DO i = 1, SIZE(codes)
         block = decode_integral_block(group, codes(i))
         ikind = ri_rs_kp%ri_rs%particle_set(block(6))%atomic_kind%kind_number
         kind_flops(ikind) = kind_flops(ikind) + flops(i)
      END DO
      CALL ri_rs_kp%ri_rs%para_env%sum(kind_flops)
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      budget_GB = budget_after_reserve(available_GB)/bytes_per_GB
      num_pe = ri_rs_kp%ri_rs%para_env%num_pe
      least_GB = HUGE(1.0_dp)
      DO n_trial = 1, num_pe
         IF (MODULO(num_pe, n_trial) /= 0) CYCLE
         n_max = 0
         n_max_atom = 0
         n_total = 0
         DO rank_in_group = 0, n_trial - 1
            CALL reference_ri_sets_of_rank_in_group(ri_rs_kp, n_trial, rank_in_group, kind_flops, &
                                                    sets, functions, col_offset, set_share)
            n_max = MAX(n_max, col_offset(ri_rs_kp%ri_rs%n_atom + 1))
            n_total = n_total + col_offset(ri_rs_kp%ri_rs%n_atom + 1)
            n_max_atom = MAX(n_max_atom, &
                             MAXVAL(col_offset(2:) - col_offset(:ri_rs_kp%ri_rs%n_atom)))
         END DO
         ! Single-rank AUTO_RI groups exchange contracted columns. The integral buffers
         ! still use the reference functions of one atom.
         IF (ri_rs_kp%auto_ri%enabled .AND. n_trial == 1) THEN
            n_max = ri_rs_kp%n_RI
            n_total = n_max
         END IF
         ! Send all columns for the local q points, receive and reorder all q points for
         ! the local columns. B_ref holds one atom of one q point during packing.
         send_bytes = complex_bytes*MAXVAL(n_owned_of_rank)*n_total
         recv_bytes = complex_bytes*SUM(n_owned_of_rank)*n_max
         trial_rows = d_lP_chunk_rows(ri_rs_kp%ri_rs%n_grid_points, MAX(send_bytes, recv_bytes))
         exchange_GB = trial_rows*(send_bytes + 2.0_dp*recv_bytes + complex_bytes*n_max_atom)/bytes_per_GB
         rank_GB = GB_per_column*n_max + MAX(exchange_GB, omp_get_max_threads()*GB_per_thread_column*n_max_atom)
         IF (rank_GB < least_GB) THEN
            least_GB = rank_GB
            n_ranks_per_group = n_trial
            rows_per_chunk = trial_rows
         END IF
         IF (rank_GB <= budget_GB) RETURN
      END DO
      CALL node_comm%from_split_type(ri_rs_kp%ri_rs%para_env, mp_comm_split_type_shared, &
                                     key=ri_rs_kp%ri_rs%para_env%mepos)
      WRITE (message, '(A,F0.1,A,F0.1,A)') "B^T of the RI-RS forces needs ", &
         least_GB*REAL(node_comm%num_pe, dp), " GB per node, more than the ", &
         budget_GB*REAL(node_comm%num_pe, dp), " GB available per node"
      CALL node_comm%free()
      CPWARN(TRIM(message))

   END SUBROUTINE rank_group_size_for_ri_columns

END MODULE ri_rs_kp_compute_d_lP_analytic
