!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines needed for kpoint calculation
!> \par History
!>       2014.07 created [JGH]
!>       2014.11 unified k-point and gamma-point code [Ole Schuett]
!> \author JGH
! **************************************************************************************************
MODULE kpoint_methods
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE cell_types,                      ONLY: cell_type,&
                                              pbc_stable,&
                                              real_to_scaled
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_scale_and_add,&
                                              cp_cfm_transpose
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: hairy_probes_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_deallocate_matrix, dbcsr_distribution_get, &
        dbcsr_distribution_type, dbcsr_get_block_p, dbcsr_get_info, dbcsr_get_readonly_block_p, &
        dbcsr_get_stored_coordinates, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_readonly_start, dbcsr_iterator_start, dbcsr_iterator_stop, &
        dbcsr_iterator_type, dbcsr_p_type, dbcsr_set, dbcsr_type, dbcsr_type_antisymmetric, &
        dbcsr_type_no_symmetry, dbcsr_type_symmetric
   USE cp_dbcsr_contrib,                ONLY: dbcsr_dot_batch
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl,&
                                              cp_dbcsr_create_set_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_fm_to_dbcsr,&
                                              dbcsr_deallocate_matrix_set
   USE cp_dbcsr_redistribution,         ONLY: cp_array_to_dbcsr_blocks
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale
   USE cp_fm_pool_types,                ONLY: cp_fm_pool_p_type,&
                                              cp_fm_pool_type,&
                                              fm_pool_get_el_struct
   USE cp_fm_struct,                    ONLY: cp_fm_struct_equivalent,&
                                              cp_fm_struct_get,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: &
        copy_info_type, cp_fm_cleanup_copy_general, cp_fm_create, cp_fm_finish_copy_general, &
        cp_fm_get_info, cp_fm_get_submatrix, cp_fm_release, cp_fm_start_copy_general, cp_fm_to_fm, &
        cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE cryssym,                         ONLY: crys_sym_gen,&
                                              csym_type,&
                                              kpoint_gen,&
                                              kpoint_gen_general,&
                                              print_crys_symmetry,&
                                              print_kp_symmetry,&
                                              release_csym_type
   USE hairy_probes,                    ONLY: probe_occupancy_kp
   USE input_constants,                 ONLY: rskp_backend_fft,&
                                              rskp_backend_gemm,&
                                              smear_fermi_dirac,&
                                              smear_gaussian,&
                                              smear_mp,&
                                              smear_mv
   USE input_cp2k_kpoints,              ONLY: use_spglib_kpoint_backend,&
                                              use_spglib_kpoint_symmetry
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_lattice_fft,              ONLY: k_grid_to_cell_execute,&
                                              k_grid_to_cell_prepare,&
                                              k_grid_to_cell_release,&
                                              k_grid_to_cell_work_type,&
                                              lattice_fft_shape,&
                                              regular_kpoint_grid
   USE kpoint_mo_symmetry_methods,      ONLY: kpoint_same_periodic
   USE kpoint_transform,                ONLY: &
        cell_to_k_transform, ensure_work_matrix => rskp_work_matrix, k_grid_to_cell_block_type, &
        k_grid_to_cell_contract, k_grid_to_cell_contract_fft, k_grid_to_cell_phase_prepare, &
        k_grid_to_cell_phase_type, kp_matrix_view_type, &
        kp_symmetry_phase_factors => rskp_phase_factors, kp_transform_plan_create, &
        kp_transform_plan_type, rskp_dbcsr_transform_batch, rskp_transform
   USE kpoint_types,                    ONLY: &
        find_kpoint_rotation_slot, get_kpoint_info, kind_rotmat_type, kpoint_env_type, &
        kpoint_grid_shape, kpoint_star_type, kpoint_sym_create, kpoint_sym_type, kpoint_type
   USE local_gemm_api,                  ONLY: LOCAL_GEMM_PU_GPU,&
                                              LOCAL_GEMM_PU_HOST,&
                                              local_gemm_ctxt_type
   USE mathconstants,                   ONLY: twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: inv_3x3
   USE memory_utilities,                ONLY: reallocate
   USE message_passing,                 ONLY: mp_cart_type,&
                                              mp_comm_type,&
                                              mp_para_env_type
   USE parallel_gemm_api,               ONLY: contract_ABA_diag,&
                                              parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE qs_matrix_pools,                 ONLY: mpools_create,&
                                              mpools_get,&
                                              mpools_rebuild_fm_pools,&
                                              qs_matrix_pools_type
   USE qs_mo_types,                     ONLY: allocate_mo_set,&
                                              get_mo_set,&
                                              init_mo_set,&
                                              mo_set_type,&
                                              set_mo_set
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              get_neighbor_list_set_p,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE scf_control_types,               ONLY: smear_type
   USE smearing_utils,                  ONLY: Smearkp,&
                                              smearing_separate_spin,&
                                              smearing_spin_targets
   USE util,                            ONLY: get_limit,&
                                              sort

!$ USE OMP_LIB, ONLY: omp_get_max_threads, &
!$                    omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'kpoint_methods'
   ! Largest accepted error of the number of electrons per cell when MOs are filled without smearing
   REAL(KIND=dp), PARAMETER, PRIVATE :: electron_number_tolerance = 1.0E-10_dp

   ! Non-owning view of one symmetry contribution; valid while kpoint metadata is unchanged.
   TYPE :: kp_symmetry_op_type
      TYPE(kind_rotmat_type), DIMENSION(:), POINTER :: kind_rot => NULL()
      TYPE(kind_rotmat_type), DIMENSION(:), POINTER :: kind_rot_right => NULL()
      INTEGER, DIMENSION(:), POINTER :: atom_map => NULL(), atom_kind => NULL()
      INTEGER, DIMENSION(:, :), POINTER :: cell_shift => NULL()
      REAL(KIND=dp), DIMENSION(3) :: xkp = 0.0_dp
      LOGICAL :: time_reversal = .FALSE., identity = .FALSE., redistribute = .FALSE.
   END TYPE kp_symmetry_op_type

   ! The entries first:last in the local list share this atom map and gauge.
   TYPE :: kp_density_group_type
      TYPE(kp_symmetry_op_type) :: op
      INTEGER, ALLOCATABLE :: inverse(:)
      INTEGER :: first = 1, last = 0
      LOGICAL :: reverse_phase = .FALSE.
   END TYPE kp_density_group_type

   ! One list of local star members, independent of the AO pair.
   TYPE :: kp_density_points_type
      TYPE(k_grid_to_cell_phase_type) :: phases
      ! Inclusive ranges of operation slots that can share an inverse FFT.
      INTEGER :: nfft = 0
      INTEGER, ALLOCATABLE :: fft_groups(:, :)
      INTEGER, ALLOCATABLE :: ikp(:), slot(:)
      REAL(KIND=dp), ALLOCATABLE :: weight(:), xkp(:, :)
   END TYPE kp_density_points_type

   PUBLIC :: kpoint_initialize, kpoint_env_initialize, kpoint_initialize_mos, &
             kpoint_initialize_mo_set
   PUBLIC :: kpoint_init_cell_index, kpoint_set_mo_occupation
   PUBLIC :: kpoint_star_create, kpoint_star_density, kpoint_star_operator, &
             kpoint_star_symmetrize_guess
   PUBLIC :: kpoint_smearing_edge_status
   PUBLIC :: kpoint_density_matrices, kpoint_density_transform, calibrate_symmetry_phases
   PUBLIC :: kpoint_density_adjoint
   PUBLIC :: kpoint_ot_energy_weighted_density
   PUBLIC :: rskp_transform, lowdin_kp_trans, lowdin_kp_mo_coeff
   PUBLIC :: bvk_wigner_seitz_weights, bvk_wigner_seitz_weights_scale_images
   PUBLIC :: bvk_supercell_from_images, bvk_supercell_to_images

! **************************************************************************************************

! **************************************************************************************************

CONTAINS

! **************************************************************************************************
!> \brief Index the native symmetry contributions without adding little-group multiplicities.
!>        Each explicit contribution has its original representative weight divided by nwght.
!>        The corresponding relative weight defines the unweighted operator adjoint, including
!>        zero-weight representatives. AO blocks follow the native atom order. The cell Fourier
!>        gauge uses exp(-i*k_target*L_atom), with the original atom images.
!> \param kpoint Borrowed initialized native k-point metadata.
!> \param ao_sizes AO block sizes for all atoms, including empty blocks.
!> \param map Owned contribution indices and borrowed native symmetry data.
! **************************************************************************************************
   SUBROUTINE kpoint_star_create(kpoint, ao_sizes, map)
      TYPE(kpoint_type), POINTER                         :: kpoint
      INTEGER, INTENT(IN)                                :: ao_sizes(:)
      TYPE(kpoint_star_type), INTENT(OUT)                :: map

      INTEGER                                            :: a, ik, is, link, n, ncontrib, nlink
      INTEGER, ALLOCATABLE                               :: counts(:)
      LOGICAL                                            :: valid
      TYPE(kp_symmetry_op_type)                          :: op
      TYPE(kpoint_sym_type), POINTER                     :: sym

      CPASSERT(ASSOCIATED(kpoint))
      CPASSERT(kpoint%nkp > 0)
      CPASSERT(ASSOCIATED(kpoint%xkp) .AND. ASSOCIATED(kpoint%wkp))
      CPASSERT(ASSOCIATED(kpoint%kp_sym))
      CPASSERT(SIZE(kpoint%wkp) == kpoint%nkp)
      CPASSERT(ALL(SHAPE(kpoint%xkp) == [3, kpoint%nkp]))
      CPASSERT(ALL(kpoint%wkp >= 0.0_dp))
      CPASSERT(ABS(SUM(kpoint%wkp) - 1.0_dp) <= 128.0_dp*EPSILON(0.0_dp)*kpoint%nkp)
      n = SIZE(ao_sizes)
      CPASSERT(n > 0 .AND. SUM(ao_sizes) > 0)
      CPASSERT(ALL(ao_sizes >= 0))
      map%kpoints => kpoint
      ALLOCATE (map%first(n), map%last(n), counts(n))
      link = 0
      DO a = 1, n
         map%first(a) = link + 1
         link = link + ao_sizes(a)
         map%last(a) = link
      END DO
      nlink = 0
      DO ik = 1, kpoint%nkp
         CPASSERT(ASSOCIATED(kpoint%kp_sym(ik)%kpoint_sym))
         sym => kpoint%kp_sym(ik)%kpoint_sym
         ncontrib = 1
         IF (sym%apply_symmetry) ncontrib = sym%nwght
         CPASSERT(ncontrib > 0)
         nlink = nlink + ncontrib
      END DO
      ALLOCATE (map%representative(nlink), map%operation(nlink), map%vectors(3, nlink), &
                map%weights(nlink), map%relative_weights(nlink))
      link = 0
      DO ik = 1, kpoint%nkp
         sym => kpoint%kp_sym(ik)%kpoint_sym
         ncontrib = 1
         IF (sym%apply_symmetry) ncontrib = sym%nwght
         DO is = 1, ncontrib
            link = link + 1
            map%representative(link) = ik
            map%operation(link) = 0
            map%vectors(:, link) = kpoint%xkp(:, ik)
            map%relative_weights(link) = 1.0_dp/REAL(ncontrib, dp)
            map%weights(link) = kpoint%wkp(ik)*map%relative_weights(link)
            IF (.NOT. sym%apply_symmetry) CYCLE
            CPASSERT(ASSOCIATED(kpoint%atype) .AND. ASSOCIATED(kpoint%kind_rotmat))
            CPASSERT(SIZE(kpoint%atype) == n)
            CALL kp_symmetry_op_init(op, kpoint, sym, is, original_atom_positions=.TRUE.)
            CPASSERT(SIZE(op%atom_map) == n)
            CPASSERT(ALL(op%atom_map >= 1 .AND. op%atom_map <= n))
            CPASSERT(ALL(ao_sizes(op%atom_map) == ao_sizes))
            counts = 0
            DO a = 1, n
               counts(op%atom_map(a)) = counts(op%atom_map(a)) + 1
               IF (ao_sizes(a) == 0) CYCLE
               CPASSERT(ASSOCIATED(op%kind_rot(op%atom_kind(a))%rmat))
               valid = ALL(SHAPE(op%kind_rot(op%atom_kind(a))%rmat) == [ao_sizes(a), ao_sizes(a)])
               CPASSERT(valid)
            END DO
            CPASSERT(ALL(counts == 1))
            map%operation(link) = is
            map%vectors(:, link) = sym%xkp(:, is)
         END DO
      END DO
   END SUBROUTINE kpoint_star_create

! **************************************************************************************************
!> \brief Expand unweighted AO density matrices with native rotations and cell-gauge phases.
!> \param map Native contribution map.
!> \param density Replicated AO matrices indexed by irreducible representative.
!> \param expanded New matrices indexed by explicit contribution, without mesh weights.
! **************************************************************************************************
   SUBROUTINE kpoint_star_density(map, density, expanded)
      TYPE(kpoint_star_type), INTENT(IN)                 :: map
      COMPLEX(dp), INTENT(IN)                            :: density(:, :, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: expanded(:, :, :)

      INTEGER                                            :: link, n

      CPASSERT(ASSOCIATED(map%kpoints))
      n = SUM(map%last - map%first + 1)
      CPASSERT(ALL(SHAPE(density) == [n, n, map%kpoints%nkp]))
      ALLOCATE (expanded(n, n, SIZE(map%weights)))
      DO link = 1, SIZE(map%weights)
         CALL kpoint_star_matrix(map, map%representative(link), map%operation(link), &
                                 density(:, :, map%representative(link)), expanded(:, :, link), .FALSE.)
      END DO
   END SUBROUTINE kpoint_star_density

! **************************************************************************************************
!> \brief Return the weighted adjoint as unweighted irreducible AO operators.
!>        Averaging by the relative star multiplicity applies each original mesh weight once
!>        in the native trace pairing. No division by a possibly zero representative weight occurs.
!> \param map Native contribution map.
!> \param operators Unweighted operators indexed by explicit contribution.
!> \param reduced New unweighted operators indexed by irreducible representative.
! **************************************************************************************************
   SUBROUTINE kpoint_star_operator(map, operators, reduced)
      TYPE(kpoint_star_type), INTENT(IN)                 :: map
      COMPLEX(dp), INTENT(IN)                            :: operators(:, :, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: reduced(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: matrix(:, :)
      INTEGER                                            :: ik, link, n

      CPASSERT(ASSOCIATED(map%kpoints))
      n = SUM(map%last - map%first + 1)
      CPASSERT(ALL(SHAPE(operators) == [n, n, SIZE(map%weights)]))
      IF (ALL(map%operation == 0)) THEN
         ALLOCATE (reduced, SOURCE=operators)
         RETURN
      END IF
      ALLOCATE (reduced(n, n, map%kpoints%nkp), matrix(n, n))
      reduced = z_zero
      DO link = 1, SIZE(map%weights)
         ik = map%representative(link)
         CALL kpoint_star_matrix(map, ik, map%operation(link), operators(:, :, link), matrix, .TRUE.)
         reduced(:, :, ik) = reduced(:, :, ik) + map%relative_weights(link)*matrix
      END DO
   END SUBROUTINE kpoint_star_operator

! **************************************************************************************************
!> \brief Average an initial Hamiltonian over operations preserving the representative k point.
!>        Additional little-group operations have no integration weight. Apply them only
!>        to the starting guess, using the same AO blocks and phases as the star adjoint.
!> \param map Native star and its atom blocks.
!> \param ik Index of the representative k point.
!> \param matrix Initial Hamiltonian in the original cell gauge.
! **************************************************************************************************
   SUBROUTINE kpoint_star_symmetrize_guess(map, ik, matrix)
      TYPE(kpoint_star_type), INTENT(IN)                 :: map
      INTEGER, INTENT(IN)                                :: ik
      COMPLEX(dp), INTENT(INOUT)                         :: matrix(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: average(:, :), rotated(:, :)
      INTEGER                                            :: is, nops
      TYPE(kpoint_sym_type), POINTER                     :: sym

      sym => map%kpoints%kp_sym(ik)%kpoint_sym
      IF (.NOT. sym%apply_symmetry .OR. sym%nwred <= sym%nwght) RETURN
      ALLOCATE (average(SIZE(matrix, 1), SIZE(matrix, 2)), rotated(SIZE(matrix, 1), SIZE(matrix, 2)))
      average = z_zero
      nops = 0
      DO is = 1, sym%nwred
         IF (.NOT. kpoint_same_periodic(sym%xkp(:, is), map%kpoints%xkp(:, ik))) CYCLE
         CALL kpoint_star_matrix(map, ik, is, matrix, rotated, .TRUE.)
         average(:, :) = average + rotated
         nops = nops + 1
      END DO
      IF (nops > 1) matrix(:, :) = (average + CONJG(TRANSPOSE(average)))/(2.0_dp*nops)
   END SUBROUTINE kpoint_star_symmetrize_guess

! **************************************************************************************************
!> \brief Apply one native AO symmetry map or its real-Hermitian trace adjoint.
!>        Only atom-block workspaces are allocated. No dense AO rotation matrix is formed.
!> \param map Native contribution map.
!> \param ik Irreducible k point.
!> \param is Symmetry operation, zero for the identity.
!> \param matrix Input AO matrix.
!> \param transformed New AO matrix.
!> \param adjoint Apply the transpose of the real-linear map, including time reversal.
! **************************************************************************************************
   SUBROUTINE kpoint_star_matrix(map, ik, is, matrix, transformed, adjoint)
      TYPE(kpoint_star_type), INTENT(IN)                 :: map
      INTEGER, INTENT(IN)                                :: ik, is
      COMPLEX(dp), INTENT(IN)                            :: matrix(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: transformed(:, :)
      LOGICAL, INTENT(IN)                                :: adjoint

      INTEGER                                            :: a, b, ia, ib, na, nb, shift(3)
      REAL(dp)                                           :: phase(2, 2)
      REAL(dp), ALLOCATABLE                              :: cpart(:, :), cwork(:, :), rpart(:, :), &
                                                            rwork(:, :), work(:, :)
      REAL(dp), POINTER                                  :: left(:, :), right(:, :)
      TYPE(kp_symmetry_op_type)                          :: op
      TYPE(kpoint_sym_type), POINTER                     :: sym

      IF (is == 0) THEN
         transformed = matrix
         RETURN
      END IF
      sym => map%kpoints%kp_sym(ik)%kpoint_sym
      CALL kp_symmetry_op_init(op, map%kpoints, sym, is, original_atom_positions=.TRUE.)
      transformed = z_zero
      DO b = 1, SIZE(map%first)
         nb = map%last(b) - map%first(b) + 1
         IF (nb == 0) CYCLE
         ib = op%atom_map(b)
         right => op%kind_rot(op%atom_kind(b))%rmat
         DO a = 1, SIZE(map%first)
            na = map%last(a) - map%first(a) + 1
            IF (na == 0) CYCLE
            ia = op%atom_map(a)
            left => op%kind_rot(op%atom_kind(a))%rmat
            CALL ensure_work_matrix(rpart, na, nb)
            CALL ensure_work_matrix(cpart, na, nb)
            rpart = 0.0_dp
            cpart = 0.0_dp
            shift = op%cell_shift(:, a) - op%cell_shift(:, b)
            IF (adjoint) THEN
               CALL kp_symmetry_rotate_block(REAL(matrix(map%first(ia):map%last(ia), map%first(ib):map%last(ib)), dp), &
                                             TRANSPOSE(left), TRANSPOSE(right), .FALSE., 1.0_dp, rpart, work)
               CALL kp_symmetry_rotate_block(AIMAG(matrix(map%first(ia):map%last(ia), map%first(ib):map%last(ib))), &
                                             TRANSPOSE(left), TRANSPOSE(right), .FALSE., 1.0_dp, cpart, work)
               CALL kp_symmetry_phase_factors(shift, op%xkp, op%time_reversal, .FALSE., phase)
               transformed(map%first(a):map%last(a), map%first(b):map%last(b)) = &
                  CMPLX(phase(1, 1)*rpart + phase(2, 1)*cpart, phase(1, 2)*rpart + phase(2, 2)*cpart, dp)
            ELSE
               CALL kp_symmetry_phase_block(REAL(matrix(map%first(a):map%last(a), map%first(b):map%last(b)), dp), &
                                            shift, op%xkp, op%time_reversal, rwork, cwork, &
                                            AIMAG(matrix(map%first(a):map%last(a), map%first(b):map%last(b))))
               CALL kp_symmetry_rotate_block(rwork, left, right, .FALSE., 1.0_dp, rpart, work)
               CALL kp_symmetry_rotate_block(cwork, left, right, .FALSE., 1.0_dp, cpart, work)
               transformed(map%first(ia):map%last(ia), map%first(ib):map%last(ib)) = CMPLX(rpart, cpart, dp)
            END IF
         END DO
      END DO
   END SUBROUTINE kpoint_star_matrix

! **************************************************************************************************
!> \brief Index full-grid links by irreducible k-point without rescanning the complete mesh.
!> \param representative irreducible representative of each full-grid link
!> \param nkp number of irreducible k-points
!> \param start offsets into order for each irreducible k-point
!> \param order full-grid link indices grouped by irreducible representative
! **************************************************************************************************
   SUBROUTINE kp_link_index_create(representative, nkp, start, order)

      INTEGER, INTENT(IN)                                :: representative(:), nkp
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: start(:), order(:)

      INTEGER                                            :: i, ik
      INTEGER, ALLOCATABLE                               :: count(:), next(:)

      ALLOCATE (COUNT(nkp), next(nkp), start(nkp + 1), order(SIZE(representative)))
      COUNT(:) = 0
      DO i = 1, SIZE(representative)
         ik = representative(i)
         CPASSERT(ik >= 1 .AND. ik <= nkp)
         COUNT(ik) = COUNT(ik) + 1
      END DO
      start(1) = 1
      DO ik = 1, nkp
         start(ik + 1) = start(ik) + COUNT(ik)
         next(ik) = start(ik)
      END DO
      DO i = 1, SIZE(representative)
         ik = representative(i)
         order(next(ik)) = i
         next(ik) = next(ik) + 1
      END DO

   END SUBROUTINE kp_link_index_create

! **************************************************************************************************
!> \brief Precompute lattice representations of crystallographic rotations.
!> \param crys_sym crystallographic symmetry data
!> \param cell simulation cell
!> \param srot scaled-coordinate rotations
!> \param frot integer direct-lattice rotations
!> \param krot integer reciprocal-lattice rotations
! **************************************************************************************************
   SUBROUTINE kp_rotation_cache_create(crys_sym, cell, srot, frot, krot)

      TYPE(csym_type), INTENT(IN)                        :: crys_sym
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: srot(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: frot(:, :, :), krot(:, :, :)

      INTEGER                                            :: ic

      ALLOCATE (srot(3, 3, crys_sym%nrtot), frot(3, 3, crys_sym%nrtot), krot(3, 3, crys_sym%nrtot))
      DO ic = 1, crys_sym%nrtot
         srot(:, :, ic) = MATMUL(cell%h_inv, MATMUL(crys_sym%rt(:, :, ic), cell%hmat))
         frot(:, :, ic) = NINT(srot(:, :, ic))
         krot(:, :, ic) = NINT(TRANSPOSE(inv_3x3(REAL(frot(:, :, ic), KIND=dp))))
      END DO

   END SUBROUTINE kp_rotation_cache_create

! **************************************************************************************************
!> \brief Import symmetry metadata for one irreducible k-point.
!> \param kpoint k-point environment
!> \param crys_sym crystallographic symmetry data
!> \param ik irreducible k-point index
!> \param natom number of atoms
!> \param scoord scaled atomic coordinates
!> \param agauge periodic-image gauge of each atom
!> \param eps_kpoint reciprocal-space matching tolerance
!> \param link_start offsets into link_order
!> \param link_order full-grid links grouped by irreducible representative
!> \param srot_cache scaled-coordinate rotations
!> \param frot_cache integer direct-lattice rotations
!> \param krot_cache integer reciprocal-lattice rotations
! **************************************************************************************************
   SUBROUTINE kp_symmetry_import(kpoint, crys_sym, ik, natom, scoord, agauge, eps_kpoint, &
                                 link_start, link_order, srot_cache, frot_cache, krot_cache)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(csym_type), INTENT(IN)                        :: crys_sym
      INTEGER, INTENT(IN)                                :: ik, natom
      REAL(KIND=dp), INTENT(IN)                          :: scoord(:, :)
      INTEGER, INTENT(IN)                                :: agauge(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: eps_kpoint
      INTEGER, ALLOCATABLE, INTENT(IN)                   :: link_start(:), link_order(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(IN)             :: srot_cache(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(IN)                   :: frot_cache(:, :, :), krot_cache(:, :, :)

      INTEGER                                            :: ic, ilink, ir, ira, is, isign, j, nr, ns
      INTEGER, DIMENSION(3, 3)                           :: frot, krot
      REAL(KIND=dp), DIMENSION(3)                        :: diff, kgvec, srot
      REAL(KIND=dp), DIMENSION(3, 3)                     :: srotmat
      TYPE(kpoint_sym_type), POINTER                     :: kpsym

      NULLIFY (kpoint%kp_sym(ik)%kpoint_sym)
      CALL kpoint_sym_create(kpoint%kp_sym(ik)%kpoint_sym)
      kpsym => kpoint%kp_sym(ik)%kpoint_sym
      IF (crys_sym%nrtot <= 0 .OR. crys_sym%fullgrid .OR. &
          crys_sym%istriz /= 1 .OR. crys_sym%inversion_only) RETURN

      CPASSERT(ALLOCATED(link_start) .AND. ALLOCATED(link_order))
      CPASSERT(ALLOCATED(srot_cache) .AND. ALLOCATED(frot_cache) .AND. ALLOCATED(krot_cache))
      kpsym%nwght = NINT(crys_sym%wkpoint(ik))
      ns = kpsym%nwght
      IF (ns <= 1) RETURN

      ! Count mappings not already recorded by kpoint_gen.
      DO ilink = link_start(ik), link_start(ik + 1) - 1
         is = link_order(ilink)
         DO ic = 1, crys_sym%nrtot
            krot(1:3, 1:3) = krot_cache(1:3, 1:3, ic)
            DO isign = 1, 2
               ir = MERGE(crys_sym%ibrot(ic), -crys_sym%ibrot(ic), isign == 1)
               IF (ir == crys_sym%kpop(is)) CYCLE
               kgvec(1:3) = crys_sym%kpmesh(1:3, is) - &
                            MATMUL(REAL(MERGE(krot(1:3, 1:3), -krot(1:3, 1:3), isign == 1), KIND=dp), &
                                   kpoint%xkp(1:3, ik))
               diff(1:3) = kgvec(1:3) - ANINT(kgvec(1:3))
               IF (ALL(ABS(diff(1:3)) < eps_kpoint)) ns = ns + 1
            END DO
         END DO
      END DO

      kpsym%apply_symmetry = .TRUE.
      ALLOCATE (kpsym%rot(3, 3, ns), kpsym%xkp(3, ns), kpsym%rotp(ns))
      ALLOCATE (kpsym%f0(natom, ns), kpsym%fcell(3, natom, ns), kpsym%fcell_gauge(3, natom, ns))
      ALLOCATE (kpsym%phase_mode(ns))
      kpsym%phase_mode(:) = 0
      kpoint%phases_calibrated = .FALSE.

      nr = 0
      DO ilink = link_start(ik), link_start(ik + 1) - 1
         is = link_order(ilink)
         nr = nr + 1
         ir = crys_sym%kpop(is)
         ira = ABS(ir)
         DO ic = 1, crys_sym%nrtot
            IF (crys_sym%ibrot(ic) /= ira) CYCLE
            kpsym%rotp(nr) = ir
            kpsym%rot(1:3, 1:3, nr) = crys_sym%rt(1:3, 1:3, ic)
            srotmat(1:3, 1:3) = srot_cache(1:3, 1:3, ic)
            frot(1:3, 1:3) = frot_cache(1:3, 1:3, ic)
            kpsym%xkp(1:3, nr) = crys_sym%kpmesh(1:3, is)
            kpsym%f0(1:natom, nr) = crys_sym%f0(1:natom, ic)
            DO j = 1, natom
               srot(1:3) = MATMUL(srotmat, scoord(1:3, j)) + crys_sym%vt(1:3, ic)
               kpsym%fcell(1:3, j, nr) = NINT(srot(1:3) - scoord(1:3, kpsym%f0(j, nr)))
               kpsym%fcell_gauge(1:3, j, nr) = kpsym%fcell(1:3, j, nr) + &
                                               MATMUL(frot, agauge(1:3, j)) - &
                                               agauge(1:3, kpsym%f0(j, nr))
            END DO
            EXIT
         END DO
         CPASSERT(ic <= crys_sym%nrtot)
      END DO

      ! Complete each star with equivalent operations not selected by kpoint_gen.
      DO ilink = link_start(ik), link_start(ik + 1) - 1
         is = link_order(ilink)
         DO ic = 1, crys_sym%nrtot
            srotmat(1:3, 1:3) = srot_cache(1:3, 1:3, ic)
            frot(1:3, 1:3) = frot_cache(1:3, 1:3, ic)
            krot(1:3, 1:3) = krot_cache(1:3, 1:3, ic)
            DO isign = 1, 2
               ir = MERGE(crys_sym%ibrot(ic), -crys_sym%ibrot(ic), isign == 1)
               IF (ir == crys_sym%kpop(is)) CYCLE
               kgvec(1:3) = crys_sym%kpmesh(1:3, is) - &
                            MATMUL(REAL(MERGE(krot(1:3, 1:3), -krot(1:3, 1:3), isign == 1), KIND=dp), &
                                   kpoint%xkp(1:3, ik))
               diff(1:3) = kgvec(1:3) - ANINT(kgvec(1:3))
               IF (.NOT. ALL(ABS(diff(1:3)) < eps_kpoint)) CYCLE
               nr = nr + 1
               kpsym%rotp(nr) = ir
               kpsym%rot(1:3, 1:3, nr) = crys_sym%rt(1:3, 1:3, ic)
               kpsym%xkp(1:3, nr) = crys_sym%kpmesh(1:3, is)
               kpsym%f0(1:natom, nr) = crys_sym%f0(1:natom, ic)
               DO j = 1, natom
                  srot(1:3) = MATMUL(srotmat, scoord(1:3, j)) + crys_sym%vt(1:3, ic)
                  kpsym%fcell(1:3, j, nr) = NINT(srot(1:3) - scoord(1:3, kpsym%f0(j, nr)))
                  kpsym%fcell_gauge(1:3, j, nr) = kpsym%fcell(1:3, j, nr) + &
                                                  MATMUL(frot, agauge(1:3, j)) - &
                                                  agauge(1:3, kpsym%f0(j, nr))
               END DO
            END DO
         END DO
      END DO
      CPASSERT(nr == ns)
      kpsym%nwred = nr

   END SUBROUTINE kp_symmetry_import

! **************************************************************************************************
!> \brief Generate the kpoints and initialize the kpoint environment
!> \param kpoint       The kpoint environment
!> \param particle_set Particle types and coordinates
!> \param cell         Computational cell information
! **************************************************************************************************
   SUBROUTINE kpoint_initialize(kpoint, particle_set, cell)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'kpoint_initialize'

      INTEGER                                            :: handle, i, ik, iounit, j, natom, nkind, &
                                                            ns
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atype, kp_link_order, kp_link_start
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: agauge
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: frot_cache, krot_cache
      LOGICAL                                            :: spez
      REAL(KIND=dp)                                      :: eps_kpoint, wsum
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coord, scoord
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: srot_cache
      REAL(KIND=dp), DIMENSION(3)                        :: r_pbc, scoord_pbc
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp_full
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp_full
      TYPE(csym_type)                                    :: crys_sym

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(kpoint))

      SELECT CASE (kpoint%kp_scheme)
      CASE ("NONE")
         ! do nothing
      CASE ("GAMMA")
         kpoint%nkp = 1
         ALLOCATE (kpoint%xkp(3, 1), kpoint%wkp(1))
         kpoint%xkp(1:3, 1) = 0.0_dp
         kpoint%wkp(1) = 1.0_dp
         ALLOCATE (kpoint%kp_sym(1))
         NULLIFY (kpoint%kp_sym(1)%kpoint_sym)
         CALL kpoint_sym_create(kpoint%kp_sym(1)%kpoint_sym)
      CASE ("MONKHORST-PACK", "MACDONALD")

         IF (.NOT. kpoint%symmetry) THEN
            ! we set up a random molecule to avoid any possible symmetry
            natom = 10
            ALLOCATE (coord(3, natom), scoord(3, natom), atype(natom))
            DO i = 1, natom
               atype(i) = i
               coord(1, i) = SIN(i*0.12345_dp)
               coord(2, i) = COS(i*0.23456_dp)
               coord(3, i) = SIN(i*0.34567_dp)
               CALL real_to_scaled(scoord(1:3, i), coord(1:3, i), cell)
            END DO
         ELSE
            natom = SIZE(particle_set)
            ALLOCATE (scoord(3, natom), atype(natom))
            DO i = 1, natom
               CALL get_atomic_kind(atomic_kind=particle_set(i)%atomic_kind, kind_number=atype(i))
               CALL real_to_scaled(scoord(1:3, i), particle_set(i)%r(1:3), cell)
            END DO
         END IF
         IF (kpoint%verbose) THEN
            iounit = cp_logger_get_default_io_unit()
         ELSE
            iounit = -1
         END IF
         ! kind type list
         ALLOCATE (kpoint%atype(natom))
         kpoint%atype = atype
         ! Match the atom images used by CP2K's periodic neighbor lists.
         ALLOCATE (agauge(3, natom))
         agauge = 0
         IF (kpoint%symmetry) THEN
            DO i = 1, natom
               r_pbc(1:3) = pbc_stable(particle_set(i)%r(1:3), cell)
               CALL real_to_scaled(scoord_pbc, r_pbc, cell)
               agauge(1:3, i) = NINT(scoord_pbc(1:3) - scoord(1:3, i))
            END DO
         END IF

         CALL crys_sym_gen(crys_sym, scoord, atype, cell%hmat, delta=kpoint%eps_geo, iounit=iounit, &
                           use_spglib=kpoint%symmetry)
         CALL kpoint_gen(crys_sym, kpoint%nkp_grid, symm=kpoint%symmetry, shift=kpoint%kp_shift, &
                         full_grid=kpoint%full_grid, gamma_centered=kpoint%gamma_centered, &
                         inversion_symmetry_only=kpoint%inversion_symmetry_only, &
                         use_spglib_reduction= &
                         kpoint%symmetry_reduction_method == use_spglib_kpoint_symmetry, &
                         use_spglib_backend=kpoint%symmetry_backend == use_spglib_kpoint_backend, &
                         cartesian_half_turns=kpoint%cartesian_half_turns, &
                         proper_rotations_only=kpoint%proper_rotations_only, &
                         integration_grids=kpoint%integration_grids, &
                         angular_rotations=kpoint%angular_rotations)
         IF (crys_sym%inversion_only) kpoint%inversion_symmetry_only = .TRUE.
         kpoint%nkp = crys_sym%nkpoint
         ALLOCATE (kpoint%xkp(3, kpoint%nkp), kpoint%wkp(kpoint%nkp))
         wsum = SUM(crys_sym%wkpoint)
         DO ik = 1, kpoint%nkp
            kpoint%xkp(1:3, ik) = crys_sym%xkpoint(1:3, ik)
            kpoint%wkp(ik) = crys_sym%wkpoint(ik)/wsum
         END DO
         IF (crys_sym%nrtot > 0 .AND. .NOT. crys_sym%fullgrid .AND. &
             crys_sym%istriz == 1 .AND. .NOT. crys_sym%inversion_only) THEN
            CALL kp_link_index_create(crys_sym%kplink(2, :), kpoint%nkp, kp_link_start, kp_link_order)
            CALL kp_rotation_cache_create(crys_sym, cell, srot_cache, frot_cache, krot_cache)
         END IF

         eps_kpoint = MAX(1.e-12_dp, 10.0_dp*kpoint%eps_geo)
         ! print output
         IF (kpoint%symmetry) CALL print_crys_symmetry(crys_sym)
         IF (kpoint%symmetry) CALL print_kp_symmetry(crys_sym)

         ! transfer symmetry information
         ALLOCATE (kpoint%kp_sym(kpoint%nkp))
         DO ik = 1, kpoint%nkp
            CALL kp_symmetry_import(kpoint, crys_sym, ik, natom, scoord, agauge, eps_kpoint, &
                                    kp_link_start, kp_link_order, srot_cache, frot_cache, krot_cache)
         END DO
         IF (kpoint%symmetry) THEN
            nkind = MAXVAL(atype)
            ns = crys_sym%nrtot
            ALLOCATE (kpoint%kind_rotmat(ns, nkind))
            DO i = 1, ns
               DO j = 1, nkind
                  NULLIFY (kpoint%kind_rotmat(i, j)%rmat)
               END DO
            END DO
            ALLOCATE (kpoint%kind_rotmat_aux(ns, nkind))
            DO i = 1, ns
               DO j = 1, nkind
                  NULLIFY (kpoint%kind_rotmat_aux(i, j)%rmat)
               END DO
            END DO
            ALLOCATE (kpoint%ibrot(ns))
            kpoint%ibrot(1:ns) = crys_sym%ibrot(1:ns)
         END IF

         CALL release_csym_type(crys_sym)
         DEALLOCATE (scoord, atype)
         DEALLOCATE (agauge)

      CASE ("GENERAL")
         NULLIFY (xkp_full, wkp_full)
         IF (ASSOCIATED(kpoint%xkp_input)) THEN
            xkp_full => kpoint%xkp_input
            wkp_full => kpoint%wkp_input
         ELSE
            xkp_full => kpoint%xkp
            wkp_full => kpoint%wkp
         END IF
         CPASSERT(ASSOCIATED(xkp_full))
         CPASSERT(ASSOCIATED(wkp_full))
         IF (.NOT. ASSOCIATED(kpoint%xkp_input)) THEN
            ALLOCATE (kpoint%xkp_input(3, SIZE(wkp_full)), kpoint%wkp_input(SIZE(wkp_full)))
            kpoint%xkp_input(1:3, 1:SIZE(wkp_full)) = xkp_full(1:3, 1:SIZE(wkp_full))
            kpoint%wkp_input(1:SIZE(wkp_full)) = wkp_full(1:SIZE(wkp_full))
            xkp_full => kpoint%xkp_input
            wkp_full => kpoint%wkp_input
         END IF
         IF (.NOT. kpoint%symmetry) THEN
            IF (.NOT. ASSOCIATED(kpoint%xkp)) THEN
               kpoint%nkp = SIZE(wkp_full)
               ALLOCATE (kpoint%xkp(3, kpoint%nkp), kpoint%wkp(kpoint%nkp))
               kpoint%xkp(1:3, 1:kpoint%nkp) = xkp_full(1:3, 1:kpoint%nkp)
               kpoint%wkp(1:kpoint%nkp) = wkp_full(1:kpoint%nkp)
            END IF
            ! default: no symmetry settings
            ALLOCATE (kpoint%kp_sym(kpoint%nkp))
            DO i = 1, kpoint%nkp
               NULLIFY (kpoint%kp_sym(i)%kpoint_sym)
               CALL kpoint_sym_create(kpoint%kp_sym(i)%kpoint_sym)
            END DO
         ELSE
            IF (kpoint%verbose) THEN
               iounit = cp_logger_get_default_io_unit()
            ELSE
               iounit = -1
            END IF
            natom = SIZE(particle_set)
            ALLOCATE (scoord(3, natom), atype(natom))
            DO i = 1, natom
               CALL get_atomic_kind(atomic_kind=particle_set(i)%atomic_kind, kind_number=atype(i))
               CALL real_to_scaled(scoord(1:3, i), particle_set(i)%r(1:3), cell)
            END DO
            ALLOCATE (kpoint%atype(natom))
            kpoint%atype = atype
            ALLOCATE (agauge(3, natom))
            DO i = 1, natom
               r_pbc(1:3) = pbc_stable(particle_set(i)%r(1:3), cell)
               CALL real_to_scaled(scoord_pbc, r_pbc, cell)
               agauge(1:3, i) = NINT(scoord_pbc(1:3) - scoord(1:3, i))
            END DO

            CALL crys_sym_gen(crys_sym, scoord, atype, cell%hmat, delta=kpoint%eps_geo, iounit=iounit, &
                              use_spglib=(kpoint%symmetry_backend == use_spglib_kpoint_backend .OR. &
                                          kpoint%symmetry_reduction_method == use_spglib_kpoint_symmetry))
            CALL kpoint_gen_general(crys_sym, xkp_full, wkp_full, symm=kpoint%symmetry, &
                                    full_grid=kpoint%full_grid, &
                                    inversion_symmetry_only=kpoint%inversion_symmetry_only, &
                                    use_spglib_reduction= &
                                    kpoint%symmetry_reduction_method == use_spglib_kpoint_symmetry, &
                                    use_spglib_backend=kpoint%symmetry_backend == use_spglib_kpoint_backend, &
                                    cartesian_half_turns=kpoint%cartesian_half_turns, &
                                    proper_rotations_only=kpoint%proper_rotations_only, &
                                    integration_grids=kpoint%integration_grids, &
                                    angular_rotations=kpoint%angular_rotations)
            IF (crys_sym%inversion_only) kpoint%inversion_symmetry_only = .TRUE.
            IF (ASSOCIATED(kpoint%xkp)) THEN
               DEALLOCATE (kpoint%xkp)
               NULLIFY (kpoint%xkp)
            END IF
            IF (ASSOCIATED(kpoint%wkp)) THEN
               DEALLOCATE (kpoint%wkp)
               NULLIFY (kpoint%wkp)
            END IF
            kpoint%nkp = crys_sym%nkpoint
            ALLOCATE (kpoint%xkp(3, kpoint%nkp), kpoint%wkp(kpoint%nkp))
            wsum = SUM(crys_sym%wkpoint)
            DO ik = 1, kpoint%nkp
               kpoint%xkp(1:3, ik) = crys_sym%xkpoint(1:3, ik)
               kpoint%wkp(ik) = crys_sym%wkpoint(ik)/wsum
            END DO
            IF (crys_sym%nrtot > 0 .AND. .NOT. crys_sym%fullgrid .AND. &
                crys_sym%istriz == 1 .AND. .NOT. crys_sym%inversion_only) THEN
               CALL kp_link_index_create(crys_sym%kplink(2, :), kpoint%nkp, kp_link_start, kp_link_order)
               CALL kp_rotation_cache_create(crys_sym, cell, srot_cache, frot_cache, krot_cache)
            END IF

            eps_kpoint = MAX(1.e-12_dp, 10.0_dp*kpoint%eps_geo)
            CALL print_crys_symmetry(crys_sym)
            CALL print_kp_symmetry(crys_sym)

            ALLOCATE (kpoint%kp_sym(kpoint%nkp))
            DO ik = 1, kpoint%nkp
               CALL kp_symmetry_import(kpoint, crys_sym, ik, natom, scoord, agauge, eps_kpoint, &
                                       kp_link_start, kp_link_order, srot_cache, frot_cache, krot_cache)
            END DO
            nkind = MAXVAL(atype)
            ns = crys_sym%nrtot
            ALLOCATE (kpoint%kind_rotmat(ns, nkind))
            DO i = 1, ns
               DO j = 1, nkind
                  NULLIFY (kpoint%kind_rotmat(i, j)%rmat)
               END DO
            END DO
            ALLOCATE (kpoint%kind_rotmat_aux(ns, nkind))
            DO i = 1, ns
               DO j = 1, nkind
                  NULLIFY (kpoint%kind_rotmat_aux(i, j)%rmat)
               END DO
            END DO
            ALLOCATE (kpoint%ibrot(ns))
            kpoint%ibrot(1:ns) = crys_sym%ibrot(1:ns)

            CALL release_csym_type(crys_sym)
            DEALLOCATE (scoord, atype)
            DEALLOCATE (agauge)
         END IF
      CASE DEFAULT
         CPABORT("Option invalid or unavailable for kpoint%kp_scheme")
      END SELECT

      ! check for consistency of options
      SELECT CASE (kpoint%kp_scheme)
      CASE ("NONE")
         ! don't use k-point code
      CASE ("GAMMA")
         CPASSERT(kpoint%nkp == 1)
         CPASSERT(SUM(ABS(kpoint%xkp)) <= 1.e-12_dp)
         CPASSERT(kpoint%wkp(1) == 1.0_dp)
         CPASSERT(.NOT. kpoint%symmetry)
      CASE ("GENERAL")
         CPASSERT(kpoint%nkp >= 1)
      CASE ("MONKHORST-PACK", "MACDONALD")
         CPASSERT(kpoint%nkp >= 1)
      END SELECT
      IF (kpoint%use_real_wfn) THEN
         ! what about inversion symmetry?
         ikloop: DO ik = 1, kpoint%nkp
            DO i = 1, 3
               spez = (kpoint%xkp(i, ik) == 0.0_dp .OR. kpoint%xkp(i, ik) == 0.5_dp)
               IF (.NOT. spez) EXIT ikloop
            END DO
         END DO ikloop
         IF (.NOT. spez) THEN
            ! Warning: real wfn might be wrong for this system
            CALL cp_warn(__LOCATION__, &
                         "A calculation using real wavefunctions is requested. "// &
                         "We could not determine if the symmetry of the system allows real wavefunctions. ")
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE kpoint_initialize

! **************************************************************************************************
!> \brief Initialize the kpoint environment
!> \param kpoint       Kpoint environment
!> \param para_env ...
!> \param blacs_env ...
!> \param with_aux_fit ...
! **************************************************************************************************
   SUBROUTINE kpoint_env_initialize(kpoint, para_env, blacs_env, with_aux_fit)

      TYPE(kpoint_type), INTENT(INOUT)                   :: kpoint
      TYPE(mp_para_env_type), INTENT(IN), TARGET         :: para_env
      TYPE(cp_blacs_env_type), INTENT(IN), TARGET        :: blacs_env
      LOGICAL, INTENT(IN), OPTIONAL                      :: with_aux_fit

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_env_initialize'

      INTEGER                                            :: handle, igr, ngr, niogrp, nkp, &
                                                            nkp_grp, nkp_loc, npe, unit_nr
      INTEGER, DIMENSION(2)                              :: dims, pos
      LOGICAL                                            :: aux_fit
      TYPE(mp_cart_type)                                 :: comm_cart
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp, para_env_kp

      CALL timeset(routineN, handle)

      IF (PRESENT(with_aux_fit)) THEN
         aux_fit = with_aux_fit
      ELSE
         aux_fit = .FALSE.
      END IF

      kpoint%para_env => para_env
      CALL kpoint%para_env%retain()
      kpoint%blacs_env_all => blacs_env
      CALL kpoint%blacs_env_all%retain()

      CPASSERT(.NOT. ASSOCIATED(kpoint%kp_env))
      IF (aux_fit) THEN
         CPASSERT(.NOT. ASSOCIATED(kpoint%kp_aux_env))
      END IF

      nkp = kpoint%nkp
      npe = para_env%num_pe
      IF (npe == 1) THEN
         ! only one process available -> owns all kpoints
         ALLOCATE (kpoint%kp_dist(2, 1))
         kpoint%kp_dist(1, 1) = 1
         kpoint%kp_dist(2, 1) = nkp
         kpoint%kp_range(1) = 1
         kpoint%kp_range(2) = nkp

         ! parallel environments
         kpoint%para_env_kp => para_env
         CALL kpoint%para_env_kp%retain()
         kpoint%para_env_inter_kp => para_env
         CALL kpoint%para_env_inter_kp%retain()
         kpoint%iogrp = .TRUE.
         kpoint%nkp_groups = 1
      ELSE
         IF (kpoint%parallel_group_size == -1) THEN
            ! Maximum parallelization over kpoints with equal-sized MPI groups.
            ! Each group must own at least one kpoint; their kpoint counts may differ.
            DO igr = npe, 1, -1
               IF (MOD(npe, igr) /= 0) CYCLE
               nkp_grp = npe/igr
               IF (nkp_grp > nkp) CYCLE
               ngr = igr
            END DO
         ELSE IF (kpoint%parallel_group_size == 0) THEN
            ! no parallelization over kpoints
            ngr = npe
         ELSE IF (kpoint%parallel_group_size > 0) THEN
            ngr = MIN(kpoint%parallel_group_size, npe)
         ELSE
            CPABORT("kpoint%parallel_group_size cannot be smaller than -1")
         END IF
         nkp_grp = npe/ngr
         ! processor dimensions
         dims(1) = ngr
         dims(2) = nkp_grp
         IF ((dims(1)*dims(2) /= npe)) THEN
            CPABORT("Number of processors is not divisible by the kpoint group size.")
         END IF
         IF (nkp_grp > nkp) THEN
            CPABORT("Too many kpoint groups. Increase PARALLEL_GROUP_SIZE.")
         END IF

         ! Create the subgroups, one for each k-point group and one interconnecting group
         CALL comm_cart%create(comm_old=para_env, ndims=2, dims=dims)
         pos = comm_cart%mepos_cart
         ALLOCATE (para_env_kp)
         CALL para_env_kp%from_split(comm_cart, pos(2))
         ALLOCATE (para_env_inter_kp)
         CALL para_env_inter_kp%from_split(comm_cart, pos(1))
         CALL comm_cart%free()

         niogrp = 0
         IF (para_env%is_source()) niogrp = 1
         CALL para_env_kp%sum(niogrp)
         kpoint%iogrp = (niogrp == 1)

         ! parallel groups
         kpoint%para_env_kp => para_env_kp
         kpoint%para_env_inter_kp => para_env_inter_kp

         ! distribution of kpoints
         ALLOCATE (kpoint%kp_dist(2, nkp_grp))
         DO igr = 1, nkp_grp
            kpoint%kp_dist(1:2, igr) = get_limit(nkp, nkp_grp, igr - 1)
         END DO
         ! local kpoints
         kpoint%kp_range(1:2) = kpoint%kp_dist(1:2, para_env_inter_kp%mepos + 1)
         nkp_loc = kpoint%kp_range(2) - kpoint%kp_range(1) + 1

         unit_nr = cp_logger_get_default_io_unit()

         IF (unit_nr > 0 .AND. kpoint%verbose) THEN
            WRITE (unit_nr, *)
            WRITE (unit_nr, FMT="(T2,A,T71,I10)") "KPOINTS| Total number of kpoints", nkp
            WRITE (unit_nr, FMT="(T2,A,T71,I10)") "KPOINTS| Number of kpoint groups ", nkp_grp
            WRITE (unit_nr, FMT="(T2,A,T71,I10)") "KPOINTS| Size of each kpoint group", ngr
            IF (MOD(nkp, nkp_grp) == 0) THEN
               WRITE (unit_nr, FMT="(T2,A,T71,I10)") "KPOINTS| Number of kpoints per group", nkp_loc
            ELSE
               WRITE (unit_nr, FMT="(T2,A,T71,I10)") "KPOINTS| Minimum number of kpoints per group", nkp/nkp_grp
               WRITE (unit_nr, FMT="(T2,A,T71,I10)") "KPOINTS| Maximum number of kpoints per group", nkp/nkp_grp + 1
            END IF
         END IF
         kpoint%nkp_groups = nkp_grp

      END IF

      nkp_loc = kpoint%kp_range(2) - kpoint%kp_range(1) + 1
      CALL create_local_environments(kpoint%kp_env)
      IF (aux_fit) CALL create_local_environments(kpoint%kp_aux_env)

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Allocate and initialize the states owned by this k-point group.
!> \param env Owned local states for the orbital or ADMM basis.
! **************************************************************************************************
      SUBROUTINE create_local_environments(env)
         TYPE(kpoint_env_type), INTENT(OUT), POINTER        :: env(:)

         INTEGER                                            :: ik, ikk

         ALLOCATE (env(nkp_loc))
         DO ik = 1, nkp_loc
            ikk = kpoint%kp_range(1) + ik - 1
            env(ik)%nkpoint = ikk
            env(ik)%wkp = kpoint%wkp(ikk)
            env(ik)%xkp(:) = kpoint%xkp(1:3, ikk)
            env(ik)%is_local = (kpoint%para_env_kp%num_pe == 1)
         END DO
      END SUBROUTINE create_local_environments

   END SUBROUTINE kpoint_env_initialize

! **************************************************************************************************
!> \brief Initialize a set of MOs and density matrix for each kpoint (kpoint group)
!> \param kpoint  Kpoint environment
!> \param mos     Reference MOs (global)
!> \param added_mos ...
!> \param for_aux_fit ...
!> \param alloc_dm Allocate per-kpoint density and energy-weighted density matrices (default .TRUE.)
! **************************************************************************************************
   SUBROUTINE kpoint_initialize_mos(kpoint, mos, added_mos, for_aux_fit, alloc_dm)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(mo_set_type), DIMENSION(:), INTENT(INOUT)     :: mos
      INTEGER, INTENT(IN), OPTIONAL                      :: added_mos
      LOGICAL, OPTIONAL                                  :: for_aux_fit
      LOGICAL, INTENT(IN), OPTIONAL                      :: alloc_dm

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_initialize_mos'

      INTEGER                                            :: handle, ik, is, nadd, nao, &
                                                            nelectron, nkp_loc, nmo, nmorig(2), &
                                                            nspin
      LOGICAL                                            :: aux_fit, my_alloc_dm
      REAL(KIND=dp)                                      :: flexible_electron_count, maxocc, n_el_f
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_pool_type), POINTER     :: ao_ao_fm_pool
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(qs_matrix_pools_type), POINTER                :: mpools

      CALL timeset(routineN, handle)

      IF (PRESENT(for_aux_fit)) THEN
         aux_fit = for_aux_fit
      ELSE
         aux_fit = .FALSE.
      END IF
      IF (PRESENT(alloc_dm)) THEN
         my_alloc_dm = alloc_dm
      ELSE
         my_alloc_dm = .TRUE.
      END IF

      CPASSERT(ASSOCIATED(kpoint))

      IF (aux_fit) THEN
         CPASSERT(ASSOCIATED(kpoint%kp_aux_env))
      END IF

      IF (PRESENT(added_mos)) THEN
         nadd = added_mos
      ELSE
         nadd = 0
      END IF

      nspin = SIZE(mos, 1)
      nkp_loc = kpoint%kp_range(2) - kpoint%kp_range(1) + 1
      IF (nkp_loc > 0) THEN
         IF (aux_fit) THEN
            CPASSERT(SIZE(kpoint%kp_aux_env) == nkp_loc)
         ELSE
            CPASSERT(SIZE(kpoint%kp_env) == nkp_loc)
         END IF
         ! Allocate one MO set per spin; its coefficient matrix owns the scalar type.
         DO ik = 1, nkp_loc
            IF (aux_fit) THEN
               kp => kpoint%kp_aux_env(ik)
            ELSE
               kp => kpoint%kp_env(ik)
            END IF
            ALLOCATE (kp%mos(nspin))
            DO is = 1, nspin
               CALL get_mo_set(mos(is), nao=nao, nmo=nmo, nelectron=nelectron, &
                               n_el_f=n_el_f, maxocc=maxocc, flexible_electron_count=flexible_electron_count)
               ! aux ADMM basis keeps the orbital nmo; do not cap at aux nao
               IF (.NOT. aux_fit) nmo = MIN(nao, nmo + nadd)
               CALL allocate_mo_set(kp%mos(is), nao, nmo, nelectron, n_el_f, maxocc, &
                                    flexible_electron_count)
            END DO
            ! freshly allocated MOS carry no coefficients: solvers must
            ! cold-start again until an extrapolation refills them
            kp%mos_prefilled = .FALSE.
         END DO

         ! generate the blacs environment for the kpoint group
         ! we generate a blacs env for each kpoint group in parallel
         ! we assume here that the group para_env_inter_kp will connect
         ! equivalent parts of fm matrices, i.e. no reshuffeling of processors
         NULLIFY (blacs_env)
         IF (ASSOCIATED(kpoint%blacs_env)) THEN
            blacs_env => kpoint%blacs_env
         ELSE
            CALL cp_blacs_env_create(blacs_env=blacs_env, para_env=kpoint%para_env_kp)
            kpoint%blacs_env => blacs_env
         END IF

         ! set possible new number of MOs
         DO is = 1, nspin
            CALL get_mo_set(mos(is), nmo=nmorig(is))
            IF (aux_fit) THEN
               nmo = nmorig(is)
            ELSE
               nmo = MIN(nao, nmorig(is) + nadd)
            END IF
            CALL set_mo_set(mos(is), nmo=nmo)
         END DO
         ! matrix pools for the kpoint group, information on MOs is transferred using
         ! generic mos structure
         NULLIFY (mpools)
         CALL mpools_create(mpools=mpools)
         CALL mpools_rebuild_fm_pools(mpools=mpools, mos=mos, &
                                      blacs_env=blacs_env, para_env=kpoint%para_env_kp)

         IF (aux_fit) THEN
            kpoint%mpools_aux_fit => mpools
         ELSE
            kpoint%mpools => mpools
         END IF

         ! reset old number of MOs
         DO is = 1, nspin
            CALL set_mo_set(mos(is), nmo=nmorig(is))
         END DO

         IF (my_alloc_dm) THEN
            ! allocate density matrices
            CALL mpools_get(mpools, ao_ao_fm_pool=ao_ao_fm_pool)
            matrix_struct => fm_pool_get_el_struct(ao_ao_fm_pool)
            DO ik = 1, nkp_loc
               IF (aux_fit) THEN
                  kp => kpoint%kp_aux_env(ik)
               ELSE
                  kp => kpoint%kp_env(ik)
               END IF
               CALL kp%release_density()
               kp%density_struct => matrix_struct
               IF (kpoint%use_real_wfn) THEN
                  ALLOCATE (kp%pmat(nspin), kp%wmat(nspin))
                  DO is = 1, nspin
                     CALL cp_fm_create(kp%pmat(is), matrix_struct)
                     CALL cp_fm_create(kp%wmat(is), matrix_struct)
                  END DO
               ELSE
                  ALLOCATE (kp%cpmat(nspin), kp%cwmat(nspin))
                  DO is = 1, nspin
                     CALL cp_cfm_create(kp%cpmat(is), matrix_struct)
                     CALL cp_cfm_create(kp%cwmat(is), matrix_struct)
                  END DO
               END IF
            END DO
         END IF

      END IF

      CALL timestop(handle)

   END SUBROUTINE kpoint_initialize_mos

! **************************************************************************************************
!> \brief ...
!> \param kpoint ...
! **************************************************************************************************
   SUBROUTINE kpoint_initialize_mo_set(kpoint)
      TYPE(kpoint_type), POINTER                         :: kpoint

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_initialize_mo_set'

      INTEGER                                            :: handle, ik, ispin
      TYPE(cp_fm_pool_p_type), DIMENSION(:), POINTER     :: ao_mo_fm_pools
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: moskp

      CALL timeset(routineN, handle)

      DO ik = 1, SIZE(kpoint%kp_env)
         CALL mpools_get(kpoint%mpools, ao_mo_fm_pools=ao_mo_fm_pools)
         moskp => kpoint%kp_env(ik)%mos
         CPASSERT(ASSOCIATED(moskp))
         DO ispin = 1, SIZE(moskp)
            IF (ASSOCIATED(moskp(ispin)%mo_coeff) .OR. &
                ASSOCIATED(moskp(ispin)%cmo_coeff)) CYCLE
            CALL init_mo_set(moskp(ispin), fm_pool=ao_mo_fm_pools(ispin)%pool, &
                             name="kpoints", complex_coeff=.NOT. kpoint%use_real_wfn)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE kpoint_initialize_mo_set

! **************************************************************************************************
!> \brief Generates the mapping of cell indices and linear RS index
!>        CELL (0,0,0) is always mapped to index 1
!> \param kpoint    Kpoint environment
!> \param sab_nl    Defining neighbour list
!> \param para_env  Parallel environment
!> \param nimages   [output]
! **************************************************************************************************
   SUBROUTINE kpoint_init_cell_index(kpoint, sab_nl, para_env, nimages)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: nimages

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_init_cell_index'

      INTEGER                                            :: handle, i1, i2, i3, ic, icount, it, &
                                                            ncount
      INTEGER, DIMENSION(3)                              :: cell, itm
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell, list
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index, cti
      LOGICAL                                            :: new
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      NULLIFY (cell_to_index, index_to_cell)

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(kpoint))

      ALLOCATE (list(3, 125))
      list = 0
      icount = 1

      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, cell=cell)

         new = .TRUE.
         DO ic = 1, icount
            IF (cell(1) == list(1, ic) .AND. cell(2) == list(2, ic) .AND. &
                cell(3) == list(3, ic)) THEN
               new = .FALSE.
               EXIT
            END IF
         END DO
         IF (new) THEN
            icount = icount + 1
            IF (icount > SIZE(list, 2)) THEN
               CALL reallocate(list, 1, 3, 1, 2*SIZE(list, 2))
            END IF
            list(1:3, icount) = cell(1:3)
         END IF

      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      itm(1) = MAXVAL(ABS(list(1, 1:icount)))
      itm(2) = MAXVAL(ABS(list(2, 1:icount)))
      itm(3) = MAXVAL(ABS(list(3, 1:icount)))
      CALL para_env%max(itm)
      it = MAXVAL(itm(1:3))
      IF (ASSOCIATED(kpoint%cell_to_index)) THEN
         DEALLOCATE (kpoint%cell_to_index)
      END IF
      ALLOCATE (kpoint%cell_to_index(-itm(1):itm(1), -itm(2):itm(2), -itm(3):itm(3)))
      cell_to_index => kpoint%cell_to_index
      cti => cell_to_index
      cti(:, :, :) = 0
      DO ic = 1, icount
         i1 = list(1, ic)
         i2 = list(2, ic)
         i3 = list(3, ic)
         cti(i1, i2, i3) = ic
      END DO
      CALL para_env%sum(cti)
      ncount = 0
      DO i1 = -itm(1), itm(1)
         DO i2 = -itm(2), itm(2)
            DO i3 = -itm(3), itm(3)
               IF (cti(i1, i2, i3) == 0) THEN
                  cti(i1, i2, i3) = 1000000
               ELSE
                  ncount = ncount + 1
                  cti(i1, i2, i3) = (ABS(i1) + ABS(i2) + ABS(i3))*1000 + ABS(i3)*100 + ABS(i2)*10 + ABS(i1)
                  cti(i1, i2, i3) = cti(i1, i2, i3) + (i1 + i2 + i3)
               END IF
            END DO
         END DO
      END DO

      IF (ASSOCIATED(kpoint%index_to_cell)) THEN
         DEALLOCATE (kpoint%index_to_cell)
      END IF
      ALLOCATE (kpoint%index_to_cell(3, ncount))
      index_to_cell => kpoint%index_to_cell
      DO ic = 1, ncount
         cell = MINLOC(cti)
         i1 = cell(1) - 1 - itm(1)
         i2 = cell(2) - 1 - itm(2)
         i3 = cell(3) - 1 - itm(3)
         cti(i1, i2, i3) = 1000000
         index_to_cell(1, ic) = i1
         index_to_cell(2, ic) = i2
         index_to_cell(3, ic) = i3
      END DO
      cti(:, :, :) = 0
      DO ic = 1, ncount
         i1 = index_to_cell(1, ic)
         i2 = index_to_cell(2, ic)
         i3 = index_to_cell(3, ic)
         cti(i1, i2, i3) = ic
      END DO

      ! keep pointer to this neighborlist
      kpoint%sab_nl => sab_nl

      ! set number of images
      nimages = SIZE(index_to_cell, 2)

      DEALLOCATE (list)

      CALL timestop(handle)

   END SUBROUTINE kpoint_init_cell_index

! **************************************************************************************************
!> \brief Given the eigenvalues of all kpoints, calculates the occupation numbers
!> \param kpoint  Kpoint environment
!> \param smear   Smearing information
!> \param probe ...
!> \param added_mos_auto ...
!> \param added_mos_auto_grow ...
!> \param separate_spin_occupations enforce the electron count of each spin channel
!> \param relax_multiplicity_failed RELAX_MULTIPLICITY could not be used, the multiplicity was kept
! **************************************************************************************************
   SUBROUTINE kpoint_set_mo_occupation( &
      kpoint, smear, probe, added_mos_auto, added_mos_auto_grow, separate_spin_occupations, &
      relax_multiplicity_failed)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(smear_type)                                   :: smear
      TYPE(hairy_probes_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: probe
      LOGICAL, DIMENSION(:), INTENT(IN), OPTIONAL        :: added_mos_auto
      LOGICAL, INTENT(OUT), OPTIONAL                     :: added_mos_auto_grow
      LOGICAL, INTENT(IN), OPTIONAL                      :: separate_spin_occupations
      LOGICAL, INTENT(OUT), OPTIONAL                     :: relax_multiplicity_failed

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_set_mo_occupation'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: csmatrix
      INTEGER                                            :: handle, ik, ikpgr, ispin, kplocal, nao, &
                                                            nb, ncol_global, ne_a, ne_b, &
                                                            nelectron, nkp, nmo, nrow_global, nspin
      INTEGER, DIMENSION(2)                              :: kp_range, n_occupied
      LOGICAL                                            :: multiplicity_is_kept, &
                                                            my_added_mos_auto_grow, &
                                                            my_separate_spin_occupations
      REAL(KIND=dp)                                      :: kTS, kTS_spin(2), mu, mus(2), nel, &
                                                            relax_multiplicity
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: smatrix
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: weig, wocc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: icoeff, rcoeff
      REAL(KIND=dp), DIMENSION(2)                        :: spin_targets
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation, wkp
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(mo_set_type), POINTER                         :: mo_set
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp

      CALL timeset(routineN, handle)

      multiplicity_is_kept = .FALSE.
      my_added_mos_auto_grow = .FALSE.
      IF (PRESENT(added_mos_auto_grow)) added_mos_auto_grow = .FALSE.

      ! first collect all the eigenvalues
      CALL get_kpoint_info(kpoint, nkp=nkp)
      kp => kpoint%kp_env(1)
      nspin = SIZE(kp%mos)
      my_separate_spin_occupations = smearing_separate_spin(smear%fixed_mag_mom)
      IF (PRESENT(separate_spin_occupations)) THEN
         my_separate_spin_occupations = my_separate_spin_occupations .OR. separate_spin_occupations
      END IF
      mo_set => kp%mos(1)
      CALL get_mo_set(mo_set, nmo=nmo, nao=nao, nelectron=nelectron, &
                      flexible_electron_count=relax_multiplicity)
      ne_a = nelectron
      ne_b = 0
      IF (nspin == 2) THEN
         CALL get_mo_set(kp%mos(2), nmo=nb, nelectron=ne_b)
         CPASSERT(nmo == nb)
      END IF
      spin_targets(:) = smearing_spin_targets([ne_a, ne_b], smear%fixed_mag_mom)
      ALLOCATE (weig(nmo, nkp, nspin), wocc(nmo, nkp, nspin))
      weig = 0.0_dp
      wocc = 0.0_dp
      IF (PRESENT(probe)) THEN
         ALLOCATE (rcoeff(nao, nmo, nkp, nspin), icoeff(nao, nmo, nkp, nspin))
         rcoeff = 0.0_dp !coeff, real part
         icoeff = 0.0_dp !coeff, imaginary part
      END IF
      CALL get_kpoint_info(kpoint, kp_range=kp_range)
      kplocal = kp_range(2) - kp_range(1) + 1
      DO ikpgr = 1, kplocal
         ik = kp_range(1) + ikpgr - 1
         kp => kpoint%kp_env(ikpgr)
         DO ispin = 1, nspin
            mo_set => kp%mos(ispin)
            CALL get_mo_set(mo_set, eigenvalues=eigenvalues)
            weig(1:nmo, ik, ispin) = eigenvalues(1:nmo)
            IF (PRESENT(probe)) THEN
               IF (kpoint%use_real_wfn) THEN
                  CALL get_mo_set(mo_set, mo_coeff=mo_coeff)
                  CALL cp_fm_get_info(mo_coeff, nrow_global=nrow_global, ncol_global=ncol_global)
                  ALLOCATE (smatrix(nrow_global, ncol_global))
                  CALL cp_fm_get_submatrix(mo_coeff, smatrix)
                  rcoeff(1:nao, 1:nmo, ik, ispin) = smatrix(1:nao, 1:nmo)
                  DEALLOCATE (smatrix)
               ELSE
                  CALL get_mo_set(mo_set, cmo_coeff=cmo_coeff)
                  CALL cp_cfm_get_info(cmo_coeff, nrow_global=nrow_global, ncol_global=ncol_global)
                  ALLOCATE (csmatrix(nrow_global, ncol_global))
                  CALL cp_cfm_get_submatrix(cmo_coeff, csmatrix)
                  rcoeff(1:nao, 1:nmo, ik, ispin) = REAL(csmatrix(1:nao, 1:nmo), KIND=dp)
                  icoeff(1:nao, 1:nmo, ik, ispin) = AIMAG(csmatrix(1:nao, 1:nmo))
                  DEALLOCATE (csmatrix)
               END IF
            END IF
         END DO
      END DO
      CALL get_kpoint_info(kpoint, para_env_inter_kp=para_env_inter_kp)
      CALL para_env_inter_kp%sum(weig)

      IF (PRESENT(probe)) THEN
         CALL para_env_inter_kp%sum(rcoeff)
         CALL para_env_inter_kp%sum(icoeff)
      END IF

      CALL get_kpoint_info(kpoint, wkp=wkp)
      kTS_spin = 0.0_dp

!calling of HP module HERE, before smear
      IF (PRESENT(probe)) THEN
         smear%do_smear = .FALSE. !ensures smearing is switched off

         IF (nspin == 1) THEN
            nel = REAL(nelectron, KIND=dp)
            CALL probe_occupancy_kp(wocc(:, :, :), mus(1), kTS, weig(:, :, :), rcoeff(:, :, :, :), icoeff(:, :, :, :), 2.0d0, &
                                    probe, nel, wkp)
         ELSE
            nel = REAL(ne_a, KIND=dp) + REAL(ne_b, KIND=dp)
            CALL probe_occupancy_kp(wocc(:, :, :), mu, kTS, weig(:, :, :), rcoeff(:, :, :, :), icoeff(:, :, :, :), 1.0d0, &
                                    probe, nel, wkp)
            kTS = kTS/2._dp
            mus(1:2) = mu
         END IF

         DO ikpgr = 1, kplocal
            ik = kp_range(1) + ikpgr - 1
            kp => kpoint%kp_env(ikpgr)
            DO ispin = 1, nspin
               mo_set => kp%mos(ispin)
               CALL get_mo_set(mo_set, eigenvalues=eigenvalues, occupation_numbers=occupation)
               eigenvalues(1:nmo) = weig(1:nmo, ik, ispin)
               occupation(1:nmo) = wocc(1:nmo, ik, ispin)
               mo_set%kTS = kTS
               mo_set%mu = mus(ispin)

            END DO
         END DO

         DEALLOCATE (weig, wocc, rcoeff, icoeff)

      END IF

      IF (PRESENT(probe) .EQV. .FALSE.) THEN
         IF (smear%do_smear) THEN
            SELECT CASE (smear%method)
            CASE (smear_fermi_dirac)
               ! finite electronic temperature
               IF (nspin == 1) THEN
                  nel = REAL(nelectron, KIND=dp)
                  CALL Smearkp(wocc(:, :, 1:1), mus(1), kTS, weig(:, :, 1:1), nel, wkp, &
                               smear%electronic_temperature, 2.0_dp, smear_fermi_dirac)
                  kTS_spin(1) = kTS
               ELSE IF (my_separate_spin_occupations) THEN
                  nel = spin_targets(1)
                  CALL Smearkp(wocc(:, :, 1:1), mus(1), kTS, weig(:, :, 1:1), nel, wkp, &
                               smear%electronic_temperature, 1.0_dp, smear_fermi_dirac)
                  kTS_spin(1) = kTS
                  nel = spin_targets(2)
                  CALL Smearkp(wocc(:, :, 2:2), mus(2), kTS, weig(:, :, 2:2), nel, wkp, &
                               smear%electronic_temperature, 1.0_dp, smear_fermi_dirac)
                  kTS_spin(2) = kTS
               ELSE
                  nel = REAL(ne_a, KIND=dp) + REAL(ne_b, KIND=dp)
                  CALL Smearkp(wocc(:, :, :), mu, kTS, weig(:, :, :), nel, wkp, &
                               smear%electronic_temperature, 1.0_dp, smear_fermi_dirac)
                  kTS = kTS/2._dp
                  kTS_spin(1:2) = kTS
                  mus(1:2) = mu
               END IF
            CASE (smear_gaussian, smear_mp, smear_mv)
               IF (nspin == 1) THEN
                  nel = REAL(nelectron, KIND=dp)
                  CALL Smearkp(wocc(:, :, 1:1), mus(1), kTS, weig(:, :, 1:1), nel, wkp, &
                               smear%smearing_width, 2.0_dp, smear%method)
                  kTS_spin(1) = kTS
               ELSE IF (my_separate_spin_occupations) THEN
                  nel = spin_targets(1)
                  CALL Smearkp(wocc(:, :, 1:1), mus(1), kTS, weig(:, :, 1:1), nel, wkp, &
                               smear%smearing_width, 1.0_dp, smear%method)
                  kTS_spin(1) = kTS
                  nel = spin_targets(2)
                  CALL Smearkp(wocc(:, :, 2:2), mus(2), kTS, weig(:, :, 2:2), nel, wkp, &
                               smear%smearing_width, 1.0_dp, smear%method)
                  kTS_spin(2) = kTS
               ELSE
                  nel = REAL(ne_a, KIND=dp) + REAL(ne_b, KIND=dp)
                  CALL Smearkp(wocc(:, :, :), mu, kTS, weig(:, :, :), nel, wkp, &
                               smear%smearing_width, 1.0_dp, smear%method)
                  kTS = kTS/2._dp
                  kTS_spin(1:2) = kTS
                  mus(1:2) = mu
               END IF
            CASE DEFAULT
               CPABORT("kpoints: Selected smearing not (yet) supported")
            END SELECT
         ELSE
            ! fixed occupations (2/1)
            IF (nspin == 1) THEN
               nel = REAL(nelectron, KIND=dp)
               CALL Smearkp(wocc(:, :, 1:1), mus(1), kTS, weig(:, :, 1:1), nel, wkp, &
                            0.0_dp, 2.0_dp, smear_gaussian)
               kTS_spin(1) = kTS
            ELSE IF (relax_multiplicity > 0.0_dp) THEN
               ! Both spins are filled up to one common level. The alpha MOs are lowered by the
               ! tolerance, so that they are preferred if alpha and beta MOs are degenerate.
               nel = REAL(ne_a, KIND=dp) + REAL(ne_b, KIND=dp)
               weig(:, :, 1) = weig(:, :, 1) - relax_multiplicity
               CALL Smearkp(wocc(:, :, :), mu, kTS, weig(:, :, :), nel, wkp, &
                            0.0_dp, 1.0_dp, smear_gaussian)
               weig(:, :, 1) = weig(:, :, 1) + relax_multiplicity
               mus(1) = mu + relax_multiplicity
               mus(2) = mu
               IF (nmo < nao .AND. ANY(MATMUL(wkp, wocc(nmo, :, :)) > 0.0_dp)) THEN
                  CALL cp_warn(__LOCATION__, &
                               "RELAX_MULTIPLICITY: the highest calculated MO is occupied. Increase "// &
                               "SCF%ADDED_MOS to allow for a change of the multiplicity.")
               END IF
               ! No common level gives the right number of electrons if the highest occupied orbitals are
               ! degenerate, also at symmetry-equivalent k-points, which can only be filled together
               multiplicity_is_kept = ABS(SUM(MATMUL(wkp, SUM(wocc, DIM=1))) - nel) > electron_number_tolerance
               IF (multiplicity_is_kept) THEN
                  CALL cp_warn(__LOCATION__, &
                               "RELAX_MULTIPLICITY: degenerate orbitals, no common level of both spins gives "// &
                               "the right number of electrons. The multiplicity is kept in this SCF step.")
                  ! The same number of MOs at every k-point
                  n_occupied(:) = [ne_a, ne_b]
                  wocc(:, :, :) = 0.0_dp
                  DO ispin = 1, nspin
                     wocc(1:n_occupied(ispin), :, ispin) = 1.0_dp
                     IF (n_occupied(ispin) > 0) THEN
                        mus(ispin) = MAXVAL(weig(n_occupied(ispin), :, ispin), MASK=wkp > 0.0_dp)
                     ELSE
                        ! Below all MOs of the empty spin
                        mus(ispin) = MINVAL(weig(1, :, ispin), MASK=wkp > 0.0_dp) - relax_multiplicity
                     END IF
                  END DO
               END IF
            ELSE
               nel = REAL(ne_a, KIND=dp)
               CALL Smearkp(wocc(:, :, 1:1), mus(1), kTS, weig(:, :, 1:1), nel, wkp, &
                            0.0_dp, 1.0_dp, smear_gaussian)
               kTS_spin(1) = kTS
               nel = REAL(ne_b, KIND=dp)
               CALL Smearkp(wocc(:, :, 2:2), mus(2), kTS, weig(:, :, 2:2), nel, wkp, &
                            0.0_dp, 1.0_dp, smear_gaussian)
               kTS_spin(2) = kTS
            END IF
         END IF
         IF (PRESENT(relax_multiplicity_failed)) relax_multiplicity_failed = multiplicity_is_kept
         IF (smear%do_smear .AND. PRESENT(added_mos_auto)) THEN
            CALL kpoint_check_added_mos_auto_occupation( &
               wocc, wkp, smear, nspin, added_mos_auto, nao, my_added_mos_auto_grow)
         END IF
         IF (my_added_mos_auto_grow) THEN
            IF (PRESENT(added_mos_auto_grow)) THEN
               added_mos_auto_grow = .TRUE.
               DEALLOCATE (weig, wocc)
               CALL timestop(handle)
               RETURN
            ELSE
               CALL cp_abort(__LOCATION__, &
                             "K-point ADDED_MOS AUTO needs a larger virtual-space buffer, "// &
                             "but this call path cannot grow it.")
            END IF
         END IF
         DO ikpgr = 1, kplocal
            ik = kp_range(1) + ikpgr - 1
            kp => kpoint%kp_env(ikpgr)
            DO ispin = 1, nspin
               mo_set => kp%mos(ispin)
               CALL get_mo_set(mo_set, eigenvalues=eigenvalues, occupation_numbers=occupation)
               eigenvalues(1:nmo) = weig(1:nmo, ik, ispin)
               occupation(1:nmo) = wocc(1:nmo, ik, ispin)
               mo_set%kTS = kTS_spin(ispin)
               mo_set%mu = mus(ispin)
               IF (.NOT. smear%do_smear) THEN
                  ! Zero-width filling can give different occupied ranks at different k points.
                  kp%mos(ispin)%homo = COUNT(occupation(1:nmo) > 0.0_dp)
               END IF
            END DO
         END DO

         DEALLOCATE (weig, wocc)

      END IF

      CALL timestop(handle)

   END SUBROUTINE kpoint_set_mo_occupation

! **************************************************************************************************
!> \brief summarize whether weighted k-point smearing reaches the available band edges
!> \param wocc ...
!> \param wkp ...
!> \param smear ...
!> \param nspin ...
!> \param has_weight ...
!> \param first_fractional ...
!> \param last_occupied ...
!> \param last_occupied_spin ...
! **************************************************************************************************
   SUBROUTINE kpoint_smearing_edge_status(wocc, wkp, smear, nspin, has_weight, &
                                          first_fractional, last_occupied, last_occupied_spin)

      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: wocc
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: wkp
      TYPE(smear_type), INTENT(IN)                       :: smear
      INTEGER, INTENT(IN)                                :: nspin
      LOGICAL, INTENT(OUT)                               :: has_weight, first_fractional, &
                                                            last_occupied
      LOGICAL, DIMENSION(:), INTENT(OUT), OPTIONAL       :: last_occupied_spin

      INTEGER                                            :: ik, ispin, nmo
      LOGICAL                                            :: band_occupied
      REAL(KIND=dp)                                      :: eps_occ, maxocc, weight, weight_threshold

      has_weight = .FALSE.
      first_fractional = .FALSE.
      last_occupied = .FALSE.
      IF (PRESENT(last_occupied_spin)) last_occupied_spin(:) = .FALSE.
      IF (.NOT. smear%do_smear) RETURN

      nmo = SIZE(wocc, 1)
      IF (nmo < 1) RETURN
      eps_occ = MAX(smear%eps_fermi_dirac, 10.0_dp*EPSILON(1.0_dp))
      weight_threshold = 10.0_dp*EPSILON(1.0_dp)

      DO ispin = 1, MIN(nspin, SIZE(wocc, 3))
         maxocc = MERGE(2.0_dp, 1.0_dp, nspin == 1)
         DO ik = 1, MIN(SIZE(wkp), SIZE(wocc, 2))
            weight = ABS(wkp(ik))
            IF (weight <= weight_threshold) CYCLE
            has_weight = .TRUE.
            first_fractional = first_fractional .OR. &
                               ABS(wocc(1, ik, ispin) - maxocc) > eps_occ
            band_occupied = ABS(wocc(nmo, ik, ispin)) > eps_occ
            last_occupied = last_occupied .OR. band_occupied
            IF (band_occupied .AND. PRESENT(last_occupied_spin)) THEN
               IF (ispin <= SIZE(last_occupied_spin)) last_occupied_spin(ispin) = .TRUE.
            END IF
         END DO
      END DO

   END SUBROUTINE kpoint_smearing_edge_status

! **************************************************************************************************
!> \brief request ADDED_MOS AUTO growth if weighted k-point smearing occupies the last band
!> \param wocc ...
!> \param wkp ...
!> \param smear ...
!> \param nspin ...
!> \param added_mos_auto ...
!> \param nao ...
!> \param added_mos_auto_grow ...
! **************************************************************************************************
   SUBROUTINE kpoint_check_added_mos_auto_occupation(wocc, wkp, smear, nspin, &
                                                     added_mos_auto, nao, added_mos_auto_grow)

      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: wocc
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: wkp
      TYPE(smear_type), INTENT(IN)                       :: smear
      INTEGER, INTENT(IN)                                :: nspin
      LOGICAL, DIMENSION(:), INTENT(IN)                  :: added_mos_auto
      INTEGER, INTENT(IN)                                :: nao
      LOGICAL, INTENT(OUT)                               :: added_mos_auto_grow

      INTEGER                                            :: ispin, nmo
      LOGICAL                                            :: first_fractional, has_weight, &
                                                            last_occupied
      LOGICAL, DIMENSION(nspin)                          :: last_occupied_spin

      added_mos_auto_grow = .FALSE.
      IF (.NOT. ANY(added_mos_auto) .OR. .NOT. smear%do_smear) RETURN

      CALL kpoint_smearing_edge_status(wocc, wkp, smear, nspin, has_weight, &
                                       first_fractional, last_occupied, &
                                       last_occupied_spin=last_occupied_spin)
      IF (.NOT. has_weight) RETURN

      nmo = SIZE(wocc, 1)
      DO ispin = 1, MIN(nspin, SIZE(added_mos_auto))
         IF (.NOT. added_mos_auto(ispin) .OR. .NOT. last_occupied_spin(ispin)) CYCLE
         IF (nmo >= nao) THEN
            CALL cp_abort(__LOCATION__, &
                          "K-point ADDED_MOS AUTO exhausted the AO basis but the highest band "// &
                          "is still occupied. Use a larger basis or reduce the smearing width.")
         END IF
         added_mos_auto_grow = .TRUE.
         RETURN
      END DO

   END SUBROUTINE kpoint_check_added_mos_auto_occupation

! **************************************************************************************************
!> \brief Calculate kpoint density matrices (rho(k), owned by kpoint groups)
!> \param kpoint    kpoint environment
!> \param energy_weighted  calculate energy weighted density matrix
!> \param for_aux_fit ...
! **************************************************************************************************
   SUBROUTINE kpoint_density_matrices(kpoint, energy_weighted, for_aux_fit)

      TYPE(kpoint_type), POINTER                         :: kpoint
      LOGICAL, OPTIONAL                                  :: energy_weighted, for_aux_fit

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_density_matrices'

      INTEGER                                            :: handle, ikpgr, ispin, kplocal, nao, nmo, &
                                                            nspin, nworkers, thread
      LOGICAL                                            :: aux_fit, local, wtype
      TYPE(cp_cfm_type), ALLOCATABLE                     :: cwork(:)
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_fm_type), ALLOCATABLE                      :: work(:)
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(local_gemm_ctxt_type), ALLOCATABLE            :: gemm_ctx(:)

      CALL timeset(routineN, handle)
      wtype = .FALSE.
      IF (PRESENT(energy_weighted)) wtype = energy_weighted
      aux_fit = .FALSE.
      IF (PRESENT(for_aux_fit)) aux_fit = for_aux_fit
      IF (aux_fit) THEN
         CPASSERT(ASSOCIATED(kpoint%kp_aux_env))
         kp => kpoint%kp_aux_env(1)
      ELSE
         kp => kpoint%kp_env(1)
      END IF
      CALL get_mo_set(kp%mos(1), nao=nao, nmo=nmo)
      IF (kpoint%use_real_wfn) THEN
         CALL cp_fm_get_info(kp%mos(1)%mo_coeff, matrix_struct=matrix_struct)
      ELSE
         CALL cp_cfm_get_info(kp%mos(1)%cmo_coeff, matrix_struct=matrix_struct)
      END IF
      kplocal = kpoint%kp_range(2) - kpoint%kp_range(1) + 1
      nspin = SIZE(kp%mos)
      ! Only the group layout matters. Distributed GEMM stays on the calling thread.
      local = PRODUCT(matrix_struct%context%num_pe) == 1
      nworkers = 1
!$    IF (local) nworkers = MIN(omp_get_max_threads(), kplocal*nspin)
      ALLOCATE (gemm_ctx(nworkers))
      IF (kpoint%use_real_wfn) THEN
         ALLOCATE (work(nworkers))
      ELSE
         ALLOCATE (cwork(nworkers))
      END IF
      DO thread = 1, nworkers
         IF (kpoint%use_real_wfn) THEN
            CALL cp_fm_create(work(thread), matrix_struct)
         ELSE
            CALL cp_cfm_create(cwork(thread), matrix_struct)
         END IF
         IF (local) CALL gemm_ctx(thread)%create(LOCAL_GEMM_PU_GPU, timing=.FALSE.)
      END DO

!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) SCHEDULE(DYNAMIC, 1) NUM_THREADS(nworkers) IF(nworkers > 1) &
!$OMP SHARED(kpoint,wtype,aux_fit,nao,nmo,kplocal,nspin,nworkers,work,cwork,local,gemm_ctx) PRIVATE(ikpgr,ispin,thread)
      DO ikpgr = 1, kplocal
         DO ispin = 1, nspin
            thread = 1
!$          thread = omp_get_thread_num() + 1
            IF (kpoint%use_real_wfn) THEN
               CALL kpoint_density_matrix_job(kpoint, ikpgr, ispin, wtype, aux_fit, nao, nmo, &
                                              local, gemm_ctx(thread), work=work(thread))
            ELSE
               CALL kpoint_density_matrix_job(kpoint, ikpgr, ispin, wtype, aux_fit, nao, nmo, &
                                              local, gemm_ctx(thread), cwork=cwork(thread))
            END IF
         END DO
      END DO
!$OMP END PARALLEL DO
      DO thread = 1, nworkers
         CALL gemm_ctx(thread)%destroy()
         IF (kpoint%use_real_wfn) THEN
            CALL cp_fm_release(work(thread))
         ELSE
            CALL cp_cfm_release(cwork(thread))
         END IF
      END DO
      IF (.NOT. wtype .AND. .NOT. aux_fit) THEN
         kpoint%hubbard_density_ready = .TRUE.
         kpoint%hubbard_population_ready = .FALSE.
      END IF
      CALL timestop(handle)

   END SUBROUTINE kpoint_density_matrices

! **************************************************************************************************
!> \brief Build W(k) for noncanonical complex OT orbitals from H(k) C(k).
!>        The occupied-space Lagrange multiplier is
!>        Hermitian[(C^H H C) f], which reduces to the usual eigenvalue-weighted
!>        expression for canonical orbitals.
!> \param coeff C(k)
!> \param hc H(k) C(k)
!> \param occupation orbital occupations
!> \param wmat W(k)
! **************************************************************************************************
   SUBROUTINE kpoint_ot_energy_weighted_density(coeff, hc, occupation, wmat)

      TYPE(cp_cfm_type), INTENT(IN)                      :: coeff, hc
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: occupation
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: wmat

      COMPLEX(KIND=dp), PARAMETER                        :: zhalf = (0.5_dp, 0.0_dp), &
                                                            zone = (1.0_dp, 0.0_dp), &
                                                            zzero = (0.0_dp, 0.0_dp)

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: occupation_complex
      INTEGER                                            :: nao, nmo
      TYPE(cp_cfm_type)                                  :: hblock, hblock_h, weighted

      CALL cp_cfm_get_info(coeff, nrow_global=nao, ncol_global=nmo)
      CPASSERT(nmo >= 1)
      CPASSERT(SIZE(occupation) >= nmo)

      CALL cp_cfm_create(weighted, coeff%matrix_struct)
      CALL cp_cfm_create(hblock, coeff%matrix_struct, nrow=nmo, ncol=nmo)
      CALL cp_cfm_create(hblock_h, coeff%matrix_struct, nrow=nmo, ncol=nmo)
      CALL parallel_gemm("C", "N", nmo, nmo, nao, zone, coeff, hc, zzero, hblock)

      ALLOCATE (occupation_complex(nmo))
      occupation_complex(:) = CMPLX(occupation(1:nmo), 0.0_dp, KIND=dp)
      CALL cp_cfm_column_scale(hblock, occupation_complex)
      DEALLOCATE (occupation_complex)
      CALL cp_cfm_transpose(hblock, "C", hblock_h)
      CALL cp_cfm_scale_and_add(zhalf, hblock, zhalf, hblock_h)

      CALL parallel_gemm("N", "N", nao, nmo, nmo, zone, coeff, hblock, zzero, weighted)
      CALL parallel_gemm("N", "C", nao, nao, nmo, zone, weighted, coeff, zzero, wmat)

      CALL cp_cfm_release(hblock_h)
      CALL cp_cfm_release(hblock)
      CALL cp_cfm_release(weighted)

   END SUBROUTINE kpoint_ot_energy_weighted_density

! **************************************************************************************************
!> \brief Common C-to-P algebra for local and distributed k-point groups.
!> \param kpoint host environment
!> \param ikpgr local k-point index
!> \param ispin spin index
!> \param wtype construct the energy-weighted density
!> \param aux_fit use the auxiliary MO set
!> \param nao number of atomic orbitals
!> \param nmo number of molecular orbitals
!> \param local use local GEMM, without communication
!> \param gemm_ctx private local GEMM context, unused for distributed groups
!> \param work real column-scaled MO scratch
!> \param cwork complex column-scaled MO scratch
! **************************************************************************************************
   SUBROUTINE kpoint_density_matrix_job(kpoint, ikpgr, ispin, wtype, aux_fit, nao, nmo, &
                                        local, gemm_ctx, work, cwork)

      TYPE(kpoint_type), POINTER                         :: kpoint
      INTEGER, INTENT(IN)                                :: ikpgr, ispin
      LOGICAL, INTENT(IN)                                :: wtype, aux_fit
      INTEGER, INTENT(IN)                                :: nao, nmo
      LOGICAL, INTENT(IN)                                :: local
      TYPE(local_gemm_ctxt_type), INTENT(INOUT)          :: gemm_ctx
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: work
      TYPE(cp_cfm_type), INTENT(INOUT), OPTIONAL         :: cwork

      COMPLEX(KIND=dp)                                   :: weights(nmo)
      REAL(KIND=dp), POINTER                             :: eigenvalues(:), occupation(:)
      TYPE(cp_cfm_type), POINTER                         :: ccoeff, cdensity
      TYPE(cp_fm_type), POINTER                          :: coeff, rpmat
      TYPE(kpoint_env_type), POINTER                     :: kp

      IF (aux_fit) THEN
         kp => kpoint%kp_aux_env(ikpgr)
      ELSE
         kp => kpoint%kp_env(ikpgr)
      END IF
      CALL get_mo_set(kp%mos(ispin), occupation_numbers=occupation, eigenvalues=eigenvalues)
      IF (kpoint%use_real_wfn) THEN
         IF (wtype) THEN
            rpmat => kp%wmat(ispin)
         ELSE
            rpmat => kp%pmat(ispin)
         END IF
         CPASSERT(PRESENT(work))
         coeff => kp%mos(ispin)%mo_coeff
         CALL cp_fm_to_fm(coeff, work)
         CALL cp_fm_column_scale(work, occupation)
         IF (wtype) CALL cp_fm_column_scale(work, eigenvalues)
         IF (local) THEN
            CPASSERT(PRODUCT(coeff%matrix_struct%context%num_pe) == 1)
            CPASSERT(PRODUCT(work%matrix_struct%context%num_pe) == 1)
            CPASSERT(PRODUCT(rpmat%matrix_struct%context%num_pe) == 1)
            CALL gemm_ctx%gemm("N", "T", nao, nao, nmo, 1.0_dp, &
                               coeff%local_data, SIZE(coeff%local_data, 1), &
                               work%local_data, SIZE(work%local_data, 1), 0.0_dp, &
                               rpmat%local_data, SIZE(rpmat%local_data, 1))
         ELSE
            CALL parallel_gemm("N", "T", nao, nao, nmo, 1.0_dp, coeff, work, 0.0_dp, rpmat)
         END IF
      ELSE
         CPASSERT(PRESENT(cwork))
         IF (wtype) THEN
            cdensity => kp%cwmat(ispin)
         ELSE
            cdensity => kp%cpmat(ispin)
         END IF
         ccoeff => kp%mos(ispin)%cmo_coeff
         weights = CMPLX(occupation(1:nmo), 0.0_dp, KIND=dp)
         IF (wtype) weights = weights*eigenvalues(1:nmo)
         CALL cp_cfm_to_cfm(ccoeff, cwork)
         CALL cp_cfm_column_scale(cwork, weights)
         IF (local) THEN
            CPASSERT(PRODUCT(ccoeff%matrix_struct%context%num_pe) == 1)
            CALL gemm_ctx%gemm("N", "C", nao, nao, nmo, z_one, &
                               ccoeff%local_data, SIZE(ccoeff%local_data, 1), &
                               cwork%local_data, SIZE(cwork%local_data, 1), z_zero, &
                               cdensity%local_data, SIZE(cdensity%local_data, 1))
         ELSE
            CALL parallel_gemm("N", "C", nao, nao, nmo, z_one, ccoeff, cwork, z_zero, cdensity)
         END IF
      END IF

   END SUBROUTINE kpoint_density_matrix_job

! **************************************************************************************************
!> \brief Calculate Lowdin transformation of density matrix S^1/2 P S^1/2
!>        Integrate diagonal elements over k-points to get Lowdin charges
!> \param kpoint    kpoint environment
!> \param pmat_diag Sum over kpoints of diagonal elements
!> \par History
!>      04.2026 created [JGH]
! **************************************************************************************************
   SUBROUTINE lowdin_kp_trans(kpoint, pmat_diag)

      TYPE(kpoint_type), POINTER                         :: kpoint
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: pmat_diag

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'lowdin_kp_trans'

      INTEGER                                            :: handle, ikpgr, ispin, kplocal, nao, nspin
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: dele
      TYPE(cp_cfm_type)                                  :: cfwork
      TYPE(cp_fm_type)                                   :: f1work
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp

      CALL timeset(routineN, handle)

      nspin = SIZE(pmat_diag, 2)
      pmat_diag = 0.0_dp

      ! work matrix
      nao = kpoint%kp_env(1)%density_struct%nrow_global
      IF (kpoint%use_real_wfn) THEN
         CALL cp_fm_create(f1work, kpoint%kp_env(1)%shalf%matrix_struct)
      ELSE
         CALL cp_cfm_create(cfwork, kpoint%kp_env(1)%cshalf%matrix_struct)
      END IF
      ALLOCATE (dele(nao))

      CALL get_kpoint_info(kpoint, kp_range=kp_range)
      kplocal = kp_range(2) - kp_range(1) + 1
      DO ikpgr = 1, kplocal
         kp => kpoint%kp_env(ikpgr)
         DO ispin = 1, nspin
            ! S^(1/2) is Hermitian, so its columns give both sides of the Lowdin transform.
            IF (kpoint%use_real_wfn) THEN
               CALL contract_ABA_diag(kp%shalf, kp%pmat(ispin), dele, f1work)
            ELSE
               CALL contract_ABA_diag(kp%cshalf, kp%cpmat(ispin), dele, cfwork)
            END IF
            pmat_diag(1:nao, ispin) = pmat_diag(1:nao, ispin) + kp%wkp*dele(1:nao)
         END DO
      END DO

      CALL get_kpoint_info(kpoint, para_env_inter_kp=para_env_inter_kp)
      CALL para_env_inter_kp%sum(pmat_diag)

      IF (kpoint%use_real_wfn) THEN
         CALL cp_fm_release(f1work)
      ELSE
         CALL cp_cfm_release(cfwork)
      END IF
      DEALLOCATE (dele)

      CALL timestop(handle)

   END SUBROUTINE lowdin_kp_trans

! **************************************************************************************************
!> \brief Calculate S(k)^1/2 C(k) for real or complex k-point wavefunctions
!> \param kp           K-point environment for one local k point
!> \param ispin        Spin index
!> \param use_real_wfn Use real k-point wavefunctions
!> \param shalfc       Output matrix containing S(k)^1/2 C(k) for real wavefunctions
!> \param cshalfc      Output matrix containing S(k)^1/2 C(k) for complex wavefunctions
! **************************************************************************************************
   SUBROUTINE lowdin_kp_mo_coeff(kp, ispin, use_real_wfn, shalfc, cshalfc)

      TYPE(kpoint_env_type), POINTER                     :: kp
      INTEGER, INTENT(IN)                                :: ispin
      LOGICAL, INTENT(IN)                                :: use_real_wfn
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: shalfc
      TYPE(cp_cfm_type), INTENT(INOUT), OPTIONAL         :: cshalfc

      INTEGER                                            :: nao, nmo
      TYPE(mo_set_type), POINTER                         :: mo_set

      IF (use_real_wfn) THEN
         CPASSERT(PRESENT(shalfc))
         mo_set => kp%mos(ispin)
         CALL get_mo_set(mo_set, nao=nao, nmo=nmo)

         CALL parallel_gemm("N", "N", nao, nmo, nao, 1.0_dp, kp%shalf, &
                            mo_set%mo_coeff, 0.0_dp, shalfc)
      ELSE
         CPASSERT(PRESENT(cshalfc))
         mo_set => kp%mos(ispin)
         CALL get_mo_set(mo_set, nao=nao, nmo=nmo)
         CALL parallel_gemm("N", "N", nao, nmo, nao, z_one, kp%cshalf, &
                            mo_set%cmo_coeff, z_zero, cshalfc)
      END IF

   END SUBROUTINE lowdin_kp_mo_coeff

! **************************************************************************************************
!> \brief generate real space density matrices in DBCSR format
!> \param kpoint  Kpoint environment
!> \param denmat  Real space (DBCSR) density matrices
!> \param wtype   True = energy weighted density matrix
!>                False = normal density matrix
!> \param tempmat DBCSR matrix to be used as template
!> \param sab_nl ...
!> \param fmwork  FM work matrices (kpoint group)
!> \param for_aux_fit ...
!> \param pmat_ext Optional external real FMs by local k point and spin.
!> \param overlap_rs ...
!> \param mixed_aux_orb ...
!> \param add_weights if present, add weighted blocks to denmat. Weights follow sab_nl.
!> \param cpmat_ext Optional external complex FMs by local k point and first index of denmat (spin,
!>        or x, y, z of the spin-orbit matrices).
! **************************************************************************************************
   SUBROUTINE kpoint_density_transform(kpoint, denmat, wtype, tempmat, sab_nl, fmwork, for_aux_fit, &
                                       pmat_ext, overlap_rs, mixed_aux_orb, add_weights, cpmat_ext)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(dbcsr_p_type), DIMENSION(:, :)                :: denmat
      LOGICAL, INTENT(IN)                                :: wtype
      TYPE(dbcsr_type), POINTER                          :: tempmat
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN), TARGET :: fmwork
      LOGICAL, OPTIONAL                                  :: for_aux_fit
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: pmat_ext(:, :)
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: overlap_rs
      LOGICAL, OPTIONAL                                  :: mixed_aux_orb
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: add_weights(:)
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: cpmat_ext(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_density_transform'

      INTEGER                                            :: handle, ik, ikp, ispin, kplocal, nimg, &
                                                            nkp, nspin
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: aux_fit, do_symmetric, local, &
                                                            mixed_aux_orb_local, regular_fft
      TYPE(dbcsr_p_type), DIMENSION(2)                   :: components
      TYPE(dbcsr_type), POINTER                          :: cpmat, rpmat
      TYPE(kp_matrix_view_type), ALLOCATABLE             :: source(:, :)
      TYPE(kp_transform_plan_type)                       :: transform_plan
      TYPE(kpoint_env_type), POINTER                     :: kp(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CALL get_neighbor_list_set_p(neighbor_list_sets=sab_nl, symmetric=do_symmetric)

      IF (PRESENT(for_aux_fit)) THEN
         aux_fit = for_aux_fit
      ELSE
         aux_fit = .FALSE.
      END IF
      IF (PRESENT(mixed_aux_orb)) THEN
         mixed_aux_orb_local = mixed_aux_orb
      ELSE
         mixed_aux_orb_local = .FALSE.
      END IF

      IF (aux_fit) THEN
         CPASSERT(ASSOCIATED(kpoint%kp_aux_env))
      END IF

      ! work storage
      ALLOCATE (rpmat)
      CALL dbcsr_create(rpmat, template=tempmat, &
                        matrix_type=MERGE(dbcsr_type_symmetric, dbcsr_type_no_symmetry, do_symmetric))
      CALL cp_dbcsr_alloc_block_from_nbl(rpmat, sab_nl)
      CALL dbcsr_set(rpmat, 0.0_dp)
      NULLIFY (cpmat)
      components(1)%matrix => rpmat

      CALL get_kpoint_info(kpoint, nkp=nkp, cell_to_index=cell_to_index)
      IF (PRESENT(overlap_rs)) THEN
         CALL calibrate_symmetry_phases(kpoint, overlap_rs, tempmat, sab_nl, cell_to_index, &
                                        for_aux_fit=aux_fit, mixed_aux_orb=mixed_aux_orb_local)
      END IF
      ! initialize real space density matrices
      IF (aux_fit) THEN
         kp => kpoint%kp_aux_env
      ELSE
         kp => kpoint%kp_env
      END IF
      IF (PRESENT(cpmat_ext)) THEN
         nspin = SIZE(cpmat_ext, 2)
      ELSE
         nspin = SIZE(kp(1)%mos)
      END IF
      CPASSERT(SIZE(denmat, 1) >= nspin)
      nimg = SIZE(denmat, 2)
      CALL kp_transform_plan_create(transform_plan, sab_nl, cell_to_index, nimg, &
                                    group_entries=.TRUE., add_weights=add_weights)

      ! Borrow one common view for ordinary P, W, auxiliary and external matrices.
      kplocal = kpoint%kp_range(2) - kpoint%kp_range(1) + 1
      IF (PRESENT(cpmat_ext)) THEN
         CPASSERT(.NOT. PRESENT(pmat_ext))
         CPASSERT(SIZE(cpmat_ext, 1) == kplocal)
      ELSE IF (PRESENT(pmat_ext)) THEN
         CPASSERT(kpoint%use_real_wfn)
         CPASSERT(ALL(SHAPE(pmat_ext) == [kplocal, nspin]))
      END IF
      ALLOCATE (source(kplocal, nspin))
      DO ispin = 1, nspin
         DO ikp = 1, kplocal
            ASSOCIATE (src => source(ikp, ispin))
               IF (PRESENT(cpmat_ext)) THEN
                  src%matrix_struct => cpmat_ext(ikp, ispin)%matrix_struct
                  src%z => cpmat_ext(ikp, ispin)%local_data
               ELSE IF (PRESENT(pmat_ext)) THEN
                  src%matrix_struct => pmat_ext(ikp, ispin)%matrix_struct
                  src%re => pmat_ext(ikp, ispin)%local_data
               ELSE
                  src%matrix_struct => kp(ikp)%density_struct
                  IF (kpoint%use_real_wfn) THEN
                     IF (wtype) THEN
                        src%re => kp(ikp)%wmat(ispin)%local_data
                     ELSE
                        src%re => kp(ikp)%pmat(ispin)%local_data
                     END IF
                  ELSE
                     IF (wtype) THEN
                        src%z => kp(ikp)%cwmat(ispin)%local_data
                     ELSE
                        src%z => kp(ikp)%cpmat(ispin)%local_data
                     END IF
                  END IF
               END IF
            END ASSOCIATE
         END DO
      END DO

      para_env => kpoint%blacs_env_all%para_env
      local = para_env%num_pe == 1
      IF (local) THEN
         CPASSERT(kpoint%kp_range(1) == 1 .AND. kplocal == nkp)
      END IF
      SELECT CASE (kpoint%rskp_transform)
      CASE (rskp_backend_gemm)
         regular_fft = .FALSE.
      CASE (rskp_backend_fft)
         IF (.NOT. ASSOCIATED(kpoint%index_to_cell)) THEN
            CPABORT("Inverse FFT needs a lattice image map")
         END IF
         CPASSERT(nimg <= SIZE(kpoint%index_to_cell, 2))
         regular_fft = .TRUE.
         DO ik = 1, nkp
            IF (kpoint%kp_sym(ik)%kpoint_sym%apply_symmetry) regular_fft = .FALSE.
         END DO
      CASE DEFAULT
         CPABORT("Unknown RSKP transform backend")
      END SELECT

      IF (regular_fft) THEN
         ALLOCATE (cpmat)
         CALL dbcsr_create(cpmat, template=rpmat, &
                           matrix_type=MERGE(dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, do_symmetric))
         CALL cp_dbcsr_alloc_block_from_nbl(cpmat, sab_nl)
         CALL dbcsr_set(cpmat, 0.0_dp)
         components(2)%matrix => cpmat
         CALL kpoint_density_transform_regular_grid(kpoint, source, denmat, components, fmwork, transform_plan)
      ELSE
         CALL kpoint_density_transform_batched(kpoint, source, denmat, rpmat, transform_plan, &
                                               for_aux_fit=aux_fit, mixed_aux_orb=mixed_aux_orb_local)
      END IF

      CALL dbcsr_deallocate_matrix(rpmat)
      IF (ASSOCIATED(cpmat)) CALL dbcsr_deallocate_matrix(cpmat)

      CALL timestop(handle)

   END SUBROUTINE kpoint_density_transform

! **************************************************************************************************
!> \brief Pull a real-space potential back through the symmetry-expanded density map.
!>        The dual pairing on the irreducible mesh already contains the quadrature weight.
!> \param kpoint k-point distribution and calibrated symmetry operations
!> \param potential real-space spin potentials
!> \param output complex matrices by local k point and spin
! **************************************************************************************************
   SUBROUTINE kpoint_density_adjoint(kpoint, potential, output)
      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(dbcsr_p_type), INTENT(IN)                     :: potential(:, :)
      TYPE(kp_matrix_view_type), INTENT(IN)              :: output(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_density_adjoint'

      INTEGER                                            :: handle
      TYPE(dbcsr_type), POINTER                          :: template
      TYPE(kp_transform_plan_type)                       :: plan

      CALL timeset(routineN, handle)
      CPASSERT(SIZE(output, 1) == SIZE(kpoint%kp_env))
      CPASSERT(SIZE(output, 2) == SIZE(potential, 1))
      CALL kp_transform_plan_create(plan, kpoint%sab_nl, kpoint%cell_to_index, SIZE(potential, 2), &
                                    group_entries=.TRUE.)
      ALLOCATE (template)
      CALL dbcsr_create(template, template=potential(1, 1)%matrix, &
                        matrix_type=MERGE(dbcsr_type_symmetric, dbcsr_type_no_symmetry, plan%symmetric))
      CALL cp_dbcsr_alloc_block_from_nbl(template, kpoint%sab_nl)
      CALL kpoint_density_transform_batched(kpoint, output, potential, template, plan, adjoint=.TRUE.)
      CALL dbcsr_deallocate_matrix(template)
      CALL timestop(handle)
   END SUBROUTINE kpoint_density_adjoint

! **************************************************************************************************
!> \brief Contract complete image sets of owner-local AO pairs over parallel k-point batches.
!>        Both backends rotate local star members while packing their k columns. MPI
!>        returns the contracted blocks to their DBCSR owner after image expansion.
!>        Batch complete pairs for one owner while bounding the packed output per spin.
!> \param kpoint k-point distribution, symmetry operations and lattice image map
!> \param source borrowed P, W or external density matrices, or output of the adjoint
!> \param denmat real-space output matrices, or input potentials in the adjoint
!> \param template union of the source AO sparsities
!> \param plan neighbor-list traversal and storage conventions
!> \param for_aux_fit use auxiliary basis rotations for the density
!> \param mixed_aux_orb use different auxiliary and orbital basis rotations
!> \param adjoint reverse the density contraction and its MPI communication
! **************************************************************************************************
   SUBROUTINE kpoint_density_transform_batched(kpoint, source, denmat, template, plan, for_aux_fit, &
                                               mixed_aux_orb, adjoint)
      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(kp_matrix_view_type), INTENT(IN)              :: source(:, :)
      TYPE(dbcsr_p_type), DIMENSION(:, :)                :: denmat
      TYPE(dbcsr_type), POINTER                          :: template
      TYPE(kp_transform_plan_type), INTENT(IN)           :: plan
      LOGICAL, INTENT(IN), OPTIONAL                      :: for_aux_fit, mixed_aux_orb, adjoint

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_density_transform_batched'
      INTEGER(KIND=int_8), PARAMETER :: phase_bytes = 64_int_8*1024*1024
      INTEGER, PARAMETER                                 :: max_pairs = 32, max_values = 32768

      INTEGER :: boundaries(0:max_pairs), first, handle, i, igroup, ikp, image, ispin, j, last, &
         nblock, njob, nlocal, npair, nrow, nthreads, nvalue, offset, owner, pair, slot, &
         source_col, source_row, stage_handle, thread
      INTEGER(KIND=int_8)                                :: block_size
      INTEGER, ALLOCATABLE                               :: available(:, :), counts(:), jobs(:, :), &
                                                            local_jobs(:, :), tiles(:, :, :, :)
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: slice_counts, slice_displs
      INTEGER, DIMENSION(:), POINTER                     :: col_offset, col_size, row_offset, &
                                                            row_size
      LOGICAL                                            :: found, reverse, trans
      REAL(dp)                                           :: angle
      REAL(dp), ALLOCATABLE                              :: phase_cache(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                         :: local_weight(:), slice(:), values(:, :)
      REAL(KIND=dp), POINTER                             :: block(:, :)
      TYPE(kp_density_group_type), ALLOCATABLE           :: groups(:)
      TYPE(kp_density_points_type), ALLOCATABLE          :: points
      TYPE(local_gemm_ctxt_type), ALLOCATABLE            :: gemm_ctx(:)
      TYPE(mp_para_env_type), POINTER                    :: world

      CALL timeset(routineN, handle)
      world => kpoint%blacs_env_all%para_env
      CALL timeset('kp_density_plan', stage_handle)
      reverse = .FALSE.
      IF (PRESENT(adjoint)) reverse = adjoint
      CALL dbcsr_get_info(template, row_blk_size=row_size, col_blk_size=col_size, &
                          row_blk_offset=row_offset, col_blk_offset=col_offset)
      CALL kp_density_groups_create(kpoint, SIZE(row_size), groups, points, for_aux_fit=for_aux_fit, &
                                    mixed_aux_orb=mixed_aux_orb)
      IF (reverse) THEN
         DO i = 1, SIZE(points%ikp)
            ikp = kpoint%kp_range(1) + points%ikp(i) - 1
            ASSOCIATE (sym => kpoint%kp_sym(ikp)%kpoint_sym)
               points%weight(i) = 1.0_dp/REAL(MERGE(sym%nwght, 1, sym%apply_symmetry), dp)
            END ASSOCIATE
         END DO
      END IF
      CPASSERT(SIZE(row_size) == SIZE(col_size))
      ALLOCATE (tiles(4, SIZE(row_size), SIZE(source, 1), SIZE(source, 2)))
      DO ispin = 1, SIZE(source, 2)
         DO ikp = 1, SIZE(source, 1)
            CALL kp_density_layout_create(source(ikp, ispin)%matrix_struct, row_size, col_size, &
                                          row_offset, col_offset, tiles(:, :, ikp, ispin))
            IF (reverse) source(ikp, ispin)%z(:, :) = z_zero
         END DO
         IF (.NOT. reverse .AND. .NOT. ALLOCATED(plan%add_weight)) THEN
            DO image = 1, SIZE(denmat, 2)
               CALL dbcsr_set(denmat(ispin, image)%matrix, 0.0_dp)
            END DO
         END IF
      END DO

      ! Only owners request blocks. A group contains one (image,row,col), hence
      ! all its entries have the same cell; retain both multiplicity and sign.
      ALLOCATE (local_jobs(8, plan%ngroup), counts(0:world%num_pe - 1))
      ! The grouped plan already orders blocks by (column, row, image).
      IF (ALLOCATED(plan%add_weight)) ALLOCATE (local_weight(plan%ngroup))
      nlocal = 0
      DO igroup = 1, plan%ngroup
         IF (ALLOCATED(plan%add_weight)) THEN
            IF (plan%add_weight(igroup) == 0.0_dp) CYCLE
         END IF
         first = plan%group_start(igroup)
         last = plan%group_start(igroup + 1) - 1
         DO ispin = 1, MERGE(SIZE(denmat, 1), 1, reverse)
            CALL dbcsr_get_readonly_block_p(denmat(ispin, plan%image(first))%matrix, &
                                            plan%row(first), plan%col(first), block, found=found)
            IF (found) EXIT
         END DO
         IF (.NOT. found) CYCLE
         nlocal = nlocal + 1
         IF (ALLOCATED(local_weight)) local_weight(nlocal) = plan%add_weight(igroup)
         local_jobs(:, nlocal) = [plan%row(first), plan%col(first), plan%image(first), &
                                  plan%cell(:, first), last - first + 1, &
                                  NINT(SUM(plan%symmetry_sign(first:last)))]
      END DO
      CALL world%allgather(nlocal, counts)
      CALL timestop(stage_handle)
      IF (MAXVAL(counts) == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF
      nthreads = 1
!$    nthreads = MIN(omp_get_max_threads(), MAX(1, SIZE(points%ikp)))
      IF (reverse) nthreads = 0
      ALLOCATE (gemm_ctx(nthreads))
      DO thread = 1, nthreads
         gemm_ctx(thread) = local_gemm_ctxt_type()
         CALL gemm_ctx(thread)%create(LOCAL_GEMM_PU_HOST, timing=.FALSE.)
      END DO
      ! The image map is global, whereas neighbor-list entries can be rank-local.
      CPASSERT(ASSOCIATED(kpoint%index_to_cell))
      CPASSERT(SIZE(kpoint%index_to_cell, 1) == 3)
      CPASSERT(SIZE(denmat, 2) <= SIZE(kpoint%index_to_cell, 2))
      ! All owners use the same image map. Cache only the direct transform, with
      ! bounded storage per rank. Large tables retain the per-pair transform.
      IF (reverse .AND. points%nfft == 0 .AND. &
          SIZE(points%ikp, KIND=int_8)*SIZE(denmat, 2, KIND=int_8) <= phase_bytes/16_int_8) THEN
         ALLOCATE (phase_cache(2, SIZE(points%ikp), SIZE(denmat, 2)))
         DO image = 1, SIZE(denmat, 2)
            DO i = 1, SIZE(points%ikp)
               angle = twopi*DOT_PRODUCT(REAL(kpoint%index_to_cell(:, image), dp), points%xkp(:, i))
               phase_cache(1, i, image) = COS(angle)
               phase_cache(2, i, image) = SIN(angle)
            END DO
         END DO
      END IF
      IF (.NOT. reverse) CALL k_grid_to_cell_phase_prepare(points%phases, kpoint%index_to_cell(:, 1:SIZE(denmat, 2)), &
                                                           points%xkp, nthreads)

      DO owner = 0, world%num_pe - 1
         first = 1
         DO WHILE (first <= counts(owner))
            IF (world%mepos == owner) THEN
               ! Keep oversized pairs intact. Only MPI ranks benefit from combining pairs.
               njob = 0
               nvalue = 0
               DO pair = 1, MERGE(max_pairs, 1, world%num_pe > 1)
                  i = first + njob
                  last = i
                  DO WHILE (last < counts(owner))
                     IF (ANY(local_jobs(1:2, last + 1) /= local_jobs(1:2, i))) EXIT
                     last = last + 1
                  END DO
                  block_size = INT(row_size(local_jobs(1, i)), int_8)*INT(col_size(local_jobs(2, i)), int_8)
                  IF (block_size > INT(HUGE(nvalue), int_8)/(last - i + 1)) THEN
                     CPABORT("K-to-R AO-pair output exceeds the integer MPI count range")
                  END IF
                  block_size = block_size*(last - i + 1)
                  IF (pair > 1 .AND. block_size > max_values - nvalue) EXIT
                  nvalue = nvalue + INT(block_size)
                  njob = last - first + 1
                  IF (last == counts(owner) .OR. nvalue >= max_values) EXIT
               END DO
            END IF
            IF (world%num_pe > 1) CALL world%bcast(njob, owner)
            CPASSERT(njob > 0)
            IF (INT(njob, int_8) > INT(HUGE(njob), int_8)/8_int_8) THEN
               CPABORT("K-to-R AO-pair metadata exceeds the integer MPI count range")
            END IF
            ALLOCATE (jobs(8, njob))
            IF (world%mepos == owner) jobs(:, :) = local_jobs(:, first:first + njob - 1)
            IF (world%num_pe > 1) CALL world%bcast(jobs, owner)
            boundaries(0) = 0
            npair = 1
            nvalue = 0
            DO j = 1, njob
               IF (j > 1) THEN
                  IF (ANY(jobs(1:2, j) /= jobs(1:2, j - 1))) npair = npair + 1
               END IF
               boundaries(npair) = j
               nvalue = nvalue + row_size(jobs(1, j))*col_size(jobs(2, j))
            END DO
            ALLOCATE (available(0:UBOUND(groups, 1), npair))
            ALLOCATE (values(nvalue, SIZE(source, 2)), source=0.0_dp)
            available = 0
            DO pair = 1, npair
               i = boundaries(pair - 1) + 1
               DO slot = 0, UBOUND(groups, 1)
                  IF (.NOT. ALLOCATED(groups(slot)%inverse)) CYCLE
                  CALL kp_density_source_block(groups(slot), jobs(1:2, i), plan%symmetric, source_row, source_col, trans)
                  IF (source_row == 0) CYCLE
                  CALL dbcsr_get_readonly_block_p(template, source_row, source_col, block, found=found)
                  available(slot, pair) = MERGE(1, 0, found)
               END DO
            END DO
            ! Source sparsity is distributed independently of the FM layout.
            IF (world%num_pe > 1) CALL world%sum(available)
            IF (reverse) THEN
               IF (world%mepos == owner) THEN
                  DO ispin = 1, SIZE(source, 2)
                     offset = 0
                     DO j = 1, njob
                        nblock = row_size(jobs(1, j))*col_size(jobs(2, j))
                        CALL dbcsr_get_readonly_block_p(denmat(ispin, jobs(3, j))%matrix, jobs(1, j), jobs(2, j), &
                                                        block, found=found)
                        IF (found) values(offset + 1:offset + nblock, ispin) = RESHAPE(block, [nblock])
                        offset = offset + nblock
                     END DO
                  END DO
               END IF
               IF (world%num_pe > 1) CALL world%bcast(values, owner)
               offset = 0
               DO pair = 1, npair
                  i = boundaries(pair - 1) + 1
                  j = boundaries(pair)
                  nblock = row_size(jobs(1, i))*col_size(jobs(2, i))*(j - i + 1)
                  CALL kp_density_adjoint_tile(source, tiles, groups, points, jobs(:, i:j), available(:, pair), &
                                               plan%symmetric, row_size, col_size, row_offset, col_offset, &
                                               values(offset + 1:offset + nblock, :), kpoint%nkp_grid, phase_cache)
                  offset = offset + nblock
               END DO
               DEALLOCATE (available, jobs, values)
               first = first + njob
               CYCLE
            END IF
            ! equal slices of the values for the reduce-scatter, the last ones shorter or empty
            ALLOCATE (slice_counts(0:world%num_pe - 1), slice_displs(0:world%num_pe - 1))
            i = (nvalue + world%num_pe - 1)/world%num_pe
            DO j = 0, world%num_pe - 1
               slice_displs(j) = MIN(j*i, nvalue)
               slice_counts(j) = MIN((j + 1)*i, nvalue) - slice_displs(j)
            END DO
            ALLOCATE (slice(MAX(1, slice_counts(world%mepos))))
            CALL timeset('kp_density_contract', stage_handle)
            offset = 0
            DO pair = 1, npair
               i = boundaries(pair - 1) + 1
               j = boundaries(pair)
               nblock = row_size(jobs(1, i))*col_size(jobs(2, i))*(j - i + 1)
               CALL kp_density_contract_tile(source, tiles, groups, points, jobs(:, i:j), available(:, pair), &
                                             plan%symmetric, row_size, col_size, row_offset, col_offset, &
                                             values(offset + 1:offset + nblock, :), gemm_ctx, kpoint%nkp_grid)
               offset = offset + nblock
            END DO
            CALL timestop(stage_handle)
            DO ispin = 1, SIZE(source, 2)
               CALL timeset('kp_density_reduce', stage_handle)
               ! Reduce-scatter and gather on the owner move every value about twice, independent of
               ! the number of ranks; a reduce to one root sums log2(ranks) full vectors on the root.
               IF (world%num_pe > 1) THEN
                  CALL world%sum_scatter(values(:, ispin:ispin), slice(1:slice_counts(world%mepos)), &
                                         slice_counts)
                  CALL world%gatherv(slice(1:slice_counts(world%mepos)), values(:, ispin), slice_counts, &
                                     slice_displs, owner)
               END IF
               CALL timestop(stage_handle)
               IF (world%mepos /= owner) CYCLE
               CALL timeset('kp_density_scatter', stage_handle)
               nblock = 1
               DO j = 1, njob
                  CALL dbcsr_get_block_p(denmat(ispin, jobs(3, j))%matrix, jobs(1, j), jobs(2, j), block, found=found)
                  CPASSERT(found)
                  nrow = SIZE(block, 1)
                  DO i = 1, SIZE(block, 2)
                     IF (ALLOCATED(local_weight)) THEN
                        block(:, i) = block(:, i) + local_weight(first + j - 1)*values(nblock:nblock + nrow - 1, ispin)
                     ELSE
                        block(:, i) = values(nblock:nblock + nrow - 1, ispin)
                     END IF
                     nblock = nblock + nrow
                  END DO
               END DO
               CALL timestop(stage_handle)
            END DO
            DEALLOCATE (available, jobs, values, slice, slice_counts, slice_displs)
            first = first + njob
         END DO
      END DO
      DO thread = 1, SIZE(gemm_ctx)
         CALL gemm_ctx(thread)%destroy()
      END DO
      CALL timestop(handle)
   END SUBROUTINE kpoint_density_transform_batched

! **************************************************************************************************
!> \brief Reverse one AO pair. Keep the star expansion local to this pair, not the whole AO matrix.
!> \param output local Bloch operators
!> \param tiles local row and column intervals per atom and matrix
!> \param groups atom maps and calibrated symmetry operations
!> \param points local star members and their inverse multiplicities
!> \param jobs stored pair, image, cell, multiplicity and signed multiplicity
!> \param available nonzero source pattern by operation
!> \param symmetric complete the Hermitian partner for triangular storage
!> \param row_size row block sizes
!> \param col_size column block sizes
!> \param row_offset global first row of each atom
!> \param col_offset global first column of each atom
!> \param values real-space operator blocks in image order by spin
!> \param nkp_grid lattice dimensions for FFT
!> \param phase_cache optional table of cosine and sine by local star member and image
! **************************************************************************************************
   SUBROUTINE kp_density_adjoint_tile(output, tiles, groups, points, jobs, available, symmetric, &
                                      row_size, col_size, row_offset, col_offset, values, nkp_grid, phase_cache)
      TYPE(kp_matrix_view_type), INTENT(IN)              :: output(:, :)
      INTEGER, INTENT(IN)                                :: tiles(:, :, :, :)
      TYPE(kp_density_group_type), INTENT(IN)            :: groups(0:)
      TYPE(kp_density_points_type), INTENT(IN)           :: points
      INTEGER, INTENT(IN)                                :: jobs(:, :), available(0:)
      LOGICAL, INTENT(IN)                                :: symmetric
      INTEGER, INTENT(IN)                                :: row_size(:), col_size(:), row_offset(:), &
                                                            col_offset(:)
      REAL(dp), INTENT(IN), TARGET                       :: values(:, :)
      INTEGER, INTENT(IN)                                :: nkp_grid(3)
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: phase_cache(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: block(:, :), transformed(:, :, :)
      INTEGER                                            :: a, b, backend, c, column, first, i, ikp, &
                                                            image, j, k, last, nc, nelem, nk, nr, &
                                                            ns, pos, r, repetition, s, shift(3), &
                                                            slot
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      REAL(dp)                                           :: phase(2, 2)
      REAL(dp), ALLOCATABLE                              :: factors(:, :, :), images(:, :, :), &
                                                            panel(:, :, :, :, :), work(:, :)
      REAL(dp), POINTER                                  :: blocks(:, :), left(:, :), right(:, :)

      nr = row_size(jobs(1, 1))
      nc = col_size(jobs(2, 1))
      nk = SIZE(points%ikp)
      ns = SIZE(output, 2)
      IF (nr == 0 .OR. nc == 0 .OR. nk == 0) RETURN
      nelem = nr*nc
      ALLOCATE (block(nr, nc), work(nr, 2*nc))
      IF (ALLOCATED(phase_cache)) THEN
         ALLOCATE (factors(2, nk, SIZE(jobs, 2)), panel(nr, nc, 2, nk, ns))
         ! Images R and -R have equal cosines and opposite sines. Their
         ! multiplicity and signed multiplicity are already in the traversal.
         DO image = 1, SIZE(jobs, 2)
            DO k = 1, nk
               factors(1, k, image) = REAL(jobs(7, image), dp)*phase_cache(1, k, jobs(3, image))
               factors(2, k, image) = REAL(jobs(8, image), dp)*phase_cache(2, k, jobs(3, image))
            END DO
         END DO
         DO s = 1, ns
            blocks(1:nelem, 1:SIZE(jobs, 2)) => values(:, s)
            CALL dgemm('N', 'T', nelem, 2*nk, SIZE(jobs, 2), 1.0_dp, blocks, nelem, factors, 2*nk, &
                       0.0_dp, panel(:, :, :, :, s), nelem)
         END DO
      ELSE
         ALLOCATE (cells(3, SUM(jobs(7, :))), images(nr, nc*ns, SUM(jobs(7, :))))
         pos = 0
         DO image = 1, SIZE(jobs, 2)
            DO repetition = 1, jobs(7, image)
               pos = pos + 1
               cells(:, pos) = MERGE(1, -1, 2*repetition <= jobs(7, image) + jobs(8, image))*jobs(4:6, image)
               DO s = 1, ns
                  images(:, (s - 1)*nc + 1:s*nc, pos) = RESHAPE(values((image - 1)*nelem + 1:image*nelem, s), [nr, nc])
               END DO
            END DO
         END DO
         ALLOCATE (transformed(nr, nc*ns, nk), panel(nr, nc, 2, 1, ns))
         ! Use the same regular subsets as the forward transform, including incomplete k groups.
         slot = 0
         DO WHILE (slot <= UBOUND(groups, 1))
            last = UBOUND(groups, 1)
            backend = rskp_backend_gemm
            DO k = 1, points%nfft
               IF (points%fft_groups(1, k) < slot) CYCLE
               IF (points%fft_groups(1, k) == slot) THEN
                  backend = rskp_backend_fft
                  last = points%fft_groups(2, k)
               ELSE
                  last = points%fft_groups(1, k) - 1
               END IF
               EXIT
            END DO
            first = groups(slot)%first
            slot = last + 1
            last = groups(last)%last
            IF (first > last) CYCLE
            CALL cell_to_k_transform(images, cells, points%xkp(:, first:last), nkp_grid, transformed(:, :, first:last), backend)
         END DO
      END IF

      DO k = 1, nk
         slot = points%slot(k)
         IF (available(slot) == 0) CYCLE
         a = groups(slot)%inverse(jobs(1, 1))
         b = groups(slot)%inverse(jobs(2, 1))
         ikp = points%ikp(k)
         column = MERGE(k, 1, ALLOCATED(phase_cache))
         ASSOCIATE (op => groups(slot)%op)
            IF (.NOT. op%identity) THEN
               left => op%kind_rot(op%atom_kind(a))%rmat
               right => op%kind_rot_right(op%atom_kind(b))%rmat
               shift = op%cell_shift(:, b) - op%cell_shift(:, a)
               IF (groups(slot)%reverse_phase) shift = -shift
               CALL kp_symmetry_phase_factors(shift, points%xkp(:, k), op%time_reversal, .FALSE., phase)
            END IF
            DO s = 1, ns
               ASSOCIATE (tile => tiles(:, :, ikp, s), fms => output(ikp, s)%matrix_struct, &
                          z => output(ikp, s)%z, parts => panel(:, :, :, column, s))
                  IF (tile(1, a) > tile(2, a) .OR. tile(3, b) > tile(4, b)) THEN
                     IF (.NOT. symmetric .OR. a == b .OR. tile(1, b) > tile(2, b) .OR. tile(3, a) > tile(4, a)) CYCLE
                  END IF
                  IF (.NOT. ALLOCATED(phase_cache)) THEN
                     parts(:, :, 1) = REAL(transformed(:, (s - 1)*nc + 1:s*nc, k), dp)
                     parts(:, :, 2) = AIMAG(transformed(:, (s - 1)*nc + 1:s*nc, k))
                  END IF
                  IF (op%identity) THEN
                     block(:, :) = points%weight(k)*CMPLX(parts(:, :, 1), parts(:, :, 2), dp)
                  ELSE
                     ! Transpose the real-linear phase map, including antiunitary operations.
                     CALL dgemm('T', 'N', nr, 2*nc, nr, 1.0_dp, left, nr, parts, nr, 0.0_dp, work, nr)
                     DO i = 1, 2
                        CALL dgemm('N', 'N', nr, nc, nc, points%weight(k), work(:, (i - 1)*nc + 1:i*nc), nr, &
                                   right, nc, 0.0_dp, parts(:, :, i), nr)
                     END DO
                     block(:, :) = CMPLX(phase(1, 1)*parts(:, :, 1) + phase(2, 1)*parts(:, :, 2), &
                                         phase(1, 2)*parts(:, :, 1) + phase(2, 2)*parts(:, :, 2), dp)
                  END IF
                  IF (tile(2, a) - tile(1, a) + 1 == nr .AND. tile(4, b) - tile(3, b) + 1 == nc) THEN
                     DO j = 1, nc
                        i = tile(3, b) + j - 1
                        z(tile(1, a):tile(2, a), i) = z(tile(1, a):tile(2, a), i) + block(:, j)
                     END DO
                  ELSE
                     DO j = tile(3, b), tile(4, b)
                        c = fms%col_indices(j) - col_offset(b) + 1
                        DO i = tile(1, a), tile(2, a)
                           r = fms%row_indices(i) - row_offset(a) + 1
                           z(i, j) = z(i, j) + block(r, c)
                        END DO
                     END DO
                  END IF
                  IF (symmetric .AND. a /= b) THEN
                     DO j = tile(3, a), tile(4, a)
                        c = fms%col_indices(j) - col_offset(a) + 1
                        DO i = tile(1, b), tile(2, b)
                           r = fms%row_indices(i) - row_offset(b) + 1
                           z(i, j) = z(i, j) + CONJG(block(c, r))
                        END DO
                     END DO
                  END IF
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END DO
   END SUBROUTINE kp_density_adjoint_tile

! **************************************************************************************************
!> \brief Group the existing density contributions by operation and phase direction.
!>        Only nwght entries contribute; additional little-group mappings are not
!>        extra density terms. Store each local contribution once, ordered by operation.
!> \param kpoint ...
!> \param natom number of AO blocks
!> \param groups operation views and local ranges, zero is the identity
!> \param points local representatives and weighted star members
!> \param for_aux_fit ...
!> \param mixed_aux_orb ...
! **************************************************************************************************
   SUBROUTINE kp_density_groups_create(kpoint, natom, groups, points, for_aux_fit, mixed_aux_orb)
      TYPE(kpoint_type), POINTER                         :: kpoint
      INTEGER, INTENT(IN)                                :: natom
      TYPE(kp_density_group_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: groups(:)
      TYPE(kp_density_points_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: points
      LOGICAL, INTENT(IN), OPTIONAL                      :: for_aux_fit, mixed_aux_orb

      INTEGER                                            :: first, i, ik, ikp, is, last, ncontrib, &
                                                            nrot, pass, slot
      INTEGER, ALLOCATABLE                               :: counts(:)
      LOGICAL                                            :: same_gauge
      TYPE(kpoint_sym_type), POINTER                     :: kpsym

      nrot = 0
      IF (ASSOCIATED(kpoint%ibrot)) nrot = SIZE(kpoint%ibrot)
      ALLOCATE (groups(0:4*nrot), counts(0:4*nrot), points)
      DO pass = 1, 2
         counts(:) = 0
         DO ik = 1, kpoint%nkp
            ikp = ik - kpoint%kp_range(1) + 1
            kpsym => kpoint%kp_sym(ik)%kpoint_sym
            ncontrib = 1
            IF (kpsym%apply_symmetry) ncontrib = kpsym%nwght
            DO is = 1, ncontrib
               slot = 0
               IF (kpsym%apply_symmetry) THEN
                  CPASSERT(kpsym%phase_mode(is) >= 1 .AND. kpsym%phase_mode(is) <= 2)
                  slot = find_kpoint_rotation_slot(kpoint, kpsym%rotp(is))
                  CPASSERT(slot > 0)
                  slot = slot + nrot*MERGE(1, 0, kpsym%rotp(is) < 0) + 2*nrot*(kpsym%phase_mode(is) - 1)
               END IF
               IF (pass == 1) THEN
                  IF (.NOT. ALLOCATED(groups(slot)%inverse)) THEN
                     ALLOCATE (groups(slot)%inverse(natom))
                     groups(slot)%op%identity = .TRUE.
                     DO i = 1, natom
                        groups(slot)%inverse(i) = i
                     END DO
                     IF (slot > 0) THEN
                        CALL kp_symmetry_op_init(groups(slot)%op, kpoint, kpsym, is, for_aux_fit, &
                                                 mixed_aux_orb)
                        groups(slot)%reverse_phase = kpsym%phase_mode(is) == 2
                        DO i = 1, natom
                           groups(slot)%inverse(groups(slot)%op%atom_map(i)) = i
                        END DO
                     END IF
                  ELSE IF (slot > 0) THEN
                     ! One crystallographic operation has one atom/gauge mapping.
                     CPASSERT(ALL(groups(slot)%op%atom_map == kpsym%f0(:, is)))
                     same_gauge = ALL(groups(slot)%op%cell_shift == kpsym%fcell_gauge(:, :, is))
                     CPASSERT(same_gauge)
                  END IF
               END IF
               IF (ik < kpoint%kp_range(1) .OR. ik > kpoint%kp_range(2)) CYCLE
               counts(slot) = counts(slot) + 1
               IF (pass == 2) THEN
                  i = groups(slot)%first + counts(slot) - 1
                  points%ikp(i) = ikp
                  points%slot(i) = slot
                  points%weight(i) = kpoint%wkp(ik)/REAL(ncontrib, dp)
                  IF (slot == 0) THEN
                     points%xkp(:, i) = kpoint%xkp(:, ik)
                  ELSE
                     points%xkp(:, i) = kpsym%xkp(:, is)
                  END IF
               END IF
            END DO
         END DO
         IF (pass == 1) THEN
            i = 0
            DO slot = 0, 4*nrot
               groups(slot)%first = i + 1
               i = i + counts(slot)
               groups(slot)%last = i
            END DO
            ALLOCATE (points%ikp(i), points%slot(i), points%weight(i), points%xkp(3, i))
         END IF
      END DO

      ! Usually all local star members share one shifted mesh. Otherwise keep
      ! the per-operation FFT eligibility and let GEMM handle irregular groups.
      IF (kpoint%rskp_transform /= rskp_backend_fft .OR. SIZE(points%ikp) == 0) RETURN
      ALLOCATE (points%fft_groups(2, SIZE(groups)))
      IF (regular_kpoint_grid(points%xkp, kpoint%nkp_grid, allow_incomplete=.TRUE.)) THEN
         points%nfft = 1
         points%fft_groups(:, 1) = [0, UBOUND(groups, 1)]
      ELSE
         DO slot = 0, UBOUND(groups, 1)
            first = groups(slot)%first
            last = groups(slot)%last
            IF (first > last) CYCLE
            IF (.NOT. regular_kpoint_grid(points%xkp(:, first:last), kpoint%nkp_grid, allow_incomplete=.TRUE.)) CYCLE
            points%nfft = points%nfft + 1
            points%fft_groups(:, points%nfft) = slot
         END DO
      END IF
   END SUBROUTINE kp_density_groups_create

! **************************************************************************************************
!> \brief Map each AO block to its local FM row and column intervals, excluding padding.
!> \param matrix ...
!> \param row_size ...
!> \param col_size ...
!> \param row_offset ...
!> \param col_offset ...
!> \param tile local first/last row and column indices for each atom
! **************************************************************************************************
   SUBROUTINE kp_density_layout_create(matrix, row_size, col_size, row_offset, col_offset, tile)
      TYPE(cp_fm_struct_type), INTENT(IN)                :: matrix
      INTEGER, INTENT(IN)                                :: row_size(:), col_size(:), row_offset(:), &
                                                            col_offset(:)
      INTEGER, INTENT(OUT)                               :: tile(:, :)

      INTEGER                                            :: a, i, ncol, nrow
      INTEGER, ALLOCATABLE                               :: cols(:), rows(:)
      INTEGER, POINTER                                   :: col_indices(:), row_indices(:)

      CPASSERT(matrix%nrow_global == SUM(row_size))
      CPASSERT(matrix%ncol_global == SUM(col_size))
      CALL cp_fm_struct_get(matrix, nrow_local=nrow, ncol_local=ncol, &
                            row_indices=row_indices, col_indices=col_indices)
      ALLOCATE (rows(0:SUM(row_size)), cols(0:SUM(col_size)))
      rows(:) = 0
      cols(:) = 0
      DO i = 1, nrow
         rows(row_indices(i)) = 1
      END DO
      DO i = 1, ncol
         cols(col_indices(i)) = 1
      END DO
      DO i = 1, UBOUND(rows, 1)
         rows(i) = rows(i) + rows(i - 1)
      END DO
      DO i = 1, UBOUND(cols, 1)
         cols(i) = cols(i) + cols(i - 1)
      END DO
      DO a = 1, SIZE(row_size)
         tile(1:2, a) = [rows(row_offset(a) - 1) + 1, rows(row_offset(a) + row_size(a) - 1)]
      END DO
      DO a = 1, SIZE(col_size)
         tile(3:4, a) = [cols(col_offset(a) - 1) + 1, cols(col_offset(a) + col_size(a) - 1)]
      END DO
   END SUBROUTINE kp_density_layout_create

! **************************************************************************************************
!> \brief Map an output pair back to the stored source orientation.
!> \param group operation and inverse atom permutation
!> \param TARGET output atom pair
!> \param symmetric whether only upper blocks are stored
!> \param a source row, zero for an unstored target
!> \param b source column
!> \param trans whether the source needs a Hermitian transpose
! **************************************************************************************************
   SUBROUTINE kp_density_source_block(group, TARGET, symmetric, a, b, trans)
      TYPE(kp_density_group_type), INTENT(IN)            :: group
      INTEGER, INTENT(IN)                                :: target(2)
      LOGICAL, INTENT(IN)                                :: symmetric
      INTEGER, INTENT(OUT)                               :: a, b
      LOGICAL, INTENT(OUT)                               :: trans

      INTEGER                                            :: i, j

      i = group%inverse(TARGET(1))
      j = group%inverse(TARGET(2))
      trans = symmetric .AND. i > j
      a = MERGE(j, i, trans)
      b = MERGE(i, j, trans)
      IF (symmetric .AND. TARGET(1) > TARGET(2)) a = 0
   END SUBROUTINE kp_density_source_block

! **************************************************************************************************
!> \brief Map a target AO pair once per operation, then contract all local star members together.
!> \param source borrowed Bloch matrices
!> \param tiles local first/last row and column indices by atom, k-point and spin
!> \param groups symmetry operations
!> \param points local star members
!> \param jobs row, col, image, cell, real multiplicity and imaginary sign sum
!> \param available global source-block presence by operation
!> \param symmetric source storage convention
!> \param row_size ...
!> \param col_size ...
!> \param row_offset ...
!> \param col_offset ...
!> \param TARGET flattened output images, one column per spin
!> \param gemm_ctx worker-owned local GEMM contexts
!> \param nkp_grid ...
! **************************************************************************************************
   SUBROUTINE kp_density_contract_tile(source, tiles, groups, points, jobs, available, symmetric, &
                                       row_size, col_size, row_offset, col_offset, TARGET, gemm_ctx, nkp_grid)
      TYPE(kp_matrix_view_type), INTENT(IN)              :: source(:, :)
      INTEGER, INTENT(IN)                                :: tiles(:, :, :, :)
      TYPE(kp_density_group_type), INTENT(IN)            :: groups(0:)
      TYPE(kp_density_points_type), INTENT(IN)           :: points
      INTEGER, INTENT(IN)                                :: jobs(:, :), available(0:)
      LOGICAL, INTENT(IN)                                :: symmetric
      INTEGER, INTENT(IN)                                :: row_size(:), col_size(:), row_offset(:), &
                                                            col_offset(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: target(:, :)
      TYPE(local_gemm_ctxt_type), INTENT(INOUT)          :: gemm_ctx(:)
      INTEGER, INTENT(IN)                                :: nkp_grid(3)

      INTEGER                                            :: a, b, first, i, ikp, j, k, last, ncol, &
                                                            nrow, slot
      LOGICAL                                            :: contributes
      TYPE(k_grid_to_cell_block_type), ALLOCATABLE       :: blocks(:)

      nrow = row_size(jobs(1, 1))
      ncol = col_size(jobs(2, 1))
      IF (nrow == 0 .OR. ncol == 0) RETURN
      ALLOCATE (blocks(0:UBOUND(groups, 1)))
      DO slot = 0, UBOUND(groups, 1)
         first = groups(slot)%first
         last = groups(slot)%last
         IF (first > last .OR. available(slot) == 0) CYCLE
         ASSOCIATE (blk => blocks(slot), op => groups(slot)%op)
            CALL kp_density_source_block(groups(slot), jobs(1:2, 1), symmetric, a, b, blk%trans)
            CPASSERT(a > 0)
            ! A global DBCSR block need not overlap the local FM tiles.
            DO k = first, last
               ikp = points%ikp(k)
               contributes = ANY(tiles(1, a, ikp, :) <= tiles(2, a, ikp, :) .AND. &
                                 tiles(3, b, ikp, :) <= tiles(4, b, ikp, :))
               IF (contributes) EXIT
            END DO
            IF (.NOT. contributes) CYCLE
            blk%pair = [a, b]
            blk%offset = [row_offset(a), col_offset(b)]
            IF (.NOT. op%identity) THEN
               blk%shift = op%cell_shift(:, b) - op%cell_shift(:, a)
               IF (groups(slot)%reverse_phase) blk%shift = -blk%shift
               blk%time_reversal = op%time_reversal
               i = groups(slot)%inverse(jobs(1, 1))
               j = groups(slot)%inverse(jobs(2, 1))
               blk%left => op%kind_rot(op%atom_kind(i))%rmat
               blk%right => op%kind_rot_right(op%atom_kind(j))%rmat
               CPASSERT(ASSOCIATED(blk%left) .AND. ASSOCIATED(blk%right))
               CPASSERT(ALL(SHAPE(blk%left) == nrow) .AND. ALL(SHAPE(blk%right) == ncol))
            END IF
         END ASSOCIATE
      END DO

      ! At the origin the transform reduces to a weighted sum.
      IF (points%nfft > 0 .AND. ANY(jobs(4:6, :) /= 0)) THEN
         DO k = 1, points%nfft
            i = points%fft_groups(1, k)
            j = points%fft_groups(2, k)
            IF (ALL(blocks(i:j)%pair(1) == 0)) CYCLE
            first = groups(i)%first
            last = groups(j)%last
            CALL k_grid_to_cell_contract_fft(source, tiles, points%ikp(first:last), points%xkp(:, first:last), &
                                             points%weight(first:last), jobs(4:8, :), points%slot(first:last), blocks, &
                                             [nrow, ncol], nkp_grid, TARGET, SIZE(gemm_ctx))
            blocks(i:j)%pair(1) = 0
         END DO
      END IF
      IF (ANY(blocks%pair(1) /= 0)) THEN
         CALL k_grid_to_cell_contract(source, tiles, points%ikp, points%xkp, points%weight, jobs(4:8, :), &
                                      points%slot, blocks, [nrow, ncol], points%phases, TARGET, gemm_ctx)
      END IF
   END SUBROUTINE kp_density_contract_tile

! **************************************************************************************************
!> \brief FFT compatible regular-grid density matrices before returning images to DBCSR.
!>        Incompatible layouts or unavailable FFT workspaces abort.
!> \param kpoint ...
!> \param source borrowed density matrices for all local k-points and spins
!> \param denmat ...
!> \param components real/imaginary DBCSR work matrices
!> \param fmwork global FM work matrices, unused on one rank
!> \param plan neighbor-list traversal and storage conventions
! **************************************************************************************************
   SUBROUTINE kpoint_density_transform_regular_grid(kpoint, source, denmat, components, fmwork, plan)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(kp_matrix_view_type), INTENT(IN)              :: source(:, :)
      TYPE(dbcsr_p_type), DIMENSION(:, :)                :: denmat
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: components
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN), TARGET :: fmwork
      TYPE(kp_transform_plan_type), INTENT(IN)           :: plan

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_density_transform_regular_grid'

      INTEGER                                            :: compatible, element, first, handle, i, &
                                                            ic, igroup, ikp, image, ipencil, &
                                                            ispin, j, kplocal, last, nc, ncol, nrow
      INTEGER, ALLOCATABLE                               :: blocks(:, :), factors(:, :)
      INTEGER, DIMENSION(14)                             :: layout, layout_max, layout_min
      INTEGER, DIMENSION(2)                              :: fft_range
      LOGICAL                                            :: local, same_layout
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: fft_density
      TYPE(copy_info_type), DIMENSION(2)                 :: info
      TYPE(cp_fm_struct_type), POINTER                   :: fms
      TYPE(cp_fm_type)                                   :: dummy
      TYPE(cp_fm_type), DIMENSION(2), TARGET             :: partial
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: image_source
      TYPE(mp_para_env_type), POINTER                    :: inter, para_env

      para_env => kpoint%blacs_env_all%para_env
      inter => kpoint%para_env_inter_kp
      local = para_env%num_pe == 1
      kplocal = SIZE(source, 1)
      nc = MERGE(2, 1, ASSOCIATED(source(1, 1)%z))
      fms => source(1, 1)%matrix_struct
      same_layout = .TRUE.
      DO ispin = 1, SIZE(source, 2)
         DO ikp = 1, kplocal
            same_layout = same_layout .AND. cp_fm_struct_equivalent(fms, source(ikp, ispin)%matrix_struct)
            same_layout = same_layout .AND. ALL(fms%first_p_pos == source(ikp, ispin)%matrix_struct%first_p_pos)
         END DO
      END DO
      CALL cp_fm_struct_get(fms, nrow_local=nrow, ncol_local=ncol)
      layout = [fms%nrow_global, fms%ncol_global, fms%nrow_block, fms%ncol_block, &
                fms%first_p_pos, fms%context%num_pe, fms%context%mepos, &
                fms%local_leading_dimension, MAX(1, ncol), nrow, ncol]
      layout_min = layout
      layout_max = layout
      IF (inter%num_pe > 1) THEN
         CALL inter%min(layout_min)
         CALL inter%max(layout_max)
      END IF
      compatible = MERGE(1, 0, same_layout .AND. ALL(layout_min == layout_max))
      IF (.NOT. local) CALL para_env%min(compatible)
      IF (compatible == 0) THEN
         CPABORT("Inverse FFT needs compatible k-point matrix layouts")
      END IF

      CALL timeset(routineN, handle)
      DO ispin = 1, SIZE(source, 2)
         CALL kp_density_fft(kpoint, source(:, ispin), nrow, ncol, SIZE(denmat, 2), &
                             fft_range, fft_density)
         IF (kpoint%para_env_kp%num_pe == 1) THEN
            IF (.NOT. ALLOCATED(blocks)) THEN
               ! Count how often each orientation of the image occurs in the neighbor list.
               ALLOCATE (blocks(3, plan%ngroup), factors(nc, plan%ngroup))
               DO igroup = 1, plan%ngroup
                  first = plan%group_start(igroup)
                  last = plan%group_start(igroup + 1) - 1
                  blocks(:, igroup) = [plan%row(first), plan%col(first), plan%image(first)]
                  factors(1, igroup) = last - first + 1
                  IF (nc == 2) THEN
                     factors(2, igroup) = COUNT(plan%symmetry_sign(first:last) < 0.0_dp)
                     factors(1, igroup) = factors(1, igroup) - factors(2, igroup)
                  END IF
               END DO
            END IF
            CALL cp_array_to_dbcsr_blocks(fft_density, fft_range(1), fft_range(2), para_env, &
                                          denmat(ispin, :), blocks, factors, add_weight=plan%add_weight)
            DEALLOCATE (fft_density)
            CYCLE
         END IF
         IF (ispin == 1) THEN
            DO ic = 1, nc
               CALL cp_fm_create(partial(ic), fms)
            END DO
            image_source => partial
            IF (.NOT. local) THEN
               CPASSERT(SIZE(fmwork) >= nc)
               image_source => fmwork
            END IF
         END IF
         DO image = 1, SIZE(denmat, 2)
            DO ic = 1, nc
               partial(ic)%local_data(:, :) = 0.0_dp
            END DO
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(partial, fft_density, fft_range, image, nc, nrow) PRIVATE(element, i, j, ipencil)
            DO element = fft_range(1), fft_range(2)
               i = MODULO(element - 1, nrow) + 1
               j = (element - 1)/nrow + 1
               ipencil = element - fft_range(1) + 1
               IF (nc == 1) THEN
                  partial(1)%local_data(i, j) = fft_density(ipencil, 1, image)
               ELSE
                  ! Recover the even and odd components for the separate DBCSR matrices.
                  partial(1)%local_data(i, j) = 0.5_dp*(fft_density(ipencil, 1, image) + fft_density(ipencil, 2, image))
                  partial(2)%local_data(i, j) = 0.5_dp*(fft_density(ipencil, 1, image) - fft_density(ipencil, 2, image))
               END IF
            END DO
!$OMP END PARALLEL DO

            IF (.NOT. local) THEN
               DO ic = 1, nc
                  IF (inter%num_pe > 1) CALL inter%sum(partial(ic)%local_data)
                  IF (kpoint%iogrp) THEN
                     CALL cp_fm_start_copy_general(partial(ic), fmwork(ic), para_env, info(ic))
                  ELSE
                     CALL cp_fm_start_copy_general(dummy, fmwork(ic), para_env, info(ic))
                  END IF
               END DO
               DO ic = 1, nc
                  CALL cp_fm_finish_copy_general(fmwork(ic), info(ic))
                  IF (kpoint%iogrp) CALL cp_fm_cleanup_copy_general(info(ic))
               END DO
            END IF
            DO ic = 1, nc
               CALL kp_copy_fm_to_dbcsr(image_source(ic), components(ic)%matrix, local)
            END DO
            CALL kp_accumulate_density_image(denmat(ispin, image)%matrix, components(1)%matrix, &
                                             components(2)%matrix, image, nc == 1, plan)
         END DO
         IF (ALLOCATED(fft_density)) DEALLOCATE (fft_density)
      END DO
      DO ic = 1, nc
         CALL cp_fm_release(partial(ic))
      END DO
      CALL timestop(handle)

   END SUBROUTINE kpoint_density_transform_regular_grid

! **************************************************************************************************
!> \brief Exchange k-distributed FM entries into batched FFT pencils.
!>        Each inter-group rank transforms disjoint FM entries with the original k weights.
!>        Store Re F(R) and Re F(-R) in adjacent columns for each image.
!> \param kpoint ...
!> \param source group-local density matrices for one spin
!> \param nrow number of valid local FM rows (excluding padding)
!> \param ncol number of valid local FM columns
!> \param nimg number of requested real-space images
!> \param owned local FM element range assigned to this inter-group rank
!> \param density real part of the weighted transform at R and, for complex input, at -R
! **************************************************************************************************
   SUBROUTINE kp_density_fft(kpoint, source, nrow, ncol, nimg, owned, density)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(kp_matrix_view_type), INTENT(IN)              :: source(:)
      INTEGER, INTENT(IN)                                :: nrow, ncol, nimg
      INTEGER, DIMENSION(2), INTENT(OUT)                 :: owned
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), TARGET    :: density(:, :, :)

      INTEGER(KIND=int_8), PARAMETER                     :: max_bytes = 64_int_8*1024*1024
      INTEGER, PARAMETER                                 :: max_batch = 32

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: recvbuf
      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:), &
         POINTER                                         :: sendbuf
      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         POINTER                                         :: values_k
      INTEGER                                            :: batch, count, fft_status, first, group, &
                                                            handle, i, ikp, j, left, length, &
                                                            local_k, mine, nc, nel, ngroup, nkp, &
                                                            nowned, offset, pos, width
      INTEGER(KIND=int_8)                                :: count_limit, exchange_bytes, fft_bytes, &
                                                            tile_size
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: rcount, rdispl, scount, sdispl
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells, ranges
      INTEGER, DIMENSION(2)                              :: choice
      INTEGER, DIMENSION(3)                              :: nfft
      LOGICAL                                            :: compatible, fft_success, used_fft
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: values_rs(:, :, :)
      TYPE(k_grid_to_cell_work_type)                     :: fft_work_data
      TYPE(mp_para_env_type), POINTER                    :: inter

      owned = [1, 0]
      CPASSERT(kpoint%rskp_transform == rskp_backend_fft)
      nkp = SIZE(kpoint%xkp, 2)
      IF (ANY(kpoint%nkp_grid <= 0)) THEN
         CPABORT("Inverse FFT needs a regular k-point grid")
      END IF
      compatible = lattice_fft_shape(kpoint%nkp_grid, nfft, allow_arbitrary=.TRUE.)
      IF (.NOT. compatible) THEN
         CPABORT("Inverse FFT grid is unsupported")
      END IF
      compatible = regular_kpoint_grid(kpoint%xkp, kpoint%nkp_grid, allow_incomplete=.TRUE.)
      IF (.NOT. compatible) THEN
         CPABORT("Inverse FFT needs a regular k-point subset")
      END IF

      inter => kpoint%para_env_inter_kp
      ngroup = inter%num_pe
      mine = inter%mepos + 1
      local_k = SIZE(source)
      nc = MERGE(2, 1, ASSOCIATED(source(1)%z))
      tile_size = INT(nrow, int_8)*ncol
      ! Avoid default-integer overflow, including float-rounded partition limits.
      nel = 0
      IF (tile_size <= HUGE(nel)) nel = INT(tile_size)
      ALLOCATE (ranges(2, ngroup))
      DO group = 1, ngroup
         ranges(1, group) = INT(INT(nel, int_8)*(group - 1)/ngroup) + 1
         ranges(2, group) = INT(INT(nel, int_8)*group/ngroup)
      END DO
      owned = ranges(:, mine)
      nowned = MAX(0, owned(2) - owned(1) + 1)
      ! Use at most half the soft budget for the exchange. A single group packs
      ! directly into recvbuf. The FFT may split each exchange into smaller panels.
      exchange_bytes = 16_int_8*nkp
      IF (ngroup > 1) exchange_bytes = exchange_bytes + 16_int_8*ngroup*local_k
      count_limit = MIN(INT(HUGE(0), int_8)/MAX(1_int_8, INT(nkp, int_8)), &
                        INT(HUGE(0), int_8)/MAX(1_int_8, INT(ngroup, int_8)*INT(local_k, int_8)), &
                        INT(HUGE(0), int_8)/MAX(1_int_8, INT(nc, int_8)*INT(nimg, int_8)))
      width = INT(MIN(INT(max_batch, int_8), count_limit, MAX(1_int_8, max_bytes/2/exchange_bytes)))
      choice = [MERGE(1, 0, tile_size <= HUGE(nel)), width]
      ! All ranks use the same pencil width, including ranks with empty FM tiles.
      IF (kpoint%blacs_env_all%para_env%num_pe > 1) CALL kpoint%blacs_env_all%para_env%min(choice)
      IF (choice(1) == 0 .OR. choice(2) == 0) THEN
         CPABORT("Inverse FFT tile exceeds the integer MPI count range")
      END IF
      width = choice(2)
      fft_bytes = MAX(1_int_8, max_bytes - width*exchange_bytes)

      CALL timeset("kp_density_fft", handle)
      ALLOCATE (density(nowned, nc, nimg))
      ALLOCATE (cells(3, nc*nimg))
      cells(:, 1::nc) = kpoint%index_to_cell(:, 1:nimg)
      IF (nc == 2) cells(:, 2::2) = -cells(:, 1::2)
      ALLOCATE (scount(ngroup), sdispl(ngroup), rcount(ngroup), rdispl(ngroup))
      ALLOCATE (recvbuf(MAX(1, width*nkp)))
      IF (ngroup == 1) THEN
         sendbuf => recvbuf
      ELSE
         ALLOCATE (sendbuf(MAX(1, width*ngroup*local_k)))
      END IF
      IF (nowned > 0) THEN
         values_rs(1:nowned, 1:1, 1:nc*nimg) => density
         CALL k_grid_to_cell_prepare(fft_work_data, kpoint%xkp, kpoint%nkp_grid, cells, &
                                     weights=kpoint%wkp, allow_incomplete=.TRUE.)
      END IF
      fft_success = .TRUE.
      DO batch = 1, MAXVAL(ranges(2, :) - ranges(1, :) + 1), width
         count = MAX(0, MIN(width, nowned - batch + 1))
         offset = 0
         DO group = 1, ngroup
            first = ranges(1, group) + batch - 1
            scount(group) = MAX(0, MIN(width, ranges(2, group) - first + 1))*local_k
            sdispl(group) = offset
            offset = offset + scount(group)
            rcount(group) = count*(kpoint%kp_dist(2, group) - kpoint%kp_dist(1, group) + 1)
            rdispl(group) = count*(kpoint%kp_dist(1, group) - 1)
         END DO
         ! Read each k-point in column segments, skipping FM padding. Each
         ! destination receives its pencils in k-major order.
!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(source, sendbuf, scount, sdispl, ranges, batch, width, nrow, local_k, ngroup) &
!$OMP PRIVATE(first, i, j, pos, left, length)
         DO ikp = 1, local_k
            DO group = 1, ngroup
               IF (scount(group) == 0) CYCLE
               first = ranges(1, group) + batch - 1
               left = MIN(width, ranges(2, group) - first + 1)
               pos = sdispl(group) + (ikp - 1)*left + 1
               i = MODULO(first - 1, nrow) + 1
               j = (first - 1)/nrow + 1
               DO WHILE (left > 0)
                  length = MIN(left, nrow - i + 1)
                  IF (ASSOCIATED(source(ikp)%z)) THEN
                     sendbuf(pos:pos + length - 1) = source(ikp)%z(i:i + length - 1, j)
                  ELSE
                     sendbuf(pos:pos + length - 1) = CMPLX(source(ikp)%re(i:i + length - 1, j), 0.0_dp, dp)
                  END IF
                  pos = pos + length
                  left = left - length
                  i = 1
                  j = j + 1
               END DO
            END DO
         END DO
!$OMP END PARALLEL DO
         IF (ngroup > 1) CALL inter%alltoall(sendbuf, scount, sdispl, recvbuf, rcount, rdispl)
         used_fft = .TRUE.
         IF (count > 0) THEN
            values_k(1:count, 1:1, 1:nkp) => recvbuf(1:count*nkp)
            CALL k_grid_to_cell_execute(fft_work_data, values_k, values_real=values_rs(batch:batch + count - 1, :, :), &
                                        max_workspace_bytes=fft_bytes, &
                                        used_fft=used_fft, require_fft=.TRUE., &
                                        allow_direct_fallback=.FALSE.)
         END IF
         fft_success = fft_success .AND. used_fft
      END DO
      fft_status = MERGE(1, 0, fft_success)
      CALL kpoint%blacs_env_all%para_env%min(fft_status)
      IF (fft_status == 0) THEN
         CPABORT("Inverse lattice FFT execution failed")
      END IF
      CALL k_grid_to_cell_release(fft_work_data)
      IF (ngroup > 1) DEALLOCATE (sendbuf)
      NULLIFY (sendbuf)
      CALL timestop(handle)

   END SUBROUTINE kp_density_fft

! **************************************************************************************************
!> \brief Apply the neighbor-list storage convention to an already k-summed image.
!>        Cell phases and k weights have been applied in the FM distribution;
!>        retain the multiplicity and imaginary sign of each neighbor-list entry.
!> \param denmat ...
!> \param rpmat ...
!> \param cpmat ...
!> \param image ...
!> \param real_only ...
!> \param plan ...
! **************************************************************************************************
   SUBROUTINE kp_accumulate_density_image(denmat, rpmat, cpmat, image, real_only, plan)

      TYPE(dbcsr_type), POINTER                          :: denmat, rpmat, cpmat
      INTEGER, INTENT(IN)                                :: image
      LOGICAL, INTENT(IN)                                :: real_only
      TYPE(kp_transform_plan_type), INTENT(IN)           :: plan

      INTEGER                                            :: first, igroup, last
      LOGICAL                                            :: found
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: cblock, dblock, rblock

      IF (.NOT. ALLOCATED(plan%add_weight)) CALL dbcsr_set(denmat, 0.0_dp)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(denmat, rpmat, cpmat, image, real_only, plan) &
!$OMP PRIVATE(igroup, first, last, found, dblock, rblock, cblock)
      DO igroup = 1, plan%ngroup
         first = plan%group_start(igroup)
         IF (plan%image(first) /= image) CYCLE
         IF (ALLOCATED(plan%add_weight)) THEN
            IF (plan%add_weight(igroup) == 0.0_dp) CYCLE
         END IF
         last = plan%group_start(igroup + 1) - 1
         CALL dbcsr_get_block_p(denmat, plan%row(first), plan%col(first), dblock, found=found)
         IF (.NOT. found) CYCLE
         CALL dbcsr_get_readonly_block_p(rpmat, plan%row(first), plan%col(first), rblock, found=found)
         IF (.NOT. found) CYCLE
         IF (.NOT. real_only) THEN
            CALL dbcsr_get_readonly_block_p(cpmat, plan%row(first), plan%col(first), cblock, found=found)
            IF (.NOT. found) CYCLE
         END IF
         IF (ALLOCATED(plan%add_weight)) THEN
            dblock(:, :) = dblock + plan%add_weight(igroup)*REAL(last - first + 1, dp)*rblock
            IF (.NOT. real_only) dblock(:, :) = dblock + plan%add_weight(igroup)*SUM(plan%symmetry_sign(first:last))*cblock
         ELSE
            dblock(:, :) = REAL(last - first + 1, dp)*rblock
            IF (.NOT. real_only) dblock(:, :) = dblock + SUM(plan%symmetry_sign(first:last))*cblock
         END IF
      END DO
!$OMP END PARALLEL DO

   END SUBROUTINE kp_accumulate_density_image

! **************************************************************************************************
!> \brief Copy density FM data to existing DBCSR blocks, with no redistribution on one rank.
!> \param fm ...
!> \param matrix ...
!> \param local all matrix data and DBCSR blocks belong to this rank
! **************************************************************************************************
   SUBROUTINE kp_copy_fm_to_dbcsr(fm, matrix, local)

      TYPE(cp_fm_type), INTENT(IN)                       :: fm
      TYPE(dbcsr_type), POINTER                          :: matrix
      LOGICAL, INTENT(IN)                                :: local

      INTEGER                                            :: col_offset, row_offset
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: full
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iterator

      IF (.NOT. local) THEN
         CALL copy_fm_to_dbcsr(fm, matrix, keep_sparsity=.TRUE.)
         RETURN
      END IF
      CALL cp_fm_get_info(fm, local_data=full)
      CALL dbcsr_iterator_start(iterator, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iterator))
         CALL dbcsr_iterator_next_block(iterator, block=block, row_offset=row_offset, &
                                        col_offset=col_offset)
         block(:, :) = full(row_offset:row_offset + SIZE(block, 1) - 1, &
                            col_offset:col_offset + SIZE(block, 2) - 1)
      END DO
      CALL dbcsr_iterator_stop(iterator)

   END SUBROUTINE kp_copy_fm_to_dbcsr

! **************************************************************************************************
!> \brief Select the Bloch-phase convention that preserves overlap covariance.
!> \param kpoint ...
!> \param overlap_rs ...
!> \param tempmat ...
!> \param sab_nl ...
!> \param cell_to_index ...
!> \param for_aux_fit ...
!> \param mixed_aux_orb ...
! **************************************************************************************************
   SUBROUTINE calibrate_symmetry_phases(kpoint, overlap_rs, tempmat, sab_nl, cell_to_index, &
                                        for_aux_fit, mixed_aux_orb)

      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: overlap_rs
      TYPE(dbcsr_type), POINTER                          :: tempmat
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL, INTENT(IN), OPTIONAL                      :: for_aux_fit, mixed_aux_orb

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calibrate_symmetry_phases'
      INTEGER(KIND=int_8), PARAMETER :: batch_bytes = 64_int_8*1024*1024

      CHARACTER(LEN=256)                                 :: phase_error
      INTEGER                                            :: batch, best_mode, handle, i, iatom, ik, &
                                                            is, key, mode, ncol, nk, nrot, nrow, &
                                                            rot_slot
      INTEGER, ALLOCATABLE                               :: best_ik(:), best_is(:), keys(:), &
                                                            mode_by_op(:)
      LOGICAL                                            :: aux_fit, mixed_aux_orb_local, &
                                                            needs_calibration, reverse
      REAL(KIND=dp) :: arg, best_residual, candidate_norm, direct_norm, dots(4), overlap_dot, &
         phase_score, phase_tolerance, relative_residual
      REAL(KIND=dp), ALLOCATABLE                         :: best_score(:), xkp(:, :)
      TYPE(dbcsr_p_type)                                 :: direct(2), trial(2)
      TYPE(dbcsr_p_type), POINTER                        :: im(:, :), re(:, :)
      TYPE(kp_symmetry_op_type)                          :: op
      TYPE(kpoint_sym_type), POINTER                     :: kpsym
      TYPE(mp_comm_type)                                 :: group

      aux_fit = .FALSE.
      IF (PRESENT(for_aux_fit)) aux_fit = for_aux_fit
      mixed_aux_orb_local = .FALSE.
      IF (PRESENT(mixed_aux_orb)) mixed_aux_orb_local = mixed_aux_orb

      IF (kpoint%phases_calibrated) RETURN

      needs_calibration = .FALSE.
      DO ik = 1, kpoint%nkp
         kpsym => kpoint%kp_sym(ik)%kpoint_sym
         IF (kpsym%apply_symmetry) THEN
            ! Only the first nwght operations enter the density transform.
            IF (ANY(kpsym%phase_mode(1:kpsym%nwght) == 0)) THEN
               needs_calibration = .TRUE.
               EXIT
            END IF
         END IF
      END DO
      IF (.NOT. needs_calibration) THEN
         kpoint%phases_calibrated = .TRUE.
         RETURN
      END IF

      CALL timeset(routineN, handle)
      CPASSERT(ASSOCIATED(kpoint%ibrot))
      nrot = SIZE(kpoint%ibrot)
      ALLOCATE (best_ik(2*nrot), best_is(2*nrot), mode_by_op(2*nrot), best_score(2*nrot))
      best_ik(:) = 0
      best_is(:) = 0
      mode_by_op(:) = 0
      best_score(:) = -1.0_dp

      ! The Bloch-phase direction is a convention of the signed crystallographic
      ! operation, not of an individual member of its k-point star. Select one
      ! numerically discriminating representative per signed operation and reuse
      ! the result for all equivalent contributions.
      DO ik = 1, kpoint%nkp
         kpsym => kpoint%kp_sym(ik)%kpoint_sym
         IF (.NOT. kpsym%apply_symmetry) CYCLE
         DO is = 1, kpsym%nwght
            rot_slot = find_kpoint_rotation_slot(kpoint, kpsym%rotp(is))
            CPASSERT(rot_slot > 0)
            key = rot_slot + nrot*MERGE(1, 0, kpsym%rotp(is) < 0)
            IF (kpsym%phase_mode(is) > 0) THEN
               IF (mode_by_op(key) == 0) THEN
                  mode_by_op(key) = kpsym%phase_mode(is)
               ELSE
                  CPASSERT(mode_by_op(key) == kpsym%phase_mode(is))
               END IF
               CYCLE
            END IF

            phase_score = 0.0_dp
            DO iatom = 2, SIZE(kpsym%fcell_gauge, 2)
               arg = DOT_PRODUCT(REAL(kpsym%fcell_gauge(:, iatom, is) - &
                                      kpsym%fcell_gauge(:, 1, is), KIND=dp), &
                                 kpsym%xkp(:, is))
               phase_score = MAX(phase_score, ABS(SIN(twopi*arg)))
            END DO
            IF (phase_score > best_score(key)) THEN
               best_score(key) = phase_score
               best_ik(key) = ik
               best_is(key) = is
            END IF
         END DO
      END DO

      ! Indistinguishable phase directions need no overlap transform.
      WHERE (best_ik > 0 .AND. mode_by_op == 0 .AND. best_score <= 1000.0_dp*EPSILON(1.0_dp)) mode_by_op = 1
      WHERE (mode_by_op > 0) best_ik = 0

      ! Group operations by source. Use global dimensions to limit the target
      ! overlaps to the same batch size on every rank.
      CALL dbcsr_get_info(tempmat, nfullrows_total=nrow, nfullcols_total=ncol, group=group)
      batch = MIN(2*nrot, MAX(1, INT(batch_bytes/16/MAX(1, nrow)/MAX(1, ncol))))
      ALLOCATE (keys(batch), xkp(3, batch + 1))
      NULLIFY (re, im)
      phase_tolerance = MAX(1.0e-6_dp, 100.0_dp*kpoint%eps_geo)
      DO
         ik = MAXVAL(best_ik)
         IF (ik == 0) EXIT
         kpsym => kpoint%kp_sym(ik)%kpoint_sym
         xkp(:, 1) = kpoint%xkp(:, ik)
         nk = 0
         DO key = 1, 2*nrot
            IF (best_ik(key) /= ik) CYCLE
            nk = nk + 1
            keys(nk) = key
            xkp(:, nk + 1) = kpsym%xkp(:, best_is(key))
            best_ik(key) = 0
            IF (nk == batch) EXIT
         END DO

         ! GEMM accepts arbitrary representatives. Reserve the last slot for
         ! the trial rotation of the common source in the first slot.
         CALL cp_dbcsr_create_set_from_nbl(re, 1, nk + 2, tempmat, sab_nl, dbcsr_type_symmetric)
         CALL cp_dbcsr_create_set_from_nbl(im, 1, nk + 2, tempmat, sab_nl, dbcsr_type_antisymmetric)
         CALL rskp_dbcsr_transform_batch(overlap_rs(1:1, :), re(:, :nk + 1), im(:, :nk + 1), xkp(:, :nk + 1), &
                                         cell_to_index, sab_nl, kpoint%nkp_grid, rskp_backend_gemm)
         trial = [re(1, nk + 2), im(1, nk + 2)]
         DO i = 1, nk
            key = keys(i)
            is = best_is(key)
            direct = [re(1, i + 1), im(1, i + 1)]
            CALL dbcsr_dot_batch(direct, direct, dots(1:2), comm=group)
            direct_norm = SUM(dots(1:2))

            CALL kp_symmetry_op_init(op, kpoint, kpsym, is, for_aux_fit=aux_fit, &
                                     mixed_aux_orb=mixed_aux_orb_local)
            best_mode = 0
            best_residual = HUGE(1.0_dp)
            DO mode = 1, 2
               reverse = mode == 2
               CALL symtrans_phase(trial(1)%matrix, trial(2)%matrix, re(1, 1)%matrix, im(1, 1)%matrix, .FALSE., op, reverse)
               CALL dbcsr_dot_batch([trial, trial], [trial, direct], dots, comm=group)
               candidate_norm = SUM(dots(1:2))
               overlap_dot = SUM(dots(3:4))
               relative_residual = SQRT(MAX(0.0_dp, candidate_norm + direct_norm - &
                                            2.0_dp*overlap_dot)/MAX(direct_norm, TINY(1.0_dp)))
               IF (relative_residual < best_residual) THEN
                  best_residual = relative_residual
                  best_mode = mode
               END IF
            END DO
            IF (best_residual > phase_tolerance) THEN
               WRITE (phase_error, '(A,ES12.4,A,I0,A,I0)') &
                  "No Bloch-phase direction preserves overlap covariance; residual=", &
                  best_residual, ", irreducible k-point=", ik, ", operation=", is
               CALL cp_abort(__LOCATION__, TRIM(phase_error))
            END IF
            mode_by_op(key) = best_mode
         END DO
         CALL dbcsr_deallocate_matrix_set(re)
         CALL dbcsr_deallocate_matrix_set(im)
      END DO

      DO ik = 1, kpoint%nkp
         kpsym => kpoint%kp_sym(ik)%kpoint_sym
         IF (.NOT. kpsym%apply_symmetry) CYCLE
         DO is = 1, kpsym%nwght
            IF (kpsym%phase_mode(is) > 0) CYCLE
            rot_slot = find_kpoint_rotation_slot(kpoint, kpsym%rotp(is))
            CPASSERT(rot_slot > 0)
            key = rot_slot + nrot*MERGE(1, 0, kpsym%rotp(is) < 0)
            CPASSERT(mode_by_op(key) > 0)
            kpsym%phase_mode(is) = mode_by_op(key)
         END DO
      END DO

      kpoint%phases_calibrated = .TRUE.
      CALL timestop(handle)

   END SUBROUTINE calibrate_symmetry_phases

! **************************************************************************************************
!> \brief Borrow the atom mapping and basis rotations for one symmetry contribution.
!> \param op non-owning operation view
!> \param kpoint k-point environment
!> \param kpsym symmetry data for the representative k-point
!> \param is index in the existing symmetry contribution list
!> \param for_aux_fit ...
!> \param mixed_aux_orb ...
!> \param original_atom_positions Use the symmetry shifts for the input atom images.
! **************************************************************************************************
   SUBROUTINE kp_symmetry_op_init(op, kpoint, kpsym, is, for_aux_fit, mixed_aux_orb, original_atom_positions)
      TYPE(kp_symmetry_op_type), INTENT(OUT)             :: op
      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(kpoint_sym_type), POINTER                     :: kpsym
      INTEGER, INTENT(IN)                                :: is
      LOGICAL, INTENT(IN), OPTIONAL                      :: for_aux_fit, mixed_aux_orb, &
                                                            original_atom_positions

      INTEGER                                            :: iatom, rot_slot
      LOGICAL                                            :: aux_fit, has_phase, my_mixed, perm, &
                                                            rotates
      REAL(KIND=dp)                                      :: dr
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rot

      aux_fit = .FALSE.
      IF (PRESENT(for_aux_fit)) aux_fit = for_aux_fit
      my_mixed = .FALSE.
      IF (PRESENT(mixed_aux_orb)) my_mixed = mixed_aux_orb

      rot_slot = find_kpoint_rotation_slot(kpoint, kpsym%rotp(is))
      CPASSERT(rot_slot > 0)
      IF (aux_fit .AND. ASSOCIATED(kpoint%kind_rotmat_aux)) THEN
         op%kind_rot => kpoint%kind_rotmat_aux(rot_slot, :)
         IF (my_mixed) THEN
            op%kind_rot_right => kpoint%kind_rotmat(rot_slot, :)
         ELSE
            op%kind_rot_right => kpoint%kind_rotmat_aux(rot_slot, :)
         END IF
      ELSE
         op%kind_rot => kpoint%kind_rotmat(rot_slot, :)
         op%kind_rot_right => kpoint%kind_rotmat(rot_slot, :)
      END IF
      op%atom_map => kpsym%f0(:, is)
      op%atom_kind => kpoint%atype
      op%cell_shift => kpsym%fcell_gauge(:, :, is)
      IF (PRESENT(original_atom_positions)) THEN
         IF (original_atom_positions) op%cell_shift => kpsym%fcell(:, :, is)
      END IF
      op%xkp(:) = kpsym%xkp(:, is)
      op%time_reversal = kpsym%rotp(is) < 0

      perm = .FALSE.
      DO iatom = 1, SIZE(op%atom_map)
         IF (op%atom_map(iatom) == iatom) CYCLE
         perm = .TRUE.
         EXIT
      END DO
      rot => kpsym%rot(:, :, is)
      dr = ABS(rot(1, 1) - 1.0_dp) + ABS(rot(2, 2) - 1.0_dp) + ABS(rot(3, 3) - 1.0_dp)
      rotates = ABS(SUM(ABS(rot)) - 3.0_dp) > 1.e-12_dp .OR. ABS(dr) > 1.e-12_dp
      has_phase = ANY(op%cell_shift /= 0) .OR. op%time_reversal
      op%identity = .NOT. (rotates .OR. perm .OR. has_phase)
      op%redistribute = perm .OR. has_phase

   END SUBROUTINE kp_symmetry_op_init

! **************************************************************************************************
!> \brief DBCSR adapter for a complex k-point symmetry operation.
!> \param srpmat real part of transformed matrix
!> \param scpmat imaginary part of transformed matrix
!> \param rpmat real part of reference matrix
!> \param cpmat imaginary part of reference matrix
!> \param real_only whether only the real part is present
!> \param op symmetry operation and atom mapping
!> \param reverse_phase use the reverse Bloch-phase convention
! **************************************************************************************************
   SUBROUTINE symtrans_phase(srpmat, scpmat, rpmat, cpmat, real_only, op, reverse_phase)
      TYPE(dbcsr_type), POINTER                          :: srpmat, scpmat, rpmat, cpmat
      LOGICAL, INTENT(IN)                                :: real_only
      TYPE(kp_symmetry_op_type), INTENT(IN)              :: op
      LOGICAL, INTENT(IN)                                :: reverse_phase

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'symtrans_phase'

      INTEGER :: blk_size, group_handle, handle, iblk, icol, ip, iproc, irow, jcol, jp, jrow, &
         m_pos, mynode, ncols_t, ncomp, nrows_t, nthreads, numnodes, owner, total_recv_blks, &
         total_recv_vals, total_send_blks, total_send_vals, v_pos
      INTEGER, ALLOCATABLE, DIMENSION(:) :: recv_meta, rmeta_cnt, rmeta_displ, rval_cnt, &
         rval_displ, send_meta, smeta_cnt, smeta_displ, smeta_pos, sval_cnt, sval_displ, sval_pos
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: recv_counts, send_counts
      INTEGER, DIMENSION(3)                              :: shift
      LOGICAL                                            :: found, trans
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: recv_data, send_data
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: crot, cwork, rrot, rwork, twork
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: cblock, left_rot, rblock, right_rot, &
                                                            scblock, srblock
      TYPE(dbcsr_distribution_type)                      :: dist
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)

      IF (op%identity) THEN
         CALL dbcsr_copy(srpmat, rpmat)
         IF (.NOT. real_only) CALL dbcsr_copy(scpmat, cpmat)
         CALL timestop(handle)
         RETURN
      END IF

      CALL dbcsr_get_info(rpmat, distribution=dist)
      CALL dbcsr_distribution_get(dist, group=group_handle, mynode=mynode, numnodes=numnodes)

      CALL dbcsr_set(srpmat, 0.0_dp)
      IF (.NOT. real_only) CALL dbcsr_set(scpmat, 0.0_dp)

      IF (numnodes == 1 .OR. .NOT. op%redistribute) THEN
         nthreads = 1
!$       nthreads = omp_get_max_threads()
         ! Atom permutations preserve row ownership, while block scheduling can race on a target row.
!$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(nthreads) &
!$OMP SHARED(rpmat,cpmat,srpmat,scpmat,real_only,op,reverse_phase) &
!$OMP PRIVATE(iter,irow,icol,rblock,cblock,rwork,cwork,twork,left_rot,right_rot,shift, &
!$OMP         found,ip,jp,jrow,jcol,trans,srblock,scblock)
         CALL dbcsr_iterator_readonly_start(iter, rpmat)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, irow, icol, rblock)
            shift(:) = op%cell_shift(:, icol) - op%cell_shift(:, irow)
            IF (reverse_phase) shift(:) = -shift
            IF (real_only) THEN
               CALL kp_symmetry_phase_block(rblock, shift, op%xkp, op%time_reversal, rwork)
            ELSE
               CALL dbcsr_get_readonly_block_p(matrix=cpmat, row=irow, col=icol, block=cblock, found=found)
               IF (.NOT. found) NULLIFY (cblock)
               CALL kp_symmetry_phase_block(rblock, shift, op%xkp, op%time_reversal, rwork, cwork, cblock)
            END IF

            ip = op%atom_map(irow)
            jp = op%atom_map(icol)
            jrow = MIN(ip, jp)
            jcol = MAX(ip, jp)
            trans = ip > jp
            IF (trans) THEN
               left_rot => op%kind_rot(op%atom_kind(icol))%rmat
               right_rot => op%kind_rot_right(op%atom_kind(irow))%rmat
            ELSE
               left_rot => op%kind_rot(op%atom_kind(irow))%rmat
               right_rot => op%kind_rot_right(op%atom_kind(icol))%rmat
            END IF

            CALL dbcsr_get_block_p(matrix=srpmat, row=jrow, col=jcol, block=srblock, found=found)
            CPASSERT(found)
            CALL kp_symmetry_rotate_block(rwork, left_rot, right_rot, trans, 1.0_dp, srblock, twork)
            IF (.NOT. real_only) THEN
               CALL dbcsr_get_block_p(matrix=scpmat, row=jrow, col=jcol, block=scblock, found=found)
               CPASSERT(found)
               ! Returning to the stored upper triangle conjugates the imaginary part.
               CALL kp_symmetry_rotate_block(cwork, left_rot, right_rot, trans, &
                                             MERGE(-1.0_dp, 1.0_dp, trans), scblock, twork)
            END IF
         END DO
         CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL
      ELSE
         CALL group%set_handle(group_handle)
         ncomp = MERGE(1, 2, real_only)
         ALLOCATE (send_counts(2, numnodes), recv_counts(2, numnodes))
         send_counts = 0

         CALL dbcsr_iterator_readonly_start(iter, rpmat)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, irow, icol, rblock)
            ip = op%atom_map(irow)
            jp = op%atom_map(icol)
            jrow = MIN(ip, jp)
            jcol = MAX(ip, jp)
            CALL dbcsr_get_stored_coordinates(srpmat, jrow, jcol, owner)
            IF (owner /= mynode) THEN
               trans = ip > jp
               IF (trans) THEN
                  nrows_t = SIZE(op%kind_rot(op%atom_kind(icol))%rmat, 1)
                  ncols_t = SIZE(op%kind_rot_right(op%atom_kind(irow))%rmat, 1)
               ELSE
                  nrows_t = SIZE(op%kind_rot(op%atom_kind(irow))%rmat, 1)
                  ncols_t = SIZE(op%kind_rot_right(op%atom_kind(icol))%rmat, 1)
               END IF
               send_counts(1, owner + 1) = send_counts(1, owner + 1) + 1
               send_counts(2, owner + 1) = send_counts(2, owner + 1) + ncomp*nrows_t*ncols_t
            END IF
         END DO
         CALL dbcsr_iterator_stop(iter)

         CALL group%alltoall(send_counts, recv_counts, 2)

         ALLOCATE (smeta_cnt(numnodes), smeta_displ(numnodes), smeta_pos(numnodes))
         ALLOCATE (rmeta_cnt(numnodes), rmeta_displ(numnodes))
         ALLOCATE (sval_cnt(numnodes), sval_displ(numnodes), sval_pos(numnodes))
         ALLOCATE (rval_cnt(numnodes), rval_displ(numnodes))
         smeta_cnt(:) = 2*send_counts(1, :)
         rmeta_cnt(:) = 2*recv_counts(1, :)
         sval_cnt(:) = send_counts(2, :)
         rval_cnt(:) = recv_counts(2, :)
         smeta_displ(1) = 0
         rmeta_displ(1) = 0
         sval_displ(1) = 0
         rval_displ(1) = 0
         DO iproc = 2, numnodes
            smeta_displ(iproc) = smeta_displ(iproc - 1) + smeta_cnt(iproc - 1)
            rmeta_displ(iproc) = rmeta_displ(iproc - 1) + rmeta_cnt(iproc - 1)
            sval_displ(iproc) = sval_displ(iproc - 1) + sval_cnt(iproc - 1)
            rval_displ(iproc) = rval_displ(iproc - 1) + rval_cnt(iproc - 1)
         END DO
         smeta_pos(:) = smeta_displ(:)
         sval_pos(:) = sval_displ(:)

         total_send_blks = SUM(send_counts(1, :))
         total_send_vals = SUM(send_counts(2, :))
         total_recv_blks = SUM(recv_counts(1, :))
         total_recv_vals = SUM(recv_counts(2, :))
         ALLOCATE (send_meta(MAX(1, 2*total_send_blks)), recv_meta(MAX(1, 2*total_recv_blks)))
         ALLOCATE (send_data(MAX(1, total_send_vals)), recv_data(MAX(1, total_recv_vals)))

         CALL dbcsr_iterator_readonly_start(iter, rpmat)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, irow, icol, rblock)
            shift(:) = op%cell_shift(:, icol) - op%cell_shift(:, irow)
            IF (reverse_phase) shift(:) = -shift
            IF (real_only) THEN
               CALL kp_symmetry_phase_block(rblock, shift, op%xkp, op%time_reversal, rwork)
            ELSE
               CALL dbcsr_get_readonly_block_p(matrix=cpmat, row=irow, col=icol, block=cblock, found=found)
               IF (.NOT. found) NULLIFY (cblock)
               CALL kp_symmetry_phase_block(rblock, shift, op%xkp, op%time_reversal, rwork, cwork, cblock)
            END IF

            ip = op%atom_map(irow)
            jp = op%atom_map(icol)
            jrow = MIN(ip, jp)
            jcol = MAX(ip, jp)
            trans = ip > jp
            IF (trans) THEN
               left_rot => op%kind_rot(op%atom_kind(icol))%rmat
               right_rot => op%kind_rot_right(op%atom_kind(irow))%rmat
            ELSE
               left_rot => op%kind_rot(op%atom_kind(irow))%rmat
               right_rot => op%kind_rot_right(op%atom_kind(icol))%rmat
            END IF

            CALL dbcsr_get_stored_coordinates(srpmat, jrow, jcol, owner)
            IF (owner == mynode) THEN
               CALL dbcsr_get_block_p(matrix=srpmat, row=jrow, col=jcol, block=srblock, found=found)
               CPASSERT(found)
               CALL kp_symmetry_rotate_block(rwork, left_rot, right_rot, trans, 1.0_dp, srblock, twork)
               IF (.NOT. real_only) THEN
                  CALL dbcsr_get_block_p(matrix=scpmat, row=jrow, col=jcol, block=scblock, found=found)
                  CPASSERT(found)
                  ! Returning to the stored upper triangle conjugates the imaginary part.
                  CALL kp_symmetry_rotate_block(cwork, left_rot, right_rot, trans, &
                                                MERGE(-1.0_dp, 1.0_dp, trans), scblock, twork)
               END IF
            ELSE
               nrows_t = SIZE(left_rot, 1)
               ncols_t = SIZE(right_rot, 1)
               blk_size = nrows_t*ncols_t
               m_pos = smeta_pos(owner + 1)
               send_meta(m_pos + 1) = jrow
               send_meta(m_pos + 2) = jcol
               smeta_pos(owner + 1) = m_pos + 2

               CALL ensure_work_matrix(rrot, nrows_t, ncols_t)
               rrot(:, :) = 0.0_dp
               CALL kp_symmetry_rotate_block(rwork, left_rot, right_rot, trans, 1.0_dp, rrot, twork)
               v_pos = sval_pos(owner + 1)
               IF (blk_size > 0) THEN
                  send_data(v_pos + 1:v_pos + blk_size) = RESHAPE(rrot, [blk_size])
                  v_pos = v_pos + blk_size
               END IF
               IF (.NOT. real_only) THEN
                  CALL ensure_work_matrix(crot, nrows_t, ncols_t)
                  crot(:, :) = 0.0_dp
                  ! Returning to the stored upper triangle conjugates the imaginary part.
                  CALL kp_symmetry_rotate_block(cwork, left_rot, right_rot, trans, &
                                                MERGE(-1.0_dp, 1.0_dp, trans), crot, twork)
                  IF (blk_size > 0) THEN
                     send_data(v_pos + 1:v_pos + blk_size) = RESHAPE(crot, [blk_size])
                     v_pos = v_pos + blk_size
                  END IF
               END IF
               sval_pos(owner + 1) = v_pos
            END IF
         END DO
         CALL dbcsr_iterator_stop(iter)

         CALL group%alltoall(send_meta, smeta_cnt, smeta_displ, recv_meta, rmeta_cnt, rmeta_displ)
         CALL group%alltoall(send_data, sval_cnt, sval_displ, recv_data, rval_cnt, rval_displ)

         v_pos = 1
         DO iblk = 1, total_recv_blks
            jrow = recv_meta(2*(iblk - 1) + 1)
            jcol = recv_meta(2*(iblk - 1) + 2)
            CALL dbcsr_get_block_p(matrix=srpmat, row=jrow, col=jcol, block=srblock, found=found)
            CPASSERT(found)
            nrows_t = SIZE(srblock, 1)
            ncols_t = SIZE(srblock, 2)
            blk_size = nrows_t*ncols_t
            IF (blk_size > 0) THEN
               srblock(:, :) = srblock(:, :) + &
                               RESHAPE(recv_data(v_pos:v_pos + blk_size - 1), [nrows_t, ncols_t])
               v_pos = v_pos + blk_size
            END IF
            IF (.NOT. real_only) THEN
               CALL dbcsr_get_block_p(matrix=scpmat, row=jrow, col=jcol, block=scblock, found=found)
               CPASSERT(found)
               IF (blk_size > 0) THEN
                  scblock(:, :) = scblock(:, :) + &
                                  RESHAPE(recv_data(v_pos:v_pos + blk_size - 1), [nrows_t, ncols_t])
                  v_pos = v_pos + blk_size
               END IF
            END IF
         END DO

         DEALLOCATE (send_counts, recv_counts, send_meta, recv_meta, send_data, recv_data)
         DEALLOCATE (smeta_cnt, smeta_displ, smeta_pos, rmeta_cnt, rmeta_displ)
         DEALLOCATE (sval_cnt, sval_displ, sval_pos, rval_cnt, rval_displ)
      END IF

      CALL timestop(handle)

   END SUBROUTINE symtrans_phase

! **************************************************************************************************
!> \brief Apply the Bloch phase and optional time reversal to one AO block.
!> \param rblock real part of source block
!> \param shift column-minus-row cell shift, with the selected phase direction
!> \param xkp target k-point coordinates
!> \param time_reversal conjugate the source before applying the phase
!> \param rwork real part of the phased block; caller-owned reusable workspace
!> \param cwork imaginary workspace; absent for real-only wavefunctions
!> \param cblock imaginary source block; absent when the sparse block is missing
! **************************************************************************************************
   SUBROUTINE kp_symmetry_phase_block(rblock, shift, xkp, time_reversal, rwork, cwork, cblock)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: rblock
      INTEGER, DIMENSION(3), INTENT(IN)                  :: shift
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      LOGICAL, INTENT(IN)                                :: time_reversal
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: rwork
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT), OPTIONAL                         :: cwork
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: cblock

      REAL(KIND=dp)                                      :: phase(2, 2)

      CALL kp_symmetry_phase_factors(shift, xkp, time_reversal,.NOT. PRESENT(cwork), phase)
      CALL ensure_work_matrix(rwork, SIZE(rblock, 1), SIZE(rblock, 2))
      rwork(:, :) = phase(1, 1)*rblock
      IF (.NOT. PRESENT(cwork)) RETURN
      CALL ensure_work_matrix(cwork, SIZE(rblock, 1), SIZE(rblock, 2))
      cwork(:, :) = phase(2, 1)*rblock
      IF (PRESENT(cblock)) THEN
         rwork(:, :) = rwork + phase(1, 2)*cblock
         cwork(:, :) = cwork + phase(2, 2)*cblock
      END IF

   END SUBROUTINE kp_symmetry_phase_block

! **************************************************************************************************
!> \brief Accumulate left_rot * op(block) * right_rot^T into one AO block.
!> \param block phased source block
!> \param left_rot rotation for the target row
!> \param right_rot rotation for the target column
!> \param trans transpose the source when the atom mapping reverses block order
!> \param alpha sign for real symmetric or imaginary antisymmetric storage
!> \param TARGET destination block, updated in place
!> \param work caller-owned reusable GEMM workspace
! **************************************************************************************************
   SUBROUTINE kp_symmetry_rotate_block(block, left_rot, right_rot, trans, alpha, TARGET, work)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: block, left_rot, right_rot
      LOGICAL, INTENT(IN)                                :: trans
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: target
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: work

      INTEGER                                            :: ncol

      ncol = MERGE(SIZE(block, 1), SIZE(block, 2), trans)
      CALL ensure_work_matrix(work, SIZE(left_rot, 1), ncol)
      CALL dgemm('N', MERGE('T', 'N', trans), SIZE(left_rot, 1), ncol, SIZE(left_rot, 2), &
                 1.0_dp, left_rot, SIZE(left_rot, 1), block, SIZE(block, 1), &
                 0.0_dp, work, SIZE(work, 1))
      CALL dgemm('N', 'T', SIZE(work, 1), SIZE(right_rot, 1), SIZE(work, 2), &
                 alpha, work, SIZE(work, 1), right_rot, SIZE(right_rot, 1), &
                 1.0_dp, TARGET, SIZE(TARGET, 1))

   END SUBROUTINE kp_symmetry_rotate_block

! **************************************************************************************************
!> \brief Compute the Wigner-Seitz weights of the neighbor-list entries in the
!>        Born-von Karman supercell of the k-point mesh. The cells R of one atom pair fall into the
!>        classes R mod N_k of the mesh N_k. A cell whose atom-pair vector is one of the m shortest
!>        of its class gets the weight 1/m, all other cells get the weight zero.
!>        A matrix X(R) = sum_k w_k X(k) exp(-ikR) repeats itself up to a sign in every supercell,
!>        so on a neighbor list larger than the supercell, sum_R X(R) exp(ikR) counts each class
!>        several times. After the weighting, sum_R X(R) exp(ikR) = X(k) holds on the mesh.
!> \param sab_nl symmetric neighbor list of the matrices
!> \param kpoints k-point environment with the mesh and the image indices
!> \param weight image weights in neighbor-list order
!> \param entry_block optional (block row, block column, image) per entry
! **************************************************************************************************
   SUBROUTINE bvk_wigner_seitz_weights(sab_nl, kpoints, weight, entry_block)
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: weight(:)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: entry_block(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bvk_wigner_seitz_weights'
      REAL(KIND=dp), PARAMETER                           :: eps_distance = 1.0E-6_dp

      INTEGER                                            :: first, handle, iatom, ientry, jatom, &
                                                            last, natom, nentry, nshortest
      INTEGER(KIND=int_8)                                :: nclass
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: class_key
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: order
      INTEGER, DIMENSION(3)                              :: cell, cell_class, nkp_grid
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      REAL(KIND=dp)                                      :: shortest
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: distance
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      CALL timeset(routineN, handle)

      CALL get_kpoint_info(kpoints, cell_to_index=cell_to_index)
      nkp_grid(:) = kpoint_grid_shape(kpoints)
      CPASSERT(ALL(nkp_grid >= 1))
      nclass = INT(nkp_grid(1), int_8)*INT(nkp_grid(2), int_8)*INT(nkp_grid(3), int_8)

      ! atom pairs (iatom, jatom), image and atom-pair distance of all local list entries
      nentry = 0
      natom = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom)
         nentry = nentry + 1
         natom = MAX(natom, iatom, jatom)
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      IF (PRESENT(entry_block)) ALLOCATE (entry_block(3, nentry))
      ALLOCATE (distance(nentry), class_key(nentry), order(nentry), weight(nentry))
      ientry = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom, cell=cell, r=rab)
         ientry = ientry + 1
         ! symmetric storage: the block of the pair (iatom, jatom) has row MIN and column MAX
         IF (PRESENT(entry_block)) THEN
            entry_block(:, ientry) = [MIN(iatom, jatom), MAX(iatom, jatom), cell_to_index(cell(1), cell(2), cell(3))]
         END IF
         distance(ientry) = NORM2(rab)
         cell_class(:) = MODULO(cell(:), nkp_grid(:))
         class_key(ientry) = (INT(iatom - 1, int_8)*INT(natom, int_8) + INT(jatom - 1, int_8))*nclass + &
                             INT(cell_class(1), int_8) + INT(nkp_grid(1), int_8)* &
                             (INT(cell_class(2), int_8) + INT(nkp_grid(2), int_8)*INT(cell_class(3), int_8))
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ! all cells of one atom pair and class are neighbors after sorting by the class key
      IF (nentry > 0) CALL sort(class_key, nentry, order)
      first = 1
      DO WHILE (first <= nentry)
         last = first
         DO WHILE (last < nentry)
            IF (class_key(last + 1) /= class_key(first)) EXIT
            last = last + 1
         END DO
         shortest = MINVAL(distance(order(first:last)))
         nshortest = COUNT(distance(order(first:last)) < shortest + eps_distance)
         DO ientry = first, last
            IF (distance(order(ientry)) < shortest + eps_distance) THEN
               weight(order(ientry)) = 1.0_dp/REAL(nshortest, dp)
            ELSE
               weight(order(ientry)) = 0.0_dp
            END IF
         END DO
         first = last + 1
      END DO

      CALL timestop(handle)

   END SUBROUTINE bvk_wigner_seitz_weights

! **************************************************************************************************
!> \brief Multiply every block of the matrices X(R) by its Wigner-Seitz weight.
!> \param matrices real-space matrices (spin, image)
!> \param sab_nl symmetric neighbor list
!> \param kpoints k-point mesh and image indices
! **************************************************************************************************
   SUBROUTINE bvk_wigner_seitz_weights_scale_images(matrices, sab_nl, kpoints)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrices
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(kpoint_type), POINTER                         :: kpoints

      INTEGER                                            :: ientry, img, ispin
      INTEGER, ALLOCATABLE                               :: entry_block(:, :)
      LOGICAL                                            :: found
      REAL(KIND=dp), ALLOCATABLE                         :: weight(:)
      REAL(KIND=dp), POINTER                             :: block(:, :)

      CALL bvk_wigner_seitz_weights(sab_nl, kpoints, weight, entry_block)
      DO ientry = 1, SIZE(weight)
         IF (weight(ientry) == 1.0_dp) CYCLE
         img = entry_block(3, ientry)
         DO ispin = 1, SIZE(matrices, 1)
            CALL dbcsr_get_block_p(matrices(ispin, img)%matrix, entry_block(1, ientry), &
                                   entry_block(2, ientry), block, found)
            IF (found) block(:, :) = weight(ientry)*block(:, :)
         END DO
      END DO

   END SUBROUTINE bvk_wigner_seitz_weights_scale_images

! **************************************************************************************************
!> \brief Find the cells R whose matrices X(R) = Σ_k w_k X(k) exp(-2πi k·R) are equal up to a sign.
!>        On a regular N1 x N2 x N3 k-point mesh with an offset of zero or half a mesh step,
!>
!>            X(R + T) = ± X(R)   for   T = (n1*N1, n2*N2, n3*N3),
!>
!>        so one matrix for each cell MODULO(R, N) of the Born-von Karman supercell is enough.
!> \param kpoints ...
!> \param nimages Number of cells R.
!> \param ncells Number of different cells MODULO(R, N). Equal to nimages if no matrices are equal
!>        or if the k points are not such a mesh.
!> \param cell_of_image Number of the cell MODULO(R, N) for every R, negative for the minus sign.
! **************************************************************************************************
   SUBROUTINE bvk_supercell_cell_and_sign_of_images(kpoints, nimages, ncells, cell_of_image)
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, INTENT(IN)                                :: nimages
      INTEGER, INTENT(OUT)                               :: ncells, cell_of_image(nimages)

      REAL(KIND=dp), PARAMETER                           :: offset_tolerance = 1.0E-9_dp

      INTEGER                                            :: cell(3), icell, ik, img, nkp_grid(3), &
                                                            translation(3), twice_offset(3)
      INTEGER, ALLOCATABLE                               :: cell_number(:)
      REAL(KIND=dp)                                      :: offset(3)

      ncells = nimages
      cell_of_image(:) = [(img, img=1, nimages)]
      IF (nimages == 1) RETURN
      nkp_grid(:) = kpoint_grid_shape(kpoints)
      ! k points with zero weight (band structure) do not contribute to X(R)
      IF (.NOT. regular_kpoint_grid(kpoints%xkp(:, PACK([(ik, ik=1, kpoints%nkp)], &
                                                        kpoints%wkp /= 0.0_dp)), &
                                    nkp_grid, k_offset=offset, allow_incomplete=.TRUE.)) RETURN
      ! The mesh offset must be zero or half a mesh step (up to rounding errors)
      twice_offset(:) = NINT(2.0_dp*nkp_grid*offset)
      IF (ANY(ABS(nkp_grid*offset - 0.5_dp*twice_offset) > offset_tolerance)) RETURN

      ! Number only the cells MODULO(R, N) that occur
      ALLOCATE (cell_number(PRODUCT(nkp_grid)), SOURCE=0)
      ncells = 0
      DO img = 1, nimages
         cell(:) = MODULO(kpoints%index_to_cell(:, img), nkp_grid)
         translation(:) = (kpoints%index_to_cell(:, img) - cell)/nkp_grid
         icell = 1 + cell(1) + nkp_grid(1)*(cell(2) + nkp_grid(2)*cell(3))
         IF (cell_number(icell) == 0) THEN
            ncells = ncells + 1
            cell_number(icell) = ncells
         END IF
         cell_of_image(img) = cell_number(icell)
         IF (MODULO(DOT_PRODUCT(twice_offset, translation), 2) == 1) THEN
            cell_of_image(img) = -cell_of_image(img)
         END IF
      END DO

   END SUBROUTINE bvk_supercell_cell_and_sign_of_images

! **************************************************************************************************
!> \brief Average the matrices X(R'+T), which are equal up to a sign, into one matrix for every
!>        cell R' of the Born-von Karman supercell,
!>
!>            X(R') = Σ_T ± w(R'+T) X(R'+T),
!>
!>        with the weights w of bvk_wigner_seitz_weights: only the blocks with the shortest atom
!>        distance are used. This matters after a restart from another k-point mesh, when the X(R'+T) differ.
!> \param images Matrices X(R) (spin, image)
!> \param sab_nl symmetric neighbor list
!> \param kpoints k-point mesh and image indices
!> \param supercell Matrices X(R') (spin, cell), created here with all blocks of the neighbor list.
! **************************************************************************************************
   SUBROUTINE bvk_supercell_from_images(images, sab_nl, kpoints, supercell)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: images
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: supercell

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bvk_supercell_from_images'

      INTEGER                                            :: col, handle, icell, ientry, img, ispin, &
                                                            ncells, nimages, nspins, row
      INTEGER, ALLOCATABLE                               :: cell_of_image(:), entry_block(:, :)
      LOGICAL                                            :: found
      REAL(KIND=dp), ALLOCATABLE                         :: weight(:)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, supercell_block

      CALL timeset(routineN, handle)

      nspins = SIZE(images, 1)
      nimages = SIZE(images, 2)
      ALLOCATE (cell_of_image(nimages))
      CALL bvk_supercell_cell_and_sign_of_images(kpoints, nimages, ncells, cell_of_image)
      NULLIFY (supercell)
      CALL cp_dbcsr_create_set_from_nbl(supercell, nspins, ncells, images(1, 1)%matrix, sab_nl)
      IF (ncells == nimages) THEN
         DO img = 1, nimages
            DO ispin = 1, nspins
               CALL dbcsr_copy(supercell(ispin, img)%matrix, images(ispin, img)%matrix, &
                               keep_sparsity=.TRUE.)
            END DO
         END DO
         CALL timestop(handle)
         RETURN
      END IF

      CALL bvk_wigner_seitz_weights(sab_nl, kpoints, weight, entry_block)
      DO ientry = 1, SIZE(weight)
         IF (weight(ientry) == 0.0_dp) CYCLE
         row = entry_block(1, ientry)
         col = entry_block(2, ientry)
         img = entry_block(3, ientry)
         icell = ABS(cell_of_image(img))
         DO ispin = 1, nspins
            CALL dbcsr_get_block_p(images(ispin, img)%matrix, row, col, block, found)
            IF (.NOT. found) CYCLE
            CALL dbcsr_get_block_p(supercell(ispin, icell)%matrix, row, col, supercell_block, found)
            CPASSERT(found)
            supercell_block(:, :) = supercell_block + &
                                    SIGN(weight(ientry), REAL(cell_of_image(img), dp))*block
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE bvk_supercell_from_images

! **************************************************************************************************
!> \brief Copy the matrices X(R') of the Born-von Karman supercell to all cells, X(R'+T) = ± X(R').
!> \param supercell Matrices X(R') (spin, cell) from bvk_supercell_from_images
!> \param sab_nl symmetric neighbor list
!> \param kpoints k-point mesh and image indices
!> \param images Matrices X(R) (spin, image)
! **************************************************************************************************
   SUBROUTINE bvk_supercell_to_images(supercell, sab_nl, kpoints, images)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: supercell
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: images

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bvk_supercell_to_images'

      INTEGER                                            :: col, handle, icell, ientry, img, ispin, &
                                                            ncells, nimages, nspins, row
      INTEGER, ALLOCATABLE                               :: cell_of_image(:)
      LOGICAL                                            :: found
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, supercell_block
      TYPE(kp_transform_plan_type)                       :: neighbor_plan

      CALL timeset(routineN, handle)

      nspins = SIZE(images, 1)
      nimages = SIZE(images, 2)
      ALLOCATE (cell_of_image(nimages))
      CALL bvk_supercell_cell_and_sign_of_images(kpoints, nimages, ncells, cell_of_image)
      IF (ncells == nimages) THEN
         DO img = 1, nimages
            DO ispin = 1, nspins
               CALL dbcsr_copy(images(ispin, img)%matrix, supercell(ispin, img)%matrix, &
                               keep_sparsity=.TRUE.)
            END DO
         END DO
         CALL timestop(handle)
         RETURN
      END IF

      ! Only the blocks of the neighbor list are copied
      CALL kp_transform_plan_create(neighbor_plan, sab_nl, kpoints%cell_to_index, nimages)
      DO ientry = 1, neighbor_plan%nentry
         row = neighbor_plan%row(ientry)
         col = neighbor_plan%col(ientry)
         img = neighbor_plan%image(ientry)
         icell = ABS(cell_of_image(img))
         DO ispin = 1, nspins
            CALL dbcsr_get_block_p(images(ispin, img)%matrix, row, col, block, found)
            IF (.NOT. found) CYCLE
            CALL dbcsr_get_block_p(supercell(ispin, icell)%matrix, row, col, supercell_block, found)
            CPASSERT(found)
            block(:, :) = SIGN(1, cell_of_image(img))*supercell_block
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE bvk_supercell_to_images

END MODULE kpoint_methods
