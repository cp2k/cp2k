!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Calculates the moment integrals <a|r^m|b> and <a|r x d/dr|b>
!> \par History
!>      added angular moments (JGH 11.2012)
!> \author JGH (20.07.2006)
! **************************************************************************************************
MODULE qs_moments
   USE ai_angmom,                       ONLY: angmom
   USE ai_moments,                      ONLY: contract_expikr,&
                                              diff_momop,&
                                              expikr,&
                                              moment
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE bibliography,                    ONLY: Mattiat2019,&
                                              cite_reference
   USE block_p_types,                   ONLY: block_p_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell,&
                                              pbc,&
                                              pbc_stable
   USE commutator_rpnl,                 ONLY: build_com_mom_nl
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_det
   USE cp_cfm_types,                    ONLY: cp_cfm_copy_general,&
                                              cp_cfm_create,&
                                              cp_cfm_get_element,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_deallocate_matrix, dbcsr_distribution_type, &
        dbcsr_get_block_p, dbcsr_get_info, dbcsr_get_matrix_type, dbcsr_init_p, dbcsr_multiply, &
        dbcsr_p_type, dbcsr_set, dbcsr_type, dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, &
        dbcsr_type_symmetric
   USE cp_dbcsr_contrib,                ONLY: dbcsr_dot,&
                                              dbcsr_trace
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_double,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_copy_general,&
                                              cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_type
   USE cp_parser_methods,               ONLY: read_float_object
   USE cp_result_methods,               ONLY: cp_results_erase,&
                                              put_results
   USE cp_result_types,                 ONLY: cp_result_type
   USE cp_units,                        ONLY: &
        cp_ukind_dipole, cp_unit_create, cp_unit_from_cp2k, cp_unit_from_cp2k1, cp_unit_release, &
        cp_unit_type, cp_units_au, cp_units_c_m, cp_units_debye, cp_units_e_angstrom
   USE distribution_1d_types,           ONLY: distribution_1d_type
   USE input_constants,                 ONLY: use_mom_ref_coac
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              max_line_length
   USE kpoint_k_r_trafo_simple,         ONLY: replicate_rs_matrices,&
                                              rs_to_kp
   USE kpoint_methods,                  ONLY: kpoint_init_cell_index,&
                                              kpoint_initialize
   USE kpoint_transform,                ONLY: rskp_prepared_transform_type,&
                                              rskp_transform_evaluate,&
                                              rskp_transform_prepare,&
                                              rskp_transform_release
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_create,&
                                              kpoint_env_p_type,&
                                              kpoint_env_type,&
                                              kpoint_release,&
                                              kpoint_type,&
                                              read_kpoint_section
   USE mathconstants,                   ONLY: gaussi,&
                                              pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: geeig_right,&
                                              gemm_square
   USE message_passing,                 ONLY: mp_para_env_type
   USE moments_utils,                   ONLY: get_reference_point
   USE orbital_pointers,                ONLY: current_maxl,&
                                              indco,&
                                              ncoset
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              get_qs_kind_set,&
                                              qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE qs_operators_ao,                 ONLY: build_exp_ikr_matrix,&
                                              build_lin_mom_matrix
   USE qs_overlap,                      ONLY: build_overlap_matrix
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE rt_propagation_types,            ONLY: get_rtp,&
                                              rt_prop_type
   USE soc_pseudopotential_methods,     ONLY: V_SOC_xyz_from_pseudopotential
   USE string_utilities,                ONLY: uppercase
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_moments'

   ! Public subroutines
   PUBLIC :: build_berry_moment_matrix, build_local_moment_matrix, get_multipoles_ao
   PUBLIC :: build_berry_kpoint_matrix, build_local_magmom_matrix
   PUBLIC :: qs_moment_berry_phase, qs_moment_locop
   PUBLIC :: qs_moment_kpoints, build_local_moment_matrix_rs_img
   PUBLIC :: qs_moment_kpoints_deep, qs_moment_kpoints_deep_soc
   PUBLIC :: qs_moment_kpoints_scf_mos
   PUBLIC :: build_local_moments_der_matrix
   PUBLIC :: calculate_commutator_nl_terms, op_orbbas, op_orbbas_rtp, &
             print_moments, print_moments_nl, set_label

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param moments ...
!> \param nmoments ...
!> \param ref_point ...
!> \param ref_points ...
!> \param basis_type ...
!> \param all_images accumulate all neighbor images belonging to one atom pair
!> \param minimum_image apply the half-cell image filter
!> \param neighbor_image preserve the neighbor-list image geometry
!> \param first_component first Cartesian moment component to write
! **************************************************************************************************
   SUBROUTINE build_local_moment_matrix(qs_env, moments, nmoments, ref_point, ref_points, basis_type, &
                                        all_images, minimum_image, neighbor_image, first_component)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: moments
      INTEGER, INTENT(IN)                                :: nmoments
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: ref_point
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: ref_points
      CHARACTER(LEN=*), OPTIONAL                         :: basis_type
      LOGICAL, OPTIONAL                                  :: all_images, minimum_image, neighbor_image
      INTEGER, OPTIONAL                                  :: first_component

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_local_moment_matrix'

      INTEGER :: component_start, handle, i, iatom, icol, ikind, inode, irow, iset, jatom, jkind, &
         jset, last_jatom, maxco, maxsgf, ncoa, ncob, nkind, nm, nseta, nsetb, sgfa, sgfb
      LOGICAL                                            :: found, my_all_images, my_minimum_image, &
                                                            my_neighbor_image, new_atom_pair
      REAL(KIND=dp)                                      :: dab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: mab
      REAL(KIND=dp), DIMENSION(3)                        :: half_cell, ra, rab, rac, rb, rbc, rc
      TYPE(block_p_type), ALLOCATABLE, DIMENSION(:)      :: mint
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_list
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_a, basis_set_b
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      IF (nmoments < 1) RETURN

      CALL timeset(routineN, handle)

      my_all_images = .FALSE.
      IF (PRESENT(all_images)) my_all_images = all_images
      my_minimum_image = .FALSE.
      IF (PRESENT(minimum_image)) my_minimum_image = minimum_image
      my_neighbor_image = .FALSE.
      IF (PRESENT(neighbor_image)) my_neighbor_image = neighbor_image

      nm = (6 + 11*nmoments + 6*nmoments**2 + nmoments**3)/6 - 1
      CPASSERT(SIZE(moments) >= nm)
      component_start = 1
      IF (PRESENT(first_component)) component_start = first_component
      CPASSERT(component_start >= 1 .AND. component_start <= nm)

      NULLIFY (qs_kind_set, particle_set, sab_orb, cell)
      CALL get_qs_env(qs_env=qs_env, &
                      qs_kind_set=qs_kind_set, &
                      particle_set=particle_set, cell=cell, &
                      sab_orb=sab_orb)

      IF (my_minimum_image) THEN
         half_cell = 0.5_dp*NORM2(cell%hmat, DIM=1)
      END IF

      nkind = SIZE(qs_kind_set)
      ! Allocate work storage
      CALL get_qs_kind_set(qs_kind_set=qs_kind_set, &
                           maxco=maxco, maxsgf=maxsgf, &
                           basis_type=basis_type)

      ALLOCATE (mab(maxco, maxco, nm))
      mab(:, :, :) = 0.0_dp

      ALLOCATE (work(maxco, maxsgf))
      work(:, :) = 0.0_dp

      ALLOCATE (mint(nm))
      DO i = component_start, nm
         NULLIFY (mint(i)%block)
      END DO

      ALLOCATE (basis_set_list(nkind))
      DO ikind = 1, nkind
         qs_kind => qs_kind_set(ikind)
         CALL get_qs_kind(qs_kind=qs_kind, basis_set=basis_set_a, basis_type=basis_type)
         IF (ASSOCIATED(basis_set_a)) THEN
            basis_set_list(ikind)%gto_basis_set => basis_set_a
         ELSE
            NULLIFY (basis_set_list(ikind)%gto_basis_set)
         END IF
      END DO
      CALL neighbor_list_iterator_create(nl_iterator, sab_orb)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, ikind=ikind, jkind=jkind, inode=inode, &
                                iatom=iatom, jatom=jatom, r=rab)
         basis_set_a => basis_set_list(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_a)) CYCLE
         basis_set_b => basis_set_list(jkind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_b)) CYCLE
         ASSOCIATE ( &
            ! basis ikind
            first_sgfa => basis_set_a%first_sgf, &
            la_max => basis_set_a%lmax, &
            la_min => basis_set_a%lmin, &
            npgfa => basis_set_a%npgf, &
            nsgfa => basis_set_a%nsgf_set, &
            rpgfa => basis_set_a%pgf_radius, &
            set_radius_a => basis_set_a%set_radius, &
            sphi_a => basis_set_a%sphi, &
            zeta => basis_set_a%zet, &
            ! basis jkind, &
            first_sgfb => basis_set_b%first_sgf, &
            lb_max => basis_set_b%lmax, &
            lb_min => basis_set_b%lmin, &
            npgfb => basis_set_b%npgf, &
            nsgfb => basis_set_b%nsgf_set, &
            rpgfb => basis_set_b%pgf_radius, &
            set_radius_b => basis_set_b%set_radius, &
            sphi_b => basis_set_b%sphi, &
            zetb => basis_set_b%zet)

            nseta = basis_set_a%nset
            nsetb = basis_set_b%nset

            IF (inode == 1) last_jatom = 0

            IF (my_minimum_image) THEN
               IF (ANY(ABS(rab(:)) > half_cell(:))) CYCLE
            END IF

            new_atom_pair = jatom /= last_jatom
            IF (.NOT. my_all_images .AND. .NOT. new_atom_pair) THEN
               CYCLE
            END IF

            IF (new_atom_pair) THEN
               last_jatom = jatom

               IF (iatom <= jatom) THEN
                  irow = iatom
                  icol = jatom
               ELSE
                  irow = jatom
                  icol = iatom
               END IF

               DO i = component_start, nm
                  NULLIFY (mint(i)%block)
                  CALL dbcsr_get_block_p(matrix=moments(i)%matrix, &
                                         row=irow, col=icol, BLOCK=mint(i)%block, found=found)
                  CPASSERT(found .AND. ASSOCIATED(mint(i)%block))
                  mint(i)%block = 0._dp
               END DO
            END IF

            ! Reference point and image geometry.
            IF (PRESENT(ref_points)) THEN
               rc(:) = 0.5_dp*(ref_points(:, iatom) + ref_points(:, jatom))
            ELSE IF (PRESENT(ref_point)) THEN
               rc(:) = ref_point(:)
            ELSE
               rc(:) = 0._dp
            END IF

            IF (my_all_images) THEN
               ! Keep the image represented by the current neighbor-list node.
               ra(:) = pbc(particle_set(iatom)%r(:), cell)
               rb(:) = ra(:) + rab(:)
               rac(:) = pbc(rc, ra, cell)
               IF (my_neighbor_image) THEN
                  rbc(:) = rac(:) + rab(:)
               ELSE
                  rbc(:) = pbc(rc, rb, cell)
               END IF
               dab = NORM2(rab)
            ELSE IF (my_neighbor_image) THEN
               ! Keep the neighbor-list image while selecting one atom-pair representative.
               ra(:) = particle_set(iatom)%r(:)
               rb(:) = ra(:) + rab(:)
               rac(:) = pbc(rc, ra, cell)
               rbc(:) = rac(:) + rab(:)
               dab = NORM2(rab)
            ELSE
               ! Fold atomic positions around the reference point.
               ra(:) = pbc(particle_set(iatom)%r(:) - rc, cell) + rc
               rb(:) = pbc(particle_set(jatom)%r(:) - rc, cell) + rc
               rab(:) = ra(:) - rb(:)
               rac(:) = ra(:) - rc(:)
               rbc(:) = rb(:) - rc(:)
               dab = NORM2(rab)
            END IF

            DO iset = 1, nseta

               ncoa = npgfa(iset)*ncoset(la_max(iset))
               sgfa = first_sgfa(1, iset)

               DO jset = 1, nsetb

                  IF (set_radius_a(iset) + set_radius_b(jset) < dab) CYCLE

                  ncob = npgfb(jset)*ncoset(lb_max(jset))
                  sgfb = first_sgfb(1, jset)

                  ! Calculate the primitive integrals
                  CALL moment(la_max(iset), npgfa(iset), zeta(:, iset), &
                              rpgfa(:, iset), la_min(iset), &
                              lb_max(jset), npgfb(jset), zetb(:, jset), &
                              rpgfb(:, jset), nmoments, rac, rbc, mab)

                  ! Contraction step
                  DO i = component_start, nm

                     CALL dgemm("N", "N", ncoa, nsgfb(jset), ncob, &
                                1.0_dp, mab(1, 1, i), SIZE(mab, 1), &
                                sphi_b(1, sgfb), SIZE(sphi_b, 1), &
                                0.0_dp, work(1, 1), SIZE(work, 1))

                     IF (iatom <= jatom) THEN

                        CALL dgemm("T", "N", nsgfa(iset), nsgfb(jset), ncoa, &
                                   1.0_dp, sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                   work(1, 1), SIZE(work, 1), &
                                   1.0_dp, mint(i)%block(sgfa, sgfb), &
                                   SIZE(mint(i)%block, 1))

                     ELSE

                        CALL dgemm("T", "N", nsgfb(jset), nsgfa(iset), ncoa, &
                                   1.0_dp, work(1, 1), SIZE(work, 1), &
                                   sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                   1.0_dp, mint(i)%block(sgfb, sgfa), &
                                   SIZE(mint(i)%block, 1))

                     END IF

                  END DO

               END DO
            END DO
         END ASSOCIATE

      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ! Release work storage
      DEALLOCATE (mab, basis_set_list)
      DEALLOCATE (work)
      DO i = component_start, nm
         NULLIFY (mint(i)%block)
      END DO
      DEALLOCATE (mint)

      CALL timestop(handle)

   END SUBROUTINE build_local_moment_matrix

! **************************************************************************************************
!> \brief The AO multipoles M^k_µν = <φ_µ|(r - r_0)^k|φ_ν> of every order up to n_moments, on the
!>        block pattern of the overlap, about r_0, the centre of atomic charges;
!>        k = x, y, z for order 1, then xx, xy, xz, yy, yz, zz for order 2
!> \param qs_env source of the basis, the geometry and the overlap's block pattern
!> \param n_moments highest order, 1 for dipoles, 2 adds quadrupoles
!> \param matrix_multipole M^k_µν, one entry per component k, allocated here; the caller releases it
!> \param rpoint r_0
! **************************************************************************************************
   SUBROUTINE get_multipoles_ao(qs_env, n_moments, matrix_multipole, rpoint)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: n_moments
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_multipole
      REAL(KIND=dp), DIMENSION(3), INTENT(OUT)           :: rpoint

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_multipoles_ao'

      INTEGER                                            :: handle, idir, n_multipole
      REAL(KIND=dp), DIMENSION(:), POINTER               :: ref_point
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb

      CALL timeset(routineN, handle)

      NULLIFY (matrix_s, sab_orb, ref_point)
      CALL get_qs_env(qs_env, matrix_s=matrix_s, sab_orb=sab_orb)

      ! components of every order up to n_moments: 3 dipoles, then 6 quadrupoles
      n_multipole = (6 + 11*n_moments + 6*n_moments**2 + n_moments**3)/6 - 1
      NULLIFY (matrix_multipole)
      CALL dbcsr_allocate_matrix_set(matrix_multipole, n_multipole)
      DO idir = 1, n_multipole
         CALL dbcsr_init_p(matrix_multipole(idir)%matrix)
         CALL dbcsr_create(matrix_multipole(idir)%matrix, name="ao_multipole", &
                           template=matrix_s(1)%matrix, matrix_type=dbcsr_type_symmetric)
         CALL cp_dbcsr_alloc_block_from_nbl(matrix_multipole(idir)%matrix, sab_orb)
         CALL dbcsr_set(matrix_multipole(idir)%matrix, 0._dp)
      END DO

      CALL get_reference_point(rpoint, qs_env=qs_env, reference=use_mom_ref_coac, ref_point=ref_point)
      CALL build_local_moment_matrix(qs_env, matrix_multipole, n_moments, ref_point=rpoint)

      CALL timestop(handle)

   END SUBROUTINE get_multipoles_ao

! **************************************************************************************************
!> \brief Calculate right-hand sided derivatives of multipole moments, e. g. < a | xy d/dz | b >
!>        Optionally stores the multipole moments themselves for free.
!>        Note that the multipole moments are symmetric while their derivatives are anti-symmetric
!>        Only first derivatives are performed, e. g. x d/dy
!> \param qs_env ...
!> \param moments_der will contain the derivatives of the multipole moments
!> \param nmoments_der order of the moments with derivatives
!> \param nmoments order of the multipole moments (no derivatives, same output as
!>        build_local_moment_matrix, needs moments as arguments to store results)
!> \param ref_point ...
!> \param moments contains the multipole moments, optionally for free, up to order nmoments
!> \param basis_type basis set used for the integral evaluation
!> \param minimum_image apply the half-cell image filter
!> \param ordered use ordered neighbor blocks and, for ordinary derivatives, the full neighbor list
!> \param lambda optional atom selector for the right-hand derivative
!> \param deltaR optional weights for left and right nuclear-coordinate derivatives
!> \param neighbor_image use the neighbor-list image for coordinate construction
! **************************************************************************************************
   SUBROUTINE build_local_moments_der_matrix(qs_env, moments_der, nmoments_der, nmoments, &
                                             ref_point, moments, basis_type, minimum_image, ordered, lambda, &
                                             deltaR, neighbor_image)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), &
         INTENT(INOUT), POINTER                          :: moments_der
      INTEGER, INTENT(IN)                                :: nmoments_der, nmoments
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: ref_point
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL, POINTER                               :: moments
      CHARACTER(LEN=*), OPTIONAL                         :: basis_type
      LOGICAL, OPTIONAL                                  :: minimum_image, ordered
      INTEGER, OPTIONAL                                  :: lambda
      REAL(KIND=dp), DIMENSION(:, :), OPTIONAL, POINTER  :: deltaR
      LOGICAL, OPTIONAL                                  :: neighbor_image

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_local_moments_der_matrix'

      INTEGER :: dimders, handle, i, iatom, icol, ider, ii, ikind, inode, ipgf, irow, iset, j, &
         jatom, jkind, jpgf, jset, last_jatom, lda_min, M_dim, maxco, maxsgf, na, nb, ncoa, ncob, &
         nda, ndb, nders, nkind, nm, nmom_build, nseta, nsetb, sgfa, sgfb
      LOGICAL                                            :: accumulate_images, found, &
                                                            my_minimum_image, my_neighbor_image, &
                                                            my_ordered, new_atom_pair
      REAL(KIND=dp)                                      :: dab, derivative_sign
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: mab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: difmab
      REAL(KIND=dp), DIMENSION(3)                        :: half_cell, ra, rab, rac, rb, rbc, rc
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: mab_tmp
      TYPE(block_p_type), ALLOCATABLE, DIMENSION(:)      :: mom_block
      TYPE(block_p_type), ALLOCATABLE, DIMENSION(:, :)   :: mom_block_der
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_list
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_a, basis_set_b
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_all, sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      nmom_build = MAX(nmoments, nmoments_der)      ! build moments up to order nmom_buiod
      IF (nmom_build < 1) RETURN

      CALL timeset(routineN, handle)

      nders = 1                                    ! only first order derivatives
      dimders = ncoset(nders) - 1

      my_minimum_image = .FALSE.
      IF (PRESENT(minimum_image)) my_minimum_image = minimum_image
      my_ordered = .FALSE.
      IF (PRESENT(ordered)) my_ordered = ordered
      my_neighbor_image = my_ordered
      IF (PRESENT(neighbor_image)) my_neighbor_image = neighbor_image
      CPASSERT(.NOT. (PRESENT(deltaR) .AND. PRESENT(lambda)))
      IF (PRESENT(lambda) .OR. PRESENT(deltaR)) THEN
         CPASSERT(my_ordered)
      END IF
      accumulate_images = my_ordered .AND. my_neighbor_image
      IF (PRESENT(deltaR) .OR. PRESENT(lambda)) accumulate_images = .FALSE.
      derivative_sign = 1._dp
      ! diff_momop returns the right nuclear-center derivative. The former
      ! rRc_xyz_der_ao interface exposed the corresponding electronic derivative
      ! on the ordinary ordered path.
      IF (my_ordered .AND. .NOT. PRESENT(deltaR) .AND. .NOT. PRESENT(lambda)) THEN
         derivative_sign = -1._dp
      END IF

      NULLIFY (qs_kind_set, particle_set, sab_all, sab_orb, cell)
      CALL get_qs_env(qs_env=qs_env, &
                      qs_kind_set=qs_kind_set, &
                      particle_set=particle_set, &
                      cell=cell, &
                      sab_orb=sab_orb, &
                      sab_all=sab_all)

      IF (my_ordered) THEN
         CPASSERT(nmoments_der > 0)
         CPASSERT(dbcsr_get_matrix_type(moments_der(1, 1)%matrix) == dbcsr_type_no_symmetry)
         IF (nmoments > 0) THEN
            CPASSERT(PRESENT(moments))
            CPASSERT(dbcsr_get_matrix_type(moments(1)%matrix) == dbcsr_type_no_symmetry)
         END IF
      END IF

      IF (my_minimum_image) THEN
         half_cell = 0.5_dp*NORM2(cell%hmat, DIM=1)
      END IF

      nkind = SIZE(qs_kind_set)

      ! Work storage
      CALL get_qs_kind_set(qs_kind_set=qs_kind_set, &
                           maxco=maxco, maxsgf=maxsgf, &
                           basis_type=basis_type)

      IF (nmoments > 0) THEN
         nm = (6 + 11*nmoments + 6*nmoments**2 + nmoments**3)/6 - 1
         CPASSERT(SIZE(moments) == nm)
         ! storage for integrals
         ALLOCATE (mab(maxco, maxco, nm))
         ! blocks
         mab(:, :, :) = 0.0_dp
         ALLOCATE (mom_block(nm))
         DO i = 1, nm
            NULLIFY (mom_block(i)%block)
         END DO
      END IF

      IF (nmoments_der > 0) THEN
         M_dim = ncoset(nmoments_der) - 1
         CPASSERT(SIZE(moments_der, dim=1) == M_dim)
         CPASSERT(SIZE(moments_der, dim=2) == dimders)
         ! storage for integrals
         ALLOCATE (difmab(maxco, maxco, M_dim, dimders))
         difmab(:, :, :, :) = 0.0_dp
         ! blocks
         ALLOCATE (mom_block_der(M_dim, dimders))
         DO i = 1, M_dim
            DO ider = 1, dimders
               NULLIFY (mom_block_der(i, ider)%block)
            END DO
         END DO
      END IF

      ALLOCATE (work(maxco, maxsgf))
      work(:, :) = 0.0_dp

      NULLIFY (basis_set_a, basis_set_b, basis_set_list)
      NULLIFY (qs_kind)
      ALLOCATE (basis_set_list(nkind))
      DO ikind = 1, nkind
         qs_kind => qs_kind_set(ikind)
         CALL get_qs_kind(qs_kind=qs_kind, basis_set=basis_set_a, basis_type=basis_type)
         IF (ASSOCIATED(basis_set_a)) THEN
            basis_set_list(ikind)%gto_basis_set => basis_set_a
         ELSE
            NULLIFY (basis_set_list(ikind)%gto_basis_set)
         END IF
      END DO

      ! Calculate derivatives looping over neighbour list
      NULLIFY (nl_iterator)
      IF (my_ordered) THEN
         CALL neighbor_list_iterator_create(nl_iterator, sab_all)
      ELSE
         CALL neighbor_list_iterator_create(nl_iterator, sab_orb)
      END IF
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, ikind=ikind, jkind=jkind, inode=inode, &
                                iatom=iatom, jatom=jatom, r=rab)
         basis_set_a => basis_set_list(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_a)) CYCLE
         basis_set_b => basis_set_list(jkind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_b)) CYCLE
         ASSOCIATE ( &
            ! basis ikind
            first_sgfa => basis_set_a%first_sgf, &
            la_max => basis_set_a%lmax, &
            la_min => basis_set_a%lmin, &
            npgfa => basis_set_a%npgf, &
            nsgfa => basis_set_a%nsgf_set, &
            rpgfa => basis_set_a%pgf_radius, &
            set_radius_a => basis_set_a%set_radius, &
            sphi_a => basis_set_a%sphi, &
            zeta => basis_set_a%zet, &
            ! basis jkind, &
            first_sgfb => basis_set_b%first_sgf, &
            lb_max => basis_set_b%lmax, &
            lb_min => basis_set_b%lmin, &
            npgfb => basis_set_b%npgf, &
            nsgfb => basis_set_b%nsgf_set, &
            rpgfb => basis_set_b%pgf_radius, &
            set_radius_b => basis_set_b%set_radius, &
            sphi_b => basis_set_b%sphi, &
            zetb => basis_set_b%zet)

            IF (SIZE(sphi_a, 1) == 0) CYCLE
            IF (SIZE(sphi_b, 1) == 0) CYCLE

            nseta = basis_set_a%nset
            nsetb = basis_set_b%nset

            IF (inode == 1) last_jatom = 0

            IF (my_minimum_image) THEN
               IF (ANY(ABS(rab(:)) > half_cell(:))) CYCLE
            END IF

            new_atom_pair = jatom /= last_jatom
            ! The ordinary ordered neighbor-image path accumulates all images for one atom pair.
            ! Specialized derivative paths select one representative image, as in the former builders.
            IF (.NOT. accumulate_images .AND. .NOT. new_atom_pair) CYCLE

            IF (new_atom_pair) THEN
               last_jatom = jatom

               ! get blocks
               IF (my_ordered) THEN
                  irow = iatom
                  icol = jatom
               ELSE IF (iatom <= jatom) THEN
                  irow = iatom
                  icol = jatom
               ELSE
                  irow = jatom
                  icol = iatom
               END IF

               IF (nmoments > 0) THEN
                  DO i = 1, nm
                     NULLIFY (mom_block(i)%block)
                     ! get block from pre calculated overlap matrix
                     CALL dbcsr_get_block_p(matrix=moments(i)%matrix, &
                                            row=irow, col=icol, BLOCK=mom_block(i)%block, found=found)
                     CPASSERT(found .AND. ASSOCIATED(mom_block(i)%block))
                     mom_block(i)%block = 0._dp
                  END DO
               END IF
               IF (nmoments_der > 0) THEN
                  DO i = 1, M_dim
                     DO ider = 1, dimders
                        NULLIFY (mom_block_der(i, ider)%block)
                        CALL dbcsr_get_block_p(matrix=moments_der(i, ider)%matrix, &
                                               row=irow, col=icol, &
                                               block=mom_block_der(i, ider)%block, &
                                               found=found)
                        CPASSERT(found .AND. ASSOCIATED(mom_block_der(i, ider)%block))
                        mom_block_der(i, ider)%block = 0._dp
                     END DO
                  END DO
               END IF
            END IF

            ! reference point
            IF (PRESENT(ref_point)) THEN
               rc(:) = ref_point(:)
            ELSE
               rc(:) = 0._dp
            END IF
            ! using PBC here might screw a molecule that fits the box (but e.g. hasn't been shifted by center_molecule)
            ! by folding around the center, such screwing can be avoided for a proper choice of center.
            IF (my_neighbor_image) THEN
               ra(:) = pbc(particle_set(iatom)%r(:), cell)
               rb(:) = ra(:) + rab(:)
               rac(:) = pbc(rc, ra, cell)
               rbc(:) = rac(:) + rab(:)
            ELSE IF (my_ordered) THEN
               ra(:) = particle_set(iatom)%r(:)
               rb(:) = particle_set(jatom)%r(:)
               rab(:) = pbc(rb, ra, cell)
               rac(:) = pbc(ra - rc, cell)
               rbc(:) = pbc(rb - rc, cell)
            ELSE
               ra(:) = pbc(particle_set(iatom)%r(:) - rc, cell) + rc
               rb(:) = pbc(particle_set(jatom)%r(:) - rc, cell) + rc
               ! we dont use PBC at this point
               rab(:) = ra(:) - rb(:)
               rac(:) = ra(:) - rc(:)
               rbc(:) = rb(:) - rc(:)
            END IF
            dab = NORM2(rab)

            DO iset = 1, nseta

               ncoa = npgfa(iset)*ncoset(la_max(iset))
               sgfa = first_sgfa(1, iset)

               DO jset = 1, nsetb

                  IF (set_radius_a(iset) + set_radius_b(jset) < dab) CYCLE

                  ncob = npgfb(jset)*ncoset(lb_max(jset))
                  sgfb = first_sgfb(1, jset)

                  NULLIFY (mab_tmp)
                  ALLOCATE (mab_tmp(npgfa(iset)*ncoset(la_max(iset) + 1), &
                                    npgfb(jset)*ncoset(lb_max(jset) + 1), ncoset(nmom_build) - 1))

                  ! Calculate the primitive integrals (need l+1 for derivatives)
                  lda_min = MAX(0, la_min(iset) - 1)
                  CALL moment(la_max(iset) + 1, npgfa(iset), zeta(:, iset), &
                              rpgfa(:, iset), lda_min, &
                              lb_max(jset) + 1, npgfb(jset), zetb(:, jset), &
                              rpgfb(:, jset), nmom_build, rac, rbc, mab_tmp)

                  IF (nmoments_der > 0) THEN
                     CALL diff_momop(la_max(iset), npgfa(iset), zeta(:, iset), &
                                     rpgfa(:, iset), la_min(iset), &
                                     lb_max(jset), npgfb(jset), zetb(:, jset), &
                                     rpgfb(:, jset), lb_min(jset), &
                                     nmoments_der, rac, rbc, difmab, mab_ext=mab_tmp, &
                                     lambda=lambda, deltaR=deltaR, iatom=iatom, jatom=jatom)
                  END IF

                  IF (nmoments > 0) THEN
                     ! copy subset of mab_tmp (l+1) to mab (l)
                     mab = 0.0_dp
                     DO ii = 1, nm
                        na = 0
                        nda = 0
                        DO ipgf = 1, npgfa(iset)
                           nb = 0
                           ndb = 0
                           DO jpgf = 1, npgfb(jset)
                              DO j = 1, ncoset(lb_max(jset))
                                 DO i = 1, ncoset(la_max(iset))
                                    mab(i + na, j + nb, ii) = mab_tmp(i + nda, j + ndb, ii)
                                 END DO ! i
                              END DO ! j
                              nb = nb + ncoset(lb_max(jset))
                              ndb = ndb + ncoset(lb_max(jset) + 1)
                           END DO ! jpgf
                           na = na + ncoset(la_max(iset))
                           nda = nda + ncoset(la_max(iset) + 1)
                        END DO ! ipgf
                     END DO
                     ! Contraction step
                     DO i = 1, nm

                        CALL dgemm("N", "N", ncoa, nsgfb(jset), ncob, &
                                   1.0_dp, mab(1, 1, i), SIZE(mab, 1), &
                                   sphi_b(1, sgfb), SIZE(sphi_b, 1), &
                                   0.0_dp, work(1, 1), SIZE(work, 1))

                        IF (my_ordered .OR. iatom <= jatom) THEN
                           CALL dgemm("T", "N", nsgfa(iset), nsgfb(jset), ncoa, &
                                      1.0_dp, sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                      work(1, 1), SIZE(work, 1), &
                                      1.0_dp, mom_block(i)%block(sgfa, sgfb), &
                                      SIZE(mom_block(i)%block, 1))
                        ELSE
                           CALL dgemm("T", "N", nsgfb(jset), nsgfa(iset), ncoa, &
                                      1.0_dp, work(1, 1), SIZE(work, 1), &
                                      sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                      1.0_dp, mom_block(i)%block(sgfb, sgfa), &
                                      SIZE(mom_block(i)%block, 1))
                        END IF
                     END DO
                  END IF

                  IF (nmoments_der > 0) THEN
                     DO i = 1, M_dim
                        DO ider = 1, dimders
                           CALL dgemm("N", "N", ncoa, nsgfb(jset), ncob, &
                                      derivative_sign, difmab(1, 1, i, ider), SIZE(difmab, 1), &
                                      sphi_b(1, sgfb), SIZE(sphi_b, 1), &
                                      0._dp, work(1, 1), SIZE(work, 1))

                           IF (my_ordered .OR. iatom <= jatom) THEN
                              CALL dgemm("T", "N", nsgfa(iset), nsgfb(jset), ncoa, &
                                         1.0_dp, sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                         work(1, 1), SIZE(work, 1), &
                                         1.0_dp, mom_block_der(i, ider)%block(sgfa, sgfb), &
                                         SIZE(mom_block_der(i, ider)%block, 1))
                           ELSE
                              CALL dgemm("T", "N", nsgfb(jset), nsgfa(iset), ncoa, &
                                         -1.0_dp, work(1, 1), SIZE(work, 1), &
                                         sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                         1.0_dp, mom_block_der(i, ider)%block(sgfb, sgfa), &
                                         SIZE(mom_block_der(i, ider)%block, 1))
                           END IF
                        END DO
                     END DO
                  END IF
                  DEALLOCATE (mab_tmp)
               END DO
            END DO
         END ASSOCIATE
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ! deallocations
      DEALLOCATE (basis_set_list)
      DEALLOCATE (work)
      IF (nmoments > 0) THEN
         DEALLOCATE (mab)
         DO i = 1, nm
            NULLIFY (mom_block(i)%block)
         END DO
         DEALLOCATE (mom_block)
      END IF
      IF (nmoments_der > 0) THEN
         DEALLOCATE (difmab)
         DO i = 1, M_dim
            DO ider = 1, dimders
               NULLIFY (mom_block_der(i, ider)%block)
            END DO
         END DO
         DEALLOCATE (mom_block_der)
      END IF

      CALL timestop(handle)

   END SUBROUTINE build_local_moments_der_matrix

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param magmom ...
!> \param nmoments ...
!> \param ref_point ...
!> \param ref_points ...
!> \param basis_type ...
! **************************************************************************************************
   SUBROUTINE build_local_magmom_matrix(qs_env, magmom, nmoments, ref_point, ref_points, basis_type)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: magmom
      INTEGER, INTENT(IN)                                :: nmoments
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: ref_point
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: ref_points
      CHARACTER(LEN=*), OPTIONAL                         :: basis_type

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_local_magmom_matrix'

      INTEGER                                            :: handle, i, iatom, icol, ikind, inode, &
                                                            irow, iset, jatom, jkind, jset, maxco, &
                                                            maxsgf, ncoa, ncob, nkind, nm, nseta, &
                                                            nsetb, sgfa, sgfb
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: dab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: mab
      REAL(KIND=dp), DIMENSION(3)                        :: ra, rab, rac, rb, rbc, rc
      TYPE(block_p_type), ALLOCATABLE, DIMENSION(:)      :: mint
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_list
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_a, basis_set_b
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      IF (nmoments < 1) RETURN

      CALL timeset(routineN, handle)

      ! magnetic dipoles/angular moments only
      nm = 3

      NULLIFY (qs_kind_set, particle_set, sab_orb, cell)
      CALL get_qs_env(qs_env=qs_env, &
                      qs_kind_set=qs_kind_set, &
                      particle_set=particle_set, cell=cell, &
                      sab_orb=sab_orb)

      nkind = SIZE(qs_kind_set)

      ! Allocate work storage
      CALL get_qs_kind_set(qs_kind_set=qs_kind_set, &
                           maxco=maxco, maxsgf=maxsgf)

      ALLOCATE (mab(maxco, maxco, nm))
      mab(:, :, :) = 0.0_dp

      ALLOCATE (work(maxco, maxsgf))
      work(:, :) = 0.0_dp

      ALLOCATE (mint(nm))
      DO i = 1, nm
         NULLIFY (mint(i)%block)
      END DO

      ALLOCATE (basis_set_list(nkind))
      DO ikind = 1, nkind
         qs_kind => qs_kind_set(ikind)
         CALL get_qs_kind(qs_kind=qs_kind, basis_set=basis_set_a, basis_type=basis_type)
         IF (ASSOCIATED(basis_set_a)) THEN
            basis_set_list(ikind)%gto_basis_set => basis_set_a
         ELSE
            NULLIFY (basis_set_list(ikind)%gto_basis_set)
         END IF
      END DO
      CALL neighbor_list_iterator_create(nl_iterator, sab_orb)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, ikind=ikind, jkind=jkind, inode=inode, &
                                iatom=iatom, jatom=jatom, r=rab)
         basis_set_a => basis_set_list(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_a)) CYCLE
         basis_set_b => basis_set_list(jkind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_b)) CYCLE
         ASSOCIATE ( &
            ! basis ikind
            first_sgfa => basis_set_a%first_sgf, &
            la_max => basis_set_a%lmax, &
            la_min => basis_set_a%lmin, &
            npgfa => basis_set_a%npgf, &
            nsgfa => basis_set_a%nsgf_set, &
            rpgfa => basis_set_a%pgf_radius, &
            set_radius_a => basis_set_a%set_radius, &
            sphi_a => basis_set_a%sphi, &
            zeta => basis_set_a%zet, &
            ! basis jkind, &
            first_sgfb => basis_set_b%first_sgf, &
            lb_max => basis_set_b%lmax, &
            lb_min => basis_set_b%lmin, &
            npgfb => basis_set_b%npgf, &
            nsgfb => basis_set_b%nsgf_set, &
            rpgfb => basis_set_b%pgf_radius, &
            set_radius_b => basis_set_b%set_radius, &
            sphi_b => basis_set_b%sphi, &
            zetb => basis_set_b%zet)

            nseta = basis_set_a%nset
            nsetb = basis_set_b%nset

            IF (iatom <= jatom) THEN
               irow = iatom
               icol = jatom
            ELSE
               irow = jatom
               icol = iatom
            END IF

            DO i = 1, nm
               NULLIFY (mint(i)%block)
               CALL dbcsr_get_block_p(matrix=magmom(i)%matrix, &
                                      row=irow, col=icol, BLOCK=mint(i)%block, found=found)
               CPASSERT(found .AND. ASSOCIATED(mint(i)%block))
               mint(i)%block = 0._dp
            END DO

            ! fold atomic position back into unit cell
            IF (PRESENT(ref_points)) THEN
               rc(:) = 0.5_dp*(ref_points(:, iatom) + ref_points(:, jatom))
            ELSE IF (PRESENT(ref_point)) THEN
               rc(:) = ref_point(:)
            ELSE
               rc(:) = 0._dp
            END IF
            ! using PBC here might screw a molecule that fits the box (but e.g. hasn't been shifted by center_molecule)
            ! by folding around the center, such screwing can be avoided for a proper choice of center.
            ra(:) = pbc(particle_set(iatom)%r(:) - rc, cell) + rc
            rb(:) = pbc(particle_set(jatom)%r(:) - rc, cell) + rc
            ! we dont use PBC at this point
            rab(:) = ra(:) - rb(:)
            rac(:) = ra(:) - rc(:)
            rbc(:) = rb(:) - rc(:)
            dab = NORM2(rab)

            DO iset = 1, nseta

               ncoa = npgfa(iset)*ncoset(la_max(iset))
               sgfa = first_sgfa(1, iset)

               DO jset = 1, nsetb

                  IF (set_radius_a(iset) + set_radius_b(jset) < dab) CYCLE

                  ncob = npgfb(jset)*ncoset(lb_max(jset))
                  sgfb = first_sgfb(1, jset)

                  ! Calculate the primitive integrals
                  CALL angmom(la_max(iset), npgfa(iset), zeta(:, iset), &
                              rpgfa(:, iset), la_min(iset), &
                              lb_max(jset), npgfb(jset), zetb(:, jset), &
                              rpgfb(:, jset), rac, rbc, mab)

                  ! Contraction step
                  DO i = 1, nm
                     CALL dgemm("N", "N", ncoa, nsgfb(jset), ncob, &
                                1.0_dp, mab(1, 1, i), SIZE(mab, 1), &
                                sphi_b(1, sgfb), SIZE(sphi_b, 1), &
                                0.0_dp, work(1, 1), SIZE(work, 1))

                     IF (iatom <= jatom) THEN
                        CALL dgemm("T", "N", nsgfa(iset), nsgfb(jset), ncoa, &
                                   1.0_dp, sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                   work(1, 1), SIZE(work, 1), &
                                   1.0_dp, mint(i)%block(sgfa, sgfb), &
                                   SIZE(mint(i)%block, 1))
                     ELSE
                        CALL dgemm("T", "N", nsgfb(jset), nsgfa(iset), ncoa, &
                                   -1.0_dp, work(1, 1), SIZE(work, 1), &
                                   sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                   1.0_dp, mint(i)%block(sgfb, sgfa), &
                                   SIZE(mint(i)%block, 1))
                     END IF

                  END DO

               END DO
            END DO
         END ASSOCIATE
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ! Release work storage
      DEALLOCATE (mab, basis_set_list)
      DEALLOCATE (work)
      DO i = 1, nm
         NULLIFY (mint(i)%block)
      END DO
      DEALLOCATE (mint)

      CALL timestop(handle)

   END SUBROUTINE build_local_magmom_matrix

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param cosmat ...
!> \param sinmat ...
!> \param kvec ...
!> \param sab_orb_external ...
!> \param basis_type ...
! **************************************************************************************************
   SUBROUTINE build_berry_moment_matrix(qs_env, cosmat, sinmat, kvec, sab_orb_external, basis_type)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_type), POINTER                          :: cosmat, sinmat
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: kvec
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: sab_orb_external
      CHARACTER(LEN=*), OPTIONAL                         :: basis_type

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_berry_moment_matrix'

      INTEGER                                            :: handle
      REAL(KIND=dp), DIMENSION(3, 1)                     :: kvec_batch
      TYPE(dbcsr_p_type), DIMENSION(2, 1)                :: op_sm_set

      CALL timeset(routineN, handle)

      op_sm_set(1, 1)%matrix => cosmat
      op_sm_set(2, 1)%matrix => sinmat
      kvec_batch(:, 1) = kvec(:)

      CALL build_exp_ikr_matrix(qs_env, op_sm_set, kvec_batch, &
                                sab_orb_external=sab_orb_external, basis_type=basis_type)

      CALL timestop(handle)

   END SUBROUTINE build_berry_moment_matrix

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param cosmat ...
!> \param sinmat ...
!> \param kvec ...
!> \param basis_type ...
!> \param ordered use all ordered atom pairs for a non-Hermitian cross-k overlap
!> \param ordered_kpoints image-cell mapping for the ordered neighbour list
! **************************************************************************************************
   SUBROUTINE build_berry_kpoint_matrix(qs_env, cosmat, sinmat, kvec, basis_type, ordered, ordered_kpoints)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: cosmat, sinmat
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: kvec
      CHARACTER(LEN=*), OPTIONAL                         :: basis_type
      LOGICAL, INTENT(IN), OPTIONAL                      :: ordered
      TYPE(kpoint_type), OPTIONAL, POINTER               :: ordered_kpoints

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_berry_kpoint_matrix'

      CHARACTER                                          :: matrix_symmetry
      COMPLEX(dp), ALLOCATABLE                           :: expab(:, :)
      INTEGER :: handle, i, iatom, ic, icol, ikind, inode, irow, iset, jatom, jkind, jset, ldsa, &
         ldsb, ldwork, natom, ncoa, ncob, nimg, nkind, nseta, nsetb, sgfa, sgfb
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: row_blk_sizes
      INTEGER, DIMENSION(3)                              :: icell
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: found, full_pairs, stable_images, &
                                                            use_cell_mapping
      REAL(dp), DIMENSION(:, :), POINTER                 :: cblock, sblock, work
      REAL(KIND=dp)                                      :: dab
      REAL(KIND=dp), DIMENSION(3)                        :: ra, rab, rb
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_distribution_type), POINTER             :: dbcsr_dist
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_list
      TYPE(gto_basis_set_type), POINTER                  :: basis_set, basis_set_a, basis_set_b
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_kind_type), POINTER                        :: qs_kind
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      CALL timeset(routineN, handle)

      full_pairs = .FALSE.
      IF (PRESENT(ordered)) full_pairs = ordered
      matrix_symmetry = dbcsr_type_symmetric
      IF (full_pairs) matrix_symmetry = dbcsr_type_no_symmetry

      CALL get_qs_env(qs_env, &
                      ks_env=ks_env, &
                      dft_control=dft_control)
      CALL get_ks_env(ks_env=ks_env, kpoints=kpoints)
      stable_images = kpoints%nkp > 0 .AND. kpoints%symmetry
      nimg = dft_control%nimages
      IF (nimg > 1) THEN
         CALL get_kpoint_info(kpoint=kpoints, cell_to_index=cell_to_index)
         use_cell_mapping = .TRUE.
      ELSE
         use_cell_mapping = .FALSE.
      END IF

      CALL get_qs_env(qs_env=qs_env, &
                      qs_kind_set=qs_kind_set, &
                      particle_set=particle_set, cell=cell, &
                      sab_orb=sab_orb)

      IF (full_pairs) THEN
         CALL get_qs_env(qs_env, sab_all=sab_orb)
         IF (.NOT. ASSOCIATED(sab_orb)) CPABORT("Ordered Berry integrals require k-point neighbour lists.")
         CPASSERT(PRESENT(ordered_kpoints))
         CALL get_kpoint_info(ordered_kpoints, cell_to_index=cell_to_index)
         nimg = SIZE(ordered_kpoints%index_to_cell, 2)
         use_cell_mapping = .TRUE.
      END IF

      nkind = SIZE(qs_kind_set)
      natom = SIZE(particle_set)
      ALLOCATE (basis_set_list(nkind))
      DO ikind = 1, nkind
         qs_kind => qs_kind_set(ikind)
         CALL get_qs_kind(qs_kind=qs_kind, basis_set=basis_set, basis_type=basis_type)
         IF (ASSOCIATED(basis_set)) THEN
            basis_set_list(ikind)%gto_basis_set => basis_set
         ELSE
            NULLIFY (basis_set_list(ikind)%gto_basis_set)
         END IF
      END DO

      ALLOCATE (row_blk_sizes(natom))
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=row_blk_sizes, &
                            basis=basis_set_list)
      CALL get_ks_env(ks_env, dbcsr_dist=dbcsr_dist)
      ! (re)allocate matrix sets
      CALL dbcsr_allocate_matrix_set(sinmat, 1, nimg)
      CALL dbcsr_allocate_matrix_set(cosmat, 1, nimg)
      DO i = 1, nimg
         ! sin
         ALLOCATE (sinmat(1, i)%matrix)
         CALL dbcsr_create(matrix=sinmat(1, i)%matrix, &
                           name="SINMAT", &
                           dist=dbcsr_dist, matrix_type=matrix_symmetry, &
                           row_blk_size=row_blk_sizes, col_blk_size=row_blk_sizes)
         CALL cp_dbcsr_alloc_block_from_nbl(sinmat(1, i)%matrix, sab_orb)
         CALL dbcsr_set(sinmat(1, i)%matrix, 0.0_dp)
         ! cos
         ALLOCATE (cosmat(1, i)%matrix)
         CALL dbcsr_create(matrix=cosmat(1, i)%matrix, &
                           name="COSMAT", &
                           dist=dbcsr_dist, matrix_type=matrix_symmetry, &
                           row_blk_size=row_blk_sizes, col_blk_size=row_blk_sizes)
         CALL cp_dbcsr_alloc_block_from_nbl(cosmat(1, i)%matrix, sab_orb)
         CALL dbcsr_set(cosmat(1, i)%matrix, 0.0_dp)
      END DO

      CALL get_qs_kind_set(qs_kind_set=qs_kind_set, maxco=ldwork)
      ALLOCATE (expab(ldwork, ldwork))
      ALLOCATE (work(ldwork, ldwork))

      CALL neighbor_list_iterator_create(nl_iterator, sab_orb)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, ikind=ikind, jkind=jkind, inode=inode, &
                                iatom=iatom, jatom=jatom, r=rab, cell=icell)
         basis_set_a => basis_set_list(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_a)) CYCLE
         basis_set_b => basis_set_list(jkind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_b)) CYCLE
         ASSOCIATE ( &
            ! basis ikind
            first_sgfa => basis_set_a%first_sgf, &
            la_max => basis_set_a%lmax, &
            la_min => basis_set_a%lmin, &
            npgfa => basis_set_a%npgf, &
            nsgfa => basis_set_a%nsgf_set, &
            rpgfa => basis_set_a%pgf_radius, &
            set_radius_a => basis_set_a%set_radius, &
            sphi_a => basis_set_a%sphi, &
            zeta => basis_set_a%zet, &
            ! basis jkind, &
            first_sgfb => basis_set_b%first_sgf, &
            lb_max => basis_set_b%lmax, &
            lb_min => basis_set_b%lmin, &
            npgfb => basis_set_b%npgf, &
            nsgfb => basis_set_b%nsgf_set, &
            rpgfb => basis_set_b%pgf_radius, &
            set_radius_b => basis_set_b%set_radius, &
            sphi_b => basis_set_b%sphi, &
            zetb => basis_set_b%zet)

            nseta = basis_set_a%nset
            nsetb = basis_set_b%nset

            ldsa = SIZE(sphi_a, 1)
            ldsb = SIZE(sphi_b, 1)

            IF (iatom <= jatom .OR. full_pairs) THEN
               irow = iatom
               icol = jatom
            ELSE
               irow = jatom
               icol = iatom
            END IF

            IF (use_cell_mapping) THEN
               ic = cell_to_index(icell(1), icell(2), icell(3))
               CPASSERT(ic > 0)
            ELSE
               ic = 1
            END IF

            NULLIFY (sblock)
            CALL dbcsr_get_block_p(matrix=sinmat(1, ic)%matrix, &
                                   row=irow, col=icol, BLOCK=sblock, found=found)
            CPASSERT(found)
            NULLIFY (cblock)
            CALL dbcsr_get_block_p(matrix=cosmat(1, ic)%matrix, &
                                   row=irow, col=icol, BLOCK=cblock, found=found)
            CPASSERT(found)

            ! Absolute phases must use the same atom images as the orbital neighbour list.
            IF (stable_images) THEN
               ra(:) = pbc_stable(particle_set(iatom)%r(:), cell)
            ELSE
               ra(:) = pbc(particle_set(iatom)%r(:), cell)
            END IF
            rb(:) = ra + rab
            dab = SQRT(rab(1)*rab(1) + rab(2)*rab(2) + rab(3)*rab(3))

            DO iset = 1, nseta

               ncoa = npgfa(iset)*ncoset(la_max(iset))
               sgfa = first_sgfa(1, iset)

               DO jset = 1, nsetb

                  IF (set_radius_a(iset) + set_radius_b(jset) < dab) CYCLE

                  ncob = npgfb(jset)*ncoset(lb_max(jset))
                  sgfb = first_sgfb(1, jset)

                  ! Calculate the primitive integrals
                  CALL expikr(la_max(iset), npgfa(iset), zeta(:, iset), rpgfa(:, iset), la_min(iset), &
                              lb_max(jset), npgfb(jset), zetb(:, jset), rpgfb(:, jset), lb_min(jset), &
                              ra, rb, kvec, expab)
                  CALL contract_expikr(cblock, sblock, &
                                       iatom, ncoa, nsgfa(iset), sgfa, sphi_a, ldsa, &
                                       jatom, ncob, nsgfb(jset), sgfb, sphi_b, ldsb, &
                                       expab, work, ldwork, ordered=full_pairs)

               END DO
            END DO
         END ASSOCIATE
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      DEALLOCATE (expab)
      DEALLOCATE (work)
      DEALLOCATE (basis_set_list)
      DEALLOCATE (row_blk_sizes)

      CALL timestop(handle)

   END SUBROUTINE build_berry_kpoint_matrix

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param magnetic ...
!> \param nmoments ...
!> \param reference ...
!> \param ref_point ...
!> \param unit_number ...
!> \param unit_str unit of the printed moments (dipole unit of cp_units), default debye
! **************************************************************************************************
   SUBROUTINE qs_moment_berry_phase(qs_env, magnetic, nmoments, reference, ref_point, unit_number, unit_str)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: magnetic
      INTEGER, INTENT(IN)                                :: nmoments, reference
      REAL(dp), DIMENSION(:), POINTER                    :: ref_point
      INTEGER, INTENT(IN)                                :: unit_number
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: unit_str

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_moment_berry_phase'
      REAL(dp), PARAMETER                                :: eps_occ = 1.0E-6_dp

      CHARACTER(LEN=8), ALLOCATABLE, DIMENSION(:)        :: rlab
      CHARACTER(LEN=default_string_length)               :: description
      COMPLEX(dp)                                        :: xphase(3), zdet, zdeta, zi(3), &
                                                            zij(3, 3), zijk(3, 3, 3), &
                                                            zijkl(3, 3, 3, 3), zphase(3), zz
      INTEGER                                            :: handle, i, ia, idim, ikind, ispin, ix, &
                                                            iy, iz, j, k, l, nao, nm, nmo, &
                                                            nmo_max, nmom, tmp_dim
      LOGICAL                                            :: floating, fractional, ghost
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: all_occupied
      LOGICAL, ALLOCATABLE, DIMENSION(:, :)              :: mo_occupied
      REAL(dp)                                           :: charge, ci(3), cij(3, 3), dd, nel_det, &
                                                            occ, trace
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: mmom
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: rmom
      REAL(dp), DIMENSION(3)                             :: kvec, qq, rcc, ria
      REAL(dp), DIMENSION(:), POINTER                    :: occupation_numbers
      TYPE(atomic_kind_type), POINTER                    :: atomic_kind
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: eigrmat
      TYPE(cp_fm_struct_type), POINTER                   :: tmp_fm_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: opvec
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: op_fm_set
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: mos_new
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(cp_result_type), POINTER                      :: results
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s, rho_ao
      TYPE(dbcsr_type), POINTER                          :: cosmat, sinmat
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(distribution_1d_type), POINTER                :: local_particles
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(rt_prop_type), POINTER                        :: rtp

      CPASSERT(ASSOCIATED(qs_env))

      IF (ASSOCIATED(qs_env%ls_scf_env)) THEN
         IF (unit_number > 0) WRITE (unit_number, *) "Periodic moment calculation not implemented in linear scaling code"
         RETURN
      END IF

      CALL timeset(routineN, handle)

      ! restrict maximum moment available
      nmom = MIN(nmoments, 2)

      nm = (6 + 11*nmom + 6*nmom**2 + nmom**3)/6 - 1
      ! rmom(:,1)=electronic
      ! rmom(:,2)=nuclear
      ! rmom(:,1)=total
      ALLOCATE (rmom(nm + 1, 3))
      ALLOCATE (rlab(nm + 1))
      rmom = 0.0_dp
      rlab = ""
      IF (magnetic) THEN
         nm = 3
         ALLOCATE (mmom(nm))
         mmom = 0._dp
      END IF

      NULLIFY (dft_control, rho, cell, particle_set, results, para_env, &
               local_particles, matrix_s, mos, rho_ao)

      CALL get_qs_env(qs_env, &
                      dft_control=dft_control, &
                      rho=rho, &
                      cell=cell, &
                      results=results, &
                      particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, &
                      para_env=para_env, &
                      local_particles=local_particles, &
                      matrix_s=matrix_s, &
                      mos=mos)

      CALL qs_rho_get(rho, rho_ao=rho_ao)

      NULLIFY (cosmat, sinmat)
      ALLOCATE (cosmat, sinmat)
      CALL dbcsr_copy(cosmat, matrix_s(1)%matrix, 'COS MOM')
      CALL dbcsr_copy(sinmat, matrix_s(1)%matrix, 'SIN MOM')

      ALLOCATE (op_fm_set(2, dft_control%nspins))
      ALLOCATE (opvec(dft_control%nspins))
      ALLOCATE (eigrmat(dft_control%nspins))
      nmo_max = 0
      DO ispin = 1, dft_control%nspins
         NULLIFY (tmp_fm_struct, mo_coeff)
         CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff, nao=nao, nmo=nmo)
         nmo_max = MAX(nmo_max, nmo)
         CALL cp_fm_create(opvec(ispin), mo_coeff%matrix_struct)
         CALL cp_fm_struct_create(tmp_fm_struct, nrow_global=nmo, &
                                  ncol_global=nmo, para_env=para_env, context=mo_coeff%matrix_struct%context)
         DO i = 1, SIZE(op_fm_set, 1)
            CALL cp_fm_create(op_fm_set(i, ispin), tmp_fm_struct)
         END DO
         CALL cp_cfm_create(eigrmat(ispin), op_fm_set(1, ispin)%matrix_struct)
         CALL cp_fm_struct_release(tmp_fm_struct)
      END DO

      ! occupation
      ALLOCATE (mo_occupied(nmo_max, dft_control%nspins), all_occupied(dft_control%nspins))
      mo_occupied = .FALSE.
      fractional = .FALSE.
      nel_det = 0.0_dp
      DO ispin = 1, dft_control%nspins
         NULLIFY (occupation_numbers)
         CALL get_mo_set(mo_set=mos(ispin), maxocc=occ, nmo=nmo, occupation_numbers=occupation_numbers)
         DO i = 1, nmo
            IF (occupation_numbers(i) > eps_occ) THEN
               mo_occupied(i, ispin) = .TRUE.
               nel_det = nel_det + occ
               IF (ABS(occupation_numbers(i) - occ) > eps_occ) fractional = .TRUE.
            END IF
         END DO
         all_occupied(ispin) = ALL(mo_occupied(1:nmo, ispin))
      END DO
      IF (fractional) THEN
         CPWARN("Berry phase moments for fractional MOs' occupation numbers not implemented")
      END IF

      ! reference point
      CALL get_reference_point(rcc, qs_env=qs_env, reference=reference, ref_point=ref_point)
      rcc = pbc(rcc, cell)

      ! label
      DO l = 1, nm
         ix = indco(1, l + 1)
         iy = indco(2, l + 1)
         iz = indco(3, l + 1)
         CALL set_label(rlab(l + 1), ix, iy, iz)
      END DO

      ! nuclear contribution
      DO ia = 1, SIZE(particle_set)
         atomic_kind => particle_set(ia)%atomic_kind
         CALL get_atomic_kind(atomic_kind, kind_number=ikind)
         CALL get_qs_kind(qs_kind_set(ikind), core_charge=charge, ghost=ghost, floating=floating)
         IF (.NOT. ghost .AND. .NOT. floating) THEN
            rmom(1, 2) = rmom(1, 2) - charge
         END IF
      END DO
      ria = twopi*MATMUL(cell%h_inv, rcc)
      zphase = CMPLX(COS(ria), SIN(ria), dp)**rmom(1, 2)

      zi = 0._dp
      zij = 0._dp
      zijk = 0._dp
      zijkl = 0._dp

      DO l = 1, nmom
         SELECT CASE (l)
         CASE (1)
            ! Dipole
            zi(:) = CMPLX(1._dp, 0._dp, dp)
            DO ia = 1, SIZE(particle_set)
               atomic_kind => particle_set(ia)%atomic_kind
               CALL get_atomic_kind(atomic_kind, kind_number=ikind)
               CALL get_qs_kind(qs_kind_set(ikind), core_charge=charge, ghost=ghost, floating=floating)
               IF (.NOT. ghost .AND. .NOT. floating) THEN
                  ria = particle_set(ia)%r
                  ria = pbc(ria, cell)
                  DO i = 1, 3
                     kvec(:) = twopi*cell%h_inv(i, :)
                     dd = SUM(kvec(:)*ria(:))
                     zdeta = CMPLX(COS(dd), SIN(dd), KIND=dp)**charge
                     zi(i) = zi(i)*zdeta
                  END DO
               END IF
            END DO
            zi = zi*zphase
            ci = AIMAG(LOG(zi))/twopi
            qq = AIMAG(LOG(zi))
            rmom(2:4, 2) = MATMUL(cell%hmat, ci)
         CASE (2)
            ! Quadrupole
            CPABORT("Berry phase moments bigger than 1 not implemented")
            zij(:, :) = CMPLX(1._dp, 0._dp, dp)
            DO ia = 1, SIZE(particle_set)
               atomic_kind => particle_set(ia)%atomic_kind
               CALL get_atomic_kind(atomic_kind, kind_number=ikind)
               CALL get_qs_kind(qs_kind_set(ikind), core_charge=charge)
               ria = particle_set(ia)%r
               ria = pbc(ria, cell)
               DO i = 1, 3
                  DO j = i, 3
                     kvec(:) = twopi*(cell%h_inv(i, :) + cell%h_inv(j, :))
                     dd = SUM(kvec(:)*ria(:))
                     zdeta = CMPLX(COS(dd), SIN(dd), KIND=dp)**charge
                     zij(i, j) = zij(i, j)*zdeta
                     zij(j, i) = zij(i, j)
                  END DO
               END DO
            END DO
            DO i = 1, 3
               DO j = 1, 3
                  zij(i, j) = zij(i, j)*zphase(i)*zphase(j)
                  zz = zij(i, j)/zi(i)/zi(j)
                  cij(i, j) = AIMAG(LOG(zz))/twopi
               END DO
            END DO
            cij = 0.5_dp*cij/twopi/twopi
            cij = MATMUL(MATMUL(cell%hmat, cij), TRANSPOSE(cell%hmat))
            DO k = 4, 9
               ix = indco(1, k + 1)
               iy = indco(2, k + 1)
               iz = indco(3, k + 1)
               IF (ix == 0) THEN
                  rmom(k + 1, 2) = cij(iy, iz)
               ELSE IF (iy == 0) THEN
                  rmom(k + 1, 2) = cij(ix, iz)
               ELSE IF (iz == 0) THEN
                  rmom(k + 1, 2) = cij(ix, iy)
               END IF
            END DO
         CASE (3)
            ! Octapole
            CPABORT("Berry phase moments bigger than 2 not implemented")
         CASE (4)
            ! Hexadecapole
            CPABORT("Berry phase moments bigger than 3 not implemented")
         CASE DEFAULT
            CPABORT("Berry phase moments bigger than 4 not implemented")
         END SELECT
      END DO

      ! electronic contribution

      ria = twopi*nel_det*MATMUL(cell%h_inv, rcc)
      xphase = CMPLX(COS(ria), SIN(ria), dp)

      ! charge
      trace = 0.0_dp
      DO ispin = 1, dft_control%nspins
         CALL dbcsr_dot(rho_ao(ispin)%matrix, matrix_s(1)%matrix, trace)
         rmom(1, 1) = rmom(1, 1) + trace
      END DO

      zi = 0._dp
      zij = 0._dp
      zijk = 0._dp
      zijkl = 0._dp

      DO l = 1, nmom
         SELECT CASE (l)
         CASE (1)
            ! Dipole
            DO i = 1, 3
               kvec(:) = twopi*cell%h_inv(i, :)
               CALL build_berry_moment_matrix(qs_env, cosmat, sinmat, kvec)
               IF (qs_env%run_rtp) THEN
                  CALL get_qs_env(qs_env, rtp=rtp)
                  CALL get_rtp(rtp, mos_new=mos_new)
                  CALL op_orbbas_rtp(cosmat, sinmat, mos, op_fm_set, mos_new)
               ELSE
                  CALL op_orbbas(cosmat, sinmat, mos, op_fm_set, opvec)
               END IF
               zdet = CMPLX(1._dp, 0._dp, dp)
               DO ispin = 1, dft_control%nspins
                  CALL cp_cfm_get_info(eigrmat(ispin), ncol_local=tmp_dim)
                  DO idim = 1, tmp_dim
                     eigrmat(ispin)%local_data(:, idim) = &
                        CMPLX(op_fm_set(1, ispin)%local_data(:, idim), &
                              -op_fm_set(2, ispin)%local_data(:, idim), dp)
                  END DO
                  IF (.NOT. all_occupied(ispin)) THEN
                     CALL berry_phase_remove_unocc(eigrmat(ispin), mo_occupied(:, ispin))
                  END IF
                  ! CALL cp_cfm_lu_decompose(eigrmat(ispin), zdeta)
                  CALL cp_cfm_det(eigrmat(ispin), zdeta)
                  zdet = zdet*zdeta
                  IF (dft_control%nspins == 1) THEN
                     zdet = zdet*zdeta
                  END IF
               END DO
               zi(i) = zdet
            END DO
            zi = zi*xphase
         CASE (2)
            ! Quadrupole
            CPABORT("Berry phase moments bigger than 1 not implemented")
            DO i = 1, 3
               DO j = i, 3
                  kvec(:) = twopi*(cell%h_inv(i, :) + cell%h_inv(j, :))
                  CALL build_berry_moment_matrix(qs_env, cosmat, sinmat, kvec)
                  IF (qs_env%run_rtp) THEN
                     CALL get_qs_env(qs_env, rtp=rtp)
                     CALL get_rtp(rtp, mos_new=mos_new)
                     CALL op_orbbas_rtp(cosmat, sinmat, mos, op_fm_set, mos_new)
                  ELSE
                     CALL op_orbbas(cosmat, sinmat, mos, op_fm_set, opvec)
                  END IF
                  zdet = CMPLX(1._dp, 0._dp, dp)
                  DO ispin = 1, dft_control%nspins
                     CALL cp_cfm_get_info(eigrmat(ispin), ncol_local=tmp_dim)
                     DO idim = 1, tmp_dim
                        eigrmat(ispin)%local_data(:, idim) = &
                           CMPLX(op_fm_set(1, ispin)%local_data(:, idim), &
                                 -op_fm_set(2, ispin)%local_data(:, idim), dp)
                     END DO
                     IF (.NOT. all_occupied(ispin)) THEN
                        CALL berry_phase_remove_unocc(eigrmat(ispin), mo_occupied(:, ispin))
                     END IF
                     ! CALL cp_cfm_lu_decompose(eigrmat(ispin), zdeta)
                     CALL cp_cfm_det(eigrmat(ispin), zdeta)
                     zdet = zdet*zdeta
                     IF (dft_control%nspins == 1) THEN
                        zdet = zdet*zdeta
                     END IF
                  END DO
                  zij(i, j) = zdet*xphase(i)*xphase(j)
                  zij(j, i) = zdet*xphase(i)*xphase(j)
               END DO
            END DO
         CASE (3)
            ! Octapole
            CPABORT("Berry phase moments bigger than 2 not implemented")
         CASE (4)
            ! Hexadecapole
            CPABORT("Berry phase moments bigger than 3 not implemented")
         CASE DEFAULT
            CPABORT("Berry phase moments bigger than 4 not implemented")
         END SELECT
      END DO
      DO l = 1, nmom
         SELECT CASE (l)
         CASE (1)
            ! Dipole (apply periodic (2 Pi) boundary conditions)
            ci = AIMAG(LOG(zi))
            DO i = 1, 3
               IF (qq(i) + ci(i) > pi) ci(i) = ci(i) - twopi
               IF (qq(i) + ci(i) < -pi) ci(i) = ci(i) + twopi
            END DO
            rmom(2:4, 1) = MATMUL(cell%hmat, ci)/twopi
         CASE (2)
            ! Quadrupole
            CPABORT("Berry phase moments bigger than 1 not implemented")
            DO i = 1, 3
               DO j = 1, 3
                  zz = zij(i, j)/zi(i)/zi(j)
                  cij(i, j) = AIMAG(LOG(zz))/twopi
               END DO
            END DO
            cij = 0.5_dp*cij/twopi/twopi
            cij = MATMUL(MATMUL(cell%hmat, cij), TRANSPOSE(cell%hmat))
            DO k = 4, 9
               ix = indco(1, k + 1)
               iy = indco(2, k + 1)
               iz = indco(3, k + 1)
               IF (ix == 0) THEN
                  rmom(k + 1, 1) = cij(iy, iz)
               ELSE IF (iy == 0) THEN
                  rmom(k + 1, 1) = cij(ix, iz)
               ELSE IF (iz == 0) THEN
                  rmom(k + 1, 1) = cij(ix, iy)
               END IF
            END DO
         CASE (3)
            ! Octapole
            CPABORT("Berry phase moments bigger than 2 not implemented")
         CASE (4)
            ! Hexadecapole
            CPABORT("Berry phase moments bigger than 3 not implemented")
         CASE DEFAULT
            CPABORT("Berry phase moments bigger than 4 not implemented")
         END SELECT
      END DO

      rmom(:, 3) = rmom(:, 1) + rmom(:, 2)
      description = "[DIPOLE]"
      CALL cp_results_erase(results=results, description=description)
      CALL put_results(results=results, description=description, &
                       values=rmom(2:4, 3))
      IF (magnetic) THEN
         CALL print_moments(unit_number, nmom, rmom, rlab, rcc, cell, periodic=.TRUE., mmom=mmom, &
                            unit_str=unit_str)
      ELSE
         CALL print_moments(unit_number, nmom, rmom, rlab, rcc, cell, periodic=.TRUE., unit_str=unit_str)
      END IF

      DEALLOCATE (rmom)
      DEALLOCATE (rlab)
      IF (magnetic) THEN
         DEALLOCATE (mmom)
      END IF

      CALL dbcsr_deallocate_matrix(cosmat)
      CALL dbcsr_deallocate_matrix(sinmat)

      CALL cp_fm_release(opvec)
      CALL cp_fm_release(op_fm_set)
      DO ispin = 1, dft_control%nspins
         CALL cp_cfm_release(eigrmat(ispin))
      END DO
      DEALLOCATE (eigrmat)
      DEALLOCATE (mo_occupied, all_occupied)

      CALL timestop(handle)

   END SUBROUTINE qs_moment_berry_phase

! **************************************************************************************************
!> \brief Removes unoccupied MOs from the Berry phase matrix Z_ij = <psi_i|exp(i k.r)|psi_j> by
!>        replacing their rows and columns with those of the unit matrix. The determinant of the
!>        result equals the determinant of Z.
!> \param zmat        nmo x nmo Berry phase matrix of one spin channel, modified on output
!> \param mo_occupied .TRUE. for the MOs that are part of the Slater determinant
! **************************************************************************************************
   SUBROUTINE berry_phase_remove_unocc(zmat, mo_occupied)

      TYPE(cp_cfm_type), INTENT(IN)                      :: zmat
      LOGICAL, DIMENSION(:), INTENT(IN)                  :: mo_occupied

      INTEGER                                            :: icol, irow, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      NULLIFY (col_indices, row_indices)
      CALL cp_cfm_get_info(zmat, nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)
      DO icol = 1, ncol_local
         DO irow = 1, nrow_local
            IF (mo_occupied(row_indices(irow)) .AND. mo_occupied(col_indices(icol))) CYCLE
            IF (row_indices(irow) == col_indices(icol)) THEN
               zmat%local_data(irow, icol) = z_one
            ELSE
               zmat%local_data(irow, icol) = z_zero
            END IF
         END DO
      END DO

   END SUBROUTINE berry_phase_remove_unocc

! **************************************************************************************************
!> \brief ...
!> \param cosmat ...
!> \param sinmat ...
!> \param mos ...
!> \param op_fm_set ...
!> \param opvec ...
! **************************************************************************************************
   SUBROUTINE op_orbbas(cosmat, sinmat, mos, op_fm_set, opvec)

      TYPE(dbcsr_type), POINTER                          :: cosmat, sinmat
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mos
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: op_fm_set
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: opvec

      INTEGER                                            :: i, nao, nmo
      TYPE(cp_fm_type), POINTER                          :: mo_coeff

      DO i = 1, SIZE(op_fm_set, 2) ! spin
         CALL get_mo_set(mo_set=mos(i), nao=nao, mo_coeff=mo_coeff, nmo=nmo)
         CALL cp_dbcsr_sm_fm_multiply(cosmat, mo_coeff, opvec(i), ncol=nmo)
         CALL parallel_gemm("T", "N", nmo, nmo, nao, 1.0_dp, mo_coeff, opvec(i), 0.0_dp, &
                            op_fm_set(1, i))
         CALL cp_dbcsr_sm_fm_multiply(sinmat, mo_coeff, opvec(i), ncol=nmo)
         CALL parallel_gemm("T", "N", nmo, nmo, nao, 1.0_dp, mo_coeff, opvec(i), 0.0_dp, &
                            op_fm_set(2, i))
      END DO

   END SUBROUTINE op_orbbas

! **************************************************************************************************
!> \brief ...
!> \param cosmat ...
!> \param sinmat ...
!> \param mos ...
!> \param op_fm_set ...
!> \param mos_new ...
! **************************************************************************************************
   SUBROUTINE op_orbbas_rtp(cosmat, sinmat, mos, op_fm_set, mos_new)

      TYPE(dbcsr_type), POINTER                          :: cosmat, sinmat
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mos
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: op_fm_set
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: mos_new

      INTEGER                                            :: i, icol, lcol, nao, newdim, nmo
      LOGICAL                                            :: double_col, double_row
      TYPE(cp_fm_struct_type), POINTER                   :: newstruct, newstruct1
      TYPE(cp_fm_type)                                   :: work, work1, work2
      TYPE(cp_fm_type), POINTER                          :: mo_coeff

      DO i = 1, SIZE(op_fm_set, 2) ! spin
         CALL get_mo_set(mo_set=mos(i), nao=nao, mo_coeff=mo_coeff, nmo=nmo)
         CALL cp_fm_get_info(mos_new(2*i), ncol_local=lcol, ncol_global=nmo)
         double_col = .TRUE.
         double_row = .FALSE.
         CALL cp_fm_struct_double(newstruct, &
                                  mos_new(2*i)%matrix_struct, &
                                  mos_new(2*i)%matrix_struct%context, &
                                  double_col, &
                                  double_row)

         CALL cp_fm_create(work, matrix_struct=newstruct)
         CALL cp_fm_create(work1, matrix_struct=newstruct)
         CALL cp_fm_create(work2, matrix_struct=newstruct)
         CALL cp_fm_get_info(work, ncol_global=newdim)

         CALL cp_fm_set_all(work, 0.0_dp, 0.0_dp)
         DO icol = 1, lcol
            work%local_data(:, icol) = mos_new(2*i - 1)%local_data(:, icol)
            work%local_data(:, icol + lcol) = mos_new(2*i)%local_data(:, icol)
         END DO

         CALL cp_dbcsr_sm_fm_multiply(cosmat, work, work1, ncol=newdim)
         CALL cp_dbcsr_sm_fm_multiply(sinmat, work, work2, ncol=newdim)

         DO icol = 1, lcol
            work%local_data(:, icol) = work1%local_data(:, icol) - work2%local_data(:, icol + lcol)
            work%local_data(:, icol + lcol) = work1%local_data(:, icol + lcol) + work2%local_data(:, icol)
         END DO

         CALL cp_fm_release(work1)
         CALL cp_fm_release(work2)

         CALL cp_fm_struct_double(newstruct1, &
                                  op_fm_set(1, i)%matrix_struct, &
                                  op_fm_set(1, i)%matrix_struct%context, &
                                  double_col, &
                                  double_row)

         CALL cp_fm_create(work1, matrix_struct=newstruct1)

         CALL parallel_gemm("T", "N", nmo, newdim, nao, 1.0_dp, mos_new(2*i - 1), &
                            work, 0.0_dp, work1)

         DO icol = 1, lcol
            op_fm_set(1, i)%local_data(:, icol) = work1%local_data(:, icol)
            op_fm_set(2, i)%local_data(:, icol) = work1%local_data(:, icol + lcol)
         END DO

         CALL parallel_gemm("T", "N", nmo, newdim, nao, 1.0_dp, mos_new(2*i), &
                            work, 0.0_dp, work1)

         DO icol = 1, lcol
            op_fm_set(1, i)%local_data(:, icol) = &
               op_fm_set(1, i)%local_data(:, icol) + work1%local_data(:, icol + lcol)
            op_fm_set(2, i)%local_data(:, icol) = &
               op_fm_set(2, i)%local_data(:, icol) - work1%local_data(:, icol)
         END DO

         CALL cp_fm_release(work)
         CALL cp_fm_release(work1)
         CALL cp_fm_struct_release(newstruct)
         CALL cp_fm_struct_release(newstruct1)

      END DO

   END SUBROUTINE op_orbbas_rtp

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param magnetic ...
!> \param nmoments ...
!> \param reference ...
!> \param ref_point ...
!> \param unit_number ...
!> \param vel_reprs ...
!> \param com_nl ...
!> \param unit_str unit of the printed moments (dipole unit of cp_units), default debye
! **************************************************************************************************
   SUBROUTINE qs_moment_locop(qs_env, magnetic, nmoments, reference, ref_point, unit_number, vel_reprs, com_nl, &
                              unit_str)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: magnetic
      INTEGER, INTENT(IN)                                :: nmoments, reference
      REAL(dp), DIMENSION(:), INTENT(IN), POINTER        :: ref_point
      INTEGER, INTENT(IN)                                :: unit_number
      LOGICAL, INTENT(IN), OPTIONAL                      :: vel_reprs, com_nl
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: unit_str

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'qs_moment_locop'

      CHARACTER(LEN=8), ALLOCATABLE, DIMENSION(:)        :: rlab
      CHARACTER(LEN=default_string_length)               :: description
      INTEGER                                            :: akind, handle, i, ia, iatom, idir, &
                                                            ikind, ispin, ix, iy, iz, l, nm, nmom, &
                                                            order
      LOGICAL                                            :: my_com_nl, my_velreprs, &
                                                            use_periodic_images
      REAL(dp)                                           :: charge, dd, strace, trace
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: mmom, nlcom_rrv, nlcom_rrv_vrr, &
                                                            nlcom_rv, nlcom_rvr, nlcom_rxrv, &
                                                            qupole_der, rmom_vel
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: rmom
      REAL(dp), DIMENSION(3)                             :: rcc, ria
      TYPE(atomic_kind_type), POINTER                    :: atomic_kind
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_result_type), POINTER                      :: results
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: magmom, matrix_s, moments, momentum, &
                                                            rho_ao
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: moments_der
      TYPE(dbcsr_type), POINTER                          :: tmp_ao
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(distribution_1d_type), POINTER                :: local_particles
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_all, sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho

      CPASSERT(ASSOCIATED(qs_env))

      CALL timeset(routineN, handle)

      my_velreprs = .FALSE.
      IF (PRESENT(vel_reprs)) my_velreprs = vel_reprs
      IF (PRESENT(com_nl)) my_com_nl = com_nl
      IF (my_velreprs) CALL cite_reference(Mattiat2019)

      ! reference point
      CALL get_reference_point(rcc, qs_env=qs_env, reference=reference, ref_point=ref_point)

      ! only allow for moments up to maxl set by basis
      nmom = MIN(nmoments, current_maxl)
      ! electronic contribution
      NULLIFY (dft_control, rho, cell, particle_set, qs_kind_set, results, para_env, matrix_s, rho_ao, sab_all, sab_orb)
      CALL get_qs_env(qs_env, &
                      dft_control=dft_control, &
                      rho=rho, &
                      cell=cell, &
                      results=results, &
                      particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, &
                      para_env=para_env, &
                      matrix_s=matrix_s, &
                      sab_all=sab_all, &
                      sab_orb=sab_orb)

      IF (my_com_nl) THEN
         IF ((nmom >= 1) .AND. my_velreprs) THEN
            ALLOCATE (nlcom_rv(3))
            nlcom_rv(:) = 0._dp
         END IF
         IF ((nmom >= 2) .AND. my_velreprs) THEN
            ALLOCATE (nlcom_rrv(6))
            nlcom_rrv(:) = 0._dp
            ALLOCATE (nlcom_rvr(6))
            nlcom_rvr(:) = 0._dp
            ALLOCATE (nlcom_rrv_vrr(6))
            nlcom_rrv_vrr(:) = 0._dp
         END IF
         IF (magnetic) THEN
            ALLOCATE (nlcom_rxrv(3))
            nlcom_rxrv = 0._dp
         END IF
         ! Calculate non local correction terms
         CALL calculate_commutator_nl_terms(qs_env, nlcom_rv, nlcom_rxrv, nlcom_rrv, nlcom_rvr, nlcom_rrv_vrr, rcc)
      END IF

      NULLIFY (moments)
      nm = (6 + 11*nmom + 6*nmom**2 + nmom**3)/6 - 1
      CALL dbcsr_allocate_matrix_set(moments, nm)
      DO i = 1, nm
         ALLOCATE (moments(i)%matrix)
         IF (my_velreprs .AND. (nmom >= 2)) THEN
            CALL dbcsr_create(moments(i)%matrix, template=matrix_s(1)%matrix, &
                              matrix_type=dbcsr_type_symmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(moments(i)%matrix, sab_orb)
         ELSE
            CALL dbcsr_copy(moments(i)%matrix, matrix_s(1)%matrix, "Moments")
         END IF
         CALL dbcsr_set(moments(i)%matrix, 0.0_dp)
      END DO

      ! calculate derivatives if quadrupole in vel. reprs. is requested
      IF (my_velreprs .AND. (nmom >= 2)) THEN
         NULLIFY (moments_der)
         CALL dbcsr_allocate_matrix_set(moments_der, 3, 3)
         DO i = 1, 3 ! x, y, z
            DO idir = 1, 3 ! d/dx, d/dy, d/dz
               CALL dbcsr_init_p(moments_der(i, idir)%matrix)
               CALL dbcsr_create(moments_der(i, idir)%matrix, template=matrix_s(1)%matrix, &
                                 matrix_type=dbcsr_type_antisymmetric)
               CALL cp_dbcsr_alloc_block_from_nbl(moments_der(i, idir)%matrix, sab_orb)
               CALL dbcsr_set(moments_der(i, idir)%matrix, 0.0_dp)
            END DO
         END DO
         CALL build_local_moments_der_matrix(qs_env, moments_der, 1, 2, ref_point=rcc, moments=moments)
      ELSE
         ! In non-periodic directions the moment must include the same images as the overlap.
         use_periodic_images = ANY(cell%perd /= 0) .AND. ANY(cell%perd == 0)
         CALL build_local_moment_matrix(qs_env, moments, nmom, ref_point=rcc, &
                                        all_images=use_periodic_images, neighbor_image=use_periodic_images)
      END IF

      CALL qs_rho_get(rho, rho_ao=rho_ao)

      ALLOCATE (rmom(nm + 1, 3))
      ALLOCATE (rlab(nm + 1))
      rmom = 0.0_dp
      rlab = ""

      IF ((my_velreprs .AND. (nmoments >= 1)) .OR. magnetic) THEN
         ! Allocate matrix to store the matrix product to be traced (dbcsr_dot only works for products of
         ! symmetric matrices)
         NULLIFY (tmp_ao)
         CALL dbcsr_init_p(tmp_ao)
         CALL dbcsr_create(tmp_ao, template=matrix_s(1)%matrix, matrix_type=dbcsr_type_no_symmetry, name="tmp")
         CALL cp_dbcsr_alloc_block_from_nbl(tmp_ao, sab_all)
         CALL dbcsr_set(tmp_ao, 0.0_dp)
      END IF

      trace = 0.0_dp
      DO ispin = 1, dft_control%nspins
         CALL dbcsr_dot(rho_ao(ispin)%matrix, matrix_s(1)%matrix, trace)
         rmom(1, 1) = rmom(1, 1) + trace
      END DO

      DO i = 1, SIZE(moments)
         strace = 0._dp
         DO ispin = 1, dft_control%nspins
            IF (my_velreprs .AND. nmoments >= 2) THEN
               CALL dbcsr_multiply("T", "N", 1.0_dp, rho_ao(ispin)%matrix, moments(i)%matrix, &
                                   0.0_dp, tmp_ao)
               CALL dbcsr_trace(tmp_ao, trace)
            ELSE
               CALL dbcsr_dot(rho_ao(ispin)%matrix, moments(i)%matrix, trace)
            END IF
            strace = strace + trace
         END DO
         rmom(i + 1, 1) = strace
      END DO

      CALL dbcsr_deallocate_matrix_set(moments)

      ! nuclear contribution
      CALL get_qs_env(qs_env=qs_env, &
                      local_particles=local_particles)
      DO ikind = 1, SIZE(local_particles%n_el)
         DO ia = 1, local_particles%n_el(ikind)
            iatom = local_particles%list(ikind)%array(ia)
            ! fold atomic positions back into unit cell
            ria = pbc(particle_set(iatom)%r - rcc, cell) + rcc
            ria = ria - rcc
            atomic_kind => particle_set(iatom)%atomic_kind
            CALL get_atomic_kind(atomic_kind, kind_number=akind)
            CALL get_qs_kind(qs_kind_set(akind), core_charge=charge)
            rmom(1, 2) = rmom(1, 2) - charge
            DO l = 1, nm
               ix = indco(1, l + 1)
               iy = indco(2, l + 1)
               iz = indco(3, l + 1)
               dd = 1._dp
               IF (ix > 0) dd = dd*ria(1)**ix
               IF (iy > 0) dd = dd*ria(2)**iy
               IF (iz > 0) dd = dd*ria(3)**iz
               rmom(l + 1, 2) = rmom(l + 1, 2) - charge*dd
               CALL set_label(rlab(l + 1), ix, iy, iz)
            END DO
         END DO
      END DO
      CALL para_env%sum(rmom(:, 2))
      rmom(:, :) = -rmom(:, :)
      rmom(:, 3) = rmom(:, 1) + rmom(:, 2)

      ! magnetic moments
      IF (magnetic) THEN
         NULLIFY (magmom)
         CALL dbcsr_allocate_matrix_set(magmom, 3)
         DO i = 1, SIZE(magmom)
            CALL dbcsr_init_p(magmom(i)%matrix)
            CALL dbcsr_create(magmom(i)%matrix, template=matrix_s(1)%matrix, &
                              matrix_type=dbcsr_type_antisymmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(magmom(i)%matrix, sab_orb)
            CALL dbcsr_set(magmom(i)%matrix, 0.0_dp)
         END DO

         CALL build_local_magmom_matrix(qs_env, magmom, nmom, ref_point=rcc)

         ALLOCATE (mmom(SIZE(magmom)))
         mmom(:) = 0.0_dp
         IF (qs_env%run_rtp) THEN
            ! get imaginary part of the density in rho_ao (the real part is not needed since the trace of the product
            ! of a symmetric (REAL(rho_ao)) and an anti-symmetric (L_AO) matrix is zero)
            ! There may be other cases, where the imaginary part of the density is relevant
            NULLIFY (rho_ao)
            CALL qs_rho_get(rho, rho_ao_im=rho_ao)
         END IF
         ! if the density is purely real this is an expensive way to calculate zero
         DO i = 1, SIZE(magmom)
            strace = 0._dp
            DO ispin = 1, dft_control%nspins
               CALL dbcsr_set(tmp_ao, 0.0_dp)
               CALL dbcsr_multiply("T", "N", 1.0_dp, rho_ao(ispin)%matrix, magmom(i)%matrix, &
                                   0.0_dp, tmp_ao)
               CALL dbcsr_trace(tmp_ao, trace)
               strace = strace + trace
            END DO
            mmom(i) = strace
         END DO

         CALL dbcsr_deallocate_matrix_set(magmom)
      END IF

      ! velocity representations
      IF (my_velreprs) THEN
         ALLOCATE (rmom_vel(nm))
         rmom_vel = 0.0_dp

         DO order = 1, nmom
            SELECT CASE (order)

            CASE (1) ! expectation value of momentum
               NULLIFY (momentum)
               CALL dbcsr_allocate_matrix_set(momentum, 3)
               DO i = 1, 3
                  CALL dbcsr_init_p(momentum(i)%matrix)
                  CALL dbcsr_create(momentum(i)%matrix, template=matrix_s(1)%matrix, &
                                    matrix_type=dbcsr_type_antisymmetric)
                  CALL cp_dbcsr_alloc_block_from_nbl(momentum(i)%matrix, sab_orb)
                  CALL dbcsr_set(momentum(i)%matrix, 0.0_dp)
               END DO
               CALL build_lin_mom_matrix(qs_env, momentum)

               ! imaginary part of the density for RTP, real part gives 0 since momentum is antisymmetric
               IF (qs_env%run_rtp) THEN
                  NULLIFY (rho_ao)
                  CALL qs_rho_get(rho, rho_ao_im=rho_ao)
                  DO idir = 1, SIZE(momentum)
                     strace = 0._dp
                     DO ispin = 1, dft_control%nspins
                        CALL dbcsr_set(tmp_ao, 0.0_dp)
                        CALL dbcsr_multiply("T", "N", 1.0_dp, rho_ao(ispin)%matrix, momentum(idir)%matrix, &
                                            0.0_dp, tmp_ao)
                        CALL dbcsr_trace(tmp_ao, trace)
                        strace = strace + trace
                     END DO
                     rmom_vel(idir) = rmom_vel(idir) + strace
                  END DO
               END IF

               CALL dbcsr_deallocate_matrix_set(momentum)

            CASE (2) ! expectation value of quadrupole moment in vel. reprs.
               ALLOCATE (qupole_der(9)) ! will contain the expectation values of r_\alpha * d/d r_\beta
               qupole_der = 0._dp

               NULLIFY (rho_ao)
               CALL qs_rho_get(rho, rho_ao=rho_ao)

               ! Calculate expectation value over real part
               trace = 0._dp
               DO i = 1, 3
                  DO idir = 1, 3
                     strace = 0._dp
                     DO ispin = 1, dft_control%nspins
                        CALL dbcsr_set(tmp_ao, 0._dp)
                        CALL dbcsr_multiply("T", "N", 1._dp, rho_ao(ispin)%matrix, moments_der(i, idir)%matrix, 0._dp, tmp_ao)
                        CALL dbcsr_trace(tmp_ao, trace)
                        strace = strace + trace
                     END DO
                     qupole_der((i - 1)*3 + idir) = qupole_der((i - 1)*3 + idir) + strace
                  END DO
               END DO

               IF (qs_env%run_rtp) THEN
                  NULLIFY (rho_ao)
                  CALL qs_rho_get(rho, rho_ao_im=rho_ao)

                  ! Calculate expectation value over imaginary part
                  trace = 0._dp
                  DO i = 1, 3
                     DO idir = 1, 3
                        strace = 0._dp
                        DO ispin = 1, dft_control%nspins
                           CALL dbcsr_set(tmp_ao, 0._dp)
                           CALL dbcsr_multiply("T", "N", 1._dp, rho_ao(ispin)%matrix, moments_der(i, idir)%matrix, 0._dp, tmp_ao)
                           CALL dbcsr_trace(tmp_ao, trace)
                           strace = strace + trace
                        END DO
                        qupole_der((i - 1)*3 + idir) = qupole_der((i - 1)*3 + idir) + strace
                     END DO
                  END DO
               END IF

               ! calculate vel. reprs. of quadrupole moment from derivatives
               rmom_vel(4) = -2*qupole_der(1) - rmom(1, 1)
               rmom_vel(5) = -qupole_der(2) - qupole_der(4)
               rmom_vel(6) = -qupole_der(3) - qupole_der(7)
               rmom_vel(7) = -2*qupole_der(5) - rmom(1, 1)
               rmom_vel(8) = -qupole_der(6) - qupole_der(8)
               rmom_vel(9) = -2*qupole_der(9) - rmom(1, 1)

               DEALLOCATE (qupole_der)
            CASE DEFAULT
            END SELECT
         END DO
      END IF

      IF ((my_velreprs .AND. (nmoments >= 1)) .OR. magnetic) THEN
         CALL dbcsr_deallocate_matrix(tmp_ao)
      END IF
      IF (my_velreprs .AND. (nmoments >= 2)) THEN
         CALL dbcsr_deallocate_matrix_set(moments_der)
      END IF

      description = "[DIPOLE]"
      CALL cp_results_erase(results=results, description=description)
      CALL put_results(results=results, description=description, &
                       values=rmom(2:4, 3))

      IF (unit_number > 0 .AND. ANY(cell%perd /= 0) .AND. ANY(cell%perd == 0)) THEN
         WRITE (unit_number, "(T3,A)") &
            "Only dipole components perpendicular to the periodic lattice vectors are well-defined."
      END IF

      IF (magnetic .AND. my_velreprs) THEN
         CALL print_moments(unit_number, nmom, rmom, rlab, rcc, cell, periodic=.FALSE., mmom=mmom, rmom_vel=rmom_vel, &
                            unit_str=unit_str)
      ELSE IF (magnetic .AND. .NOT. my_velreprs) THEN
         CALL print_moments(unit_number, nmom, rmom, rlab, rcc, cell, periodic=.FALSE., mmom=mmom, &
                            unit_str=unit_str)
      ELSE IF (my_velreprs .AND. .NOT. magnetic) THEN
         CALL print_moments(unit_number, nmom, rmom, rlab, rcc, cell, periodic=.FALSE., rmom_vel=rmom_vel, &
                            unit_str=unit_str)
      ELSE
         CALL print_moments(unit_number, nmom, rmom, rlab, rcc, cell, periodic=.FALSE., unit_str=unit_str)
      END IF

      IF (my_com_nl) THEN
         IF (magnetic) THEN
            mmom(:) = nlcom_rxrv(:)
         END IF
         IF (my_velreprs .AND. (nmom >= 1)) THEN
            DEALLOCATE (rmom_vel)
            ALLOCATE (rmom_vel(21))
            rmom_vel(1:3) = nlcom_rv
         END IF
         IF (my_velreprs .AND. (nmom >= 2)) THEN
            rmom_vel(4:9) = nlcom_rrv
            rmom_vel(10:15) = nlcom_rvr
            rmom_vel(16:21) = nlcom_rrv_vrr
         END IF
         IF (magnetic .AND. .NOT. my_velreprs) THEN
            CALL print_moments_nl(unit_number, nmom, rlab, mmom=mmom)
         ELSE IF (my_velreprs .AND. .NOT. magnetic) THEN
            CALL print_moments_nl(unit_number, nmom, rlab, rmom_vel=rmom_vel)
         ELSE IF (my_velreprs .AND. magnetic) THEN
            CALL print_moments_nl(unit_number, nmom, rlab, mmom=mmom, rmom_vel=rmom_vel)
         END IF

      END IF

      IF (my_com_nl) THEN
         IF (nmom >= 1 .AND. my_velreprs) DEALLOCATE (nlcom_rv)
         IF (nmom >= 2 .AND. my_velreprs) THEN
            DEALLOCATE (nlcom_rrv)
            DEALLOCATE (nlcom_rvr)
            DEALLOCATE (nlcom_rrv_vrr)
         END IF
         IF (magnetic) DEALLOCATE (nlcom_rxrv)
      END IF

      DEALLOCATE (rmom)
      DEALLOCATE (rlab)
      IF (magnetic) THEN
         DEALLOCATE (mmom)
      END IF
      IF (my_velreprs) THEN
         DEALLOCATE (rmom_vel)
      END IF

      CALL timestop(handle)

   END SUBROUTINE qs_moment_locop

! **************************************************************************************************
!> \brief ...
!> \param label ...
!> \param ix ...
!> \param iy ...
!> \param iz ...
! **************************************************************************************************
   SUBROUTINE set_label(label, ix, iy, iz)
      CHARACTER(LEN=*), INTENT(OUT)                      :: label
      INTEGER, INTENT(IN)                                :: ix, iy, iz

      INTEGER                                            :: i

      label = ""
      DO i = 1, ix
         WRITE (label(i:), "(A1)") "X"
      END DO
      DO i = ix + 1, ix + iy
         WRITE (label(i:), "(A1)") "Y"
      END DO
      DO i = ix + iy + 1, ix + iy + iz
         WRITE (label(i:), "(A1)") "Z"
      END DO

   END SUBROUTINE set_label

! **************************************************************************************************
!> \brief ...
!> \param unit_number ...
!> \param nmom ...
!> \param rmom ...
!> \param rlab ...
!> \param rcc ...
!> \param cell ...
!> \param periodic ...
!> \param mmom ...
!> \param rmom_vel ...
!> \param unit_str unit of the printed electric moments (a dipole unit of cp_units), default debye
! **************************************************************************************************
   SUBROUTINE print_moments(unit_number, nmom, rmom, rlab, rcc, cell, periodic, mmom, rmom_vel, unit_str)
      INTEGER, INTENT(IN)                                :: unit_number, nmom
      REAL(dp), DIMENSION(:, :), INTENT(IN)              :: rmom
      CHARACTER(LEN=8), DIMENSION(:)                     :: rlab
      REAL(dp), DIMENSION(3), INTENT(IN)                 :: rcc
      TYPE(cell_type), POINTER                           :: cell
      LOGICAL                                            :: periodic
      REAL(dp), DIMENSION(:), INTENT(IN), OPTIONAL       :: mmom, rmom_vel
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: unit_str

      CHARACTER(LEN=16)                                  :: dip_label, fnum, ftot, len_label
      INTEGER                                            :: i, i0, i1, j, l
      LOGICAL                                            :: use_sci
      REAL(dp)                                           :: dd, dip_fac, len_fac

      IF (unit_number > 0) THEN
         IF (PRESENT(unit_str)) THEN
            CALL get_moment_print_units(unit_str, dip_fac, len_fac, dip_label, len_label, use_sci)
         ELSE
            CALL get_moment_print_units("debye", dip_fac, len_fac, dip_label, len_label, use_sci)
         END IF
         ! fixed-point fields would print SI values (~1e-30) as zero
         fnum = "F14.8"
         ftot = "F13.7"
         IF (use_sci) THEN
            fnum = "ES14.6"
            ftot = "ES13.5"
         END IF
         DO l = 0, nmom
            SELECT CASE (l)
            CASE (0)
               WRITE (unit_number, "(T3,A,T33,3F16.8)") "Reference Point [Bohr]", rcc
               WRITE (unit_number, "(T3,A)") "Charges"
               WRITE (unit_number, "(T5,A,T18,F14.8,T36,A,T42,F14.8,T60,A,T67,F14.8)") &
                  "Electronic=", rmom(1, 1), "Core=", rmom(1, 2), "Total=", rmom(1, 3)
            CASE (1)
               IF (periodic) THEN
                  WRITE (unit_number, "(T3,A)") "Dipole vectors are based on the periodic (Berry phase) operator."
                  WRITE (unit_number, "(T3,A)") "They are defined modulo integer multiples of the cell matrix ["// &
                     TRIM(dip_label)//"]."
                  WRITE (unit_number, "(T3,A,3("//TRIM(fnum)//",1X),A)") "[X] [", cell%hmat(1, :)*dip_fac, "] [i]"
                  WRITE (unit_number, "(T3,A,3("//TRIM(fnum)//",1X),A)") "[Y]=[", cell%hmat(2, :)*dip_fac, "]*[j]"
                  WRITE (unit_number, "(T3,A,3("//TRIM(fnum)//",1X),A)") "[Z] [", cell%hmat(3, :)*dip_fac, "] [k]"
               ELSE
                  WRITE (unit_number, "(T3,A)") "Dipoles are based on the traditional operator."
               END IF
               dd = SQRT(SUM(rmom(2:4, 3)**2))*dip_fac
               WRITE (unit_number, "(T3,A)") "Dipole moment ["//TRIM(dip_label)//"]"
               WRITE (unit_number, "(T5,3(A,A,E15.7,1X),T60,A,T68,"//TRIM(ftot)//")") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dip_fac, i=2, 4), "Total=", dd
            CASE (2)
               dd = dip_fac*len_fac
               WRITE (unit_number, "(T3,A)") "Quadrupole moment ["//TRIM(dip_label)//"*"//TRIM(len_label)//"]"
               WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=5, 7)
               WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=8, 10)
            CASE (3)
               dd = dip_fac*len_fac**2
               WRITE (unit_number, "(T3,A)") "Octapole moment ["//TRIM(dip_label)//"*"//TRIM(len_label)//"**2]"
               WRITE (unit_number, "(T7,4(A,A,"//TRIM(fnum)//",3X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=11, 14)
               WRITE (unit_number, "(T7,4(A,A,"//TRIM(fnum)//",3X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=15, 18)
               WRITE (unit_number, "(T7,4(A,A,"//TRIM(fnum)//",3X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=19, 20)
            CASE (4)
               dd = dip_fac*len_fac**3
               WRITE (unit_number, "(T3,A)") "Hexadecapole moment ["//TRIM(dip_label)//"*"//TRIM(len_label)//"**3]"
               WRITE (unit_number, "(T6,4(A,A,"//TRIM(fnum)//",2X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=21, 24)
               WRITE (unit_number, "(T6,4(A,A,"//TRIM(fnum)//",2X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=25, 28)
               WRITE (unit_number, "(T6,4(A,A,"//TRIM(fnum)//",2X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=29, 32)
               WRITE (unit_number, "(T6,4(A,A,"//TRIM(fnum)//",2X))") &
                  (TRIM(rlab(i)), "=", rmom(i, 3)*dd, i=32, 35)
            CASE DEFAULT
               WRITE (unit_number, "(T3,A,A,I2)") "Higher moment ["//TRIM(dip_label)//"*"//TRIM(len_label)// &
                  "**(L-1)]", "  L=", l
               i0 = (6 + 11*(l - 1) + 6*(l - 1)**2 + (l - 1)**3)/6
               i1 = (6 + 11*l + 6*l**2 + l**3)/6 - 1
               dd = dip_fac*len_fac**(l - 1)
               DO i = i0, i1, 3
                  WRITE (unit_number, "(T18,3(A,A,"//TRIM(fnum)//",4X))") &
                     (TRIM(rlab(j + 1)), "=", rmom(j + 1, 3)*dd, j=i, MIN(i1, i + 2))
               END DO
            END SELECT
         END DO
         IF (PRESENT(mmom)) THEN
            IF (nmom >= 1) THEN
               dd = SQRT(SUM(mmom(1:3)**2))
               WRITE (unit_number, "(T3,A)") "Orbital angular momentum [a. u.]"
               WRITE (unit_number, "(T5,3(A,A,E16.8,1X),T64,A,T71,F14.8)") &
                  (TRIM(rlab(i + 1)), "=", mmom(i), i=1, 3), "Total=", dd
            END IF
         END IF
         IF (PRESENT(rmom_vel)) THEN
            DO l = 1, nmom
               SELECT CASE (l)
               CASE (1)
                  dd = SQRT(SUM(rmom_vel(1:3)**2))
                  WRITE (unit_number, "(T3,A)") "Expectation value of momentum operator [a. u.]"
                  WRITE (unit_number, "(T5,3(A,A,E16.8,1X),T64,A,T71,F14.8)") &
                     (TRIM(rlab(i + 1)), "=", rmom_vel(i), i=1, 3), "Total=", dd
               CASE (2)
                  WRITE (unit_number, "(T3,A)") "Expectation value of quadrupole operator in vel. repr. [a. u.]"
                  WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                     (TRIM(rlab(i + 1)), "=", rmom_vel(i), i=4, 6)
                  WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                     (TRIM(rlab(i + 1)), "=", rmom_vel(i), i=7, 9)
               CASE DEFAULT
               END SELECT
            END DO
         END IF
      END IF

   END SUBROUTINE print_moments

! **************************************************************************************************
!> \brief Conversion factors and labels for printing electric moments in a chosen dipole unit.
!>        Multipoles of order L are printed in (dipole unit)*(length unit)^(L-1), where the length
!>        unit is paired with the dipole unit (debye, e_angstrom -> angstrom; au_dip -> bohr;
!>        C_m -> m).
!> \param unit_str dipole unit understood by cp_units (debye, e_angstrom, au_dip, C_m)
!> \param dip_fac factor converting a dipole from a.u. (e*bohr) to unit_str
!> \param len_fac factor converting a length from bohr to the paired length unit
!> \param dip_label label of the dipole unit for the output headers
!> \param len_label label of the paired length unit for the output headers
!> \param use_sci .TRUE. if the values are too small for fixed-point output (SI units)
! **************************************************************************************************
   SUBROUTINE get_moment_print_units(unit_str, dip_fac, len_fac, dip_label, len_label, use_sci)
      CHARACTER(LEN=*), INTENT(IN)                       :: unit_str
      REAL(dp), INTENT(OUT)                              :: dip_fac, len_fac
      CHARACTER(LEN=*), INTENT(OUT)                      :: dip_label, len_label
      LOGICAL, INTENT(OUT)                               :: use_sci

      CHARACTER(LEN=16)                                  :: len_unit
      TYPE(cp_unit_type)                                 :: unit

      CALL cp_unit_create(unit, unit_str)
      IF (unit%n_kinds /= 1 .OR. unit%kind_id(1) /= cp_ukind_dipole .OR. unit%power(1) /= 1) THEN
         CALL cp_abort(__LOCATION__, "MOMENTS%UNIT must be a dipole moment unit "// &
                       "(debye, e_angstrom, au_dip or C_m), got: "//TRIM(unit_str))
      END IF
      use_sci = .FALSE.
      SELECT CASE (unit%unit_id(1))
      CASE (cp_units_debye)
         dip_label = "Debye"
         len_label = "Angstrom"
         len_unit = "angstrom"
      CASE (cp_units_e_angstrom)
         dip_label = "e*Angstrom"
         len_label = "Angstrom"
         len_unit = "angstrom"
      CASE (cp_units_au)
         dip_label = "a.u."
         len_label = "Bohr"
         len_unit = "bohr"
      CASE (cp_units_c_m)
         dip_label = "C*m"
         len_label = "m"
         len_unit = "m"
         use_sci = .TRUE.
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "MOMENTS%UNIT: dipole unit not fully specified: "//TRIM(unit_str))
      END SELECT
      dip_fac = cp_unit_from_cp2k1(1.0_dp, unit)
      len_fac = cp_unit_from_cp2k(1.0_dp, TRIM(len_unit))
      CALL cp_unit_release(unit)

   END SUBROUTINE get_moment_print_units

! **************************************************************************************************
!> \brief ...
!> \param unit_number ...
!> \param nmom ...
!> \param rlab ...
!> \param mmom ...
!> \param rmom_vel ...
! **************************************************************************************************
   SUBROUTINE print_moments_nl(unit_number, nmom, rlab, mmom, rmom_vel)
      INTEGER, INTENT(IN)                                :: unit_number, nmom
      CHARACTER(LEN=8), DIMENSION(:)                     :: rlab
      REAL(dp), DIMENSION(:), INTENT(IN), OPTIONAL       :: mmom, rmom_vel

      INTEGER                                            :: i, l
      REAL(dp)                                           :: dd

      IF (unit_number > 0) THEN
         IF (PRESENT(mmom)) THEN
            IF (nmom >= 1) THEN
               dd = SQRT(SUM(mmom(1:3)**2))
               WRITE (unit_number, "(T3,A)") "Expectation value of rx[r,V_nl] [a. u.]"
               WRITE (unit_number, "(T5,3(A,A,E16.8,1X),T64,A,T71,F14.8)") &
                  (TRIM(rlab(i + 1)), "=", mmom(i), i=1, 3), "Total=", dd
            END IF
         END IF
         IF (PRESENT(rmom_vel)) THEN
            DO l = 1, nmom
               SELECT CASE (l)
               CASE (1)
                  dd = SQRT(SUM(rmom_vel(1:3)**2))
                  WRITE (unit_number, "(T3,A)") "Expectation value of [r,V_nl] [a. u.]"
                  WRITE (unit_number, "(T5,3(A,A,E16.8,1X),T64,A,T71,F14.8)") &
                     (TRIM(rlab(i + 1)), "=", rmom_vel(i), i=1, 3), "Total=", dd
               CASE (2)
                  WRITE (unit_number, "(T3,A)") "Expectation value of [rr,V_nl] [a. u.]"
                  WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                     (TRIM(rlab(i + 1)), "=", rmom_vel(i), i=4, 6)
                  WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                     (TRIM(rlab(i + 1)), "=", rmom_vel(i), i=7, 9)
                  WRITE (unit_number, "(T3,A)") "Expectation value of r x V_nl x r [a. u.]"
                  WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                     (TRIM(rlab(i + 1 - 6)), "=", rmom_vel(i), i=10, 12)
                  WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                     (TRIM(rlab(i + 1 - 6)), "=", rmom_vel(i), i=13, 15)
                  WRITE (unit_number, "(T3,A)") "Expectation value of r x r x V_nl + V_nl x r x r [a. u.]"
                  WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                     (TRIM(rlab(i + 1 - 12)), "=", rmom_vel(i), i=16, 18)
                  WRITE (unit_number, "(T17,3(A,A,E16.8,9X))") &
                     (TRIM(rlab(i + 1 - 12)), "=", rmom_vel(i), i=19, 21)
               CASE DEFAULT
               END SELECT
            END DO
         END IF
      END IF

   END SUBROUTINE print_moments_nl

! **************************************************************************************************
!> \brief Calculate the expectation value of operators related to non-local potential:
!>        [r, Vnl], noted rv
!>        r x [r,Vnl], noted rxrv
!>        [rr,Vnl], noted rrv
!>        r x Vnl x r, noted rvr
!>        r x r x Vnl + Vnl x r x r, noted rrv_vrr
!>        Note that the 3 first operator are commutator while the 2 last
!>        are not. For reading clarity the same notation is used for all 5
!>        operators.
!> \param qs_env ...
!> \param nlcom_rv ...
!> \param nlcom_rxrv ...
!> \param nlcom_rrv ...
!> \param nlcom_rvr ...
!> \param nlcom_rrv_vrr ...
!> \param ref_point ...
! **************************************************************************************************
   SUBROUTINE calculate_commutator_nl_terms(qs_env, nlcom_rv, nlcom_rxrv, nlcom_rrv, nlcom_rvr, &
                                            nlcom_rrv_vrr, ref_point)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(dp), ALLOCATABLE, DIMENSION(:), OPTIONAL      :: nlcom_rv, nlcom_rxrv, nlcom_rrv, &
                                                            nlcom_rvr, nlcom_rrv_vrr
      REAL(dp), DIMENSION(3)                             :: ref_point

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_commutator_nl_terms'

      INTEGER                                            :: handle, ind, ispin
      LOGICAL                                            :: calc_rrv, calc_rrv_vrr, calc_rv, &
                                                            calc_rvr, calc_rxrv
      REAL(dp)                                           :: eps_ppnl, strace, trace
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_rrv, matrix_rrv_vrr, matrix_rv, &
                                                            matrix_rvr, matrix_rxrv, matrix_s, &
                                                            rho_ao
      TYPE(dbcsr_type), POINTER                          :: tmp_ao
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_all, sab_orb, sap_ppnl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      calc_rv = .FALSE.
      calc_rxrv = .FALSE.
      calc_rrv = .FALSE.
      calc_rvr = .FALSE.
      calc_rrv_vrr = .FALSE.

      ! rv, rxrv and rrv are commutator matrices: anti-symmetric.
      ! The real part of the density matrix rho_ao is symmetric so that
      ! the expectation value of real density matrix is zero. Hence, if
      ! the density matrix is real, no need to compute these quantities.
      ! This is not the case for rvr and rrv_vrr which are symmetric.

      IF (ALLOCATED(nlcom_rv)) THEN
         nlcom_rv(:) = 0._dp
         IF (qs_env%run_rtp) calc_rv = .TRUE.
      END IF
      IF (ALLOCATED(nlcom_rxrv)) THEN
         nlcom_rxrv(:) = 0._dp
         IF (qs_env%run_rtp) calc_rxrv = .TRUE.
      END IF
      IF (ALLOCATED(nlcom_rrv)) THEN
         nlcom_rrv(:) = 0._dp
         IF (qs_env%run_rtp) calc_rrv = .TRUE.
      END IF
      IF (ALLOCATED(nlcom_rvr)) THEN
         nlcom_rvr(:) = 0._dp
         calc_rvr = .TRUE.
      END IF
      IF (ALLOCATED(nlcom_rrv_vrr)) THEN
         nlcom_rrv_vrr(:) = 0._dp
         calc_rrv_vrr = .TRUE.
      END IF

      IF (.NOT. (calc_rv .OR. calc_rrv .OR. calc_rxrv .OR. calc_rvr .OR. calc_rrv_vrr)) THEN
         CALL timestop(handle)
         RETURN
      END IF

      NULLIFY (cell, matrix_s, particle_set, qs_kind_set, rho, sab_all, sab_orb, sap_ppnl)
      CALL get_qs_env(qs_env, &
                      cell=cell, &
                      dft_control=dft_control, &
                      matrix_s=matrix_s, &
                      particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, &
                      rho=rho, &
                      sab_orb=sab_orb, &
                      sab_all=sab_all, &
                      sap_ppnl=sap_ppnl)

      eps_ppnl = dft_control%qs_control%eps_ppnl

      ! Allocate storage
      NULLIFY (matrix_rv, matrix_rxrv, matrix_rrv, matrix_rvr, matrix_rrv_vrr)
      IF (calc_rv) THEN
         CALL dbcsr_allocate_matrix_set(matrix_rv, 3)
         DO ind = 1, 3
            CALL dbcsr_init_p(matrix_rv(ind)%matrix)
            CALL dbcsr_create(matrix_rv(ind)%matrix, template=matrix_s(1)%matrix, &
                              matrix_type=dbcsr_type_antisymmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(matrix_rv(ind)%matrix, sab_orb)
            CALL dbcsr_set(matrix_rv(ind)%matrix, 0._dp)
         END DO
      END IF

      IF (calc_rxrv) THEN
         CALL dbcsr_allocate_matrix_set(matrix_rxrv, 3)
         DO ind = 1, 3
            CALL dbcsr_init_p(matrix_rxrv(ind)%matrix)
            CALL dbcsr_create(matrix_rxrv(ind)%matrix, template=matrix_s(1)%matrix, &
                              matrix_type=dbcsr_type_antisymmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(matrix_rxrv(ind)%matrix, sab_orb)
            CALL dbcsr_set(matrix_rxrv(ind)%matrix, 0._dp)
         END DO
      END IF

      IF (calc_rrv) THEN
         CALL dbcsr_allocate_matrix_set(matrix_rrv, 6)
         DO ind = 1, 6
            CALL dbcsr_init_p(matrix_rrv(ind)%matrix)
            CALL dbcsr_create(matrix_rrv(ind)%matrix, template=matrix_s(1)%matrix, &
                              matrix_type=dbcsr_type_antisymmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(matrix_rrv(ind)%matrix, sab_orb)
            CALL dbcsr_set(matrix_rrv(ind)%matrix, 0._dp)
         END DO
      END IF

      IF (calc_rvr) THEN
         CALL dbcsr_allocate_matrix_set(matrix_rvr, 6)
         DO ind = 1, 6
            CALL dbcsr_init_p(matrix_rvr(ind)%matrix)
            CALL dbcsr_create(matrix_rvr(ind)%matrix, template=matrix_s(1)%matrix, &
                              matrix_type=dbcsr_type_symmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(matrix_rvr(ind)%matrix, sab_orb)
            CALL dbcsr_set(matrix_rvr(ind)%matrix, 0._dp)
         END DO
      END IF
      IF (calc_rrv_vrr) THEN
         CALL dbcsr_allocate_matrix_set(matrix_rrv_vrr, 6)
         DO ind = 1, 6
            CALL dbcsr_init_p(matrix_rrv_vrr(ind)%matrix)
            CALL dbcsr_create(matrix_rrv_vrr(ind)%matrix, template=matrix_s(1)%matrix, &
                              matrix_type=dbcsr_type_symmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(matrix_rrv_vrr(ind)%matrix, sab_orb)
            CALL dbcsr_set(matrix_rrv_vrr(ind)%matrix, 0._dp)
         END DO
      END IF

      ! calculate evaluation of operators in AO basis set
      CALL build_com_mom_nl(qs_kind_set, sab_orb, sap_ppnl, eps_ppnl, particle_set, cell, matrix_rv=matrix_rv, &
                            matrix_rxrv=matrix_rxrv, matrix_rrv=matrix_rrv, matrix_rvr=matrix_rvr, &
                            matrix_rrv_vrr=matrix_rrv_vrr, ref_point=ref_point)

      ! Calculate expectation values
      ! Real part
      NULLIFY (tmp_ao)
      CALL dbcsr_init_p(tmp_ao)
      CALL dbcsr_create(tmp_ao, template=matrix_s(1)%matrix, matrix_type=dbcsr_type_no_symmetry, name="tmp")
      CALL cp_dbcsr_alloc_block_from_nbl(tmp_ao, sab_all)
      CALL dbcsr_set(tmp_ao, 0.0_dp)

      IF (calc_rvr .OR. calc_rrv_vrr) THEN
         NULLIFY (rho_ao)
         CALL qs_rho_get(rho, rho_ao=rho_ao)

         IF (calc_rvr) THEN
            trace = 0._dp
            DO ind = 1, SIZE(matrix_rvr)
               strace = 0._dp
               DO ispin = 1, dft_control%nspins
                  CALL dbcsr_set(tmp_ao, 0.0_dp)
                  CALL dbcsr_multiply("T", "N", 1.0_dp, rho_ao(ispin)%matrix, matrix_rvr(ind)%matrix, &
                                      0.0_dp, tmp_ao)
                  CALL dbcsr_trace(tmp_ao, trace)
                  strace = strace + trace
               END DO
               nlcom_rvr(ind) = nlcom_rvr(ind) + strace
            END DO
         END IF

         IF (calc_rrv_vrr) THEN
            trace = 0._dp
            DO ind = 1, SIZE(matrix_rrv_vrr)
               strace = 0._dp
               DO ispin = 1, dft_control%nspins
                  CALL dbcsr_set(tmp_ao, 0.0_dp)
                  CALL dbcsr_multiply("T", "N", 1.0_dp, rho_ao(ispin)%matrix, matrix_rrv_vrr(ind)%matrix, &
                                      0.0_dp, tmp_ao)
                  CALL dbcsr_trace(tmp_ao, trace)
                  strace = strace + trace
               END DO
               nlcom_rrv_vrr(ind) = nlcom_rrv_vrr(ind) + strace
            END DO
         END IF
      END IF

      ! imagninary part of the density matrix
      NULLIFY (rho_ao)
      CALL qs_rho_get(rho, rho_ao_im=rho_ao)

      IF (calc_rv) THEN
         trace = 0._dp
         DO ind = 1, SIZE(matrix_rv)
            strace = 0._dp
            DO ispin = 1, dft_control%nspins
               CALL dbcsr_set(tmp_ao, 0.0_dp)
               CALL dbcsr_multiply("T", "N", 1.0_dp, rho_ao(ispin)%matrix, matrix_rv(ind)%matrix, &
                                   0.0_dp, tmp_ao)
               CALL dbcsr_trace(tmp_ao, trace)
               strace = strace + trace
            END DO
            nlcom_rv(ind) = nlcom_rv(ind) + strace
         END DO
      END IF

      IF (calc_rrv) THEN
         trace = 0._dp
         DO ind = 1, SIZE(matrix_rrv)
            strace = 0._dp
            DO ispin = 1, dft_control%nspins
               CALL dbcsr_set(tmp_ao, 0.0_dp)
               CALL dbcsr_multiply("T", "N", 1.0_dp, rho_ao(ispin)%matrix, matrix_rrv(ind)%matrix, &
                                   0.0_dp, tmp_ao)
               CALL dbcsr_trace(tmp_ao, trace)
               strace = strace + trace
            END DO
            nlcom_rrv(ind) = nlcom_rrv(ind) + strace
         END DO
      END IF

      IF (calc_rxrv) THEN
         trace = 0._dp
         DO ind = 1, SIZE(matrix_rxrv)
            strace = 0._dp
            DO ispin = 1, dft_control%nspins
               CALL dbcsr_set(tmp_ao, 0.0_dp)
               CALL dbcsr_multiply("T", "N", 1.0_dp, rho_ao(ispin)%matrix, matrix_rxrv(ind)%matrix, &
                                   0.0_dp, tmp_ao)
               CALL dbcsr_trace(tmp_ao, trace)
               strace = strace + trace
            END DO
            nlcom_rxrv(ind) = nlcom_rxrv(ind) + strace
         END DO
      END IF
      CALL dbcsr_deallocate_matrix(tmp_ao)
      IF (calc_rv) CALL dbcsr_deallocate_matrix_set(matrix_rv)
      IF (calc_rxrv) CALL dbcsr_deallocate_matrix_set(matrix_rxrv)
      IF (calc_rrv) CALL dbcsr_deallocate_matrix_set(matrix_rrv)
      IF (calc_rvr) CALL dbcsr_deallocate_matrix_set(matrix_rvr)
      IF (calc_rrv_vrr) CALL dbcsr_deallocate_matrix_set(matrix_rrv_vrr)

      CALL timestop(handle)
   END SUBROUTINE calculate_commutator_nl_terms

! **************************************************************************************************
!> \brief Get list of kpoints from input to compute dipole moment elements
!> \param qs_env ...
!> \param xkp ...
!> \param special_pnts ...
!> \author Shridhar Shanbhag
! **************************************************************************************************
   SUBROUTINE get_xkp_for_dipole_calc(qs_env, xkp, special_pnts)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: xkp
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: special_pnts

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_xkp_for_dipole_calc'

      CHARACTER(LEN=default_string_length)               :: ustr
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: spname, strptr
      CHARACTER(LEN=max_line_length)                     :: error_message
      INTEGER                                            :: handle, i, ik, ikk, ip, n_ptr, nkp, &
                                                            npline
      LOGICAL                                            :: explicit_kpnts, explicit_kpset
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: kspecial
      REAL(KIND=dp), DIMENSION(3)                        :: kpptr
      REAL(KIND=dp), DIMENSION(3, 3)                     :: cart_hmat, hmat
      TYPE(cell_type), POINTER                           :: cell
      TYPE(kpoint_type), POINTER                         :: kpoint_work
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(section_vals_type), POINTER                   :: kpnts, kpset

      CALL timeset(routineN, handle)
      kpset => section_vals_get_subs_vals(qs_env%input, "DFT%PRINT%MOMENTS%KPOINT_SET")
      kpnts => section_vals_get_subs_vals(qs_env%input, "DFT%PRINT%MOMENTS%KPOINTS")
      CALL section_vals_get(kpset, explicit=explicit_kpset)
      CALL section_vals_get(kpnts, explicit=explicit_kpnts)
      IF (explicit_kpset .AND. explicit_kpnts) THEN
         CPABORT("Both KPOINT_SET and KPOINTS present in MOMENTS section")
      END IF

      IF (explicit_kpset) THEN
         CALL get_qs_env(qs_env, cell=cell)
         CALL get_cell(cell, h=hmat)
         cart_hmat(:, :) = hmat(:, :)
         IF (cell%input_cell_canonicalized) cart_hmat(:, :) = cell%input_hmat(:, :)
         CALL section_vals_val_get(kpset, "NPOINTS", i_val=npline)
         CALL section_vals_val_get(kpset, "UNITS", c_val=ustr)
         CALL uppercase(ustr)
         CALL section_vals_val_get(kpset, "SPECIAL_POINT", n_rep_val=n_ptr)
         CPASSERT(n_ptr > 0)
         ALLOCATE (kspecial(3, n_ptr))
         ALLOCATE (spname(n_ptr))
         DO ip = 1, n_ptr
            CALL section_vals_val_get(kpset, "SPECIAL_POINT", i_rep_val=ip, c_vals=strptr)
            IF (SIZE(strptr(:), 1) == 4) THEN
               spname(ip) = strptr(1)
               DO i = 1, 3
                  CALL read_float_object(strptr(i + 1), kpptr(i), error_message)
                  IF (LEN_TRIM(error_message) > 0) CPABORT(TRIM(error_message))
               END DO
            ELSE IF (SIZE(strptr(:), 1) == 3) THEN
               spname(ip) = "not specified"
               DO i = 1, 3
                  CALL read_float_object(strptr(i), kpptr(i), error_message)
                  IF (LEN_TRIM(error_message) > 0) CPABORT(TRIM(error_message))
               END DO
            ELSE
               CPABORT("Input SPECIAL_POINT invalid")
            END IF
            SELECT CASE (ustr)
            CASE ("B_VECTOR")
               kspecial(1:3, ip) = kpptr(1:3)
            CASE ("CART_ANGSTROM")
               kspecial(1:3, ip) = (kpptr(1)*cart_hmat(1, 1:3) + &
                                    kpptr(2)*cart_hmat(2, 1:3) + &
                                    kpptr(3)*cart_hmat(3, 1:3))/twopi*angstrom
            CASE ("CART_BOHR")
               kspecial(1:3, ip) = (kpptr(1)*cart_hmat(1, 1:3) + &
                                    kpptr(2)*cart_hmat(2, 1:3) + &
                                    kpptr(3)*cart_hmat(3, 1:3))/twopi
            CASE DEFAULT
               CPABORT("Unknown unit <"//TRIM(ustr)//"> specified for k-point definition")
            END SELECT
         END DO
         nkp = (n_ptr - 1)*npline + 1
         CPASSERT(nkp >= 1)

         ! Initialize environment and calculate MOs
         ALLOCATE (xkp(3, nkp))
         ALLOCATE (special_pnts(nkp))
         special_pnts(:) = ""
         xkp(1:3, 1) = kspecial(1:3, 1)
         ikk = 1
         special_pnts(ikk) = spname(1)
         DO ik = 2, n_ptr
            DO ip = 1, npline
               ikk = ikk + 1
               xkp(1:3, ikk) = kspecial(1:3, ik - 1) + &
                               REAL(ip, KIND=dp)/REAL(npline, KIND=dp)* &
                               (kspecial(1:3, ik) - kspecial(1:3, ik - 1))
            END DO
            special_pnts(ikk) = spname(ik)
         END DO
         DEALLOCATE (spname, kspecial)
      ELSE IF (explicit_kpnts) THEN
         CALL get_qs_env(qs_env, particle_set=particle_set, cell=cell)
         CALL get_cell(cell, h=hmat)
         NULLIFY (kpoint_work)
         CALL kpoint_create(kpoint_work)
         CALL read_kpoint_section(kpoint_work, kpnts, hmat, cell)
         CALL kpoint_initialize(kpoint_work, particle_set, cell)
         nkp = kpoint_work%nkp
         ALLOCATE (xkp(3, nkp))
         ALLOCATE (special_pnts(nkp))
         special_pnts(:) = ""
         xkp(1:3, :) = kpoint_work%xkp(1:3, :)
         CALL kpoint_release(kpoint_work)
      ELSE
         ! use k-point mesh from DFT calculation
         CALL get_qs_env(qs_env, kpoints=kpoint_work)
         nkp = kpoint_work%nkp
         nkp = kpoint_work%nkp
         ALLOCATE (xkp(3, nkp))
         ALLOCATE (special_pnts(nkp))
         special_pnts(:) = ""
         xkp(1:3, :) = kpoint_work%xkp(1:3, :)
      END IF
      CALL timestop(handle)

   END SUBROUTINE get_xkp_for_dipole_calc
! **************************************************************************************************
!> \brief Calculate local moment matrix for a periodic system for all image cells
!> \param qs_env ...
!> \param moments_rs_img ...
!> \param rcc ...
!> \param sab_ext ...
!> \author Shridhar Shanbhag
! **************************************************************************************************
   SUBROUTINE build_local_moment_matrix_rs_img(qs_env, moments_rs_img, rcc, sab_ext)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: moments_rs_img
      REAL(KIND=dp), DIMENSION(3), OPTIONAL              :: rcc
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: sab_ext

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_local_moment_matrix_rs_img'

      INTEGER                                            :: handle, i_dir, iatom, ic, ikind, iset, &
                                                            j, jatom, jkind, jset, ldsa, ldsb, &
                                                            ldwork, ncoa, ncob, nimg, nkind, &
                                                            nseta, nsetb, nsize, sgfa, sgfb
      INTEGER, DIMENSION(3)                              :: icell
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: found
      REAL(dp), DIMENSION(3)                             :: ra, rab, rac, rb, rbc, rc
      REAL(dp), DIMENSION(:, :), POINTER                 :: dblock, work
      REAL(dp), DIMENSION(:, :, :), POINTER              :: dipab
      REAL(KIND=dp)                                      :: dab
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_kp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_list
      TYPE(gto_basis_set_type), POINTER                  :: basis_set, basis_set_a, basis_set_b
      TYPE(kpoint_type), POINTER                         :: kpoints_all
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_all
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, &
                      dft_control=dft_control, &
                      qs_kind_set=qs_kind_set, &
                      matrix_ks_kp=matrix_ks_kp, &
                      particle_set=particle_set, &
                      cell=cell, &
                      para_env=para_env)
      IF (PRESENT(sab_ext)) THEN
         sab_all => sab_ext
      ELSE
         CALL get_qs_env(qs_env=qs_env, &
                         sab_all=sab_all)
      END IF

      NULLIFY (kpoints_all)
      CALL kpoint_create(kpoints_all)
      CALL kpoint_init_cell_index(kpoints_all, sab_all, para_env, nimg)

      nkind = SIZE(qs_kind_set)
      ALLOCATE (basis_set_list(nkind))
      DO ikind = 1, nkind
         qs_kind => qs_kind_set(ikind)
         CALL get_qs_kind(qs_kind=qs_kind, basis_set=basis_set)
         IF (ASSOCIATED(basis_set)) THEN
            basis_set_list(ikind)%gto_basis_set => basis_set
         ELSE
            NULLIFY (basis_set_list(ikind)%gto_basis_set)
         END IF
      END DO

      rc(:) = 0._dp
      IF (PRESENT(rcc)) rc(:) = rcc(:)

      CALL get_particle_set(particle_set, qs_kind_set, basis=basis_set_list)
      CALL get_kpoint_info(kpoints_all, cell_to_index=cell_to_index, index_to_cell=index_to_cell)
      nsize = SIZE(index_to_cell, 2)
      CPASSERT(SIZE(moments_rs_img, 2) == nsize)
      DO i_dir = 1, 3
         DO j = 1, nsize
            ALLOCATE (moments_rs_img(i_dir, j)%matrix)
            CALL dbcsr_create(matrix=moments_rs_img(i_dir, j)%matrix, &
                              template=matrix_ks_kp(1, 1)%matrix, &
                              matrix_type=dbcsr_type_no_symmetry, &
                              name="DIPMAT")
            CALL cp_dbcsr_alloc_block_from_nbl(moments_rs_img(i_dir, j)%matrix, sab_all)
            CALL dbcsr_set(moments_rs_img(i_dir, j)%matrix, 0.0_dp)
         END DO
      END DO

      CALL get_qs_kind_set(qs_kind_set=qs_kind_set, maxco=ldwork)
      ALLOCATE (dipab(ldwork, ldwork, 3))
      ALLOCATE (work(ldwork, ldwork))

      CALL neighbor_list_iterator_create(nl_iterator, sab_all)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, ikind=ikind, jkind=jkind, &
                                iatom=iatom, jatom=jatom, r=rab, cell=icell)

         basis_set_a => basis_set_list(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_a)) CYCLE
         basis_set_b => basis_set_list(jkind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_b)) CYCLE
         ASSOCIATE ( &
            ! basis ikind
            first_sgfa => basis_set_a%first_sgf, &
            la_max => basis_set_a%lmax, &
            la_min => basis_set_a%lmin, &
            npgfa => basis_set_a%npgf, &
            nsgfa => basis_set_a%nsgf_set, &
            rpgfa => basis_set_a%pgf_radius, &
            set_radius_a => basis_set_a%set_radius, &
            sphi_a => basis_set_a%sphi, &
            zeta => basis_set_a%zet, &
            ! basis jkind, &
            first_sgfb => basis_set_b%first_sgf, &
            lb_max => basis_set_b%lmax, &
            lb_min => basis_set_b%lmin, &
            npgfb => basis_set_b%npgf, &
            nsgfb => basis_set_b%nsgf_set, &
            rpgfb => basis_set_b%pgf_radius, &
            set_radius_b => basis_set_b%set_radius, &
            sphi_b => basis_set_b%sphi, &
            zetb => basis_set_b%zet)

            nseta = basis_set_a%nset
            nsetb = basis_set_b%nset

            ldsa = SIZE(sphi_a, 1)
            ldsb = SIZE(sphi_b, 1)

            NULLIFY (dblock)

            ra = pbc(particle_set(iatom)%r(:), cell)
            rb(:) = ra(:) + rab(:)
            rac = ra - rc
            rbc = rb - rc
            dab = norm2(rab)

            ic = cell_to_index(icell(1), icell(2), icell(3))

            DO iset = 1, nseta

               ncoa = npgfa(iset)*ncoset(la_max(iset))
               sgfa = first_sgfa(1, iset)

               DO jset = 1, nsetb

                  IF (set_radius_a(iset) + set_radius_b(jset) < dab) CYCLE

                  ncob = npgfb(jset)*ncoset(lb_max(jset))
                  sgfb = first_sgfb(1, jset)

                  CALL moment(la_max(iset), npgfa(iset), zeta(:, iset), rpgfa(:, iset), la_min(iset), &
                              lb_max(jset), npgfb(jset), zetb(:, jset), rpgfb(:, jset), 1, &
                              rac, rbc, dipab)
                  DO i_dir = 1, 3
                     CALL dbcsr_get_block_p(matrix=moments_rs_img(i_dir, ic)%matrix, &
                                            row=iatom, col=jatom, BLOCK=dblock, found=found)
                     CPASSERT(found)
                     CALL dgemm("N", "N", ncoa, nsgfb(jset), ncob, &
                                1.0_dp, dipab(1, 1, i_dir), ldwork, &
                                sphi_b(1, sgfb), ldsb, 0.0_dp, work(1, 1), ldwork)

                     CALL dgemm("T", "N", nsgfa(iset), nsgfb(jset), ncoa, &
                                1.0_dp, sphi_a(1, sgfa), ldsa, &
                                work(1, 1), ldwork, 1.0_dp, dblock(sgfa, sgfb), SIZE(dblock, 1))
                  END DO
               END DO
            END DO
         END ASSOCIATE
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      CALL kpoint_release(kpoints_all)
      DEALLOCATE (dipab, work, basis_set_list)
      CALL timestop(handle)

   END SUBROUTINE build_local_moment_matrix_rs_img

! **************************************************************************************************
!> \brief Image-cell index covering the images of two kpoint environments and their mirrors -R.
!>        Needed when the SCF neighbor list reaches further than sab_all (e.g. with HFX), so
!>        that real-space matrices of both kinds can be replicated into one set of arrays.
!> \param kp_a first kpoint environment (cell index initialised)
!> \param kp_b second kpoint environment (cell index initialised)
!> \param index_to_cell union image list, dim (3, n_images); allocated here, caller deallocates
!> \param cell_to_index mapping of cell coordinates to the union image index (0 = not present);
!>        allocated here, caller deallocates
!> \author Shridhar Shanbhag
! **************************************************************************************************
   SUBROUTINE get_cell_index_union(kp_a, kp_b, index_to_cell, cell_to_index)
      TYPE(kpoint_type), POINTER                         :: kp_a, kp_b
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index

      INTEGER                                            :: i, ic, isgn, n
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: list
      INTEGER, DIMENSION(3)                              :: cell, itm
      INTEGER, DIMENSION(:, :), POINTER                  :: itc_a, itc_b

      NULLIFY (itc_a, itc_b)
      CALL get_kpoint_info(kp_a, index_to_cell=itc_a)
      CALL get_kpoint_info(kp_b, index_to_cell=itc_b)
      CPASSERT(ASSOCIATED(itc_a))
      CPASSERT(ASSOCIATED(itc_b))

      DO i = 1, 3
         itm(i) = MAX(MAXVAL(ABS(itc_a(i, :))), MAXVAL(ABS(itc_b(i, :))))
      END DO
      ALLOCATE (cell_to_index(-itm(1):itm(1), -itm(2):itm(2), -itm(3):itm(3)))
      cell_to_index(:, :, :) = 0
      ALLOCATE (list(3, 2*(SIZE(itc_a, 2) + SIZE(itc_b, 2))))

      ! the images of kp_a keep their order, so index i of kp_a is index i of the union
      n = 0
      DO isgn = 1, -1, -2
         DO ic = 1, SIZE(itc_a, 2)
            cell(:) = isgn*itc_a(:, ic)
            IF (cell_to_index(cell(1), cell(2), cell(3)) /= 0) CYCLE
            n = n + 1
            cell_to_index(cell(1), cell(2), cell(3)) = n
            list(:, n) = cell(:)
         END DO
      END DO
      DO isgn = 1, -1, -2
         DO ic = 1, SIZE(itc_b, 2)
            cell(:) = isgn*itc_b(:, ic)
            IF (cell_to_index(cell(1), cell(2), cell(3)) /= 0) CYCLE
            n = n + 1
            cell_to_index(cell(1), cell(2), cell(3)) = n
            list(:, n) = cell(:)
         END DO
      END DO

      ALLOCATE (index_to_cell(3, n))
      index_to_cell(:, :) = list(:, 1:n)
      DEALLOCATE (list)

   END SUBROUTINE get_cell_index_union

! **************************************************************************************************
!> \brief Calculate interband k-point dipole moments d_nm(k) = i<u_n|∇_k|u_m>, Berry curvature,
!>        momentum and band energies for a periodic system for k-points
!> \param qs_env ...
!> \param xkp list of kpoints
!> \param dipole ...
!> \param rcc coordinates about which to calculate the dipole
!> \param berry_c berry curvature calculated using Ω^γ_n = -Σ_{m≠n} 2*Im[d^α_nm d^β_mn]
!> \param momentum ...
!> \param energy ...
!> \param do_parallel option to distribute the result in dipole across different MPI ranks
!> \param do_hfx_opt ...
!> \author Shridhar Shanbhag
! **************************************************************************************************
   SUBROUTINE qs_moment_kpoints_deep(qs_env, xkp, dipole, rcc, berry_c, momentum, energy, &
                                     do_parallel, do_hfx_opt)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: xkp
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :), OPTIONAL              :: dipole
      REAL(KIND=dp), DIMENSION(3), OPTIONAL              :: rcc
      REAL(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :), OPTIONAL                 :: berry_c
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :), OPTIONAL              :: momentum
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         OPTIONAL                                        :: energy
      LOGICAL, OPTIONAL                                  :: do_parallel, do_hfx_opt

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_moment_kpoints_deep'
      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-10_dp

      COMPLEX(KIND=dp)                                   :: phase, tmp_max
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: C_dH_C, C_dS_C, C_k, CDC, D_k, dH_dk_i, &
                                                            dS_dk_i, H_k, S_k
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: dip, mom
      INTEGER                                            :: handle, i_dir, ikp, ispin, m, mepos, mu, &
                                                            n, n_img_all, n_img_mom, n_img_scf, &
                                                            nao, nkp, nspin, num_copy, num_pe
      INTEGER, DIMENSION(3)                              :: periodic
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell_all, index_to_cell_mom
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index_all
      LOGICAL                                            :: calc_bc, calc_dipole, calc_energy, &
                                                            calc_momentum, do_hfx, my_do_parallel
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvals
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: bc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: D_rs, H_rs, S_rs
      REAL(KIND=dp), DIMENSION(3)                        :: my_rcc
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_kp, matrix_s_kp, moments_rs_img
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints_all, kpoints_scf
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_all

      CALL timeset(routineN, handle)
      calc_dipole = PRESENT(dipole)
      calc_bc = PRESENT(berry_c)
      calc_momentum = PRESENT(momentum)
      calc_energy = PRESENT(energy)
      my_do_parallel = .FALSE.
      my_rcc = 0.0_dp
      IF (PRESENT(do_parallel)) my_do_parallel = do_parallel
      IF (PRESENT(rcc)) my_rcc = rcc

      CALL get_qs_env(qs_env, &
                      matrix_ks_kp=matrix_ks_kp, &
                      matrix_s_kp=matrix_s_kp, &
                      sab_all=sab_all, &
                      cell=cell, &
                      kpoints=kpoints_scf, &
                      para_env=para_env, &
                      dft_control=dft_control, &
                      mos=mos)
      do_hfx = .FALSE.
      IF (PRESENT(do_hfx_opt)) THEN
         do_hfx = do_hfx_opt
         IF (do_hfx) THEN
            CALL get_qs_env(qs_env, sab_kp_nosym=sab_all)
         END IF
      END IF

      CALL get_mo_set(mo_set=mos(1), nao=nao)
      CALL get_cell(cell=cell, h=hmat, periodic=periodic)
      nspin = SIZE(matrix_ks_kp, 1)
      nkp = SIZE(xkp, 2)

      ! create kpoint environment kpoints_all which contains all neighbor cells R of sab_all
      ! (the images of the dipole operator) without considering any lattice symmetry
      NULLIFY (kpoints_all, index_to_cell_mom)
      CALL kpoint_create(kpoints_all)
      CALL kpoint_init_cell_index(kpoints_all, sab_all, para_env, n_img_scf)
      CALL get_kpoint_info(kpoints_all, index_to_cell=index_to_cell_mom)
      n_img_mom = SIZE(index_to_cell_mom, 2)

      ! The SCF neighbor list (e.g. extended for HFX) can contain images not in sab_all, so the
      ! arrays S_rs, H_rs, D_rs are indexed by the union of both image sets (incl. mirrors -R)
      CALL get_cell_index_union(kpoints_all, kpoints_scf, index_to_cell_all, cell_to_index_all)
      n_img_all = SIZE(index_to_cell_all, 2)

      NULLIFY (moments_rs_img)
      CALL dbcsr_allocate_matrix_set(moments_rs_img, 3, n_img_mom)
      ! D_μ,ν = <φ_μ|r|φ_ν>
      IF (do_hfx) THEN
         CALL build_local_moment_matrix_rs_img(qs_env, moments_rs_img, rcc=my_rcc, sab_ext=sab_all)
      ELSE
         CALL build_local_moment_matrix_rs_img(qs_env, moments_rs_img, rcc=my_rcc)
      END IF

      ALLOCATE (S_rs(1, nao, nao, n_img_all), H_rs(nspin, nao, nao, n_img_all), source=0.0_dp)
      ALLOCATE (D_rs(3, nao, nao, n_img_all), source=0.0_dp)

      ! Convert real-space dbcsr matrices into arrays
      CALL replicate_rs_matrices(matrix_s_kp, kpoints_scf, S_rs, cell_to_index_all)
      CALL replicate_rs_matrices(matrix_ks_kp, kpoints_scf, H_rs, cell_to_index_all)
      CALL replicate_rs_matrices(moments_rs_img, kpoints_all, D_rs, cell_to_index_all)

      mepos = 0
      num_pe = 1
      num_copy = nkp
      IF (my_do_parallel) THEN
         mepos = para_env%mepos
         num_pe = para_env%num_pe
         num_copy = CEILING(REAL(nkp)/num_pe)
      END IF

      IF (calc_dipole) ALLOCATE (dipole(nspin, num_copy, 3, nao, nao), source=z_zero)
      IF (calc_bc) ALLOCATE (berry_c(nspin, num_copy, 3, nao), source=0.0_dp)
      IF (calc_momentum) ALLOCATE (momentum(nspin, num_copy, 3, nao, nao), source=z_zero)
      IF (calc_energy) ALLOCATE (energy(nspin, num_copy, nao), source=0.0_dp)

!$OMP PARALLEL DEFAULT(NONE) PRIVATE(ikp, S_k, H_k, eigenvals, C_k, ispin, n, m, &
!$OMP i_dir, dS_dk_i, dH_dk_i, D_k, dip, bc, mom, C_dS_C, C_dH_C, CDC, tmp_max, phase) &
!$OMP SHARED(num_pe, mepos, dipole, berry_c, momentum, energy, nao, nspin, periodic, nkp, &
!$OMP xkp, S_rs, H_rs, D_rs, index_to_cell_all, hmat, calc_dipole, calc_bc, calc_momentum, calc_energy)
      ALLOCATE (dS_dk_i(nao, nao), C_dS_C(nao, nao), dH_dk_i(nao, nao), C_dH_C(nao, nao), source=z_zero)
      ALLOCATE (CDC(nao, nao), S_k(nao, nao), H_k(nao, nao), source=z_zero)
      ALLOCATE (C_k(nao, nao), D_k(nao, nao), source=z_zero)
      ALLOCATE (eigenvals(nao), source=0.0_dp)
      IF (calc_dipole .OR. calc_bc) ALLOCATE (dip(3, nao, nao), source=z_zero)
      IF (calc_bc) ALLOCATE (bc(3, nao), source=0.0_dp)
      IF (calc_momentum) ALLOCATE (mom(3, nao, nao), source=z_zero)
!$OMP DO COLLAPSE(2)
      DO ispin = 1, nspin
         DO ikp = 1, nkp
            IF (MOD(ikp - 1, num_pe) /= mepos) CYCLE

            ! S^R -> S(k), H^R -> H(k)
            S_k = 0
            H_k = 0
            CALL rs_to_kp(S_rs(1, :, :, :), S_k, index_to_cell_all, xkp(:, ikp))
            CALL rs_to_kp(H_rs(ispin, :, :, :), H_k, index_to_cell_all, xkp(:, ikp))

            ! Diagonalize H(k)C(k) = S(k)C(k)ε(k)
            CALL geeig_right(H_k, S_k, eigenvals, C_k)

            ! To have a smooth complex phase of C(k) as function of k, for every n, we force
            ! the largest C_μ,n(k) to be real.
            ! This is important to have a continuous dipole moment d_nm(k) as a function of k
            DO n = 1, nao
               tmp_max = C_k(1, n)
               DO mu = 1, nao
                  IF (ABS(C_k(mu, n)) < ABS(tmp_max)) CYCLE
                  tmp_max = C_k(mu, n)
               END DO
               phase = tmp_max/ABS(tmp_max)
               C_k(:, n) = C_k(:, n)/phase
            END DO

            ! reset per k-point/spin: degenerate pairs are skipped below and must not keep
            ! values from a previous iteration
            IF (calc_dipole .OR. calc_bc) dip = z_zero
            IF (calc_momentum) mom = z_zero

            DO i_dir = 1, 3 ! d^x, d^y, d^z

               IF (periodic(i_dir) == 0) CYCLE
               ! ∇ S(k) = Σ_R iR S^R e^(ikR), ∇ H(k) = Σ_R iR H^R e^(ikR)
               CALL rs_to_kp(S_rs(1, :, :, :), dS_dk_i, index_to_cell_all, xkp(:, ikp), i_dir, hmat)
               CALL rs_to_kp(H_rs(ispin, :, :, :), dH_dk_i, index_to_cell_all, xkp(:, ikp), i_dir, hmat)

               ! Σ_R D^R e^(ikR) = D(k), D_μ,ν = <φ_μ|r|φ_ν>
               CALL rs_to_kp(D_rs(i_dir, :, :, :), D_k(:, :), index_to_cell_all, xkp(:, ikp))

               ! Basis transform to Kohn-Sham basis: (C^H) ∇ S C, (C^H) ∇ H C, (C^H) D C
               CALL gemm_square(C_k, 'C', dS_dk_i, 'N', C_k, 'N', C_dS_C)
               CALL gemm_square(C_k, 'C', dH_dk_i, 'N', C_k, 'N', C_dH_C)
               CALL gemm_square(C_k, 'C', D_k, 'N', C_k, 'N', CDC)

               ! Compute the dipole (n ≠ m)
               !    d_nm (k) = - i/(ε_n - ε_m) [ C^† dH(k)/dk C ]_nm
               !               + i ε_n/(ε_n - ε_m) [ C^† dS(k)/dk C ]_nm + [ C^†D(k)C ]_nm
               ! and the momentum
               !    p_nm = <ψ_n|-iħ∇_r|ψ_m> = <u_n|(ħk - iħ∇_r)|u_m>
               !         = i d_nm (ε_n - ε_m) + ∇_k ε_n δ_nm
               !         = [ C^† dH(k)/dk C ]_nm - ε_n [ C^† dS(k)/dk C ]_nm
               !           + i (ε_n - ε_m) [ (C^H)D(k)C ]_nm
               DO n = 1, nao
                  DO m = 1, nao
                     IF (n == m) THEN
                        ! diagonal elements of the dipole would need to be computed from
                        ! a numerical k-derivative which is not implemented
                        IF (calc_momentum) THEN
                           mom(i_dir, n, n) = DBLE(C_dH_C(n, n)) - DBLE(eigenvals(n)*C_dS_C(n, n))
                        END IF
                     ELSE
                        IF ((calc_dipole .OR. calc_bc) .AND. (ABS(eigenvals(n) - eigenvals(m)) >= eps_degenerate)) THEN
                           dip(i_dir, n, m) = -gaussi*C_dH_C(n, m)/(eigenvals(n) - eigenvals(m)) &
                                              + gaussi*eigenvals(n)*C_dS_C(n, m)/(eigenvals(n) - eigenvals(m)) &
                                              + CDC(n, m)
                        END IF
                        IF (calc_momentum) THEN
                           mom(i_dir, n, m) = C_dH_C(n, m) - eigenvals(n)*C_dS_C(n, m) &
                                              + gaussi*CDC(n, m)*(eigenvals(n) - eigenvals(m))
                        END IF
                     END IF
                  END DO
               END DO
            END DO
            ! Compute the Berry curvature from the dipoles
            ! Ω^γ_n = -Σ_{m≠n} 2*Im[d^α_nm d^β_mn], where (α, β, γ) are cyclic in {x, y, z}
            IF (calc_bc) THEN
               bc = 0.0_dp
               DO i_dir = 1, 3
                  DO n = 1, nao
                     DO m = 1, nao
                        IF (n == m) CYCLE
                        bc(i_dir, n) = bc(i_dir, n) &
                                       - 2*AIMAG(dip(1 + MOD(i_dir, 3), n, m)*dip(1 + MOD(i_dir + 1, 3), m, n))
                     END DO
                  END DO
               END DO
            END IF
            ! Store the dipoles, momentum, berry curvature and energies for each MPI rank
            IF (calc_dipole) dipole(ispin, CEILING(REAL(ikp)/num_pe), :, :, :) = dip(:, :, :)
            IF (calc_momentum) momentum(ispin, CEILING(REAL(ikp)/num_pe), :, :, :) = mom(:, :, :)
            IF (calc_bc) berry_c(ispin, CEILING(REAL(ikp)/num_pe), :, :) = bc(:, :)
            IF (calc_energy) energy(ispin, CEILING(REAL(ikp)/num_pe), :) = eigenvals(:)
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (dS_dk_i, C_dS_C, dH_dk_i, C_dH_C, CDC, S_k, H_k, C_k, D_k, eigenvals)
      IF (calc_dipole .OR. calc_bc) DEALLOCATE (dip)
      IF (calc_bc) DEALLOCATE (bc)
      IF (calc_momentum) DEALLOCATE (mom)
!$OMP END PARALLEL
      DEALLOCATE (S_rs, H_rs, D_rs)
      DEALLOCATE (index_to_cell_all, cell_to_index_all)
      CALL dbcsr_deallocate_matrix_set(moments_rs_img)
      CALL kpoint_release(kpoints_all)
      CALL timestop(handle)
   END SUBROUTINE qs_moment_kpoints_deep

! **************************************************************************************************
!> \brief Add the spin-orbit coupling operator V^SOC(k) = sigma . V(k) (or its k-derivative) to a
!>        2*nao spinor matrix. The real-space components VSOC_rs store V^SOC without the imaginary
!>        unit (real, antisymmetric), so the physical Hermitian component is W_c = i*V_c(k). The
!>        Pauli placement mirrors H_KS_spinor_kp in post_scf_bandstructure_utils.F:
!>        uu += W_z ; dd += -W_z ; ud += W_x + i*W_y ; du += W_x - i*W_y.
!> \param mat_spinor 2*nao spinor matrix to be updated in place
!> \param VSOC_rs real-space SOC images, dim (3=xyz, nao, nao, n_img)
!> \param index_to_cell image-cell coordinates
!> \param xkp k-point
!> \param nao number of atomic orbitals (block size)
!> \param deriv_direction optional cartesian direction for the k-derivative of V^SOC
!> \param hmat cell matrix, required for the derivative
!> \author Shridhar Shanbhag
! **************************************************************************************************
   SUBROUTINE add_VSOC_to_spinor(mat_spinor, VSOC_rs, index_to_cell, xkp, nao, &
                                 deriv_direction, hmat)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: mat_spinor
      REAL(KIND=dp), DIMENSION(:, :, :, :), INTENT(IN)   :: VSOC_rs
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      INTEGER, INTENT(IN)                                :: nao
      INTEGER, INTENT(IN), OPTIONAL                      :: deriv_direction
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN), &
         OPTIONAL                                        :: hmat

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: Vx, Vy, Vz
      INTEGER                                            :: s

      s = nao + 1
      ALLOCATE (Vx(nao, nao), Vy(nao, nao), Vz(nao, nao), source=z_zero)

      IF (PRESENT(deriv_direction)) THEN
         CALL rs_to_kp(VSOC_rs(1, :, :, :), Vx, index_to_cell, xkp, deriv_direction, hmat)
         CALL rs_to_kp(VSOC_rs(2, :, :, :), Vy, index_to_cell, xkp, deriv_direction, hmat)
         CALL rs_to_kp(VSOC_rs(3, :, :, :), Vz, index_to_cell, xkp, deriv_direction, hmat)
      ELSE
         CALL rs_to_kp(VSOC_rs(1, :, :, :), Vx, index_to_cell, xkp)
         CALL rs_to_kp(VSOC_rs(2, :, :, :), Vy, index_to_cell, xkp)
         CALL rs_to_kp(VSOC_rs(3, :, :, :), Vz, index_to_cell, xkp)
      END IF

      ! physical component operators W_c = i * V_c (VSOC_rs stores V without the imaginary unit)
      Vx(:, :) = gaussi*Vx(:, :)
      Vy(:, :) = gaussi*Vy(:, :)
      Vz(:, :) = gaussi*Vz(:, :)

      mat_spinor(1:nao, 1:nao) = mat_spinor(1:nao, 1:nao) + Vz(:, :)
      mat_spinor(s:2*nao, s:2*nao) = mat_spinor(s:2*nao, s:2*nao) - Vz(:, :)
      mat_spinor(1:nao, s:2*nao) = mat_spinor(1:nao, s:2*nao) + Vx(:, :) + gaussi*Vy(:, :)
      mat_spinor(s:2*nao, 1:nao) = mat_spinor(s:2*nao, 1:nao) + Vx(:, :) - gaussi*Vy(:, :)

      DEALLOCATE (Vx, Vy, Vz)

   END SUBROUTINE add_VSOC_to_spinor

! **************************************************************************************************
!> \brief Calculate interband k-point dipole moments d_nm(k) = i<u_n|∇_k|u_m>, Berry curvature,
!>        momentum and band energies for a periodic system for k-points with spin-orbit coupling
!>        (SOC) in the 2*nao spinor basis, via the length-gauge sum rule.
!>        SOC enters both the Hamiltonian and the velocity operator (the k-derivative of V^SOC is
!>        included). Mirrors qs_moment_kpoints_deep but promoted to spinor space; the two spin
!>        channels are merged into 2*nao spinor bands (returned with spin dimension 1).
!> \param qs_env ...
!> \param xkp k-points at which the dipoles are evaluated
!> \param dipole optional output dipoles, dim (1, k copy, 3, 2*nao, 2*nao)
!> \param rcc reference point for the local dipole operator (interband dipoles are origin-independent)
!> \param berry_c optional SOC Berry curvature, dim (1, k copy, 3, 2*nao)
!> \param momentum optional SOC momentum matrix elements p_nm, dim (1, k copy, 3, 2*nao, 2*nao)
!> \param energy optional spinor band energies, dim (1, k copy, 2*nao)
!> \param do_parallel distribute k-points over MPI ranks
!> \author Shridhar Shanbhag
! **************************************************************************************************
   SUBROUTINE qs_moment_kpoints_deep_soc(qs_env, xkp, dipole, rcc, berry_c, momentum, energy, do_parallel)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: xkp
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :), OPTIONAL              :: dipole
      REAL(KIND=dp), DIMENSION(3), OPTIONAL              :: rcc
      REAL(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :), OPTIONAL                 :: berry_c
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :), OPTIONAL              :: momentum
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         OPTIONAL                                        :: energy
      LOGICAL, OPTIONAL                                  :: do_parallel

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_moment_kpoints_deep_soc'
      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-10_dp

      COMPLEX(KIND=dp)                                   :: phase, tmp_max
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: D2, D_k, dH2, dHd_k, dHu_k, dS2, dS_k, &
                                                            H2, Hd_k, Hu_k, S2, S_k, W, WD2W, &
                                                            WdH2W, WdS2W
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: dip, mom
      INTEGER                                            :: handle, i_dir, ikp, m, mepos, mu, n, &
                                                            n_img_all, n_img_mom, nao, nao2, nimg, &
                                                            nkp, nspin, num_copy, num_pe, s
      INTEGER, DIMENSION(3)                              :: periodic
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell_all, index_to_cell_mom
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index_all
      LOGICAL                                            :: calc_bc, calc_dipole, calc_energy, &
                                                            calc_momentum, my_do_parallel
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvals
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: bc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: D_rs, H_rs, S_rs, VSOC_rs
      REAL(KIND=dp), DIMENSION(3)                        :: my_rcc
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_V_SOC_xyz, matrix_ks_kp, &
                                                            matrix_s_kp, moments_rs_img
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints_all, kpoints_scf
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_all

      CALL timeset(routineN, handle)
      calc_dipole = PRESENT(dipole)
      calc_bc = PRESENT(berry_c)
      calc_momentum = PRESENT(momentum)
      calc_energy = PRESENT(energy)
      my_do_parallel = .FALSE.
      my_rcc = 0.0_dp
      IF (PRESENT(do_parallel)) my_do_parallel = do_parallel
      IF (PRESENT(rcc)) my_rcc = rcc

      NULLIFY (cell, cell_to_index_all, dft_control, index_to_cell_all, index_to_cell_mom, kpoints_all, &
               kpoints_scf, mat_V_SOC_xyz, matrix_ks_kp, matrix_s_kp, moments_rs_img, mos, &
               para_env, sab_all)

      CALL get_qs_env(qs_env, &
                      matrix_ks_kp=matrix_ks_kp, &
                      matrix_s_kp=matrix_s_kp, &
                      sab_all=sab_all, &
                      cell=cell, &
                      kpoints=kpoints_scf, &
                      para_env=para_env, &
                      dft_control=dft_control, &
                      mos=mos)

      CALL get_mo_set(mo_set=mos(1), nao=nao)
      CALL get_cell(cell=cell, h=hmat, periodic=periodic)
      nspin = SIZE(matrix_ks_kp, 1)
      nkp = SIZE(xkp, 2)
      nao2 = 2*nao
      s = nao + 1

      ! create kpoint environment kpoints_all which contains all neighbor cells R of sab_all
      ! (the images of the dipole operator)
      CALL kpoint_create(kpoints_all)
      CALL kpoint_init_cell_index(kpoints_all, sab_all, para_env, nimg)
      CALL get_kpoint_info(kpoints_all, index_to_cell=index_to_cell_mom)
      n_img_mom = SIZE(index_to_cell_mom, 2)

      ! The SCF neighbor list (e.g. extended for HFX) can contain images not in sab_all, so the
      ! arrays S_rs, H_rs, D_rs, VSOC_rs are indexed by the union of both image sets (incl. -R)
      CALL get_cell_index_union(kpoints_all, kpoints_scf, index_to_cell_all, cell_to_index_all)
      n_img_all = SIZE(index_to_cell_all, 2)

      NULLIFY (moments_rs_img)
      CALL dbcsr_allocate_matrix_set(moments_rs_img, 3, n_img_mom)
      ! D_mu,nu = <phi_mu|r|phi_nu>
      CALL build_local_moment_matrix_rs_img(qs_env, moments_rs_img, rcc=my_rcc)

      ! Real-space SOC operator V^SOC_c^R (c=x,y,z), stored real and antisymmetric on sab_orb.
      ! Aborts inside if the atoms carry no pseudopotential SOC parameters.
      CALL V_SOC_xyz_from_pseudopotential(qs_env, mat_V_SOC_xyz)

      ALLOCATE (S_rs(1, nao, nao, n_img_all), H_rs(nspin, nao, nao, n_img_all), source=0.0_dp)
      ALLOCATE (D_rs(3, nao, nao, n_img_all), VSOC_rs(3, nao, nao, n_img_all), source=0.0_dp)

      ! Convert real-space dbcsr matrices into arrays (S/H on the SCF kpoints, D on kpoints_all)
      CALL replicate_rs_matrices(matrix_s_kp, kpoints_scf, S_rs, cell_to_index_all)
      CALL replicate_rs_matrices(matrix_ks_kp, kpoints_scf, H_rs, cell_to_index_all)
      CALL replicate_rs_matrices(moments_rs_img, kpoints_all, D_rs, cell_to_index_all)
      CALL replicate_rs_matrices(mat_V_SOC_xyz, kpoints_scf, VSOC_rs, cell_to_index_all)

      mepos = 0
      num_pe = 1
      num_copy = nkp
      IF (my_do_parallel) THEN
         mepos = para_env%mepos
         num_pe = para_env%num_pe
         num_copy = CEILING(REAL(nkp)/num_pe)
      END IF

      IF (calc_dipole) ALLOCATE (dipole(1, num_copy, 3, nao2, nao2), source=z_zero)
      IF (calc_bc) ALLOCATE (berry_c(1, num_copy, 3, nao2), source=0.0_dp)
      IF (calc_momentum) ALLOCATE (momentum(1, num_copy, 3, nao2, nao2), source=z_zero)
      IF (calc_energy) ALLOCATE (energy(1, num_copy, nao2), source=0.0_dp)

!$OMP PARALLEL DEFAULT(NONE) PRIVATE(ikp, i_dir, n, m, mu, tmp_max, phase, eigenvals, &
!$OMP S_k, Hu_k, Hd_k, D_k, dS_k, dHu_k, dHd_k, S2, H2, D2, dS2, dH2, W, &
!$OMP WdH2W, WdS2W, WD2W, dip, bc, mom) &
!$OMP SHARED(num_pe, mepos, dipole, berry_c, momentum, energy, nao, nao2, s, nspin, periodic, &
!$OMP nkp, xkp, S_rs, H_rs, D_rs, VSOC_rs, index_to_cell_all, hmat, calc_dipole, calc_bc, &
!$OMP calc_momentum, calc_energy)
      ALLOCATE (S_k(nao, nao), Hu_k(nao, nao), Hd_k(nao, nao), D_k(nao, nao), source=z_zero)
      ALLOCATE (dS_k(nao, nao), dHu_k(nao, nao), dHd_k(nao, nao), source=z_zero)
      ALLOCATE (S2(nao2, nao2), H2(nao2, nao2), D2(nao2, nao2), dS2(nao2, nao2), &
                dH2(nao2, nao2), W(nao2, nao2), source=z_zero)
      ALLOCATE (WdH2W(nao2, nao2), WdS2W(nao2, nao2), WD2W(nao2, nao2), source=z_zero)
      ALLOCATE (eigenvals(nao2), source=0.0_dp)
      IF (calc_dipole .OR. calc_bc) ALLOCATE (dip(3, nao2, nao2), source=z_zero)
      IF (calc_bc) ALLOCATE (bc(3, nao2), source=0.0_dp)
      IF (calc_momentum) ALLOCATE (mom(3, nao2, nao2), source=z_zero)
!$OMP DO
      DO ikp = 1, nkp
         IF (MOD(ikp - 1, num_pe) /= mepos) CYCLE

         ! S(k), H_up(k), H_dn(k)
         CALL rs_to_kp(S_rs(1, :, :, :), S_k, index_to_cell_all, xkp(:, ikp))
         CALL rs_to_kp(H_rs(1, :, :, :), Hu_k, index_to_cell_all, xkp(:, ikp))
         CALL rs_to_kp(H_rs(nspin, :, :, :), Hd_k, index_to_cell_all, xkp(:, ikp))

         ! spinor overlap S2 = blockdiag(S, S)
         S2 = z_zero
         S2(1:nao, 1:nao) = S_k(:, :)
         S2(s:nao2, s:nao2) = S_k(:, :)

         ! spinor Hamiltonian H2 = blockdiag(H_up, H_dn) + V^SOC(k)
         H2 = z_zero
         H2(1:nao, 1:nao) = Hu_k(:, :)
         H2(s:nao2, s:nao2) = Hd_k(:, :)
         CALL add_VSOC_to_spinor(H2, VSOC_rs, index_to_cell_all, xkp(:, ikp), nao)

         ! Diagonalize H2 W = S2 W E  ->  spinor bands and AO-spinor eigenvectors
         CALL geeig_right(H2, S2, eigenvals, W)

         ! To have a smooth complex phase of C(k) as function of k, for every n, we force
         ! the largest C_μ,n(k) to be real.
         ! This is important to have a continuous dipole moment d_nm(k) as a function of k
         DO n = 1, nao2
            tmp_max = W(1, n)
            DO mu = 1, nao2
               IF (ABS(W(mu, n)) < ABS(tmp_max)) CYCLE
               tmp_max = W(mu, n)
            END DO
            phase = tmp_max/ABS(tmp_max)
            W(:, n) = W(:, n)/phase
         END DO

         IF (calc_dipole .OR. calc_bc) dip = z_zero
         IF (calc_momentum) mom = z_zero
         DO i_dir = 1, 3 ! d^x, d^y, d^z

            IF (periodic(i_dir) == 0) CYCLE

            ! spinor overlap derivative dS2 = blockdiag(grad S, grad S)
            CALL rs_to_kp(S_rs(1, :, :, :), dS_k, index_to_cell_all, xkp(:, ikp), i_dir, hmat)
            dS2 = z_zero
            dS2(1:nao, 1:nao) = dS_k(:, :)
            dS2(s:nao2, s:nao2) = dS_k(:, :)

            ! spinor Hamiltonian derivative dH2 = blockdiag(grad H_up, grad H_dn) + grad V^SOC
            CALL rs_to_kp(H_rs(1, :, :, :), dHu_k, index_to_cell_all, xkp(:, ikp), i_dir, hmat)
            CALL rs_to_kp(H_rs(nspin, :, :, :), dHd_k, index_to_cell_all, xkp(:, ikp), i_dir, hmat)
            dH2 = z_zero
            dH2(1:nao, 1:nao) = dHu_k(:, :)
            dH2(s:nao2, s:nao2) = dHd_k(:, :)
            CALL add_VSOC_to_spinor(dH2, VSOC_rs, index_to_cell_all, xkp(:, ikp), nao, i_dir, hmat)

            ! spinor dipole operator D2 = blockdiag(D(k), D(k))
            CALL rs_to_kp(D_rs(i_dir, :, :, :), D_k, index_to_cell_all, xkp(:, ikp))
            D2 = z_zero
            D2(1:nao, 1:nao) = D_k(:, :)
            D2(s:nao2, s:nao2) = D_k(:, :)

            ! Basis transform to the spinor eigenbasis: W^H (grad S) W, W^H (grad H) W, W^H D W
            CALL gemm_square(W, 'C', dH2, 'N', W, 'N', WdH2W)
            CALL gemm_square(W, 'C', dS2, 'N', W, 'N', WdS2W)
            CALL gemm_square(W, 'C', D2, 'N', W, 'N', WD2W)

            ! d_nm(k) = -i/(E_n-E_m)[W^H grad H W]_nm + i E_n/(E_n-E_m)[W^H grad S W]_nm + [W^H D W]_nm
            ! Degenerate spinor pairs (|E_n-E_m| < eps_degenerate, e.g. Kramers) are skipped for the
            ! dipole (and hence the Berry curvature): the length-gauge sum rule needs degenerate
            ! perturbation theory there. The momentum below is well defined and is still computed.
            ! Momentum (grad H includes grad V^SOC, i.e. the SOC part of the velocity):
            !    p_nm = i d_nm (E_n - E_m) + grad_k E_n delta_nm
            !         = [W^H grad H W]_nm - E_n [W^H grad S W]_nm + i (E_n - E_m) [W^H D W]_nm
            DO n = 1, nao2
               DO m = 1, nao2
                  IF (n == m) THEN
                     ! diagonal elements of the dipole would need to be computed from
                     ! a numerical k-derivative which is not implemented
                     IF (calc_momentum) THEN
                        mom(i_dir, n, n) = DBLE(WdH2W(n, n)) - DBLE(eigenvals(n)*WdS2W(n, n))
                     END IF
                  ELSE
                     IF ((calc_dipole .OR. calc_bc) .AND. (ABS(eigenvals(n) - eigenvals(m)) >= eps_degenerate)) THEN
                        dip(i_dir, n, m) = -gaussi*WdH2W(n, m)/(eigenvals(n) - eigenvals(m)) &
                                           + gaussi*eigenvals(n)*WdS2W(n, m)/(eigenvals(n) - eigenvals(m)) &
                                           + WD2W(n, m)
                     END IF
                     IF (calc_momentum) THEN
                        mom(i_dir, n, m) = WdH2W(n, m) - eigenvals(n)*WdS2W(n, m) &
                                           + gaussi*WD2W(n, m)*(eigenvals(n) - eigenvals(m))
                     END IF
                  END IF
               END DO
            END DO
         END DO

         ! Berry curvature Omega^gamma_n = -Sum_{m/=n} 2*Im[d^alpha_nm d^beta_mn], (alpha,beta,gamma) cyclic
         IF (calc_bc) THEN
            bc = 0.0_dp
            DO i_dir = 1, 3
               DO n = 1, nao2
                  DO m = 1, nao2
                     IF (n == m) CYCLE
                     bc(i_dir, n) = bc(i_dir, n) &
                                    - 2*AIMAG(dip(1 + MOD(i_dir, 3), n, m)*dip(1 + MOD(i_dir + 1, 3), m, n))
                  END DO
               END DO
            END DO
         END IF

         ! Store the dipoles, momentum, berry curvature and energies for each MPI rank
         IF (calc_dipole) dipole(1, CEILING(REAL(ikp)/num_pe), :, :, :) = dip(:, :, :)
         IF (calc_momentum) momentum(1, CEILING(REAL(ikp)/num_pe), :, :, :) = mom(:, :, :)
         IF (calc_bc) berry_c(1, CEILING(REAL(ikp)/num_pe), :, :) = bc(:, :)
         IF (calc_energy) energy(1, CEILING(REAL(ikp)/num_pe), :) = eigenvals(:)
      END DO
!$OMP END DO
      DEALLOCATE (S_k, Hu_k, Hd_k, D_k, dS_k, dHu_k, dHd_k, S2, H2, D2, dS2, dH2, W, &
                  WdH2W, WdS2W, WD2W, eigenvals)
      IF (calc_dipole .OR. calc_bc) DEALLOCATE (dip)
      IF (calc_bc) DEALLOCATE (bc)
      IF (calc_momentum) DEALLOCATE (mom)
!$OMP END PARALLEL
      DEALLOCATE (S_rs, H_rs, D_rs, VSOC_rs)
      DEALLOCATE (index_to_cell_all, cell_to_index_all)
      CALL dbcsr_deallocate_matrix_set(moments_rs_img)
      CALL dbcsr_deallocate_matrix_set(mat_V_SOC_xyz)
      CALL kpoint_release(kpoints_all)
      CALL timestop(handle)
   END SUBROUTINE qs_moment_kpoints_deep_soc

! **************************************************************************************************
!> \brief Calculates interband k-point dipoles in the existing SCF MO basis.
!> \param qs_env ...
!> \param dipole ...
!> \param rcc retained for interface compatibility; interband dipoles are origin independent
!> \param nmo_spin_out number of SCF MOs available for each spin
! **************************************************************************************************
   SUBROUTINE qs_moment_kpoints_scf_mos(qs_env, dipole, rcc, nmo_spin_out)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :)                        :: dipole
      REAL(KIND=dp), DIMENSION(3), OPTIONAL              :: rcc
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT), &
         OPTIONAL                                        :: nmo_spin_out

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_moment_kpoints_scf_mos'
      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-10_dp

      COMPLEX(KIND=dp)                                   :: moment_element
      INTEGER                                            :: handle, i_dir, ikp, ikp_local, ispin, m, &
                                                            n, nao, nkp, nmo, nspin
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: nmo_spin
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: my_kpgrp
      REAL(KIND=dp)                                      :: energy_diff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues_kp
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvals
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env_all
      TYPE(cp_cfm_type)                                  :: cfm_empty, cfm_mo_coeff_global, &
                                                            cfm_moment, cfm_operator, cfm_work
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff_source
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: fm_dummy, fm_mo_coeff_global, &
                                                            fm_operator_imag, fm_operator_real
      TYPE(cp_fm_type), POINTER                          :: fm_mo_coeff_source
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: overlap_deriv, overlap_deriv_xyz
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_p_type), DIMENSION(:), POINTER     :: kp_env
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_kp
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_inter_kp, para_env_kp
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_kp, sab_orb
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(rskp_prepared_transform_type)                 :: transform

      CALL timeset(routineN, handle)

      NULLIFY (blacs_env_all, cmo_coeff_source, dft_control, eigenvals, &
               fm_mo_coeff_source, &
               fm_struct, kp, kp_env, kpoints_scf, ks_env, mos_kp, &
               overlap_deriv, overlap_deriv_xyz, para_env, para_env_inter_kp, para_env_kp, sab_kp, sab_orb)
      IF (PRESENT(rcc)) THEN
         MARK_USED(rcc)
      END IF

      CALL get_qs_env(qs_env, dft_control=dft_control, kpoints=kpoints_scf, ks_env=ks_env, &
                      para_env=para_env, sab_orb=sab_orb)
      CPASSERT(ASSOCIATED(dft_control))
      CPASSERT(ASSOCIATED(kpoints_scf))
      CPASSERT(ASSOCIATED(ks_env))
      CPASSERT(ASSOCIATED(para_env))
      CPASSERT(ASSOCIATED(sab_orb))

      CALL get_kpoint_info(kpoints_scf, nkp=nkp, kp_range=kp_range, kp_env=kp_env, &
                           para_env_kp=para_env_kp, para_env_inter_kp=para_env_inter_kp, &
                           blacs_env_all=blacs_env_all, sab_nl=sab_kp)
      IF (kp_range(2) >= kp_range(1)) THEN
         CPASSERT(ASSOCIATED(kp_env))
      END IF
      CPASSERT(ASSOCIATED(para_env_kp))
      CPASSERT(ASSOCIATED(para_env_inter_kp))
      CPASSERT(ASSOCIATED(blacs_env_all))
      CPASSERT(ASSOCIATED(sab_kp))

      CALL build_overlap_matrix(ks_env, matrixkp_s=overlap_deriv, nderivative=1, &
                                basis_type_a="ORB", basis_type_b="ORB", sab_nl=sab_orb, &
                                ext_kpoints=kpoints_scf)

      nspin = dft_control%nspins
      CALL dbcsr_get_info(overlap_deriv(1, 1)%matrix, nfullrows_total=nao)
      ALLOCATE (nmo_spin(nspin), source=0)
      IF (kp_range(2) >= kp_range(1)) THEN
         kp => kp_env(1)%kpoint_env
         mos_kp => kp%mos
         CPASSERT(ASSOCIATED(mos_kp))
         DO ispin = 1, nspin
            CALL get_mo_set(mos_kp(ispin), nmo=nmo_spin(ispin))
         END DO
      END IF
      CALL para_env%max(nmo_spin)
      ALLOCATE (dipole(nspin, nkp, 3, MAXVAL(nmo_spin), MAXVAL(nmo_spin)), source=z_zero)
      IF (PRESENT(nmo_spin_out)) THEN
         ALLOCATE (nmo_spin_out(nspin))
         nmo_spin_out(:) = nmo_spin(:)
      END IF

      CPASSERT(SIZE(overlap_deriv, 1) >= 4)
      overlap_deriv_xyz => overlap_deriv(2:4, :)
      CALL cp_fm_struct_create(fm_struct, nrow_global=nao, ncol_global=nao, &
                               para_env=para_env, context=blacs_env_all)
      CALL rskp_transform_prepare(transform, overlap_deriv_xyz, [1, 2, 3], sab_kp, &
                                  kpoints_scf%cell_to_index, fm_struct, para_env, para_env_kp, &
                                  para_env_inter_kp, kpoints_scf%rskp_transform, kpoints_scf%xkp, &
                                  kpoints_scf%nkp_grid, kpoints_scf%kp_dist, mirror_sign=-1)
      CALL cp_fm_struct_release(fm_struct)

      DO ikp = 1, nkp
         my_kpgrp = (ikp >= kp_range(1) .AND. ikp <= kp_range(2))
         IF (my_kpgrp) THEN
            ikp_local = ikp - kp_range(1) + 1
            kp => kp_env(ikp_local)%kpoint_env
            mos_kp => kp%mos
         ELSE
            NULLIFY (kp, mos_kp)
         END IF
         DO ispin = 1, nspin
            nmo = nmo_spin(ispin)
            ALLOCATE (eigenvalues_kp(nmo), source=0.0_dp)

            CALL cp_fm_struct_create(fm_struct, nrow_global=nao, ncol_global=nmo, &
                                     para_env=para_env, context=blacs_env_all)
            CALL cp_cfm_create(cfm_mo_coeff_global, fm_struct)
            CALL cp_cfm_create(cfm_work, fm_struct)
            CALL cp_fm_struct_release(fm_struct)
            CALL cp_fm_struct_create(fm_struct, nrow_global=nmo, ncol_global=nmo, &
                                     para_env=para_env, context=blacs_env_all)
            CALL cp_cfm_create(cfm_moment, fm_struct)
            CALL cp_fm_struct_release(fm_struct)
            CALL cp_fm_struct_create(fm_struct, nrow_global=nao, ncol_global=nao, &
                                     para_env=para_env, context=blacs_env_all)
            CALL cp_cfm_create(cfm_operator, fm_struct)
            CALL cp_fm_create(fm_operator_real, fm_struct)
            CALL cp_fm_create(fm_operator_imag, fm_struct)
            CALL cp_fm_struct_release(fm_struct)

            IF (my_kpgrp) THEN
               CALL get_mo_set(mos_kp(ispin), eigenvalues=eigenvals)
               CPASSERT(ASSOCIATED(eigenvals))
               IF (kpoints_scf%use_real_wfn) THEN
                  NULLIFY (cmo_coeff_source)
                  fm_mo_coeff_source => mos_kp(ispin)%mo_coeff
               ELSE
                  NULLIFY (fm_mo_coeff_source)
                  cmo_coeff_source => mos_kp(ispin)%cmo_coeff
               END IF
               IF (para_env_kp%is_source()) eigenvalues_kp(1:nmo) = eigenvals(1:nmo)
            ELSE
               NULLIFY (cmo_coeff_source)
               NULLIFY (fm_mo_coeff_source)
            END IF
            IF (kpoints_scf%use_real_wfn) THEN
               CALL cp_fm_create(fm_mo_coeff_global, cfm_mo_coeff_global%matrix_struct)
               IF (ASSOCIATED(fm_mo_coeff_source)) THEN
                  CALL cp_fm_copy_general(fm_mo_coeff_source, fm_mo_coeff_global, para_env)
               ELSE
                  CALL cp_fm_copy_general(fm_dummy, fm_mo_coeff_global, para_env)
               END IF
               CALL cp_fm_to_cfm(msourcer=fm_mo_coeff_global, mtarget=cfm_mo_coeff_global)
               CALL cp_fm_release(fm_mo_coeff_global)
            ELSE
               IF (ASSOCIATED(cmo_coeff_source)) THEN
                  CALL cp_cfm_copy_general(cmo_coeff_source, cfm_mo_coeff_global, para_env)
               ELSE
                  CALL cp_cfm_copy_general(cfm_empty, cfm_mo_coeff_global, para_env)
               END IF
            END IF
            CALL para_env%sum(eigenvalues_kp)

            DO i_dir = 1, 3
               ! The derivative transforms are anti-Hermitian at each k point.
               CALL rskp_transform_evaluate(transform, i_dir, ikp, kpoints_scf%xkp, &
                                            fm_operator_real, fm_operator_imag)
               CALL cp_fm_to_cfm(fm_operator_real, fm_operator_imag, cfm_operator)
               CALL parallel_gemm("N", "N", nao, nmo, nao, z_one, cfm_operator, &
                                  cfm_mo_coeff_global, z_zero, cfm_work)
               CALL parallel_gemm("C", "N", nmo, nmo, nao, z_one, cfm_mo_coeff_global, &
                                  cfm_work, z_zero, cfm_moment)

               DO n = 1, nmo
                  DO m = 1, nmo
                     IF (n == m) CYCLE
                     energy_diff = eigenvalues_kp(m) - eigenvalues_kp(n)
                     IF (ABS(energy_diff) <= eps_degenerate) CYCLE
                     CALL cp_cfm_get_element(cfm_moment, m, n, moment_element)
                     IF (para_env%is_source()) THEN
                        dipole(ispin, ikp, i_dir, n, m) = moment_element/energy_diff
                     END IF
                  END DO
               END DO
            END DO
            CALL cp_cfm_release(cfm_mo_coeff_global)
            CALL cp_cfm_release(cfm_work)
            CALL cp_cfm_release(cfm_moment)
            CALL cp_cfm_release(cfm_operator)
            CALL cp_fm_release(fm_operator_real)
            CALL cp_fm_release(fm_operator_imag)
            DEALLOCATE (eigenvalues_kp)
         END DO
      END DO

      DO ispin = 1, nspin
         DO ikp = 1, nkp
            DO i_dir = 1, 3
               CALL para_env%sum(dipole(ispin, ikp, i_dir, :, :))
            END DO
         END DO
      END DO

      CALL rskp_transform_release(transform)
      CALL dbcsr_deallocate_matrix_set(overlap_deriv)
      DEALLOCATE (nmo_spin)
      CALL timestop(handle)

   END SUBROUTINE qs_moment_kpoints_scf_mos

! **************************************************************************************************
!> \brief Calculate and print dipole moment elements d_nm(k) = i<u_n|∇_k|u_m> for k-point
!>        calculations
!> \param qs_env ...
!> \param nmoments ...
!> \param reference ...
!> \param ref_point ...
!> \param max_nmo ...
!> \param unit_number ...
!> \param do_soc include spin-orbit coupling (spinor sum-rule; requires an explicit KPOINT set)
!> \param unit_str unit of the printed dipoles (dipole unit of cp_units), default debye; the Berry
!>        curvature is printed in the paired length unit squared
!> \param dip_file if present and non-empty, the dipole matrix elements are written to this file
!>        instead of being printed to unit_number
!> \param bc_file if present and non-empty, the Berry curvature is written to this file instead of
!>        being printed to unit_number
!> \author Shridhar Shanbhag
! **************************************************************************************************
   SUBROUTINE qs_moment_kpoints(qs_env, nmoments, reference, ref_point, max_nmo, unit_number, do_soc, &
                                unit_str, dip_file, bc_file)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: nmoments, reference
      REAL(dp), DIMENSION(:), INTENT(IN), POINTER        :: ref_point
      INTEGER, INTENT(IN)                                :: max_nmo, unit_number
      LOGICAL, INTENT(IN)                                :: do_soc
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: unit_str, dip_file, bc_file

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'qs_moment_kpoints'

      CHARACTER(LEN=16)                                  :: dip_label, len_label
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: special_pnts
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: dipole_to_print
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :)                        :: dipole
      INTEGER                                            :: bc_unit, dip_unit, handle, homo, i_dir, &
                                                            ikp, ispin, iu, m, mepos, n, nao, nkp, &
                                                            nmax, nmin, nmo_dim, nspin, nspin_dip, &
                                                            num_pe
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: nmo_spin_scf
      INTEGER, DIMENSION(3)                              :: out_units
      LOGICAL                                            :: do_hfx, explicit_kpnts, explicit_kpset, &
                                                            to_bc_file, to_dip_file, use_scf_mos, &
                                                            use_sci
      LOGICAL, DIMENSION(3)                              :: print_bc, print_dip
      REAL(KIND=dp)                                      :: dip_fac, len_fac
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: bc_to_print, xkp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: berry_c
      REAL(KIND=dp), DIMENSION(3)                        :: rcc
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_kp
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: hfx_section, kpnts, kpset

      CALL timeset(routineN, handle)

      IF (nmoments > 1) CPABORT("KPOINT quadrupole and higher moments not implemented.")
      IF (max_nmo < 0) CPABORT("Negative maximum number of molecular orbitals max_nmo provided.")

      CALL get_qs_env(qs_env, &
                      para_env=para_env, &
                      matrix_ks_kp=matrix_ks_kp, &
                      mos=mos)

      CALL get_mo_set(mo_set=mos(1), nao=nao)
      CALL get_xkp_for_dipole_calc(qs_env, xkp, special_pnts)
      CALL get_reference_point(rcc, qs_env=qs_env, reference=reference, ref_point=ref_point)
      nspin = SIZE(matrix_ks_kp, 1)
      nkp = SIZE(xkp, 2)

      kpset => section_vals_get_subs_vals(qs_env%input, "DFT%PRINT%MOMENTS%KPOINT_SET")
      kpnts => section_vals_get_subs_vals(qs_env%input, "DFT%PRINT%MOMENTS%KPOINTS")
      hfx_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%HF")
      CALL section_vals_get(hfx_section, explicit=do_hfx)
      CALL section_vals_get(kpset, explicit=explicit_kpset)
      CALL section_vals_get(kpnts, explicit=explicit_kpnts)
      use_scf_mos = .NOT. explicit_kpset .AND. .NOT. explicit_kpnts

      IF (do_soc .AND. use_scf_mos) THEN
         CALL cp_abort(__LOCATION__, "MOMENTS with SOC requires an explicit KPOINT_SET or "// &
                       "KPOINTS section (the interband sum-rule / deep path).")
      END IF

      ! output units: d_nm in the dipole unit, Berry curvature in the paired length unit squared
      IF (PRESENT(unit_str)) THEN
         CALL get_moment_print_units(unit_str, dip_fac, len_fac, dip_label, len_label, use_sci)
      ELSE
         CALL get_moment_print_units("debye", dip_fac, len_fac, dip_label, len_label, use_sci)
      END IF
      MARK_USED(use_sci)

      IF (unit_number > 0) WRITE (unit_number, FMT="(/,T2,A)") &
         '!-----------------------------------------------------------------------------!'
      IF (unit_number > 0) WRITE (unit_number, "(T22,A)") "Periodic Dipole Matrix Elements ["// &
         TRIM(dip_label)//"]"
      IF (unit_number > 0 .AND. do_soc) WRITE (unit_number, "(T20,A)") &
         "with Spin-Orbit Coupling (spinor bands)"

      ! optional separate files, written by the I/O rank only; data written to a file is not
      ! repeated in the main MOMENTS output
      to_dip_file = .FALSE.
      to_bc_file = .FALSE.
      IF (PRESENT(dip_file)) to_dip_file = (LEN_TRIM(dip_file) > 0)
      IF (PRESENT(bc_file)) to_bc_file = (LEN_TRIM(bc_file) > 0)
      IF (unit_number > 0 .AND. to_dip_file) WRITE (unit_number, "(/,T3,A)") &
         "Dipole matrix elements written to file: "//TRIM(dip_file)
      IF (unit_number > 0 .AND. to_bc_file) WRITE (unit_number, "(/,T3,A)") &
         "Berry curvature written to file: "//TRIM(bc_file)
      dip_unit = -1
      bc_unit = -1
      IF (para_env%is_source()) THEN
         IF (to_dip_file) THEN
            CALL open_file(file_name=TRIM(dip_file), file_status="REPLACE", file_action="WRITE", &
                           unit_number=dip_unit)
            WRITE (dip_unit, FMT="(/,T2,A)") &
               '!-----------------------------------------------------------------------------!'
            WRITE (dip_unit, "(T22,A)") "Periodic Dipole Matrix Elements ["//TRIM(dip_label)//"]"
            IF (do_soc) WRITE (dip_unit, "(T20,A)") "with Spin-Orbit Coupling (spinor bands)"
         END IF
         IF (to_bc_file) THEN
            CALL open_file(file_name=TRIM(bc_file), file_status="REPLACE", file_action="WRITE", &
                           unit_number=bc_unit)
            WRITE (bc_unit, FMT="(/,T2,A)") &
               '!-----------------------------------------------------------------------------!'
            WRITE (bc_unit, "(T22,A)") "Berry Curvature ["//TRIM(len_label)//"^2]"
            IF (do_soc) WRITE (bc_unit, "(T20,A)") "with Spin-Orbit Coupling (spinor bands)"
         END IF
      END IF
      ! output targets: main output, dipole file, Berry curvature file; each table goes
      ! to its file if one is given, otherwise to the main output
      out_units = [unit_number, dip_unit, bc_unit]
      print_dip = [.NOT. to_dip_file, to_dip_file, .FALSE.]
      print_bc = [.NOT. to_bc_file, .FALSE., to_bc_file]
      IF (to_dip_file .AND. to_bc_file) out_units(1) = -1

      nspin_dip = nspin
      IF (do_soc) THEN
         ! spinor sum-rule: SOC merges the two spin channels into 2*nao spinor bands
         CALL qs_moment_kpoints_deep_soc(qs_env, &
                                         xkp, &
                                         dipole, &
                                         rcc, &
                                         berry_c, &
                                         do_parallel=.TRUE.)
         nmo_dim = 2*nao
         nspin_dip = 1
      ELSE IF (use_scf_mos) THEN
         CALL qs_moment_kpoints_scf_mos(qs_env, dipole, rcc, nmo_spin_scf)
         nmo_dim = SIZE(dipole, 4)
         ALLOCATE (berry_c(nspin, nkp, 3, nmo_dim), source=0.0_dp)
         DO ispin = 1, nspin
            DO ikp = 1, nkp
               DO i_dir = 1, 3
                  DO n = 1, nmo_dim
                     DO m = 1, nmo_dim
                        IF (n == m) CYCLE
                        berry_c(ispin, ikp, i_dir, n) = berry_c(ispin, ikp, i_dir, n) &
                                                        + 2*AIMAG(dipole(ispin, ikp, 1 + MOD(i_dir, 3), n, m)* &
                                                                  dipole(ispin, ikp, 1 + MOD(i_dir + 1, 3), m, n))
                     END DO
                  END DO
               END DO
            END DO
         END DO
      ELSE
         CALL qs_moment_kpoints_deep(qs_env, &
                                     xkp, &
                                     dipole, &
                                     rcc, &
                                     berry_c, &
                                     do_parallel=.TRUE., &
                                     do_hfx_opt=do_hfx)
         nmo_dim = nao
      END IF

      ALLOCATE (dipole_to_print(3, nmo_dim, nmo_dim), source=z_zero)
      ALLOCATE (bc_to_print(3, nmo_dim), source=0.0_dp)

      mepos = para_env%mepos
      num_pe = para_env%num_pe

      DO ikp = 1, nkp
         DO ispin = 1, nspin_dip
            IF (do_soc) THEN
               ! spinor HOMO = number of occupied spin-up + spin-down states (mirrors SOC_ev)
               CALL get_mo_set(mo_set=mos(1), homo=homo)
               CALL get_mo_set(mo_set=mos(nspin), homo=n)
               homo = homo + n
            ELSE
               CALL get_mo_set(mo_set=mos(ispin), homo=homo)
            END IF
            nmin = MAX(1, homo - (max_nmo - 1)/2)
            nmax = MIN(nmo_dim, homo + max_nmo/2)
            IF (max_nmo == 0) THEN
               nmin = 1
               nmax = nmo_dim
            END IF
            IF (use_scf_mos) THEN
               nmax = MIN(nmax, nmo_spin_scf(ispin))
            END IF
            dipole_to_print = 0.0_dp
            bc_to_print = 0.0_dp
            IF (use_scf_mos) THEN
               dipole_to_print(:, :, :) = dipole(ispin, ikp, :, :, :)
               bc_to_print(:, :) = berry_c(ispin, ikp, :, :)
            ELSE IF (MOD(ikp - 1, num_pe) == mepos) THEN
               dipole_to_print(:, :, :) = dipole(ispin, CEILING(REAL(ikp)/num_pe), :, :, :)
               bc_to_print(:, :) = berry_c(ispin, CEILING(REAL(ikp)/num_pe), :, :)
            END IF
            IF (.NOT. use_scf_mos) THEN
               CALL para_env%sum(dipole_to_print)
               CALL para_env%sum(bc_to_print)
            END IF
            DO iu = 1, SIZE(out_units)
               IF (out_units(iu) <= 0) CYCLE
               IF (special_pnts(ikp) /= "") WRITE (out_units(iu), "(/,2X,A,A)") &
                  "Special point: ", ADJUSTL(TRIM(special_pnts(ikp)))
               WRITE (out_units(iu), "(/,1X,A,I3,1X,3(A,1F12.6))") &
                  "Kpoint:", ikp, ", kx:", xkp(1, ikp), ", ky:", xkp(2, ikp), ", kz:", xkp(3, ikp)
               IF (nspin > 1 .AND. .NOT. do_soc) WRITE (out_units(iu), "(/,2X,A,I2)") &
                  "Open Shell System. Spin:", ispin
               IF (print_dip(iu)) THEN
                  WRITE (out_units(iu), "(2X,A)") "  kp   n   m  Re(dx_nm)  Im(dx_nm) &
                  & Re(dy_nm)  Im(dy_nm)  Re(dz_nm)  Im(dz_nm)"
                  DO n = nmin, nmax
                     DO m = nmin, nmax
                        IF (n == m) CYCLE
                        WRITE (out_units(iu), "(2X,I4,2I4,6(G11.3))") ikp, n, m, dipole_to_print(1:3, n, m)*dip_fac
                     END DO
                  END DO
               END IF
               IF (print_bc(iu)) THEN
                  WRITE (out_units(iu), "(/,1X,A)") "Berry Curvature ["//TRIM(len_label)//"^2]"
                  WRITE (out_units(iu), "(2X,A)") "   kp    n      YZ          ZX          XY"
                  DO n = nmin, nmax
                     WRITE (out_units(iu), "(2X,2I5,3(1X,G11.3))") &
                        ikp, n, bc_to_print(1:3, n)*len_fac**2
                  END DO
               END IF
            END DO
         END DO
      END DO
      IF (dip_unit > 0) CALL close_file(unit_number=dip_unit)
      IF (bc_unit > 0) CALL close_file(unit_number=bc_unit)
      DEALLOCATE (dipole_to_print, bc_to_print, berry_c, dipole)
      IF (ALLOCATED(nmo_spin_scf)) DEALLOCATE (nmo_spin_scf)
      DEALLOCATE (special_pnts, xkp)

      CALL timestop(handle)

   END SUBROUTINE qs_moment_kpoints

END MODULE qs_moments
