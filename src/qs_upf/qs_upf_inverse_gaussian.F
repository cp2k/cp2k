!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
!> \brief Native Gaussian kinetic integrals, geometry response and one-center density maps.
MODULE qs_upf_inverse_gaussian
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_get_block_p, dbcsr_get_info, dbcsr_get_matrix_type, &
        dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, dbcsr_iterator_start, &
        dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_p_type, dbcsr_scale, dbcsr_set, &
        dbcsr_type_symmetric
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_star_create
   USE kpoint_transform,                ONLY: kp_transform_plan_create
   USE kpoint_types,                    ONLY: kpoint_star_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: twopi
   USE mathlib,                         ONLY: invmat
   USE orbital_pointers,                ONLY: indso,&
                                              nsoset
   USE particle_types,                  ONLY: particle_type
   USE paw_basis_types,                 ONLY: get_paw_basis_info
   USE pw_methods,                      ONLY: pw_transfer
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_collocate_density,            ONLY: calculate_rho_elec
   USE qs_environment_types,            ONLY: qs_environment_type
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE qs_harmonics_atom,               ONLY: gaunt_threshold,&
                                              harmonics_atom_type
   USE qs_integrate_potential_product,  ONLY: integrate_v_rspace
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_kinetic,                      ONLY: build_kinetic_matrix
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_gaussian_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_inverse_gaussian_prepare, qs_upf_inverse_gaussian_kinetic
   PUBLIC :: qs_upf_inverse_gaussian_operator, gaussian_images
   PUBLIC :: qs_upf_inverse_gaussian_response
   PUBLIC :: qs_upf_inverse_gaussian_radial, qs_upf_inverse_gaussian_integrate
   PUBLIC :: qs_upf_inverse_background_collocate, qs_upf_inverse_background_integrate
   PUBLIC :: qs_upf_inverse_background_operator, qs_upf_inverse_background_geometry
CONTAINS

! **************************************************************************************************
!> \brief Own native image sparsity and phases in the original-coordinate Gaussian AO basis.
!> \param ks_env Native overlap images, bases and neighbor lists at the current geometry.
!> \param map Owned image occupations and phase map, rebuilt after geometry changes.
!> \param star Full mesh contributions to the original-coordinate image transform
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_gaussian_prepare(ks_env, map, star)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_gaussian_type), INTENT(OUT)    :: map
      TYPE(kpoint_star_type), INTENT(IN), OPTIONAL       :: star

      CHARACTER(LEN=1)                                   :: symmetry
      INTEGER                                            :: a, b, ENTRY, image, info, native_cell(3)
      INTEGER, POINTER                                   :: sizes(:)
      REAL(dp)                                           :: image_error, inverse_lattice(3, 3), &
                                                            rab(3)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), POINTER                        :: overlap(:, :)
      TYPE(kpoint_star_type)                             :: current_star
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(neighbor_list_iterator_p_type), POINTER       :: iterator(:)
      TYPE(neighbor_list_set_p_type), POINTER            :: sab(:)
      TYPE(particle_type), POINTER                       :: atoms(:)

      CALL get_ks_env(ks_env, matrix_s_kp=overlap, kpoints=kpoints, do_kpoints=map%bloch, sab_orb=sab)
      CPASSERT(ASSOCIATED(overlap) .AND. ASSOCIATED(sab))
      CALL dbcsr_get_info(overlap(1, 1)%matrix, row_blk_size=sizes, group=map%comm)
      map%nao = SUM(sizes)
      CPASSERT(map%nao > 0)
      ALLOCATE (map%density(SIZE(overlap, 2)))
      DO image = 1, SIZE(overlap, 2)
         symmetry = dbcsr_get_matrix_type(overlap(1, image)%matrix)
         CPASSERT(symmetry == dbcsr_type_symmetric)
         ALLOCATE (map%density(image)%matrix)
         CALL dbcsr_copy(map%density(image)%matrix, overlap(1, image)%matrix)
         CALL dbcsr_set(map%density(image)%matrix, 0.0_dp)
      END DO
      IF (.NOT. map%bloch) THEN
         CPASSERT(SIZE(overlap, 2) == 1)
         ALLOCATE (map%reduced_k(3, 1), map%weights(1))
         map%reduced_k = 0.0_dp
         map%weights = 1.0_dp
         RETURN
      END IF
      CPASSERT(ASSOCIATED(kpoints))
      CALL kp_transform_plan_create(map%plan, sab, kpoints%cell_to_index, SIZE(overlap, 2), &
                                    block_template=overlap(1, 1)%matrix)
      CPASSERT(map%plan%symmetric)
      CALL get_ks_env(ks_env, cell=cell, particle_set=atoms)
      inverse_lattice = cell%hmat
      CALL invmat(inverse_lattice, info)
      CPASSERT(info == 0)
      ! Native image matrices use folded atoms. Convert only their AO phase cells
      ! to the original coordinates used by the inverse fields; image ownership stays native.
      ENTRY = 0
      CALL neighbor_list_iterator_create(iterator, sab)
      DO WHILE (neighbor_list_iterate(iterator) == 0)
         CALL get_iterator_info(iterator, iatom=a, jatom=b, cell=native_cell, r=rab)
         image = kpoints%cell_to_index(native_cell(1), native_cell(2), native_cell(3))
         IF (image < 1 .OR. image > SIZE(overlap, 2)) CYCLE
         ENTRY = ENTRY + 1
         map%plan%cell(:, ENTRY) = NINT(MATMUL(inverse_lattice, atoms(a)%r - atoms(b)%r + rab))
         image_error = NORM2(atoms(a)%r - atoms(b)%r + rab - &
                             MATMUL(cell%hmat, REAL(map%plan%cell(:, ENTRY), dp)))
         CPASSERT(image_error < 1.e-9_dp)
      END DO
      CALL neighbor_list_iterator_release(iterator)
      CPASSERT(ENTRY == map%plan%nentry)
      IF (PRESENT(star)) THEN
         ALLOCATE (map%reduced_k, SOURCE=star%vectors)
         ALLOCATE (map%weights, SOURCE=star%weights)
      ELSE
         CALL kpoint_star_create(kpoints, sizes, current_star)
         CALL MOVE_ALLOC(current_star%vectors, map%reduced_k)
         CALL MOVE_ALLOC(current_star%weights, map%weights)
      END IF
   END SUBROUTINE qs_upf_inverse_gaussian_prepare

! **************************************************************************************************
!> \brief Assemble native Gaussian kinetic integrals without k-point weights.
!> \param ks_env Native untransformed Gaussian image kinetic matrices.
!> \param map Original-coordinate phases and native image ownership.
!> \param matrix Replicated Hermitian Gaussian kinetic matrices indexed by global k.
!> \param k_response Optional reduced-vector derivative, yielding dT instead of T.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_gaussian_kinetic(ks_env, map, matrix, k_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_gaussian_type), INTENT(IN)     :: map
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: matrix(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: k_response(:, :)

      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)

      CALL get_ks_env(ks_env, kinetic_kp=source)
      CPASSERT(ASSOCIATED(source))
      CALL qs_upf_inverse_gaussian_operator(source(1, :), map, matrix, k_response)
   END SUBROUTINE qs_upf_inverse_gaussian_kinetic

! **************************************************************************************************
!> \brief Transform native image operators into the Gaussian Bloch basis.
!> \param source ...
!> \param map ...
!> \param matrix ...
!> \param k_response ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_gaussian_operator(source, map, matrix, k_response)
      TYPE(dbcsr_p_type), INTENT(IN)                     :: source(:)
      TYPE(qs_upf_inverse_gaussian_type), INTENT(IN)     :: map
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: matrix(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: k_response(:, :)

      COMPLEX(dp)                                        :: phase
      INTEGER                                            :: c, ENTRY, image, k, r
      LOGICAL                                            :: found
      REAL(dp)                                           :: angle_response
      REAL(dp), POINTER                                  :: block(:, :)

      CPASSERT(ASSOCIATED(map%density))
      CPASSERT(SIZE(source) == SIZE(map%density))
      IF (PRESENT(k_response)) THEN
         CPASSERT(ALL(SHAPE(k_response) == SHAPE(map%reduced_k)))
      END IF
      ALLOCATE (matrix(map%nao, map%nao, SIZE(map%weights)))
      matrix = CMPLX(0.0_dp, 0.0_dp, dp)
      DO ENTRY = 1, map%plan%nentry
         image = map%plan%image(ENTRY)
         CALL dbcsr_get_block_p(source(image)%matrix, map%plan%row(ENTRY), map%plan%col(ENTRY), block, found=found)
         IF (.NOT. found) CYCLE
         r = map%plan%row_offset(ENTRY)
         c = map%plan%col_offset(ENTRY)
         DO k = 1, SIZE(map%weights)
            phase = gaussian_phase(map, ENTRY, k)
            IF (PRESENT(k_response)) THEN
               angle_response = twopi*map%plan%symmetry_sign(ENTRY)*SUM(k_response(:, k)*map%plan%cell(:, ENTRY))
               phase = CMPLX(0.0_dp, angle_response, dp)*phase
            END IF
            CALL add_operator(block, phase, r, c, matrix(:, :, k))
         END DO
      END DO
      DO k = 1, SIZE(map%weights)
         CALL map%comm%sum(matrix(:, :, k))
      END DO
   END SUBROUTINE qs_upf_inverse_gaussian_operator

! **************************************************************************************************
!> \brief Contract native Gaussian kinetic derivatives at accepted Bloch AO occupations.
!>        Native density, forces, virial and operators are unchanged. Mesh weights occur once.
!> \param ks_env Native bases and neighbor lists at the current geometry.
!> \param map Owned native image occupations and original-coordinate phases.
!> \param density Accepted Hermitian occupations, without mesh weights.
!> \param atom_response Cartesian displacement of each Gaussian center.
!> \param cell_response Lattice-vector displacement.
!> \param k_response Reduced Bloch-vector displacement, zero for fixed-k forces and stress.
!> \param response Replicated Gaussian kinetic energy response.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_gaussian_response(ks_env, map, density, atom_response, cell_response, k_response, response)
      TYPE(qs_ks_env_type), INTENT(IN), TARGET           :: ks_env
      TYPE(qs_upf_inverse_gaussian_type), INTENT(INOUT)  :: map
      COMPLEX(dp), INTENT(IN)                            :: density(:, :, :)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), k_response(:, :)
      REAL(dp), INTENT(OUT)                              :: response

      COMPLEX(dp), ALLOCATABLE                           :: derivative(:, :, :)
      INTEGER                                            :: atom, image, info, k
      REAL(dp)                                           :: cell_inverse(3, 3), strain(3, 3), &
                                                            virial(3, 3)
      REAL(dp), ALLOCATABLE                              :: gradients(:, :), relative_motion(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), POINTER                        :: occupations(:, :), operators(:, :)
      TYPE(neighbor_list_set_p_type), POINTER            :: sab(:)
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_ks_env_type), POINTER                      :: native_ks

      native_ks => ks_env
      CALL gaussian_images(map, density)
      CALL get_ks_env(ks_env, cell=cell, particle_set=atoms, sab_orb=sab)
      CPASSERT(ASSOCIATED(sab))
      ALLOCATE (gradients(3, SIZE(atoms)), relative_motion(3, SIZE(atoms)))
      CPASSERT(ALL(SHAPE(atom_response) == SHAPE(gradients)))
      CPASSERT(ALL(SHAPE(k_response) == SHAPE(map%reduced_k)))
      cell_inverse = cell%hmat
      CALL invmat(cell_inverse, info)
      CPASSERT(info == 0)
      strain = MATMUL(cell_response, cell_inverse)
      DO atom = 1, SIZE(atoms)
         relative_motion(:, atom) = atom_response(:, atom) - MATMUL(strain, atoms(atom)%r)
      END DO
      NULLIFY (operators)
      ALLOCATE (occupations(1, SIZE(map%density)))
      DO image = 1, SIZE(map%density)
         occupations(1, image)%matrix => map%density(image)%matrix
      END DO
      CALL build_kinetic_matrix(native_ks, matrixkp_t=operators, basis_type="ORB", sab_nl=sab, &
                                calculate_forces=.TRUE., matrixkp_p=occupations, &
                                force_response=gradients, virial_response=virial)
      CALL map%comm%sum(gradients)
      CALL map%comm%sum(virial)
      response = SUM(gradients*relative_motion) - SUM(virial*strain)
      IF (ANY(k_response /= 0.0_dp)) THEN
         CALL qs_upf_inverse_gaussian_kinetic(ks_env, map, derivative, k_response)
         DO k = 1, SIZE(map%weights)
            response = response + map%weights(k)*REAL(SUM(density(:, :, k)*TRANSPOSE(derivative(:, :, k))), dp)
         END DO
      END IF
      CALL dbcsr_deallocate_matrix_set(operators)
      DEALLOCATE (occupations)
   END SUBROUTINE qs_upf_inverse_gaussian_response

! **************************************************************************************************
!> \brief Apply the native image storage convention to an explicitly supplied accepted density.
!> \param map ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE gaussian_images(map, matrix)
      TYPE(qs_upf_inverse_gaussian_type), INTENT(INOUT)  :: map
      COMPLEX(dp), INTENT(IN)                            :: matrix(:, :, :)

      COMPLEX(dp)                                        :: phase
      INTEGER                                            :: c, ENTRY, image, k, nc, nr, r
      LOGICAL                                            :: found, transposed
      REAL(dp)                                           :: defect, tolerance
      REAL(dp), POINTER                                  :: block(:, :)
      TYPE(dbcsr_iterator_type)                          :: iterator

      CPASSERT(ASSOCIATED(map%density))
      CPASSERT(ALL(SHAPE(matrix) == [map%nao, map%nao, SIZE(map%weights)]))
      DO k = 1, SIZE(map%weights)
         tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(matrix(:, :, k))))
         defect = MAXVAL(ABS(matrix(:, :, k) - CONJG(TRANSPOSE(matrix(:, :, k)))))
         CPASSERT(defect <= tolerance)
      END DO
      DO image = 1, SIZE(map%density)
         CALL dbcsr_set(map%density(image)%matrix, 0.0_dp)
      END DO
      IF (map%bloch) THEN
         DO ENTRY = 1, map%plan%nentry
            image = map%plan%image(ENTRY)
            CALL dbcsr_get_block_p(map%density(image)%matrix, map%plan%row(ENTRY), map%plan%col(ENTRY), &
                                   block, found=found)
            IF (.NOT. found) CYCLE
            r = map%plan%row_offset(ENTRY)
            c = map%plan%col_offset(ENTRY)
            nr = SIZE(block, 1)
            nc = SIZE(block, 2)
            DO k = 1, SIZE(map%weights)
               phase = gaussian_phase(map, ENTRY, k)
               block = block + map%weights(k)*REAL(CONJG(phase)*matrix(r:r + nr - 1, c:c + nc - 1, k), dp)
            END DO
         END DO
      ELSE
         CALL dbcsr_iterator_start(iterator, map%density(1)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iterator))
            CALL dbcsr_iterator_next_block(iterator, block=block, row_offset=r, col_offset=c, transposed=transposed)
            nr = SIZE(block, 1)
            nc = SIZE(block, 2)
            IF (transposed) THEN
               block = TRANSPOSE(REAL(matrix(r:r + nc - 1, c:c + nr - 1, 1), dp))
            ELSE
               block = REAL(matrix(r:r + nr - 1, c:c + nc - 1, 1), dp)
            END IF
         END DO
         CALL dbcsr_iterator_stop(iterator)
      END IF
   END SUBROUTINE gaussian_images

! **************************************************************************************************
!> \brief Native image phase including symmetric-block orientation.
!> \param map ...
!> \param ENTRY ...
!> \param k ...
!> \return ...
! **************************************************************************************************
   FUNCTION gaussian_phase(map, ENTRY, k) RESULT(phase)
      TYPE(qs_upf_inverse_gaussian_type), INTENT(IN)     :: map
      INTEGER, INTENT(IN)                                :: entry, k
      COMPLEX(dp)                                        :: phase

      REAL(dp)                                           :: angle

      angle = twopi*SUM(map%reduced_k(:, k)*map%plan%cell(:, ENTRY))
      phase = CMPLX(COS(angle), map%plan%symmetry_sign(ENTRY)*SIN(angle), dp)
   END FUNCTION gaussian_phase

! **************************************************************************************************
!> \brief Assemble a Hermitian operator from a stored symmetric native image block.
!> \param block ...
!> \param phase ...
!> \param r ...
!> \param c ...
!> \param ao_operator ...
! **************************************************************************************************
   SUBROUTINE add_operator(block, phase, r, c, ao_operator)
      REAL(dp), INTENT(IN)                               :: block(:, :)
      COMPLEX(dp), INTENT(IN)                            :: phase
      INTEGER, INTENT(IN)                                :: r, c
      COMPLEX(dp), INTENT(INOUT)                         :: ao_operator(:, :)

      INTEGER                                            :: i, j
      REAL(dp)                                           :: factor

      factor = 1.0_dp
      IF (r == c) factor = 0.5_dp
      DO j = 1, SIZE(block, 2)
         DO i = 1, SIZE(block, 1)
            ao_operator(r + i - 1, c + j - 1) = ao_operator(r + i - 1, c + j - 1) + factor*phase*block(i, j)
            ao_operator(c + j - 1, r + i - 1) = ao_operator(c + j - 1, r + i - 1) + factor*CONJG(phase)*block(i, j)
         END DO
      END DO
   END SUBROUTINE add_operator

! **************************************************************************************************
!> \brief Map the actual compressed native CPC coefficients to Gaussian harmonic densities.
!>        Preserve the native Gaunt coefficients and product-angular-momentum truncation.
!>        Apply separately to hard and soft CPC matrices before the finite angular composition.
!> \param kind Borrowed native GAPW kind, including its one-center basis, grid and harmonics.
!> \param coefficients Native compressed primitive density matrix, without a radial measure.
!> \param radial Harmonic density coefficients in native l,m order, without a radial measure.
!> \param response Optional joint coefficient and radial-coordinate response.
!> \param coefficients_response Variation of the same compressed density matrix.
!> \param radius_response Variation of the physical radial nodes, excluding quadrature weights.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_gaussian_radial(kind, coefficients, radial, response, &
                                             coefficients_response, radius_response)
      TYPE(qs_kind_type), INTENT(IN)                     :: kind
      REAL(dp), INTENT(IN)                               :: coefficients(:, :)
      REAL(dp), INTENT(OUT)                              :: radial(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: coefficients_response(:, :), &
                                                            radius_response(:)

      INTEGER                                            :: h, i, j, l, maxl, n, nh
      INTEGER, ALLOCATABLE                               :: angular(:)
      LOGICAL                                            :: derive
      REAL(dp)                                           :: coupling, exponent
      REAL(dp), ALLOCATABLE                              :: derivative(:), exponents(:), PRODUCT(:)
      TYPE(grid_atom_type), POINTER                      :: grid
      TYPE(harmonics_atom_type), POINTER                 :: harmonics

      CALL gaussian_layout(kind, grid, harmonics, angular, exponents)
      n = SIZE(angular)
      nh = harmonics%max_iso_not0
      CALL check_shapes(grid, nh, n, coefficients, radial)
      derive = PRESENT(response)
      CPASSERT(derive .EQV. PRESENT(coefficients_response))
      CPASSERT(derive .EQV. PRESENT(radius_response))
      ALLOCATE (PRODUCT(grid%nr))
      radial = 0.0_dp
      IF (derive) THEN
         CALL check_shapes(grid, nh, n, coefficients_response, response)
         CPASSERT(SIZE(radius_response) == grid%nr)
         ALLOCATE (derivative(grid%nr))
         response = 0.0_dp
      END IF
      maxl = indso(1, nh)
      DO j = 1, n
         DO i = 1, n
            l = indso(1, angular(i)) + indso(1, angular(j))
            IF (l > maxl) CYCLE
            exponent = exponents(i) + exponents(j)
            PRODUCT(:) = grid%rad**l*EXP(-exponent*grid%rad**2)
            IF (derive) THEN
               derivative(:) = -2.0_dp*exponent*grid%rad*product
               IF (l > 0) derivative(:) = derivative + &
                                          REAL(l, dp)*grid%rad**(l - 1)*EXP(-exponent*grid%rad**2)
               derivative(:) = derivative*radius_response
            END IF
            DO h = 1, nh
               coupling = harmonics%my_CG(angular(i), angular(j), h)
               IF (ABS(coupling) <= gaunt_threshold) CYCLE
               radial(:, h) = radial(:, h) + coupling*coefficients(i, j)*product
               IF (derive) response(:, h) = response(:, h) + &
                                            coupling*(coefficients_response(i, j)*product + coefficients(i, j)*derivative)
            END DO
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_gaussian_radial

! **************************************************************************************************
!> \brief Exact density transpose into the same compressed native CPC coordinates.
!>        The caller supplies the harmonic covector after the finite angular transpose.
!>        A unit point potential therefore uses the finite angular Gram covector of Y_00.
!> \param kind ...
!> \param potential Unweighted harmonic-density covector, with no radial measure included.
!> \param adjoint New compressed primitive adjoint. Native radial weights are applied once.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_gaussian_integrate(kind, potential, adjoint)
      TYPE(qs_kind_type), INTENT(IN)                     :: kind
      REAL(dp), INTENT(IN)                               :: potential(:, :)
      REAL(dp), INTENT(OUT)                              :: adjoint(:, :)

      INTEGER                                            :: h, i, j, l, maxl, n, nh
      INTEGER, ALLOCATABLE                               :: angular(:)
      REAL(dp)                                           :: coupling
      REAL(dp), ALLOCATABLE                              :: exponents(:), PRODUCT(:)
      TYPE(grid_atom_type), POINTER                      :: grid
      TYPE(harmonics_atom_type), POINTER                 :: harmonics

      CALL gaussian_layout(kind, grid, harmonics, angular, exponents)
      n = SIZE(angular)
      nh = harmonics%max_iso_not0
      CALL check_shapes(grid, nh, n, adjoint, potential)
      CPASSERT(ASSOCIATED(grid%wr))
      CPASSERT(SIZE(grid%wr) == grid%nr)
      ALLOCATE (PRODUCT(grid%nr))
      adjoint = 0.0_dp
      maxl = indso(1, nh)
      DO j = 1, n
         DO i = 1, n
            l = indso(1, angular(i)) + indso(1, angular(j))
            IF (l > maxl) CYCLE
            PRODUCT(:) = grid%wr*grid%rad**l*EXP(-(exponents(i) + exponents(j))*grid%rad**2)
            DO h = 1, nh
               coupling = harmonics%my_CG(angular(i), angular(j), h)
               IF (ABS(coupling) <= gaunt_threshold) CYCLE
               adjoint(i, j) = adjoint(i, j) + coupling*SUM(product*potential(:, h))
            END DO
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_gaussian_integrate

! **************************************************************************************************
!> \brief Decode the native compressed primitive order, including sets with nonzero lmin.
!> \param kind ...
!> \param grid Borrowed radial grid.
!> \param harmonics Borrowed native Gaunt coefficients.
!> \param angular Owned spherical-harmonic index of each compressed primitive.
!> \param exponents Owned Gaussian exponent of each compressed primitive.
! **************************************************************************************************
   SUBROUTINE gaussian_layout(kind, grid, harmonics, angular, exponents)
      TYPE(qs_kind_type), INTENT(IN)                     :: kind
      TYPE(grid_atom_type), POINTER                      :: grid
      TYPE(harmonics_atom_type), POINTER                 :: harmonics
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: angular(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: exponents(:)

      INTEGER                                            :: i, ipgf, iset, iso, n, nset
      INTEGER, POINTER                                   :: lmax(:), lmin(:), npgf(:)
      REAL(dp), POINTER                                  :: zet(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis

      CALL get_qs_kind(kind, basis_set=basis, basis_type="GAPW_1C", grid_atom=grid, harmonics=harmonics)
      CPASSERT(ASSOCIATED(basis))
      CPASSERT(ASSOCIATED(grid))
      CPASSERT(ASSOCIATED(harmonics))
      CPASSERT(ASSOCIATED(harmonics%my_CG))
      CPASSERT(grid%nr >= 0)
      CPASSERT(harmonics%max_iso_not0 > 0)
      CALL get_gto_basis_set(basis, nset=nset, lmax=lmax, lmin=lmin, npgf=npgf, zet=zet)
      CALL get_paw_basis_info(basis, nsatbas=n)
      ALLOCATE (angular(n), exponents(n))
      i = 0
      DO iset = 1, nset
         DO ipgf = 1, npgf(iset)
            DO iso = nsoset(lmin(iset) - 1) + 1, nsoset(lmax(iset))
               i = i + 1
               angular(i) = iso
               exponents(i) = zet(ipgf, iset)
            END DO
         END DO
      END DO
      CPASSERT(i == n)
   END SUBROUTINE gaussian_layout

! **************************************************************************************************
!> \brief ...
!> \param grid ...
!> \param nh ...
!> \param n ...
!> \param coefficients ...
!> \param radial ...
! **************************************************************************************************
   SUBROUTINE check_shapes(grid, nh, n, coefficients, radial)
      TYPE(grid_atom_type), INTENT(IN)                   :: grid
      INTEGER, INTENT(IN)                                :: nh, n
      REAL(dp), INTENT(IN)                               :: coefficients(:, :), radial(:, :)

      CPASSERT(ALL(SHAPE(coefficients) == [n, n]))
      CPASSERT(ALL(SHAPE(radial) == [grid%nr, nh]))
   END SUBROUTINE check_shapes

! **************************************************************************************************
!> \brief Collocate the Gaussian soft background from explicit accepted AO occupations.
!>        The native image density may be stale after inverse Bloch density mixing.
!>        Mesh weights and image multiplicities are applied once before native soft collocation.
!> \param map ...
!> \param ks_env Native owner of the current soft Gaussian task lists and PW grids.
!> \param matrix Replicated Hermitian occupation matrices indexed by global k, without mesh weights.
!> \param rho Overwritten positive electronic Gaussian soft density.
!> \param rho_gspace Its matching native Fourier transform.
!> \param total_rho Optional native negative electron charge.
!> \param kinetic Optional soft Gaussian kinetic density, using the native factor one half.
!> \param kinetic_gspace Matching Fourier kinetic density.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_background_collocate(map, ks_env, matrix, rho, rho_gspace, total_rho, kinetic, kinetic_gspace)
      TYPE(qs_upf_inverse_gaussian_type), INTENT(INOUT)  :: map
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      COMPLEX(dp), INTENT(IN)                            :: matrix(:, :, :)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: rho
      TYPE(pw_c1d_gs_type), INTENT(INOUT)                :: rho_gspace
      REAL(dp), INTENT(OUT), OPTIONAL                    :: total_rho
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: kinetic
      TYPE(pw_c1d_gs_type), INTENT(INOUT), OPTIONAL      :: kinetic_gspace

      CPASSERT(PRESENT(kinetic) .EQV. PRESENT(kinetic_gspace))
      CALL gaussian_images(map, matrix)
      CALL calculate_rho_elec(matrix_p_kp=map%density, rho=rho, rho_gspace=rho_gspace, &
                              total_rho=total_rho, ks_env=ks_env, soft_valid=.TRUE.)
      ! Remapping can split Nyquist modes. The Hartree and XC sources must represent the same real density.
      CALL pw_transfer(rho, rho_gspace)
      IF (PRESENT(kinetic)) THEN
         CPASSERT(ASSOCIATED(kinetic%pw_grid, rho%pw_grid))
         CALL calculate_rho_elec(matrix_p_kp=map%density, rho=kinetic, rho_gspace=kinetic_gspace, &
                                 ks_env=ks_env, soft_valid=.TRUE., compute_tau=.TRUE.)
         CALL pw_transfer(kinetic, kinetic_gspace)
      END IF
   END SUBROUTINE qs_upf_inverse_background_collocate

! **************************************************************************************************
!> \brief Exact complex AO transpose of native Gaussian soft collocation, without mesh weights.
!>        A unit potential gives the background contribution to the complete GAPW charge metric.
!> \param map ...
!> \param qs_env Native owner of the same soft Gaussian task lists and PW grids.
!> \param potential Native grid potential, without a grid measure or a mesh weight.
!> \param ao_operators Overwritten Hermitian AO matrices indexed by global k.
!> \param kinetic Select the transpose of the soft kinetic density instead of charge.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_background_integrate(map, qs_env, potential, ao_operators, kinetic)
      TYPE(qs_upf_inverse_gaussian_type), INTENT(INOUT)  :: map
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential
      COMPLEX(dp), INTENT(OUT)                           :: ao_operators(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: kinetic

      INTEGER                                            :: image

      CPASSERT(ASSOCIATED(map%density))
      IF (.NOT. ASSOCIATED(map%potential)) THEN
         ALLOCATE (map%potential(SIZE(map%density)))
         DO image = 1, SIZE(map%density)
            ALLOCATE (map%potential(image)%matrix)
            CALL dbcsr_copy(map%potential(image)%matrix, map%density(image)%matrix)
         END DO
      END IF
      CPASSERT(ALL(SHAPE(ao_operators) == [map%nao, map%nao, SIZE(map%weights)]))
      DO image = 1, SIZE(map%potential)
         CALL dbcsr_set(map%potential(image)%matrix, 0.0_dp)
      END DO
      CALL integrate_v_rspace(potential, hmat_kp=map%potential, qs_env=qs_env, &
                              calculate_forces=.FALSE., gapw=.TRUE., compute_tau=kinetic)
      ! Native integration leaves the auxiliary PW volume element to its caller.
      DO image = 1, SIZE(map%potential)
         CALL dbcsr_scale(map%potential(image)%matrix, potential%pw_grid%dvol)
      END DO
      CALL qs_upf_inverse_background_operator(map, map%potential, ao_operators)
   END SUBROUTINE qs_upf_inverse_background_integrate

! **************************************************************************************************
!> \brief Read a native image operator in the unreduced Hermitian Bloch AO representation.
!>        Reuses the native Gaussian image domains for kinetic, overlap and grid operators.
!> \param map Prepared native image and phase map.
!> \param source Native symmetric image matrices, without k-point weights.
!> \param ao_operators Overwritten physical Hermitian AO operators indexed by global k.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_background_operator(map, source, ao_operators)
      TYPE(qs_upf_inverse_gaussian_type), INTENT(IN)     :: map
      TYPE(dbcsr_p_type), INTENT(IN)                     :: source(:)
      COMPLEX(dp), INTENT(OUT)                           :: ao_operators(:, :, :)

      COMPLEX(dp)                                        :: phase
      INTEGER                                            :: c, ENTRY, image, k, r
      LOGICAL                                            :: found, transposed
      REAL(dp), POINTER                                  :: block(:, :)
      TYPE(dbcsr_iterator_type)                          :: iterator

      CPASSERT(ASSOCIATED(map%density))
      CPASSERT(SIZE(source) == SIZE(map%density))
      CPASSERT(ALL(SHAPE(ao_operators) == [map%nao, map%nao, SIZE(map%weights)]))
      ao_operators = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (map%bloch) THEN
         DO ENTRY = 1, map%plan%nentry
            image = map%plan%image(ENTRY)
            CALL dbcsr_get_block_p(source(image)%matrix, map%plan%row(ENTRY), map%plan%col(ENTRY), &
                                   block, found=found)
            IF (.NOT. found) CYCLE
            r = map%plan%row_offset(ENTRY)
            c = map%plan%col_offset(ENTRY)
            DO k = 1, SIZE(map%weights)
               phase = gaussian_phase(map, ENTRY, k)
               CALL add_operator(block, phase, r, c, ao_operators(:, :, k))
            END DO
         END DO
      ELSE
         CALL dbcsr_iterator_start(iterator, source(1)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iterator))
            CALL dbcsr_iterator_next_block(iterator, block=block, row_offset=r, col_offset=c, transposed=transposed)
            IF (transposed) THEN
               CALL add_operator(TRANSPOSE(block), CMPLX(1.0_dp, 0.0_dp, dp), r, c, ao_operators(:, :, 1))
            ELSE
               CALL add_operator(block, CMPLX(1.0_dp, 0.0_dp, dp), r, c, ao_operators(:, :, 1))
            END IF
         END DO
         CALL dbcsr_iterator_stop(iterator)
      END IF
      DO k = 1, SIZE(map%weights)
         CALL map%comm%sum(ao_operators(:, :, k))
      END DO
   END SUBROUTINE qs_upf_inverse_background_operator

! **************************************************************************************************
!> \brief Geometry adjoint of the same native Gaussian soft source at fixed AO occupations.
!>        Uses the original soft task list and its grid force/virial kernels. Native force owners
!>        are unchanged. The virial differentiates Gaussian fields on the moving fractional grid;
!>        the grid measure and other Fourier geometry factors remain the caller's responsibility.
!> \param map Prepared source and unreduced image-density map at the current geometry.
!> \param qs_env Native owner of the same soft task list and PW grids.
!> \param matrix Accepted Hermitian AO occupations, indexed by global k without mesh weights.
!> \param potential Unweighted real-space covector conjugate to the positive Gaussian soft density.
!> \param forces Replicated atomic forces from this source contribution, including the grid measure.
!> \param virial Replicated source virial, including the grid measure.
!> \param kinetic Select the soft kinetic-density response instead of charge.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_background_geometry(map, qs_env, matrix, potential, forces, virial, kinetic)
      TYPE(qs_upf_inverse_gaussian_type), INTENT(INOUT)  :: map
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(dp), INTENT(IN)                            :: matrix(:, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential
      REAL(dp), INTENT(OUT)                              :: forces(:, :), virial(3, 3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: kinetic

      INTEGER                                            :: image
      TYPE(pw_r3d_rs_type)                               :: weighted

      CPASSERT(ASSOCIATED(map%potential))
      CALL gaussian_images(map, matrix)
      DO image = 1, SIZE(map%potential)
         CALL dbcsr_set(map%potential(image)%matrix, 0.0_dp)
      END DO
      CALL weighted%create(potential%pw_grid)
      weighted%array = potential%pw_grid%dvol*potential%array
      CALL integrate_v_rspace(weighted, hmat_kp=map%potential, pmat_kp=map%density, qs_env=qs_env, &
                              calculate_forces=.TRUE., gapw=.TRUE., force_response=forces, virial_response=virial, &
                              compute_tau=kinetic)
      CALL map%comm%sum(forces)
      CALL map%comm%sum(virial)
      ! Native rho_elec stores the energy gradient; return physical forces from this isolated map.
      forces(:, :) = -forces
      CALL weighted%release()
   END SUBROUTINE qs_upf_inverse_background_geometry

END MODULE qs_upf_inverse_gaussian
