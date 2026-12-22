!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Image-resolved inverse coefficients for periodic exchange.
!>        For each ket image Q the home-centered projector integrals define
!>        C_Q = <beta_0|Delta_Q> and B_Q = <beta_0|chi_Q>. Solving the convolution
!>        in real space avoids aliasing the inverse through a finite Bloch mesh.
! **************************************************************************************************
MODULE qs_upf_inverse_lattice
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE qs_upf_inverse,                  ONLY: centered_grid,&
                                              centered_shell,&
                                              qs_upf_inverse_atomic_overlap,&
                                              qs_upf_inverse_centered_pairs
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_lattice_type,&
                                              qs_upf_inverse_type
   USE upf_inverse_lattice,             ONLY: upf_inverse_lattice_adjoint,&
                                              upf_inverse_lattice_error_bounds,&
                                              upf_inverse_lattice_init,&
                                              upf_inverse_lattice_project
   USE upf_radial_fields,               ONLY: upf_radial_fields_periodic
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: qs_upf_inverse_lattice_prepare, qs_upf_inverse_lattice_adjoint

CONTAINS

! **************************************************************************************************
!> \brief Solve W_R + sum_Q C_Q W_(R-Q) = B_R on expanding image shells.
!>        The projector centers are distributed over the point communicator. The support of B remains
!>        separate from the solution domain. Increasing physical shells are accepted only when
!>        both the sequence and uniform Bloch error bounds satisfy the requested tolerance.
!>        These bounds concern the original finite defining quadrature and its supplied images.
!> \param frame Atomic quadrature, Gaussian basis, image list and native geometry.
!> \param state Convolution, original overlaps and retained coefficients.
!> \param tolerance Absolute Frobenius bounds for the W sequence and every Bloch sum.
!> \param info Zero on success, one for LU failure, two for solve failure, three for an
!>        inconclusive uniform inverse bound, four if image expansion cannot resolve the
!>        remaining error and five if the image domain exceeds the integer index range.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_prepare(frame, state, tolerance, info)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_lattice_type), INTENT(OUT)     :: state
      REAL(dp), INTENT(IN)                               :: tolerance
      INTEGER, INTENT(OUT)                               :: info

      COMPLEX(dp), ALLOCATABLE                           :: coupling(:, :, :), rhs(:, :, :)
      INTEGER                                            :: extent(3), i, image, ix, iy, iz, nao, &
                                                            nimages, np, q, status, step(3), &
                                                            support(3)
      INTEGER(int_8)                                     :: capacity, width
      INTEGER, ALLOCATABLE                               :: images(:, :)
      REAL(dp)                                           :: solve_floor

      CPASSERT(.NOT. frame%atom_local .AND. .NOT. frame%direct)
      CPASSERT(ieee_is_finite(tolerance) .AND. tolerance > 0.0_dp)
      state%tolerance = tolerance
      state%solve_tolerance = MIN(0.01_dp*tolerance, 1.0e-12_dp)
      CPASSERT(ALLOCATED(frame%defining_atom_grids))
      np = SIZE(frame%coefficients, 1)
      nao = SIZE(frame%coefficients, 2)
      ALLOCATE (state%overlap_images, SOURCE=frame%images)
      ALLOCATE (coupling(np, np, SIZE(frame%images, 2)), state%overlaps(np, nao, SIZE(frame%images, 2)))
      DO q = 1, SIZE(frame%images, 2)
         CALL qs_upf_inverse_centered_pairs(frame, coupling(:, :, q), state%overlaps(:, :, q), image=frame%images(:, q))
      END DO
      support = MAXVAL(ABS(state%overlap_images), DIM=2)
      step = MIN(frame%periodicity, support)
      extent = 0
      DO
         ! Include exterior images and all three coordinates before forming any index products.
         info = 5
         capacity = HUGE(0)
         capacity = capacity/SIZE(state%overlap_images, 1)
         DO i = 1, 3
            width = 2_int_8*(INT(extent(i), int_8) + support(i)) + 1
            IF (width > capacity) RETURN
            capacity = capacity/width
         END DO
         nimages = PRODUCT(2*extent + 1)
         IF (nimages > HUGE(0)/MAX(1, np)) RETURN
         ALLOCATE (images(3, nimages))
         image = 0
         DO iz = -extent(3), extent(3)
            DO iy = -extent(2), extent(2)
               DO ix = -extent(1), extent(1)
                  image = image + 1
                  images(:, image) = [ix, iy, iz]
               END DO
            END DO
         END DO
         CALL upf_inverse_lattice_init(state%overlap_images, coupling, images, state%inverse, status)
         info = 1
         IF (status /= 0) RETURN
         ALLOCATE (rhs(np, nao, SIZE(images, 2)), state%coefficients(np, nao, SIZE(images, 2)))
         rhs = CMPLX(0.0_dp, 0.0_dp, dp)
         DO i = 1, SIZE(images, 2)
            DO q = 1, SIZE(state%overlap_images, 2)
               IF (ANY(images(:, i) /= state%overlap_images(:, q))) CYCLE
               rhs(:, :, i) = state%overlaps(:, :, q)
               EXIT
            END DO
         END DO
         CALL upf_inverse_lattice_project(state%inverse, rhs, state%coefficients, state%solve_tolerance, status)
         info = 2
         IF (status /= 0) RETURN
         CALL upf_inverse_lattice_error_bounds(state%inverse, state%coefficients, state%overlap_images, &
                                               state%overlaps, state%coefficient_error, state%bloch_error, &
                                               state%lower_bound, solve_floor, status)
         info = 3
         IF (status /= 0) RETURN
         IF (MAX(state%coefficient_error, state%bloch_error) <= tolerance) THEN
            state%ready = .TRUE.
            info = 0
            RETURN
         END IF
         ! Larger shells address exterior equations, not an unresolved interior solve.
         info = 4
         IF (solve_floor >= tolerance .OR. ALL(step == 0)) RETURN
         extent = extent + step
         DEALLOCATE (images, rhs, state%coefficients)
      END DO
   END SUBROUTINE qs_upf_inverse_lattice_prepare

! **************************************************************************************************
!> \brief Return local atomic and cell derivatives of the coupled inverse coefficients.
!>        The projector grid moves rigidly with its atom. Its weights are fixed, and
!>        no derivative with respect to the global density grid is needed.
!> \param frame Original lattice frame.
!> \param state Accepted inverse on the retained images.
!> \param covector Energy derivative with respect to the inverse coefficients.
!> \param atom_geometry Contribution from projectors owned by this rank.
!> \param cell_geometry Cell derivative at fixed home atom positions.
!> \param info Zero if the adjoint converged.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_adjoint(frame, state, covector, atom_geometry, cell_geometry, info)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_lattice_type), INTENT(IN)      :: state
      COMPLEX(dp), INTENT(IN)                            :: covector(:, :, :)
      REAL(dp), INTENT(OUT)                              :: atom_geometry(:, :), cell_geometry(3, 3)
      INTEGER, INTENT(OUT)                               :: info

      COMPLEX(dp), ALLOCATABLE                           :: coupling_covector(:, :, :), &
                                                            overlaps_covector(:, :, :), &
                                                            retained_covector(:, :, :)
      INTEGER                                            :: i, q

      CPASSERT(state%ready)
      CPASSERT(.NOT. frame%atom_local .AND. .NOT. frame%direct)
      CPASSERT(ALL(SHAPE(covector) == SHAPE(state%coefficients)))
      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      ALLOCATE (retained_covector, MOLD=state%coefficients)
      ALLOCATE (coupling_covector, MOLD=state%inverse%coupling)
      ALLOCATE (overlaps_covector, MOLD=state%overlaps)
      CALL upf_inverse_lattice_adjoint(state%inverse, state%coefficients, covector, retained_covector, &
                                       coupling_covector, state%solve_tolerance, info)
      IF (info /= 0) RETURN
      overlaps_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      DO q = 1, SIZE(state%overlap_images, 2)
         DO i = 1, SIZE(state%inverse%images, 2)
            IF (ANY(state%overlap_images(:, q) /= state%inverse%images(:, i))) CYCLE
            overlaps_covector(:, :, q) = retained_covector(:, :, i)
            EXIT
         END DO
      END DO
      CALL centered_kernel_adjoint(frame, state%inverse%kernel_images, coupling_covector, overlaps_covector, &
                                   atom_geometry, cell_geometry)
   END SUBROUTINE qs_upf_inverse_lattice_adjoint

! **************************************************************************************************
!> \brief Transpose the home-centered defining integrals for the coupled RI representation.
!> \param frame Original Gaussian and projector fields.
!> \param images Physical ket images in the same order as the defining convolution.
!> \param coupling_covector Energy derivative of each beta-Delta image integral.
!> \param overlaps_covector Energy derivative of each beta-Gaussian image integral.
!> \param atom_geometry Owner-local atom derivative, including movement of the home quadrature.
!> \param cell_geometry Owner-local lattice derivative at fixed home offsets and atom positions.
! **************************************************************************************************
   SUBROUTINE centered_kernel_adjoint(frame, images, coupling_covector, overlaps_covector, atom_geometry, cell_geometry)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coupling_covector(:, :, :), &
                                                            overlaps_covector(:, :, :)
      REAL(dp), INTENT(OUT)                              :: atom_geometry(:, :), &
                                                            cell_geometry(3, 3)

      COMPLEX(dp), ALLOCATABLE                           :: beta(:, :), delta(:, :), delta_gradient(:, :, :), &
                                                            g_delta(:, :), overlap(:, :), overlap_gradient(:, :)
      INTEGER                                            :: atom, axis, center, first, home, image, ir, kind, last, &
                                                            na, nao, nproj, p, q, single_image(3, 1)
      REAL(dp)                                           :: response, direction(3)
      REAL(dp), ALLOCATABLE                              :: angular_weights(:), directions(:, :), points(:, :), &
                                                            radial_beta(:), weights(:)
      TYPE(grid_atom_type), POINTER                      :: grid

      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      nao = SIZE(frame%coefficients, 2)
      nproj = SIZE(frame%coefficients, 1)
      DO center = frame%point_comm%mepos + 1, SIZE(frame%center_atoms), frame%point_comm%num_pe
         home = frame%center_atoms(center)
         kind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         grid => frame%defining_atom_grids(kind)%grid
         CPASSERT(ASSOCIATED(grid))
         CALL centered_grid(frame%defining_atom_grids(kind), directions, angular_weights)
         na = SIZE(angular_weights)
         ALLOCATE (points(3, na), weights(na), radial_beta(last - first + 1), beta(na, last - first + 1), &
                   delta(na, nproj), delta_gradient(na, nproj, 3), g_delta(na, nproj), &
                   overlap(last - first + 1, nao), overlap_gradient(last - first + 1, nao))
         DO image = 1, SIZE(images, 2)
            single_image(:, 1) = images(:, image)
            DO atom = 1, SIZE(frame%bases)
               p = frame%ao_first(atom)
               q = frame%ao_last(atom)
               IF (ALL(overlaps_covector(first:last, p:q, image) == 0.0_dp)) CYCLE
               DO axis = 1, 3
                  direction = 0.0_dp
                  direction(axis) = 1.0_dp
                  CALL qs_upf_inverse_atomic_overlap(frame%bases(atom)%gto_basis_set, &
                                   frame%defining_atom_grids(kind)%projectors, frame%positions(:, home), frame%positions(:, atom), &
                                                     frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], overlap(:, p:q), &
                                                     response=overlap_gradient(:, p:q), ao_response=direction)
                  response = REAL(SUM(CONJG(overlaps_covector(first:last, p:q, image))*overlap_gradient(:, p:q)), dp)
                  IF (home /= atom) THEN
                     atom_geometry(axis, home) = atom_geometry(axis, home) - response
                     atom_geometry(axis, atom) = atom_geometry(axis, atom) + response
                  END IF
                  cell_geometry(axis, :) = cell_geometry(axis, :) + response*REAL(images(:, image), dp)
               END DO
            END DO
         END DO
         DO ir = 1, grid%nr
            IF (grid%rad(ir) >= frame%beta_cache(kind)%radius) CYCLE
            CALL centered_shell(frame, center, grid%rad(ir), directions, points, beta, radial_beta)
            weights(:) = grid%wr(ir)*angular_weights
            DO image = 1, SIZE(images, 2)
               IF (ALL(coupling_covector(first:last, :, image) == 0.0_dp)) CYCLE
               g_delta(:, :) = SPREAD(weights, 2, nproj)*MATMUL(beta, coupling_covector(first:last, :, image))
               single_image(:, 1) = images(:, image)
               DO atom = 1, SIZE(frame%center_atoms)
                  IF (atom == center .AND. ALL(images(:, image) == 0)) CYCLE
                  p = frame%projector_first(atom)
                  q = frame%projector_last(atom)
                  IF (ALL(g_delta(:, p:q) == 0.0_dp)) CYCLE
                  CALL upf_radial_fields_periodic(frame%delta_cache(frame%center_kinds(atom)), points, &
                                 frame%positions(:, frame%center_atoms(atom)), frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], &
                                                  delta(:, p:q), delta_gradient(:, p:q, :))
                  CALL field_geometry(g_delta(:, p:q), delta_gradient(:, p:q, :), frame%center_atoms(atom))
               END DO
            END DO
         END DO
         DEALLOCATE (directions, angular_weights, points, weights, radial_beta, beta, delta, delta_gradient, g_delta, &
                     overlap, overlap_gradient)
      END DO

   CONTAINS

! **************************************************************************************************
!> \brief Move the ket relative to the home projector, including its physical image translation.
!> \param covector Energy gradient with respect to the sampled partial-wave differences.
!> \param gradient Cartesian gradients of the partial-wave differences.
!> \param ket_atom Atom carrying the translated partial waves.
! **************************************************************************************************
      SUBROUTINE field_geometry(covector, gradient, ket_atom)
         COMPLEX(dp), INTENT(IN)                            :: covector(:, :), gradient(:, :, :)
         INTEGER, INTENT(IN)                                :: ket_atom

         INTEGER                                            :: axis
         REAL(dp)                                           :: contraction

         DO axis = 1, 3
            contraction = REAL(SUM(CONJG(covector)*gradient(:, :, axis)), dp)
            atom_geometry(axis, home) = atom_geometry(axis, home) + contraction
            atom_geometry(axis, ket_atom) = atom_geometry(axis, ket_atom) - contraction
            cell_geometry(axis, :) = cell_geometry(axis, :) - contraction*REAL(images(:, image), dp)
         END DO
      END SUBROUTINE field_geometry
   END SUBROUTINE centered_kernel_adjoint

END MODULE qs_upf_inverse_lattice
