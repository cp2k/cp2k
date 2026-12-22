!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Original scalar USPP charge augmentation in the inverse Quickstep projector frame.
!>        Charge kernels are periodic, without a Bloch phase; W carries the k dependence.
!>        Kinetic augmentation is independent and is not inferred from the charge kernels.
! **************************************************************************************************
MODULE qs_upf_inverse_augmentation
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: invmat
   USE message_passing,                 ONLY: mp_comm_type
   USE pw_grid_types,                   ONLY: FULLSPACE,&
                                              HALFSPACE,&
                                              PW_MODE_LOCAL,&
                                              pw_grid_type
   USE pw_methods,                      ONLY: pw_derive,&
                                              pw_real_fourier_aliases,&
                                              pw_transfer
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_type
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_augmentation_type
   USE upf_inverse,                     ONLY: upf_inverse_kinetic_evaluate,&
                                              upf_inverse_kinetic_type
   USE uspp_augmentation,               ONLY: uspp_augmentation_collocate_atom,&
                                              uspp_augmentation_fourier,&
                                              uspp_augmentation_init,&
                                              uspp_augmentation_integrate_atom,&
                                              uspp_augmentation_prepare_fourier,&
                                              uspp_augmentation_prepare_realspace,&
                                              uspp_augmentation_realspace,&
                                              uspp_augmentation_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: qs_upf_inverse_augmentation_type, qs_upf_inverse_augmentation_prepare
   PUBLIC :: qs_upf_inverse_augmentation_collocate, qs_upf_inverse_augmentation_integrate
   PUBLIC :: qs_upf_inverse_augmentation_response, qs_upf_inverse_augmentation_release
   PUBLIC :: qs_upf_inverse_augmentation_fourier_collocate, &
             qs_upf_inverse_augmentation_fourier_integrate
   PUBLIC :: qs_upf_inverse_augmentation_fourier_response

   PUBLIC :: qs_upf_inverse_kinetic_collocate, qs_upf_inverse_kinetic_operator

CONTAINS

! **************************************************************************************************
!> \brief Own original Q caches in the native magnetic-projector order, without changing QS state.
!> \param ks_env Live native KS environment used for frame.
!> \param frame Prepared inverse frame with selected nonghost USPP centers.
!> \param augmentation New owned original radial/angular caches.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_augmentation_prepare(ks_env, frame, augmentation)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_augmentation_type), &
         INTENT(OUT)                                     :: augmentation

      INTEGER                                            :: center, first, ikind, last
      REAL(dp)                                           :: metric_difference
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CPASSERT((frame%atom_local .OR. frame%inverse%ready))
      CALL get_ks_env(ks_env, qs_kind_set=kinds)
      CPASSERT(ASSOCIATED(kinds))
      ALLOCATE (augmentation%kinds(SIZE(kinds)))
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         ikind = frame%center_kinds(center)
         IF (augmentation%kinds(ikind)%nproj /= 0) CYCLE
         CALL uspp_augmentation_init(kinds(ikind)%sgp_potential%upf_data, &
                                     kinds(ikind)%sgp_potential%upf_projectors, augmentation%kinds(ikind))
         CALL uspp_augmentation_prepare_realspace(kinds(ikind)%sgp_potential%upf_data, augmentation%kinds(ikind))
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         CPASSERT(augmentation%kinds(ikind)%nproj == last - first + 1)
         metric_difference = MAXVAL(ABS(augmentation%kinds(ikind)%q - REAL(frame%radial_q(first:last, first:last), dp)))
         CPASSERT(metric_difference == 0.0_dp)
      END DO
   END SUBROUTINE qs_upf_inverse_augmentation_prepare

! **************************************************************************************************
!> \brief Add original charge augmentation and its Cartesian gradient to matching local point rows.
!>        Only same-center projector blocks enter Q; inverse intercenter coupling remains in W.
!> \param frame ...
!> \param augmentation ...
!> \param projector_density Full Hermitian W P W^dagger, including occupations and k weights.
!> \param density Local density, incremented without weights.
!> \param gradient Local physical Cartesian density gradient, axis last, incremented.
!> \param points Optional evaluation points, independent of the frame's defining quadrature.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_augmentation_collocate(frame, augmentation, projector_density, density, gradient, points)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: projector_density(:, :)
      REAL(dp), INTENT(INOUT)                            :: density(:), gradient(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: points(:, :)

      INTEGER                                            :: atom, center, first, ikind, image, last, &
                                                            n
      REAL(dp)                                           :: hermiticity, position(3), tolerance
      REAL(dp), ALLOCATABLE                              :: displacements(:, :), g(:, :)

      CPASSERT((frame%atom_local .OR. frame%inverse%ready))
      n = SIZE(frame%coefficients, 1)
      CPASSERT(ALL(SHAPE(projector_density) == [n, n]))
      IF (PRESENT(points)) THEN
         CPASSERT(ALL(SHAPE(points) == [3, SIZE(density)]))
      ELSE
         CPASSERT(SIZE(density) == SIZE(frame%weights))
      END IF
      CPASSERT(ALL(SHAPE(gradient) == [SIZE(density), 3]))
      tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(projector_density)))
      hermiticity = MAXVAL(ABS(projector_density - CONJG(TRANSPOSE(projector_density))))
      CPASSERT(hermiticity <= tolerance)
      ALLOCATE (displacements(3, SIZE(density)), g(3, SIZE(density)))
      g = 0.0_dp
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         atom = frame%center_atoms(center)
         ikind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         DO image = 1, SIZE(frame%images, 2)
            position = frame%positions(:, atom) + MATMUL(frame%cell, REAL(frame%images(:, image), dp))
            IF (PRESENT(points)) THEN
               displacements(:, :) = points - SPREAD(position, 2, SIZE(density))
            ELSE
               displacements(:, :) = frame%points - SPREAD(position, 2, SIZE(density))
            END IF
            CALL uspp_augmentation_collocate_atom(augmentation%kinds(ikind), displacements, &
                                                  REAL(projector_density(first:last, first:last), dp), density, g)
         END DO
      END DO
      gradient = gradient + TRANSPOSE(g)
   END SUBROUTINE qs_upf_inverse_augmentation_collocate

! **************************************************************************************************
!> \brief Integrate the adjoint of the same original charge/gradient image sum, with one reduction.
!> \param frame ...
!> \param augmentation ...
!> \param vdensity Unweighted potential conjugate to the augmented density.
!> \param vgradient Unweighted potential conjugate to its Cartesian gradient, axis last.
!> \param projector_operator New full projector operator; original Q contributes only same-center blocks.
!> \param points Optional evaluation points, required with weights and comm.
!> \param weights Optional measure of the evaluation quadrature, including any partition weights.
!> \param comm Optional communicator distributing the evaluation points.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_augmentation_integrate(frame, augmentation, vdensity, vgradient, projector_operator, &
                                                    points, weights, comm)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      REAL(dp), INTENT(IN)                               :: vdensity(:), vgradient(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: projector_operator(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: points(:, :), weights(:)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      INTEGER                                            :: atom, center, first, ikind, image, last
      REAL(dp)                                           :: position(3)
      REAL(dp), ALLOCATABLE                              :: displacements(:, :), matrix(:, :)

      CALL check_operator(frame, vdensity, vgradient, projector_operator, points)
      IF (PRESENT(points)) THEN
         CPASSERT(PRESENT(weights) .AND. PRESENT(comm))
         CPASSERT(SIZE(weights) == SIZE(vdensity))
      ELSE
         CPASSERT(.NOT. PRESENT(weights) .AND. .NOT. PRESENT(comm))
      END IF
      projector_operator = CMPLX(0.0_dp, 0.0_dp, dp)
      ALLOCATE (displacements(3, SIZE(vdensity)))
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         atom = frame%center_atoms(center)
         ikind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         ALLOCATE (matrix(last - first + 1, last - first + 1))
         DO image = 1, SIZE(frame%images, 2)
            position = frame%positions(:, atom) + MATMUL(frame%cell, REAL(frame%images(:, image), dp))
            IF (PRESENT(points)) THEN
               displacements(:, :) = points - SPREAD(position, 2, SIZE(vdensity))
               CALL uspp_augmentation_integrate_atom(augmentation%kinds(ikind), displacements, weights, &
                                                     vdensity, TRANSPOSE(vgradient), matrix)
            ELSE
               displacements(:, :) = frame%points - SPREAD(position, 2, SIZE(vdensity))
               CALL uspp_augmentation_integrate_atom(augmentation%kinds(ikind), displacements, frame%weights, &
                                                     vdensity, TRANSPOSE(vgradient), matrix)
            END IF
            projector_operator(first:last, first:last) = projector_operator(first:last, first:last) + matrix
         END DO
         DEALLOCATE (matrix)
      END DO
      IF (PRESENT(comm)) THEN
         CALL comm%sum(projector_operator)
      ELSE
         CALL frame%point_comm%sum(projector_operator)
      END IF
   END SUBROUTINE qs_upf_inverse_augmentation_integrate

! **************************************************************************************************
!> \brief Original Q Fourier kernel projected onto the real tensor-product grid.
!>        Retain both signs independently at every even-grid boundary, with the same average
!>        for density, its adjoint, center response and cell response. Original radial data and
!>        the bounded per-vector radial cache are unchanged.
!> \param augmentation Original radial and angular kernels.
!> \param grid Native reciprocal vectors and Nyquist boundaries.
!> \param index Local Fourier coefficient index.
!> \param position Original atomic center.
!> \param kernel Projected Fourier charge kernel.
!> \param derivative Optional Cartesian center derivative.
!> \param strain Optional fixed-fractional-center strain derivative, including inverse volume.
! **************************************************************************************************
   SUBROUTINE augmentation_grid_fourier(augmentation, grid, index, position, kernel, derivative, strain)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      TYPE(pw_grid_type), INTENT(IN)                     :: grid
      INTEGER, INTENT(IN)                                :: index
      REAL(dp), INTENT(IN)                               :: position(3)
      COMPLEX(dp), INTENT(OUT)                           :: kernel(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: derivative(:, :, :), strain(:, :, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: response(:, :, :, :)
      COMPLEX(dp) :: work(SIZE(kernel, 1), SIZE(kernel, 2))
      INTEGER                                            :: alias, axis, count
      REAL(dp)                                           :: vectors(3, 8), weight

      CALL pw_real_fourier_aliases(grid, index, vectors, count)
      weight = 1.0_dp/REAL(count, dp)
      kernel = 0.0_dp
      IF (PRESENT(derivative)) derivative = 0.0_dp
      IF (PRESENT(strain)) THEN
         ALLOCATE (response(SIZE(kernel, 1), SIZE(kernel, 2), 3, 3))
         strain = 0.0_dp
      END IF
      DO alias = 1, count
         CALL uspp_augmentation_fourier(augmentation, vectors(:, alias), position, grid%vol, work, response, grid_index=index)
         kernel = kernel + weight*work
         IF (PRESENT(derivative)) THEN
            DO axis = 1, 3
               derivative(:, :, axis) = derivative(:, :, axis) + weight*CMPLX(0.0_dp, -vectors(axis, alias), dp)*work
            END DO
         END IF
         IF (PRESENT(strain)) strain = strain + weight*response
      END DO
   END SUBROUTINE augmentation_grid_fourier

! **************************************************************************************************
!> \brief Native real-grid adjoint of the projected original Q kernel and its geometry responses.
!> \param augmentation Original radial and angular kernels.
!> \param grid Native reciprocal layout and volume.
!> \param position Original atomic center.
!> \param potential Native Fourier potential without volume or multiplicity.
!> \param multiplicity One for full-space coefficients, two for retained half-space pairs.
!> \param matrix Real symmetric projector operator, overwritten.
!> \param derivative Optional Cartesian center response.
!> \param strain Optional fixed-fractional-center density strain response.
! **************************************************************************************************
   SUBROUTINE augmentation_grid_integrate(augmentation, grid, position, potential, multiplicity, matrix, derivative, strain)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      TYPE(pw_grid_type), INTENT(IN)                     :: grid
      REAL(dp), INTENT(IN)                               :: position(3)
      COMPLEX(dp), INTENT(IN)                            :: potential(:)
      REAL(dp), INTENT(IN)                               :: multiplicity(:)
      REAL(dp), INTENT(OUT)                              :: matrix(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: derivative(:, :, :), strain(:, :, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: cell(:, :, :, :), center(:, :, :)
      INTEGER                                            :: axis, index, second
      REAL(dp)                                           :: weight
      COMPLEX(dp) :: kernel(SIZE(matrix, 1), SIZE(matrix, 2))

      CPASSERT(SIZE(potential) == SIZE(grid%g, 2))
      CPASSERT(SIZE(multiplicity) == SIZE(potential))
      matrix = 0.0_dp
      IF (PRESENT(derivative)) THEN
         ALLOCATE (center(SIZE(matrix, 1), SIZE(matrix, 2), 3))
         derivative = 0.0_dp
      END IF
      IF (PRESENT(strain)) THEN
         ALLOCATE (cell(SIZE(matrix, 1), SIZE(matrix, 2), 3, 3))
         strain = 0.0_dp
      END IF
      DO index = 1, SIZE(potential)
         CALL augmentation_grid_fourier(augmentation, grid, index, position, kernel, center, cell)
         weight = grid%vol*multiplicity(index)
         matrix = matrix + weight*REAL(CONJG(kernel)*potential(index), dp)
         IF (PRESENT(derivative)) THEN
            DO axis = 1, 3
               derivative(:, :, axis) = derivative(:, :, axis) + weight*REAL(CONJG(center(:, :, axis))*potential(index), dp)
            END DO
         END IF
         IF (PRESENT(strain)) THEN
            DO second = 1, 3
               DO axis = 1, 3
                  strain(:, :, axis, second) = strain(:, :, axis, second) + &
                                               weight*REAL(CONJG(cell(:, :, axis, second))*potential(index), dp)
               END DO
            END DO
         END IF
      END DO
   END SUBROUTINE augmentation_grid_integrate

! **************************************************************************************************
!> \brief Add periodic original Q through native FFTs; its zero mode retains the reference radial q.
!>        Charge has no Bloch phase. The real-grid projection precedes each spectral gradient.
!> \param frame Prepared inverse frame on this physical-cell PW grid.
!> \param augmentation Original kernels; only their bounded Fourier caches are updated.
!> \param projector_density Full Hermitian W P W^dagger, with occupations and k weights.
!> \param density Matching native real density, incremented.
!> \param gradient Matching physical Cartesian density gradient, incremented.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_augmentation_fourier_collocate(frame, augmentation, projector_density, density, gradient)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_augmentation_type), &
         INTENT(INOUT)                                   :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: projector_density(:, :)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: density, gradient(3)

      COMPLEX(dp), ALLOCATABLE                           :: kernel(:, :)
      INTEGER                                            :: atom, axis, center, first, ikind, index, &
                                                            last, orders(3)
      REAL(dp)                                           :: hermiticity, tolerance
      TYPE(pw_c1d_gs_type)                               :: charge_g, derivative_g
      TYPE(pw_r3d_rs_type)                               :: work_r

      CALL check_fourier_grid(frame, density%pw_grid)
      CPASSERT(ALL(SHAPE(projector_density) == SIZE(frame%coefficients, 1)))
      tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(projector_density)))
      hermiticity = MAXVAL(ABS(projector_density - CONJG(TRANSPOSE(projector_density))))
      CPASSERT(hermiticity <= tolerance)
      CALL charge_g%create(density%pw_grid)
      CALL derivative_g%create(density%pw_grid)
      CALL work_r%create(density%pw_grid)
      charge_g%array = CMPLX(0.0_dp, 0.0_dp, dp)
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         atom = frame%center_atoms(center)
         ikind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         CALL uspp_augmentation_prepare_fourier(augmentation%kinds(ikind), density%pw_grid%g)
         ALLOCATE (kernel(last - first + 1, last - first + 1))
         DO index = 1, SIZE(charge_g%array)
            CALL augmentation_grid_fourier(augmentation%kinds(ikind), density%pw_grid, index, &
                                           frame%positions(:, atom), kernel)
            charge_g%array(index) = charge_g%array(index) + SUM(REAL(projector_density(first:last, first:last), dp)*kernel)
         END DO
         DEALLOCATE (kernel)
      END DO
      CALL pw_transfer(charge_g, work_r)
      density%array = density%array + work_r%array
      ! Retain the same real function for gradients, including the FULLSPACE Nyquist projection.
      CALL pw_transfer(work_r, charge_g)
      DO axis = 1, 3
         CPASSERT(ASSOCIATED(gradient(axis)%pw_grid, density%pw_grid))
         orders = 0
         orders(axis) = 1
         derivative_g%array = charge_g%array
         CALL pw_derive(derivative_g, orders)
         CALL pw_transfer(derivative_g, work_r)
         gradient(axis)%array = gradient(axis)%array + work_r%array
      END DO
      CALL charge_g%release()
      CALL derivative_g%release()
      CALL work_r%release()
   END SUBROUTINE qs_upf_inverse_augmentation_fourier_collocate

! **************************************************************************************************
!> \brief Adjoint of the native real-grid Fourier charge/gradient map.
!>        Real-grid projection also enters -div(vgradient), including FULLSPACE Nyquist modes.
!>        The original Q/q data are unchanged; unweighted conjugate potentials are required.
!> \param frame ...
!> \param augmentation ...
!> \param vdensity Potential conjugate to augmented density.
!> \param vgradient Potentials conjugate to physical Cartesian grad(n), not sigma.
!> \param projector_operator Full original-Q projector operator, overwritten and reduced once.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_augmentation_fourier_integrate(frame, augmentation, vdensity, vgradient, projector_operator)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_augmentation_type), &
         INTENT(INOUT)                                   :: augmentation
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: vdensity, vgradient(3)
      COMPLEX(dp), INTENT(OUT)                           :: projector_operator(:, :)

      INTEGER                                            :: atom, center, first, ikind, last
      REAL(dp), ALLOCATABLE                              :: matrix(:, :), multiplicity(:)
      TYPE(pw_c1d_gs_type)                               :: potential_g

      CALL check_fourier_grid(frame, vdensity%pw_grid)
      CPASSERT(ALL(SHAPE(projector_operator) == SIZE(frame%coefficients, 1)))
      CALL potential_g%create(vdensity%pw_grid)
      CALL fourier_potential(vdensity, vgradient, potential_g)
      ALLOCATE (multiplicity(SIZE(potential_g%array)))
      multiplicity = 1.0_dp
      IF (vdensity%pw_grid%grid_span == HALFSPACE) THEN
         multiplicity = 2.0_dp
         IF (vdensity%pw_grid%have_g0) multiplicity(1) = 1.0_dp
      END IF
      projector_operator = CMPLX(0.0_dp, 0.0_dp, dp)
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         atom = frame%center_atoms(center)
         ikind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         ALLOCATE (matrix(last - first + 1, last - first + 1))
         CALL uspp_augmentation_prepare_fourier(augmentation%kinds(ikind), vdensity%pw_grid%g)
         CALL augmentation_grid_integrate(augmentation%kinds(ikind), vdensity%pw_grid, &
                                          frame%positions(:, atom), potential_g%array, multiplicity, matrix)
         projector_operator(first:last, first:last) = matrix
         DEALLOCATE (matrix)
      END DO
      IF (vdensity%pw_grid%para%mode /= PW_MODE_LOCAL) CALL frame%point_comm%sum(projector_operator)
      CALL potential_g%release()
   END SUBROUTINE qs_upf_inverse_augmentation_fourier_integrate

! **************************************************************************************************
!> \brief Geometry/potential response of the same native Fourier charge/gradient adjoint.
!>        Reciprocal indices and real-grid rows are fixed; points follow the cell affinely.
!>        Includes moving centers, Cartesian reciprocal vectors, volume measure and gradient adjoint.
!>        W and its response enter the subsequent AO pullback, not this original-Q operator.
!> \param frame ...
!> \param augmentation ...
!> \param vdensity Unweighted conjugate potential on fixed fractional grid rows.
!> \param vgradient Potentials conjugate to the physical Cartesian density gradient.
!> \param atom_response Cartesian responses of all native atoms.
!> \param cell_response Cartesian lattice-vector response.
!> \param vdensity_response Response of the unweighted potential at each moving grid row.
!> \param vgradient_response Response of the Cartesian conjugate potentials at each grid row.
!> \param projector_operator Original-Q operator used for the derivative of the projector coefficients.
!> \param response Original-Q projector operator response, overwritten and reduced once.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_augmentation_fourier_response(frame, augmentation, vdensity, vgradient, &
                                                           atom_response, cell_response, vdensity_response, &
                                                           vgradient_response, projector_operator, response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_augmentation_type), &
         INTENT(INOUT)                                   :: augmentation
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: vdensity, vgradient(3)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), cell_response(3, 3)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: vdensity_response, vgradient_response(3)
      COMPLEX(dp), INTENT(OUT)                           :: projector_operator(:, :), response(:, :)

      INTEGER                                            :: atom, axis, center, first, ikind, info, &
                                                            last, second
      LOGICAL                                            :: active(0:3), active_response(0:3), &
                                                            cell_moves, gradient_moves(3), &
                                                            need_response
      REAL(dp)                                           :: cell_inverse(3, 3), displacement(3), &
                                                            strain(3, 3), volume_response
      REAL(dp), ALLOCATABLE :: derivative(:, :, :), g_response(:, :), matrix(:, :), &
         multiplicity(:), potential_matrix(:, :), strain_matrix(:, :, :, :)
      TYPE(pw_c1d_gs_type)                               :: derivative_g, potential_g, response_g
      TYPE(pw_r3d_rs_type)                               :: work_r

      CALL check_fourier_grid(frame, vdensity%pw_grid)
      CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
      CPASSERT(ALL(SHAPE(response) == SIZE(frame%coefficients, 1)))
      CPASSERT(ALL(SHAPE(projector_operator) == SHAPE(response)))
      CPASSERT(ASSOCIATED(vdensity_response%pw_grid, vdensity%pw_grid))
      cell_inverse = frame%cell
      CALL invmat(cell_inverse, info)
      CPASSERT(info == 0)
      strain = MATMUL(cell_response, cell_inverse)
      volume_response = strain(1, 1) + strain(2, 2) + strain(3, 3)
      cell_moves = ANY(strain /= 0.0_dp)
      CALL potential_g%create(vdensity%pw_grid)
      CALL response_g%create(vdensity%pw_grid)
      CALL fourier_potential(vdensity, vgradient, potential_g, active)
      CALL fourier_potential(vdensity_response, vgradient_response, response_g, active_response)
      ! Only a moving reciprocal vector contributes to the derivative of -div(vgradient).
      gradient_moves = active(1:3) .AND. ANY(strain /= 0.0_dp, DIM=1)
      need_response = ANY(active_response) .OR. ANY(gradient_moves)
      IF (ANY(gradient_moves)) THEN
         ALLOCATE (g_response(3, SIZE(vdensity%pw_grid%g, 2)))
         g_response(:, :) = -MATMUL(TRANSPOSE(strain), vdensity%pw_grid%g)
         CALL derivative_g%create(vdensity%pw_grid)
         CALL work_r%create(vdensity%pw_grid)
         DO axis = 1, 3
            IF (.NOT. gradient_moves(axis)) CYCLE
            CALL pw_transfer(vgradient(axis), derivative_g)
            derivative_g%array = derivative_g%array*CMPLX(0.0_dp, -g_response(axis, :), dp)
            CALL pw_transfer(derivative_g, work_r)
            CALL pw_transfer(work_r, derivative_g)
            response_g%array = response_g%array + derivative_g%array
         END DO
         CALL derivative_g%release()
         CALL work_r%release()
      END IF
      ALLOCATE (multiplicity(SIZE(potential_g%array)))
      multiplicity = 1.0_dp
      IF (vdensity%pw_grid%grid_span == HALFSPACE) THEN
         multiplicity = 2.0_dp
         IF (vdensity%pw_grid%have_g0) multiplicity(1) = 1.0_dp
      END IF
      projector_operator = CMPLX(0.0_dp, 0.0_dp, dp)
      response = CMPLX(0.0_dp, 0.0_dp, dp)
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         atom = frame%center_atoms(center)
         ikind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         displacement = atom_response(:, atom) - MATMUL(strain, frame%positions(:, atom))
         CALL uspp_augmentation_prepare_fourier(augmentation%kinds(ikind), vdensity%pw_grid%g)
         ALLOCATE (matrix(last - first + 1, last - first + 1))
         matrix = 0.0_dp
         IF (ANY(active)) THEN
            ! Unallocated arrays omit the corresponding optional kernel derivatives.
            IF (ANY(displacement /= 0.0_dp)) ALLOCATE (derivative(last - first + 1, last - first + 1, 3))
            IF (cell_moves) ALLOCATE (strain_matrix(last - first + 1, last - first + 1, 3, 3))
            CALL augmentation_grid_integrate(augmentation%kinds(ikind), vdensity%pw_grid, &
                                             frame%positions(:, atom), potential_g%array, multiplicity, matrix, &
                                             derivative, strain_matrix)
            projector_operator(first:last, first:last) = matrix
            matrix(:, :) = volume_response*matrix
         END IF
         IF (need_response) THEN
            ALLOCATE (potential_matrix(last - first + 1, last - first + 1))
            CALL augmentation_grid_integrate(augmentation%kinds(ikind), vdensity%pw_grid, &
                                             frame%positions(:, atom), response_g%array, multiplicity, potential_matrix)
            matrix(:, :) = matrix + potential_matrix
            DEALLOCATE (potential_matrix)
         END IF
         DO axis = 1, 3
            IF (ALLOCATED(derivative)) matrix(:, :) = matrix + displacement(axis)*derivative(:, :, axis)
            IF (ALLOCATED(strain_matrix)) THEN
               DO second = 1, 3
                  matrix(:, :) = matrix + strain(axis, second)*strain_matrix(:, :, axis, second)
               END DO
            END IF
         END DO
         response(first:last, first:last) = matrix
         IF (ALLOCATED(derivative)) DEALLOCATE (derivative)
         IF (ALLOCATED(strain_matrix)) DEALLOCATE (strain_matrix)
         DEALLOCATE (matrix)
      END DO
      IF (vdensity%pw_grid%para%mode /= PW_MODE_LOCAL) THEN
         CALL frame%point_comm%sum(projector_operator)
         CALL frame%point_comm%sum(response)
      END IF
      CALL potential_g%release()
      CALL response_g%release()
   END SUBROUTINE qs_upf_inverse_augmentation_fourier_response

! **************************************************************************************************
!> \brief Fold the projected spectral gradient adjoint into an unweighted scalar potential.
!> \param vdensity ...
!> \param vgradient ...
!> \param potential_g Allocated matching Fourier field, overwritten.
!> \param active Optional detection of nonzero scalar and gradient fields for geometry derivatives.
! **************************************************************************************************
   SUBROUTINE fourier_potential(vdensity, vgradient, potential_g, active)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: vdensity, vgradient(3)
      TYPE(pw_c1d_gs_type), INTENT(INOUT)                :: potential_g
      LOGICAL, INTENT(OUT), OPTIONAL                     :: active(0:3)

      INTEGER                                            :: axis, nonzero(0:3), orders(3)
      TYPE(pw_c1d_gs_type)                               :: derivative_g
      TYPE(pw_r3d_rs_type)                               :: work_r

      CPASSERT(ASSOCIATED(potential_g%pw_grid, vdensity%pw_grid))
      DO axis = 1, 3
         CPASSERT(ASSOCIATED(vgradient(axis)%pw_grid, vdensity%pw_grid))
      END DO
      nonzero = 1
      IF (PRESENT(active)) THEN
         nonzero(0) = MERGE(1, 0, ANY(vdensity%array /= 0.0_dp))
         DO axis = 1, 3
            nonzero(axis) = MERGE(1, 0, ANY(vgradient(axis)%array /= 0.0_dp))
         END DO
         ! All ranks must perform the same FFTs, including those with an empty slab.
         IF (vdensity%pw_grid%para%mode /= PW_MODE_LOCAL) CALL vdensity%pw_grid%para%group%max(nonzero)
         active = nonzero /= 0
      END IF
      IF (nonzero(0) /= 0) THEN
         CALL pw_transfer(vdensity, potential_g)
      ELSE
         potential_g%array = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (ALL(nonzero(1:3) == 0)) RETURN
      CALL derivative_g%create(vdensity%pw_grid)
      CALL work_r%create(vdensity%pw_grid)
      DO axis = 1, 3
         IF (nonzero(axis) == 0) CYCLE
         orders = 0
         orders(axis) = 1
         CALL pw_transfer(vgradient(axis), derivative_g)
         CALL pw_derive(derivative_g, orders)
         CALL pw_transfer(derivative_g, work_r)
         CALL pw_transfer(work_r, derivative_g)
         potential_g%array = potential_g%array - derivative_g%array
      END DO
      CALL derivative_g%release()
      CALL work_r%release()
   END SUBROUTINE fourier_potential

! **************************************************************************************************
!> \brief Require the native real/reciprocal FFT layout of the same physical-cell point frame.
!> \param frame ...
!> \param grid ...
! **************************************************************************************************
   SUBROUTINE check_fourier_grid(frame, grid)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: grid

      INTEGER                                            :: axis, npoints
      REAL(dp)                                           :: difference, tolerance

      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      CPASSERT(ASSOCIATED(grid))
      CPASSERT(ASSOCIATED(grid%g) .AND. grid%vol > 0.0_dp)
      ! The quadrature follows the real-space rectangle, not the reciprocal block.
      IF (frame%coarse_points >= 0) THEN
         CPASSERT(frame%coarse_points == PRODUCT(MAX(0, grid%npts_local)))
         npoints = frame%coarse_points + 2*frame%patch_points
         CPASSERT(SIZE(frame%weights) == npoints)
         CPASSERT(ALL(frame%weights(:frame%coarse_points) == grid%dvol))
      ELSE
         CPASSERT(SIZE(frame%weights) == PRODUCT(MAX(0, grid%npts_local)))
         CPASSERT(ALL(frame%weights == grid%dvol))
      END IF
      CPASSERT(grid%grid_span == FULLSPACE .OR. grid%grid_span == HALFSPACE)
      IF (grid%grid_span == HALFSPACE) THEN
         CPASSERT(ALL(MODULO(grid%npts, 2) == 1))
      END IF
      tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(frame%cell)))
      DO axis = 1, 3
         difference = MAXVAL(ABS(grid%dh(:, axis)*grid%npts(axis) - frame%cell(:, axis)))
         CPASSERT(difference <= tolerance)
      END DO
      IF (grid%para%mode /= PW_MODE_LOCAL) THEN
         CPASSERT(grid%para%group%mp_comm_type == frame%point_comm)
      ELSE
         CPASSERT(frame%point_comm%num_pe == 1)
      END IF
   END SUBROUTINE check_fourier_grid

! **************************************************************************************************
!> \brief Differentiate the same Q image sum, including its spatial gradient and original measure.
!>        Image membership is fixed. Inverse-coefficient responses belong to the later W pullback.
!> \param frame ...
!> \param augmentation ...
!> \param vdensity ...
!> \param vgradient ...
!> \param point_response Local Cartesian point responses, axis first.
!> \param atom_response Responses of all native atom positions, axis first.
!> \param cell_response Physical-cell response for the same fixed images.
!> \param weights_response Response of the same original local quadrature measure.
!> \param vdensity_response Explicit response of the conjugate potential.
!> \param vgradient_response ...
!> \param response New full projector-operator response, reduced once over point rows.
!> \param points Optional evaluation points, required with weights and comm.
!> \param weights Optional measure of the evaluation quadrature.
!> \param comm Optional communicator distributing the evaluation points.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_augmentation_response(frame, augmentation, vdensity, vgradient, &
                                                   point_response, atom_response, cell_response, weights_response, &
                                                   vdensity_response, vgradient_response, response, points, weights, comm)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      REAL(dp), INTENT(IN) :: vdensity(:), vgradient(:, :), point_response(:, :), &
         atom_response(:, :), cell_response(3, 3), weights_response(:), vdensity_response(:), &
         vgradient_response(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: points(:, :), weights(:)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      INTEGER                                            :: atom, axis, center, first, ikind, image, &
                                                            last, n, point
      REAL(dp)                                           :: dr(3), position(3), r(3), radius2, weight
      REAL(dp), ALLOCATABLE                              :: dq(:, :, :), dterm(:, :), &
                                                            hq(:, :, :, :), q(:, :), term(:, :)

      CALL check_operator(frame, vdensity, vgradient, response, points)
      IF (PRESENT(points)) THEN
         CPASSERT(PRESENT(weights) .AND. PRESENT(comm))
         CPASSERT(SIZE(weights) == SIZE(vdensity))
      ELSE
         CPASSERT(.NOT. PRESENT(weights) .AND. .NOT. PRESENT(comm))
      END IF
      CPASSERT(ALL(SHAPE(point_response) == [3, SIZE(vdensity)]))
      CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
      CPASSERT(SIZE(weights_response) == SIZE(vdensity))
      CPASSERT(SIZE(vdensity_response) == SIZE(vdensity))
      CPASSERT(ALL(SHAPE(vgradient_response) == SHAPE(vgradient)))
      response = CMPLX(0.0_dp, 0.0_dp, dp)
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         atom = frame%center_atoms(center)
         ikind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         n = last - first + 1
         radius2 = augmentation%kinds(ikind)%realspace_radius**2
         ALLOCATE (q(n, n), dq(n, n, 3), hq(n, n, 3, 3), term(n, n), dterm(n, n))
         DO image = 1, SIZE(frame%images, 2)
            position = frame%positions(:, atom) + MATMUL(frame%cell, REAL(frame%images(:, image), dp))
            DO point = 1, SIZE(vdensity)
               IF (PRESENT(points)) THEN
                  r = points(:, point) - position
                  weight = weights(point)
               ELSE
                  r = frame%points(:, point) - position
                  weight = frame%weights(point)
               END IF
               IF (DOT_PRODUCT(r, r) > radius2) CYCLE
               dr = point_response(:, point) - atom_response(:, atom) - MATMUL(cell_response, REAL(frame%images(:, image), dp))
               CALL uspp_augmentation_realspace(augmentation%kinds(ikind), r, q, dq, hq)
               term(:, :) = vdensity(point)*q
               dterm(:, :) = vdensity_response(point)*q
               DO axis = 1, 3
                  term(:, :) = term + vgradient(point, axis)*dq(:, :, axis)
                  dterm(:, :) = dterm + vdensity(point)*dq(:, :, axis)*dr(axis) + &
                                vgradient_response(point, axis)*dq(:, :, axis)
                  dterm(:, :) = dterm + vgradient(point, axis)*(hq(:, :, axis, 1)*dr(1) + &
                                                                hq(:, :, axis, 2)*dr(2) + hq(:, :, axis, 3)*dr(3))
               END DO
               response(first:last, first:last) = response(first:last, first:last) + &
                                                  weight*dterm + weights_response(point)*term
            END DO
         END DO
         DEALLOCATE (q, dq, hq, term, dterm)
      END DO
      IF (PRESENT(comm)) THEN
         CALL comm%sum(response)
      ELSE
         CALL frame%point_comm%sum(response)
      END IF
   END SUBROUTINE qs_upf_inverse_augmentation_response

! **************************************************************************************************
!> \brief ...
!> \param frame ...
!> \param vdensity ...
!> \param vgradient ...
!> \param projector_operator ...
!> \param points Optional evaluation points in a quadrature distinct from frame.
! **************************************************************************************************
   SUBROUTINE check_operator(frame, vdensity, vgradient, projector_operator, points)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN)                               :: vdensity(:), vgradient(:, :)
      COMPLEX(dp), INTENT(IN)                            :: projector_operator(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: points(:, :)

      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      IF (PRESENT(points)) THEN
         CPASSERT(ALL(SHAPE(points) == [3, SIZE(vdensity)]))
      ELSE
         CPASSERT(SIZE(vdensity) == SIZE(frame%weights))
      END IF
      CPASSERT(ALL(SHAPE(vgradient) == [SIZE(vdensity), 3]))
      CPASSERT(ALL(SHAPE(projector_operator) == SIZE(frame%coefficients, 1)))
   END SUBROUTINE check_operator

! **************************************************************************************************
!> \brief Release owned radial/angular caches.
!> \param augmentation ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_augmentation_release(augmentation)
      TYPE(qs_upf_inverse_augmentation_type), &
         INTENT(INOUT)                                   :: augmentation

      IF (ALLOCATED(augmentation%kinds)) DEALLOCATE (augmentation%kinds)
   END SUBROUTINE qs_upf_inverse_augmentation_release

! **************************************************************************************************
!> \brief Periodic valence kinetic augmentation.
!>        Same-center kernels have no Bloch phase. Coupled inverse coefficients retain all k data.
!> \param frame Original defining inverse with the common finite image list.
!> \param kinetic Kind-indexed partial-wave kernels for ultrasoft datasets.
!> \param points Cartesian evaluation points, without partition weights.
!> \param matrix Hermitian AO occupations for one spin and k point, without mesh weights.
!> \param density Periodic kinetic augmentation, overwritten with factor one half.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kinetic_collocate(frame, kinetic, points, matrix, density)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(upf_inverse_kinetic_type), INTENT(IN)         :: kinetic(:)
      REAL(dp), INTENT(IN)                               :: points(:, :)
      COMPLEX(dp), INTENT(IN)                            :: matrix(:, :)
      REAL(dp), INTENT(OUT)                              :: density(:)

      COMPLEX(dp), ALLOCATABLE                           :: projected(:, :)
      INTEGER                                            :: atom, center, first, ikind, image, last, &
                                                            n, nao, np, point
      REAL(dp)                                           :: lower(3), position(3), radius, upper(3)
      REAL(dp), ALLOCATABLE                              :: kernel(:, :)

      nao = SIZE(frame%coefficients, 2)
      np = SIZE(points, 2)
      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      CPASSERT(SIZE(points, 1) == 3)
      CPASSERT(ALL(SHAPE(matrix) == [nao, nao]) .AND. SIZE(density) == np)
      density = 0.0_dp
      lower = MINVAL(points, DIM=2)
      upper = MAXVAL(points, DIM=2)
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         ikind = frame%center_kinds(center)
         CPASSERT(ikind >= 1 .AND. ikind <= SIZE(kinetic))
         IF (kinetic(ikind)%delta%nproj == 0) CYCLE
         radius = kinetic(ikind)%delta%radius
         CALL kinetic_center_indices(frame, kinetic(ikind), center, points, atom, first, last)
         n = last - first + 1
         ALLOCATE (projected(n, n), kernel(n, n))
         projected(:, :) = MATMUL(frame%coefficients(first:last, :), &
                                  MATMUL(matrix, CONJG(TRANSPOSE(frame%coefficients(first:last, :)))))
         DO image = 1, SIZE(frame%images, 2)
            position = frame%positions(:, atom) + MATMUL(frame%cell, REAL(frame%images(:, image), dp))
            IF (.NOT. qs_upf_inverse_augmentation_has_support(position, radius, lower, upper)) CYCLE
            DO point = 1, np
               IF (SUM((points(:, point) - position)**2) >= radius**2) CYCLE
               CALL upf_inverse_kinetic_evaluate(kinetic(ikind), points(:, point) - position, kernel)
               density(point) = density(point) + REAL(SUM(projected*kernel), dp)
            END DO
         END DO
         DEALLOCATE (projected, kernel)
      END DO
   END SUBROUTINE qs_upf_inverse_kinetic_collocate

! **************************************************************************************************
!> \brief Exact AO transpose of the same finite periodic kinetic-augmentation image sum.
!> \param frame Projectors and their coefficients in the current orbital representation.
!> \param kinetic Original kind-indexed kernels.
!> \param points Cartesian quadrature points.
!> \param weights Evaluation measure, including any partition, applied once.
!> \param potential Unweighted potential conjugate to the kinetic density.
!> \param ao_operator Hermitian AO operator without spin or mesh weights.
!> \param comm Optional communicator distributing point rows. Replicated points omit it.
!> \param ao_response Optional derivative of the same adjoint, requiring all response inputs.
!> \param point_response Cartesian motion of evaluation points.
!> \param atom_response Cartesian motion of original atoms.
!> \param cell_response Lattice response, including translated image centers.
!> \param coefficients_response Complete coupled inverse response dW.
!> \param weights_response Response of the integration measure.
!> \param potential_response Response of the unweighted kinetic potential.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kinetic_operator(frame, kinetic, points, weights, potential, ao_operator, comm, &
                                              ao_response, point_response, atom_response, cell_response, &
                                              coefficients_response, weights_response, potential_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(upf_inverse_kinetic_type), INTENT(IN)         :: kinetic(:)
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:), potential(:)
      COMPLEX(dp), INTENT(OUT)                           :: ao_operator(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: ao_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), &
                                                            atom_response(:, :), &
                                                            cell_response(3, 3)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: weights_response(:), &
                                                            potential_response(:)

      INTEGER                                            :: atom, center, first, ikind, image, last, &
                                                            n, nao, np, point
      LOGICAL                                            :: derive, matching_shape
      REAL(dp)                                           :: lower(3), position(3), &
                                                            position_response(3), radius, upper(3)
      REAL(dp), ALLOCATABLE                              :: kernel(:, :), kernel_gradient(:, :, :), &
                                                            OPERATOR(:, :), operator_response(:, :)

      nao = SIZE(frame%coefficients, 2)
      np = SIZE(points, 2)
      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      CPASSERT(SIZE(points, 1) == 3)
      CPASSERT(SIZE(weights) == np .AND. SIZE(potential) == np)
      CPASSERT(ALL(SHAPE(ao_operator) == [nao, nao]))
      derive = PRESENT(ao_response)
      CPASSERT(derive .EQV. PRESENT(point_response))
      CPASSERT(derive .EQV. PRESENT(atom_response))
      CPASSERT(derive .EQV. PRESENT(cell_response))
      CPASSERT(derive .EQV. PRESENT(coefficients_response))
      CPASSERT(derive .EQV. PRESENT(weights_response))
      CPASSERT(derive .EQV. PRESENT(potential_response))
      IF (derive) THEN
         CPASSERT(ALL(SHAPE(ao_response) == [nao, nao]))
         CPASSERT(ALL(SHAPE(point_response) == SHAPE(points)))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
         matching_shape = ALL(SHAPE(coefficients_response) == SHAPE(frame%coefficients))
         CPASSERT(matching_shape)
         CPASSERT(SIZE(weights_response) == np)
         CPASSERT(SIZE(potential_response) == np)
         ao_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      ao_operator = CMPLX(0.0_dp, 0.0_dp, dp)
      lower = MINVAL(points, DIM=2)
      upper = MAXVAL(points, DIM=2)
      DO center = 1, SIZE(frame%center_atoms) - frame%nc_centers
         ikind = frame%center_kinds(center)
         CPASSERT(ikind >= 1 .AND. ikind <= SIZE(kinetic))
         IF (kinetic(ikind)%delta%nproj == 0) CYCLE
         radius = kinetic(ikind)%delta%radius
         CALL kinetic_center_indices(frame, kinetic(ikind), center, points, atom, first, last)
         n = last - first + 1
         ALLOCATE (kernel(n, n), OPERATOR(n, n))
         OPERATOR = 0.0_dp
         IF (derive) THEN
            ALLOCATE (kernel_gradient(n, n, 3), operator_response(n, n))
            operator_response = 0.0_dp
         END IF
         DO image = 1, SIZE(frame%images, 2)
            position = frame%positions(:, atom) + MATMUL(frame%cell, REAL(frame%images(:, image), dp))
            IF (.NOT. qs_upf_inverse_augmentation_has_support(position, radius, lower, upper)) CYCLE
            IF (derive) position_response = atom_response(:, atom) + &
                                            MATMUL(cell_response, REAL(frame%images(:, image), dp))
            DO point = 1, np
               IF (SUM((points(:, point) - position)**2) >= radius**2) CYCLE
               IF (derive) THEN
                  CALL upf_inverse_kinetic_evaluate(kinetic(ikind), points(:, point) - position, kernel, kernel_gradient)
                  operator_response(:, :) = operator_response + &
                                    (weights_response(point)*potential(point) + weights(point)*potential_response(point))*kernel + &
                                            weights(point)*potential(point)*( &
                                            kernel_gradient(:, :, 1)*(point_response(1, point) - position_response(1)) + &
                                            kernel_gradient(:, :, 2)*(point_response(2, point) - position_response(2)) + &
                                            kernel_gradient(:, :, 3)*(point_response(3, point) - position_response(3)))
               ELSE
                  CALL upf_inverse_kinetic_evaluate(kinetic(ikind), points(:, point) - position, kernel)
               END IF
               OPERATOR(:, :) = OPERATOR + weights(point)*potential(point)*kernel
            END DO
         END DO
         ao_operator = ao_operator + MATMUL(CONJG(TRANSPOSE(frame%coefficients(first:last, :))), &
                                            MATMUL(OPERATOR, frame%coefficients(first:last, :)))
         IF (derive) THEN
            ao_response = ao_response + &
                          MATMUL(CONJG(TRANSPOSE(coefficients_response(first:last, :))), &
                                 MATMUL(OPERATOR, frame%coefficients(first:last, :))) + &
                          MATMUL(CONJG(TRANSPOSE(frame%coefficients(first:last, :))), &
                                 MATMUL(OPERATOR, coefficients_response(first:last, :))) + &
                          MATMUL(CONJG(TRANSPOSE(frame%coefficients(first:last, :))), &
                                 MATMUL(operator_response, frame%coefficients(first:last, :)))
            DEALLOCATE (kernel_gradient, operator_response)
         END IF
         DEALLOCATE (kernel, OPERATOR)
      END DO
      IF (PRESENT(comm)) CALL comm%sum(ao_operator)
      IF (PRESENT(comm) .AND. derive) CALL comm%sum(ao_response)
   END SUBROUTINE qs_upf_inverse_kinetic_operator

! **************************************************************************************************
!> \brief Check the selected original projector block shared by kinetic density and its AO transpose.
!> \param frame Projectors and their coefficients in the current orbital representation.
!> \param kinetic Radial kinetic energy density kernels for this atomic kind.
!> \param center Periodic image of the atom.
!> \param points Cartesian quadrature points.
!> \param atom Atom index in the reference cell.
!> \param first First projector of the atom.
!> \param last Last projector of the atom.
! **************************************************************************************************
   SUBROUTINE kinetic_center_indices(frame, kinetic, center, points, atom, first, last)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(upf_inverse_kinetic_type), INTENT(IN)         :: kinetic
      INTEGER, INTENT(IN)                                :: center
      REAL(dp), INTENT(IN)                               :: points(:, :)
      INTEGER, INTENT(OUT)                               :: atom, first, last

      CPASSERT(center >= 1 .AND. center <= SIZE(frame%center_atoms))
      CPASSERT(SIZE(points, 1) == 3)
      atom = frame%center_atoms(center)
      CPASSERT(atom >= 1 .AND. atom <= SIZE(frame%positions, 2))
      first = frame%projector_first(center)
      last = frame%projector_last(center)
      CPASSERT(first >= 1 .AND. last <= SIZE(frame%coefficients, 1))
      CPASSERT(last - first + 1 == kinetic%delta%nproj)
   END SUBROUTINE kinetic_center_indices

! **************************************************************************************************
!> \brief Exclude only images whose compact radial support cannot intersect the point bounds.
!>        Empty local point sets remain empty. Retain a roundoff margin at box boundaries.
!> \param position Image center in Cartesian coordinates.
!> \param radius Radius of the compact augmentation kernel.
!> \param lower Componentwise lower point bounds.
!> \param upper Componentwise upper point bounds.
!> \return Whether this image may contribute at a local point.
! **************************************************************************************************
   FUNCTION qs_upf_inverse_augmentation_has_support(position, radius, lower, upper) RESULT(active)
      REAL(dp), INTENT(IN)                               :: position(3), radius, lower(3), upper(3)
      LOGICAL                                            :: active

      REAL(dp)                                           :: margin

      active = .FALSE.
      IF (ANY(lower > upper)) RETURN
      margin = 64.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, radius, MAXVAL(ABS(position)), &
                                           MAXVAL(ABS(lower)), MAXVAL(ABS(upper)))
      active = ALL(position >= lower - radius - margin .AND. position <= upper + radius + margin)
   END FUNCTION qs_upf_inverse_augmentation_has_support

END MODULE qs_upf_inverse_augmentation
