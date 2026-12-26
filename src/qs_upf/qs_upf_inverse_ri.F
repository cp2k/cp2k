!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief USPP and PAW transition integrals for RI-RHO and RI-RS exchange at Gamma.
!>        For the identity fitting metric the test functions are the auxiliary Gaussians.
!>        The physical exchange interaction enters the separate two-center RI contraction.
! **************************************************************************************************
MODULE qs_upf_inverse_ri
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE dbt_api,                         ONLY: dbt_finalize,&
                                              dbt_get_block,&
                                              dbt_get_info,&
                                              dbt_get_stored_coordinates,&
                                              dbt_put_block,&
                                              dbt_type
   USE gaussian_basis_fields,           ONLY: gaussian_basis_fields_periodic
   USE input_constants,                 ONLY: do_potential_short
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE lebedev,                         ONLY: deallocate_lebedev_grids,&
                                              get_number_of_lebedev_grid,&
                                              init_lebedev_grids,&
                                              lebedev_grid
   USE mathconstants,                   ONLY: fourpi
   USE mathlib,                         ONLY: inv_3x3
   USE particle_types,                  ONLY: particle_type
   USE paw_exchange,                    ONLY: paw_valence_augmentation_init
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_coefficients_response
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_scf_type,&
                                              qs_upf_inverse_type
   USE spherical_harmonics,             ONLY: y_lm
   USE upf_radial_fields,               ONLY: upf_radial_fields_periodic
   USE upf_types,                       ONLY: upf_radial_weights
   USE uspp_augmentation,               ONLY: uspp_augmentation_type
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   INTEGER, PARAMETER :: batch_words = 8*1024*1024

   PUBLIC :: qs_upf_ri_screening, qs_upf_ri_rs_gamma, qs_upf_ri_q_matrix
   PUBLIC :: qs_upf_inverse_ri_integrals, qs_upf_inverse_ri_forces

   PUBLIC :: qs_upf_ri_transfer_blocks, qs_upf_ri_angular_grid, qs_upf_ri_integrate_q

   TYPE transition_gradient_type
      REAL(dp), ALLOCATABLE :: atoms(:, :), coefficients(:, :)
      REAL(dp) :: virial(3, 3) = 0.0_dp
   END TYPE transition_gradient_type

CONTAINS

! **************************************************************************************************
!> \brief Add the range of the short-range fitting kernel to the support of an auxiliary Gaussian.
!> \param basis Auxiliary basis on this site.
!> \param metric Three-center fitting metric.
!> \param radius Integration radius.
!> \param omega Screening parameter, zero for the identity metric.
! **************************************************************************************************
   SUBROUTINE qs_upf_ri_screening(basis, metric, radius, omega)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      REAL(dp), INTENT(OUT)                              :: radius, omega

      radius = 2.0_dp*basis%kind_radius
      omega = 0.0_dp
      IF (metric%potential_type == do_potential_short) THEN
         radius = radius + metric%cutoff_radius
         omega = metric%omega
      END IF
   END SUBROUTINE qs_upf_ri_screening

! **************************************************************************************************
!> \brief Select the columns used by both RI integrals and their derivatives.
!> \param state The primary and, for ADMM, auxiliary representations.
!> \return Frame for valence exchange.
! **************************************************************************************************
   FUNCTION exchange_frame(state) RESULT(frame)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), TARGET  :: state
      TYPE(qs_upf_inverse_type), POINTER                 :: frame

      frame => state%frame%ao
      IF (ALLOCATED(state%auxiliary)) frame => state%auxiliary%ao
      IF (state%charge_admm) frame => state%bloch%admm(1)%auxiliary%ao
   END FUNCTION exchange_frame

! **************************************************************************************************
!> \brief Add the transition correction or contract its derivative with the RI energy derivative.
!> \param state Gamma reconstruction and original UPF augmentation.
!> \param kinds Atomic data.
!> \param bases RI basis sets in kind order.
!> \param atoms Particle list in native basis order.
!> \param tensor Bare three-center integrals, or their energy derivative when gradient is present.
!> \param metric Native three-center fitting metric.
!> \param gradient Rank-local Cartesian, strain and projector coefficient derivatives.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_ri_integrals(state, kinds, bases, atoms, tensor, metric, gradient)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), TARGET  :: state
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: bases(:)
      TYPE(particle_type), INTENT(IN)                    :: atoms(:)
      TYPE(dbt_type), INTENT(INOUT)                      :: tensor
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      TYPE(transition_gradient_type), INTENT(INOUT), &
         OPTIONAL                                        :: gradient

      INTEGER                                            :: batch, center, first, ik, nao, naux, &
                                                            offset, site
      REAL(dp)                                           :: omega, support
      REAL(dp), ALLOCATABLE                              :: slice(:, :, :)
      TYPE(qs_upf_inverse_type), POINTER                 :: frame
      TYPE(uspp_augmentation_type), ALLOCATABLE, TARGET  :: paw(:)
      TYPE(uspp_augmentation_type), POINTER              :: aug

! Work in auxiliary batches, retaining at most 64 MiB or one AO matrix per rank.

      CPASSERT(.NOT. ASSOCIATED(state%bloch%kpoints))
      CALL init_lebedev_grids()
      ALLOCATE (paw(SIZE(kinds)))
      frame => exchange_frame(state)
      DO center = 1, SIZE(frame%center_atoms)
         ik = frame%center_kinds(center)
         ASSOCIATE (source => kinds(ik)%sgp_potential)
            IF (source%upf_data%is_paw .AND. paw(ik)%nproj == 0) THEN
               CALL paw_valence_augmentation_init(source%upf_data, source%upf_projectors, paw(ik))
            END IF
         END ASSOCIATE
      END DO
      nao = SIZE(frame%coefficients, 2)
      batch = MAX(1, batch_words/nao/nao)
      offset = 0
      DO site = 1, SIZE(atoms)
         ASSOCIATE (basis => bases(atoms(site)%atomic_kind%kind_number)%gto_basis_set)
            CALL qs_upf_ri_screening(basis, metric, support, omega)
            DO first = 1, basis%nsgf, batch
               naux = MIN(batch, basis%nsgf - first + 1)
               ALLOCATE (slice(nao, nao, naux), SOURCE=0.0_dp)
               IF (PRESENT(gradient)) CALL qs_upf_ri_transfer_blocks(tensor, slice, offset, .TRUE.)
               IF (.NOT. PRESENT(gradient) .OR. ANY(slice /= 0.0_dp)) THEN
                  DO center = 1, SIZE(frame%center_atoms)
                     ik = frame%center_kinds(center)
                     aug => state%augmentation%kinds(ik)
                     IF (paw(ik)%nproj > 0) aug => paw(ik)
                     IF (aug%nproj == 0) CYCLE
                     CALL center_integrals(frame, kinds(ik), center, site, basis, first, aug, slice, support, omega, gradient)
                  END DO
               END IF
               IF (.NOT. PRESENT(gradient)) CALL qs_upf_ri_transfer_blocks(tensor, slice, offset, .FALSE.)
               DEALLOCATE (slice)
               offset = offset + naux
            END DO
         END ASSOCIATE
      END DO
      CALL deallocate_lebedev_grids()
      IF (.NOT. PRESENT(gradient)) CALL dbt_finalize(tensor)
   END SUBROUTINE qs_upf_inverse_ri_integrals

! **************************************************************************************************
!> \brief Add the physical transition density to the Gamma RI-RS fit before solving for Z.
!>        Only the diagonal of phi DeltaB(P) phi^T enters the right-hand side.
!> \param state UPF orbitals at Gamma
!> \param kinds Atomic data
!> \param basis Reference RI basis on site
!> \param metric Three-center fitting metric
!> \param site Auxiliary atom
!> \param phi Gaussian values in the fitting domain
!> \param ao_atoms Atoms retained in this domain
!> \param start First column of each retained atom
!> \param rhs Right-hand side in the uncontracted RI basis
! **************************************************************************************************
   SUBROUTINE qs_upf_ri_rs_gamma(state, kinds, basis, metric, site, phi, ao_atoms, start, rhs)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), TARGET  :: state
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      INTEGER, INTENT(IN)                                :: site
      REAL(dp), INTENT(IN)                               :: phi(:, :)
      INTEGER, INTENT(IN)                                :: ao_atoms(:), start(:)
      REAL(dp), INTENT(OUT)                              :: rhs(:, :)

      INTEGER                                            :: atom, batch, center, first, i, ik, nao, &
                                                            naux
      REAL(dp)                                           :: omega, support
      REAL(dp), ALLOCATABLE                              :: slice(:, :, :), values(:, :)
      TYPE(qs_upf_inverse_type), POINTER                 :: frame
      TYPE(uspp_augmentation_type), ALLOCATABLE, TARGET  :: paw(:)
      TYPE(uspp_augmentation_type), POINTER              :: aug

      frame => state%frame%ao
      nao = SIZE(frame%coefficients, 2)
      ALLOCATE (values(SIZE(phi, 1), nao), SOURCE=0.0_dp)
      DO i = 1, SIZE(ao_atoms)
         atom = ao_atoms(i)
         values(:, frame%ao_first(atom):frame%ao_last(atom)) = phi(:, start(i):start(i + 1) - 1)
      END DO
      CALL init_lebedev_grids()
      CALL qs_upf_ri_screening(basis, metric, support, omega)
      ALLOCATE (paw(SIZE(kinds)))
      batch = MAX(1, batch_words/nao/nao)
      DO first = 1, basis%nsgf, batch
         naux = MIN(batch, basis%nsgf - first + 1)
         ALLOCATE (slice(nao, nao, naux), SOURCE=0.0_dp)
         DO center = 1, SIZE(frame%center_atoms)
            ik = frame%center_kinds(center)
            aug => state%augmentation%kinds(ik)
            ASSOCIATE (source => kinds(ik)%sgp_potential)
               IF (source%upf_data%is_paw) THEN
                  IF (paw(ik)%nproj == 0) CALL paw_valence_augmentation_init(source%upf_data, source%upf_projectors, paw(ik))
                  aug => paw(ik)
               END IF
            END ASSOCIATE
            IF (aug%nproj == 0) CYCLE
            CALL center_integrals(frame, kinds(ik), center, site, basis, first, aug, slice, support, omega)
         END DO
         DO i = 1, naux
            rhs(:, first + i - 1) = SUM(values*MATMUL(values, slice(:, :, i)), DIM=2)
         END DO
         DEALLOCATE (slice)
      END DO
      CALL deallocate_lebedev_grids()
   END SUBROUTINE qs_upf_ri_rs_gamma

! **************************************************************************************************
!> \brief Transfer the local blocks intersecting one auxiliary site. RI can split any basis block.
!> \param tensor Distributed tensor indexed by auxiliary, left AO and right AO.
!> \param slice One site in left AO, right AO and auxiliary order.
!> \param offset Number of auxiliary functions preceding this site.
!> \param read_block Read the RI energy derivative instead of adding integral corrections.
! **************************************************************************************************
   SUBROUTINE qs_upf_ri_transfer_blocks(tensor, slice, offset, read_block)
      TYPE(dbt_type), INTENT(INOUT)                      :: tensor
      REAL(dp), INTENT(INOUT)                            :: slice(:, :, :)
      INTEGER, INTENT(IN)                                :: offset
      LOGICAL, INTENT(IN)                                :: read_block

      INTEGER                                            :: a, first, i, io, j, jo, k, ko, last, &
                                                            n(3), owner
      INTEGER, ALLOCATABLE                               :: ni(:), nj(:), nk(:)
      LOGICAL                                            :: found
      REAL(dp), ALLOCATABLE                              :: blk(:, :, :)

      CALL dbt_get_info(tensor, nblks_total=n)
      ALLOCATE (ni(n(1)), nj(n(2)), nk(n(3)))
      CALL dbt_get_info(tensor, blk_size_1=ni, blk_size_2=nj, blk_size_3=nk)
      io = 0
      DO i = 1, n(1)
         first = MAX(io, offset) + 1
         last = MIN(io + ni(i), offset + SIZE(slice, 3))
         IF (first <= last) THEN
            jo = 0
            DO j = 1, n(2)
               ko = 0
               DO k = 1, n(3)
                  CALL dbt_get_stored_coordinates(tensor, [i, j, k], owner)
                  IF (owner == tensor%pgrid%mp_comm_2d%mepos) THEN
                     ASSOCIATE (sub => slice(jo + 1:jo + nj(j), ko + 1:ko + nk(k), :))
                        IF (read_block) THEN
                           CALL dbt_get_block(tensor, [i, j, k], blk, found)
                           IF (found) THEN
                              DO a = first, last
                                 sub(:, :, a - offset) = blk(a - io, :, :)
                              END DO
                           END IF
                        ELSE IF (ANY(sub(:, :, first - offset:last - offset) /= 0.0_dp)) THEN
                           ALLOCATE (blk(ni(i), nj(j), nk(k)), SOURCE=0.0_dp)
                           DO a = first, last
                              blk(a - io, :, :) = sub(:, :, a - offset)
                           END DO
                           CALL dbt_put_block(tensor, [i, j, k], SHAPE(blk), blk, summation=.TRUE.)
                           DEALLOCATE (blk)
                        END IF
                     END ASSOCIATE
                  END IF
                  ko = ko + nk(k)
               END DO
               jo = jo + nj(j)
            END DO
         END IF
         io = io + ni(i)
      END DO
   END SUBROUTINE qs_upf_ri_transfer_blocks

! **************************************************************************************************
!> \brief Select the Lebedev rule and weight the real harmonics for one augmentation sphere.
!> \param kind Integration center.
!> \param basis Auxiliary basis.
!> \param aug USPP Q or PAW valence products.
!> \param rule Index of the selected grid.
!> \param wa Angular weights.
!> \param ylm Weighted real spherical harmonics.
! **************************************************************************************************
   SUBROUTINE qs_upf_ri_angular_grid(kind, basis, aug, rule, wa, ylm)
      TYPE(qs_kind_type), INTENT(IN)                     :: kind
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      TYPE(uspp_augmentation_type), INTENT(IN)           :: aug
      INTEGER, INTENT(OUT)                               :: rule
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: wa(:), ylm(:, :)

      INTEGER                                            :: l, lm, m, nang

      rule = MAX(get_number_of_lebedev_grid(n=kind%ngrid_ang), get_number_of_lebedev_grid(l=aug%lmax + MAXVAL(basis%lmax) + 1))
      nang = lebedev_grid(rule)%n
      ALLOCATE (wa(nang), ylm(nang, (aug%lmax + 1)**2))
      ASSOCIATE (directions => lebedev_grid(rule)%r)
         wa(:) = fourpi*lebedev_grid(rule)%w
         DO l = 0, aug%lmax
            DO m = -l, l
               lm = l*l + l + m + 1
               CALL y_lm(directions, ylm(:, lm), l, m)
               ylm(:, lm) = ylm(:, lm)*wa
            END DO
         END DO
      END ASSOCIATE
   END SUBROUTINE qs_upf_ri_angular_grid

! **************************************************************************************************
!> \brief Angular coefficient of the radially weighted augmentation matrix.
!> \param aug Transition densities
!> \param ir Radial row
!> \param l Angular momentum
!> \param lm Real harmonic index
!> \return Matrix in projector order
! **************************************************************************************************
   PURE FUNCTION qs_upf_ri_q_matrix(aug, ir, l, lm) RESULT(factor)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: aug
      INTEGER, INTENT(IN)                                :: ir, l, lm
      REAL(dp)                                           :: factor(aug%nproj, aug%nproj)

      INTEGER                                            :: i, j, p, pair, q

      DO q = 1, aug%nproj
         j = aug%radial_index(q)
         DO p = 1, aug%nproj
            i = aug%radial_index(p)
            pair = MAX(i, j)*(MAX(i, j) - 1)/2 + MIN(i, j)
            factor(p, q) = aug%gaunt(p, q, lm)*aug%weighted_q(ir, pair, l)
         END DO
      END DO
   END FUNCTION qs_upf_ri_q_matrix

! **************************************************************************************************
!> \brief Integrate one radial row of Q against a batch of RI functions or apply its transpose.
!> \param aug Transition densities and angular couplings.
!> \param ir UPF radial index.
!> \param ylm Weighted harmonics.
!> \param aux Auxiliary functions on this shell.
!> \param qaux Accumulated projector pair integrals.
!> \param dq Energy derivatives with respect to the integrals, if allocated.
!> \param daux Energy derivatives with respect to the auxiliary values, if allocated.
! **************************************************************************************************
   SUBROUTINE qs_upf_ri_integrate_q(aug, ir, ylm, aux, qaux, dq, daux)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: aug
      INTEGER, INTENT(IN)                                :: ir
      REAL(dp), INTENT(IN)                               :: ylm(:, :), aux(:, :)
      REAL(dp), INTENT(INOUT)                            :: qaux(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: dq(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: daux(:, :)

      INTEGER                                            :: a, l, lm, naux
      LOGICAL                                            :: derivatives
      REAL(dp) :: dag(SIZE(ylm, 2), SIZE(aux, 2)), angular(SIZE(ylm, 2), SIZE(aux, 2)), &
         factor(aug%nproj, aug%nproj)

      derivatives = ALLOCATED(dq)
      IF (derivatives) daux = 0.0_dp
      IF (ir > SIZE(aug%weighted_q, 1)) RETURN
      naux = SIZE(aux, 2)
      angular = MATMUL(TRANSPOSE(ylm), aux)
      IF (derivatives) dag = 0.0_dp
      DO l = 0, aug%lmax
         DO lm = l*l + 1, (l + 1)**2
            IF (ALL(aug%gaunt(:, :, lm) == 0.0_dp)) CYCLE
            factor = qs_upf_ri_q_matrix(aug, ir, l, lm)
            DO a = 1, naux
               qaux(:, :, a) = qaux(:, :, a) + angular(lm, a)*factor
               IF (derivatives) dag(lm, a) = SUM(dq(:, :, a)*factor)
            END DO
         END DO
      END DO
      IF (derivatives) daux(:, :) = MATMUL(ylm, dag)
   END SUBROUTINE qs_upf_ri_integrate_q

! **************************************************************************************************
!> \brief Integrate one radial center with its original UPF weights. The auxiliary functions
!>        are summed over all periodic images intersecting the radial support.
!> \param frame Orbital and projector representation.
!> \param kind Atomic data for this center.
!> \param center Reconstruction center index.
!> \param site Auxiliary atom index.
!> \param basis Auxiliary basis on site.
!> \param first First function of the selected auxiliary batch.
!> \param aug USPP Q or PAW valence products.
!> \param slice Transition corrections or native energy derivatives.
!> \param support Integration radius of the auxiliary basis.
!> \param omega Short-range fitting parameter.
!> \param gradient Rank-local derivatives.
! **************************************************************************************************
   SUBROUTINE center_integrals(frame, kind, center, site, basis, first, aug, slice, support, omega, gradient)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kind
      INTEGER, INTENT(IN)                                :: center, site
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      INTEGER, INTENT(IN)                                :: first
      TYPE(uspp_augmentation_type), INTENT(IN)           :: aug
      REAL(dp), INTENT(INOUT)                            :: slice(:, :, :)
      REAL(dp), INTENT(IN)                               :: support, omega
      TYPE(transition_gradient_type), INTENT(INOUT), &
         OPTIONAL                                        :: gradient

      COMPLEX(dp), ALLOCATABLE                           :: values(:, :)
      INTEGER                                            :: a, atom, axis, hi, ik, ir, ix, iy, iz, &
                                                            lo, lower(3), nang, naux, nimg, npr, &
                                                            nq, rule, upper(3)
      INTEGER, ALLOCATABLE                               :: images(:, :)
      LOGICAL                                            :: derivatives
      REAL(dp)                                           :: delta_radius, displacement(3), &
                                                            fractional(3), hinv(3, 3), radius, &
                                                            reach
      REAL(dp), ALLOCATABLE :: aux(:, :), daux(:, :), dq(:, :, :), points(:, :), qaux(:, :, :), &
         w(:, :), wa(:), weights(:), work(:, :), wr(:), ylm(:, :)

      derivatives = PRESENT(gradient)
      atom = frame%center_atoms(center)
      ik = frame%center_kinds(center)
      lo = frame%projector_first(center)
      hi = frame%projector_last(center)
      npr = aug%nproj
      nq = SIZE(aug%weighted_q, 1)
      naux = SIZE(slice, 3)
      delta_radius = frame%delta_cache(ik)%radius
      CPASSERT(npr == hi - lo + 1)
      ! The RI neighbor radius is a pair screening estimate. A hard cut at that
      ! radius would truncate individual Gaussian tails in the augmentation integrals.
      radius = MAX(aug%r(nq), delta_radius) + support
      hinv = inv_3x3(frame%cell)
      displacement = frame%positions(:, atom) - frame%positions(:, site)
      fractional = MATMUL(hinv, displacement)
      DO axis = 1, 3
         reach = radius*NORM2(hinv(axis, :))
         lower(axis) = CEILING(fractional(axis) - reach)
         upper(axis) = FLOOR(fractional(axis) + reach)
      END DO
      IF (ANY(lower > upper)) RETURN
      ALLOCATE (images(3, PRODUCT(upper - lower + 1)))
      nimg = 0
      DO iz = lower(3), upper(3)
         DO iy = lower(2), upper(2)
            DO ix = lower(1), upper(1)
               IF (NORM2(MATMUL(frame%cell, fractional - [ix, iy, iz])) > radius) CYCLE
               nimg = nimg + 1
               images(:, nimg) = [ix, iy, iz]
            END DO
         END DO
      END DO
      IF (nimg == 0) RETURN

      CALL qs_upf_ri_angular_grid(kind, basis, aug, rule, wa, ylm)
      nang = lebedev_grid(rule)%n
      ALLOCATE (points(3, nang), weights(nang), &
                values(nang, basis%nsgf), aux(nang, naux))
      ALLOCATE (w(npr, SIZE(slice, 1)), work(npr, SIZE(slice, 1)), qaux(npr, npr, naux), SOURCE=0.0_dp)
      IF (derivatives) ALLOCATE (daux(nang, naux), dq(npr, npr, naux))
      w(:, :) = REAL(frame%coefficients(lo:hi, :), dp)
      IF (derivatives) THEN
         DO a = 1, naux
            dq(:, :, a) = MATMUL(w, MATMUL(slice(:, :, a), TRANSPOSE(w)))
         END DO
      END IF
      ASSOCIATE (directions => lebedev_grid(rule)%r, pot => kind%sgp_potential%upf_data)
         ALLOCATE (wr(SIZE(pot%r)))
         wr(:) = upf_radial_weights(pot)*pot%r**2
         DO ir = 1, SIZE(pot%r)
            IF (ir > nq .AND. pot%r(ir) >= delta_radius) EXIT
            points(:, :) = SPREAD(frame%positions(:, atom), 2, nang) + pot%r(ir)*directions
            CALL gaussian_basis_fields_periodic(basis, points, frame%positions(:, site), frame%cell, images(:, :nimg), &
                                                frame%reduced_k, values, cutoff_squared=support**2, omega=omega)
            aux(:, :) = REAL(values(:, first:first + naux - 1), dp)
            CALL qs_upf_ri_integrate_q(aug, ir, ylm, aux, qaux, dq, daux)
            IF (pot%r(ir) < delta_radius) THEN
               weights(:) = 0.5_dp*wr(ir)*wa
               CALL reconstruction_terms(frame, center, points, weights, aux, slice, daux, gradient)
            END IF
            IF (derivatives) THEN
               CALL field_gradient(frame, atom, site, points, images(:, :nimg), daux, gradient, &
                                   basis=basis, first_aux=first, aux_radius=support, omega=omega)
            END IF
         END DO
      END ASSOCIATE
      DO a = 1, naux
         work(:, :) = MATMUL(qaux(:, :, a), w)
         IF (derivatives) THEN
            gradient%coefficients(lo:hi, :) = gradient%coefficients(lo:hi, :) + &
                                              MATMUL(work, slice(:, :, a) + TRANSPOSE(slice(:, :, a)))
         ELSE
            slice(:, :, a) = slice(:, :, a) + MATMUL(TRANSPOSE(w), work)
         END IF
      END DO
   END SUBROUTINE center_integrals

! **************************************************************************************************
!> \brief Add the change of the orbital products under the inverse transformation.
!>        If G is the Gaussian and S the soft orbital, integrate the symmetric product
!>        of S+G and each center's part of S-G. This also includes intercenter terms.
!> \param frame Gamma projector coefficients.
!> \param center Center contributing its difference functions.
!> \param points Rigid Cartesian integration points.
!> \param weights Half the radial and angular measure.
!> \param aux Periodic RI functions at these points.
!> \param slice Three-center tensor or its energy derivative.
!> \param daux Derivative with respect to the RI function values.
!> \param gradient Rank-local derivatives.
! **************************************************************************************************
   SUBROUTINE reconstruction_terms(frame, center, points, weights, aux, slice, daux, gradient)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:), aux(:, :)
      REAL(dp), INTENT(INOUT)                            :: slice(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: daux(:, :)
      TYPE(transition_gradient_type), INTENT(INOUT), &
         OPTIONAL                                        :: gradient

      COMPLEX(dp), ALLOCATABLE                           :: delta(:, :), g(:, :), single(:, :)
      INTEGER                                            :: a, atom, hi, ik, lo, nao, np, origin, &
                                                            other
      REAL(dp), ALLOCATABLE                              :: dd(:, :), diff(:, :), dt(:, :), &
                                                            dw(:, :), prod(:, :), sym(:, :), &
                                                            tmp(:, :), total(:, :), w(:, :), &
                                                            weighted(:, :)

      np = SIZE(points, 2)
      nao = SIZE(slice, 1)
      origin = frame%center_atoms(center)
      ALLOCATE (g(np, nao), delta(np, SIZE(frame%coefficients, 1)))
      ALLOCATE (total(np, nao), diff(np, nao), prod(nao, nao), weighted(np, nao))
      DO atom = 1, SIZE(frame%bases)
         lo = frame%ao_first(atom)
         hi = frame%ao_last(atom)
         CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), frame%cell, &
                                             frame%images, frame%reduced_k, g(:, lo:hi))
      END DO
      DO other = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(other)
         ik = frame%center_kinds(other)
         lo = frame%projector_first(other)
         hi = frame%projector_last(other)
         CALL upf_radial_fields_periodic(frame%delta_cache(ik), points, frame%positions(:, atom), frame%cell, frame%images, &
                                         frame%reduced_k, delta(:, lo:hi))
      END DO
      lo = frame%projector_first(center)
      hi = frame%projector_last(center)
      ik = frame%center_kinds(center)
      ALLOCATE (single(np, hi - lo + 1))
      CALL upf_radial_fields_periodic(frame%delta_cache(ik), points, frame%positions(:, origin), frame%cell, &
                                      RESHAPE([0, 0, 0], [3, 1]), frame%reduced_k, single)
      ALLOCATE (w(SIZE(frame%coefficients, 1), nao))
      w(:, :) = REAL(frame%coefficients, dp)
      total(:, :) = 2.0_dp*REAL(g, dp) - MATMUL(REAL(delta, dp), w)
      diff(:, :) = -MATMUL(REAL(single, dp), w(lo:hi, :))
      IF (PRESENT(gradient)) ALLOCATE (dt(np, nao), dd(np, nao), sym(nao, nao), tmp(np, nao), SOURCE=0.0_dp)
      DO a = 1, SIZE(aux, 2)
         weighted(:, :) = SPREAD(weights*aux(:, a), 2, nao)
         IF (PRESENT(gradient)) THEN
            sym(:, :) = slice(:, :, a) + TRANSPOSE(slice(:, :, a))
            tmp(:, :) = MATMUL(diff, sym)
            dt(:, :) = dt + weighted*tmp
            dd(:, :) = dd + weighted*MATMUL(total, sym)
            daux(:, a) = daux(:, a) + weights*SUM(tmp*total, DIM=2)
         ELSE
            prod(:, :) = MATMUL(TRANSPOSE(diff), weighted*total)
            slice(:, :, a) = slice(:, :, a) + prod + TRANSPOSE(prod)
         END IF
      END DO
      IF (.NOT. PRESENT(gradient)) RETURN
      ! The home difference functions move rigidly with their integration center.
      gradient%coefficients(:, :) = gradient%coefficients - MATMUL(TRANSPOSE(REAL(delta, dp)), dt)
      gradient%coefficients(lo:hi, :) = gradient%coefficients(lo:hi, :) - MATMUL(TRANSPOSE(REAL(single, dp)), dd)
      DO atom = 1, SIZE(frame%bases)
         lo = frame%ao_first(atom)
         hi = frame%ao_last(atom)
         CALL field_gradient(frame, origin, atom, points, frame%images, 2.0_dp*dt(:, lo:hi), gradient, &
                             basis=frame%bases(atom)%gto_basis_set)
      END DO
      ALLOCATE (dw(np, SIZE(w, 1)))
      dw(:, :) = -MATMUL(dt, TRANSPOSE(w))
      DO other = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(other)
         ik = frame%center_kinds(other)
         lo = frame%projector_first(other)
         hi = frame%projector_last(other)
         CALL field_gradient(frame, origin, atom, points, frame%images, dw(:, lo:hi), gradient, ikind=ik)
      END DO
   END SUBROUTINE reconstruction_terms

! **************************************************************************************************
!> \brief Contract each image's field gradient with its spatial and affine displacement.
!> \param frame Atomic geometry.
!> \param origin Integration center.
!> \param atom Center of the differentiated function.
!> \param points Rigid integration points.
!> \param images Image translations.
!> \param covector Derivative with respect to field samples.
!> \param gradient Rank-local derivatives.
!> \param basis Gaussian functions, if selected.
!> \param first_aux First auxiliary function, omitted for orbital basis functions.
!> \param ikind Radial difference functions, if selected.
!> \param aux_radius Integration radius for an auxiliary function.
!> \param omega Short-range fitting parameter.
! **************************************************************************************************
   SUBROUTINE field_gradient(frame, origin, atom, points, images, covector, gradient, basis, first_aux, ikind, aux_radius, omega)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: origin, atom
      REAL(dp), INTENT(IN)                               :: points(:, :)
      INTEGER, INTENT(IN)                                :: images(:, :)
      REAL(dp), INTENT(IN)                               :: covector(:, :)
      TYPE(transition_gradient_type), INTENT(INOUT)      :: gradient
      TYPE(gto_basis_set_type), INTENT(IN), OPTIONAL     :: basis
      INTEGER, INTENT(IN), OPTIONAL                      :: first_aux, ikind
      REAL(dp), INTENT(IN), OPTIONAL                     :: aux_radius, omega

      COMPLEX(dp), ALLOCATABLE                           :: dg(:, :, :), field(:, :)
      INTEGER                                            :: axis, first, i, last, n
      REAL(dp)                                           :: response, shell, shift(3), support
      REAL(dp), ALLOCATABLE                              :: cutoff

      n = SIZE(covector, 2)
      first = 1
      IF (PRESENT(first_aux)) THEN
         first = first_aux
         n = basis%nsgf
         cutoff = aux_radius**2
      END IF
      last = first + SIZE(covector, 2) - 1
      shell = NORM2(points(:, 1) - frame%positions(:, origin))
      support = HUGE(1.0_dp)
      IF (PRESENT(basis)) support = shell + 2.0_dp*basis%kind_radius
      IF (PRESENT(aux_radius)) support = shell + aux_radius
      IF (PRESENT(ikind)) support = shell + frame%delta_cache(ikind)%radius
      ALLOCATE (field(SIZE(covector, 1), n), dg(SIZE(covector, 1), n, 3))
      DO i = 1, SIZE(images, 2)
         shift = frame%positions(:, origin) - frame%positions(:, atom) - MATMUL(frame%cell, REAL(images(:, i), dp))
         IF (ALL(shift == 0.0_dp) .AND. atom == origin) CYCLE
         IF (NORM2(shift) > support) CYCLE
         IF (PRESENT(basis)) THEN
            CALL gaussian_basis_fields_periodic(basis, points, frame%positions(:, atom), frame%cell, images(:, i:i), &
                                                frame%reduced_k, field, gradient=dg, cutoff_squared=cutoff, omega=omega)
         ELSE
            CALL upf_radial_fields_periodic(frame%delta_cache(ikind), points, frame%positions(:, atom), frame%cell, &
                                            images(:, i:i), frame%reduced_k, field, gradient=dg)
         END IF
         DO axis = 1, 3
            response = SUM(covector*REAL(dg(:, first:last, axis), dp))
            gradient%atoms(axis, origin) = gradient%atoms(axis, origin) + response
            gradient%atoms(axis, atom) = gradient%atoms(axis, atom) - response
            gradient%virial(axis, :) = gradient%virial(axis, :) + response*shift
         END DO
      END DO
   END SUBROUTINE field_gradient

! **************************************************************************************************
!> \brief Accumulate explicit and projector contributions in the native RI force convention.
!> \param state Gamma reconstruction and original UPF augmentation.
!> \param kinds Atomic data.
!> \param bases RI basis sets in kind order.
!> \param atoms Particle list in native basis order.
!> \param tensor Energy derivative with respect to three-center integrals.
!> \param force Native force accumulators.
!> \param atom_of_kind Particle index within each kind.
!> \param use_virial Evaluate strain derivatives.
!> \param virial Native stress accumulator.
!> \param metric Native three-center fitting metric.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_ri_forces(state, kinds, bases, atoms, tensor, force, atom_of_kind, use_virial, virial, metric)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), TARGET  :: state
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: bases(:)
      TYPE(particle_type), INTENT(IN)                    :: atoms(:)
      TYPE(dbt_type), INTENT(INOUT)                      :: tensor
      TYPE(qs_force_type), INTENT(INOUT)                 :: force(:)
      INTEGER, INTENT(IN)                                :: atom_of_kind(:)
      LOGICAL, INTENT(IN)                                :: use_virial
      TYPE(virial_type), POINTER                         :: virial
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric

      COMPLEX(dp), ALLOCATABLE                           :: dw(:, :)
      INTEGER                                            :: atom, axis, column, ik
      REAL(dp)                                           :: dc(3, 3), dk(3), response
      REAL(dp), ALLOCATABLE                              :: dr(:, :)
      TYPE(qs_upf_inverse_type), POINTER                 :: frame
      TYPE(transition_gradient_type)                     :: gradient

      frame => exchange_frame(state)
      ALLOCATE (gradient%atoms(3, SIZE(atoms)), &
                gradient%coefficients(SIZE(frame%coefficients, 1), SIZE(frame%coefficients, 2)), SOURCE=0.0_dp)
      CALL qs_upf_inverse_ri_integrals(state, kinds, bases, atoms, tensor, metric, gradient)
      ALLOCATE (dr(3, SIZE(atoms)))
      ALLOCATE (dw, MOLD=frame%coefficients)
      dc = 0.0_dp
      dk = 0.0_dp
      DO atom = 1, SIZE(atoms)
         ik = atoms(atom)%atomic_kind%kind_number
         DO axis = 1, 3
            dr = 0.0_dp
            dr(axis, atom) = 1.0_dp
            CALL qs_upf_inverse_coefficients_response(frame, dr, dc, dk, dw)
            response = gradient%atoms(axis, atom) + SUM(gradient%coefficients*REAL(dw, dp))
            force(ik)%fock_4c(axis, atom_of_kind(atom)) = force(ik)%fock_4c(axis, atom_of_kind(atom)) + response
         END DO
      END DO
      IF (use_virial) THEN
         DO column = 1, 3
            DO axis = 1, 3
               dr = 0.0_dp
               dr(axis, :) = frame%positions(column, :)
               dc = 0.0_dp
               dc(axis, :) = frame%cell(column, :)
               CALL qs_upf_inverse_coefficients_response(frame, dr, dc, dk, dw)
               response = gradient%virial(axis, column) + SUM(gradient%coefficients*REAL(dw, dp))
               virial%pv_fock_4c(axis, column) = virial%pv_fock_4c(axis, column) + response
            END DO
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_ri_forces
END MODULE qs_upf_inverse_ri
