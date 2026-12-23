!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief PAW one-center functional in the native inverse Gaussian representation.
!>        Fixed kinetic and ionic terms remain in the original PP_DIJ.
! **************************************************************************************************
MODULE qs_upf_inverse_paw
   USE external_potential_types,        ONLY: sgp_potential_type
   USE hfx_types,                       ONLY: hfx_type
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: do_potential_coulomb,&
                                              do_potential_long,&
                                              do_potential_mix_cl,&
                                              do_potential_mix_cl_trunc,&
                                              do_potential_short,&
                                              do_potential_truncated
   USE input_section_types,             ONLY: section_vals_type
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: invmat
   USE message_passing,                 ONLY: mp_comm_type
   USE paw_dataset,                     ONLY: qs_upf_inverse_paw_init => paw_kind_init
   USE paw_exchange,                    ONLY: paw_core_exchange_prepare
   USE paw_onecenter,                   ONLY: paw_onecenter_hartree
   USE paw_types,                       ONLY: paw_core_exchange_type,&
                                              paw_kind_type,&
                                              paw_potential_type
   USE paw_xc,                          ONLY: paw_xc_evaluate
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_response
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_grid_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: qs_upf_inverse_paw_local_operator
   PUBLIC :: qs_upf_inverse_paw_init, qs_upf_inverse_paw_evaluate, qs_upf_inverse_paw_response
   PUBLIC :: qs_upf_inverse_paw_core_prepare

CONTAINS

! **************************************************************************************************
!> \brief Closed-core exchange with the same physical interactions as the native valence exchange.
!>        Sum each HF contribution once, independently of its thread replicas. The valence-valence
!>        exchange is already evaluated through the reconstructed RI transitions.
!> \param source Original scalar PAW dataset and its fixed-range core-exchange integrals.
!> \param kind Geometry state retaining interactions with a potentially cell-dependent cutoff.
!> \param exchange Native HF contributions and thread replicas, with parameters in atomic units.
!> \param nspins Number of physical valence spins, used for the native RI activity threshold.
!> \param energy Frozen core-core exchange constant, summed over the selected HF contributions.
!> \param potential Spin-independent core-valence projector operator, without an extra factor 1/2.
!> \param comm Communicator sharing the PAW kinds and their original-data caches.
!> \param bloch Use the signed exchange fraction from the k-point RI operator.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_paw_core_prepare(source, kind, exchange, nspins, energy, potential, comm, bloch)
      TYPE(sgp_potential_type), INTENT(IN)               :: source
      TYPE(paw_kind_type), INTENT(INOUT), TARGET         :: kind
      TYPE(hfx_type), INTENT(IN)                         :: exchange(:, :)
      INTEGER, INTENT(IN)                                :: nspins
      REAL(dp), INTENT(OUT)                              :: energy, potential(:, :)
      CLASS(mp_comm_type), INTENT(IN)                    :: comm
      LOGICAL, INTENT(IN)                                :: bloch

      INTEGER                                            :: cache, contribution, interaction(2), term
      REAL(dp)                                           :: coefficient(2), fraction
      TYPE(paw_core_exchange_type), POINTER              :: core

      CPASSERT(source%upf_data%is_paw .AND. kind%active)
      CPASSERT(nspins == 1 .OR. nspins == 2)
      CPASSERT(SIZE(exchange, 2) > 0)
      CPASSERT(ALL(SHAPE(potential) == source%upf_projectors%nproj))
      energy = 0.0_dp
      potential = 0.0_dp
      DO contribution = 1, SIZE(exchange, 1)
         ASSOCIATE (hf => exchange(contribution, 1))
            fraction = hf%general_parameter%fraction
            CPASSERT(ieee_is_finite(fraction))
            ! Only the Gamma RI operator skips nonpositive spin-scaled fractions.
            IF (.NOT. bloch .AND. MERGE(0.5_dp*fraction, fraction, nspins == 1) <= EPSILON(0.0_dp)) CYCLE
            coefficient = 0.0_dp
            interaction = 0
            SELECT CASE (hf%potential_parameter%potential_type)
            CASE (do_potential_coulomb)
               coefficient(1) = fraction
            CASE (do_potential_short)
               coefficient(1) = fraction
               interaction(1) = 1
            CASE (do_potential_long)
               coefficient = [fraction, -fraction]
               interaction = [0, 1]
            CASE (do_potential_mix_cl)
               coefficient = fraction*[hf%potential_parameter%scale_coulomb + &
                                       hf%potential_parameter%scale_longrange, &
                                       -hf%potential_parameter%scale_longrange]
               interaction = [0, 1]
            CASE (do_potential_truncated)
               coefficient(1) = fraction
               interaction(1) = 2
            CASE (do_potential_mix_cl_trunc)
               coefficient = fraction*[hf%potential_parameter%scale_coulomb + &
                                       hf%potential_parameter%scale_longrange, &
                                       -hf%potential_parameter%scale_longrange]
               interaction = [2, 1]
            CASE DEFAULT
               CPABORT("Inverse PAW core exchange for this interaction is not implemented yet")
            END SELECT
            CPASSERT(ALL(ieee_is_finite(coefficient)))
            DO term = 1, 2
               IF (coefficient(term) == 0.0_dp) CYCLE
               SELECT CASE (interaction(term))
               CASE (0)
                  CALL paw_core_exchange_prepare(source%upf_data, source%upf_projectors, &
                                                 kind%interactions, cache)
                  core => kind%interactions(cache)
               CASE (1)
                  CALL paw_core_exchange_prepare(source%upf_data, source%upf_projectors, &
                                                 kind%interactions, cache, &
                                                 omega=hf%potential_parameter%omega, comm=comm)
                  core => kind%interactions(cache)
               CASE (2)
                  CALL paw_core_exchange_prepare(source%upf_data, source%upf_projectors, &
                                                 kind%interactions, cache_index=cache, &
                                                 cutoff_radius=hf%potential_parameter%cutoff_radius)
                  core => kind%interactions(cache)
               END SELECT
               IF (.NOT. core%available) CPABORT(TRIM(core%reason))
               energy = energy + coefficient(term)*core%energy
               potential = potential + coefficient(term)*core%matrix
            END DO
         END ASSOCIATE
      END DO
   END SUBROUTINE qs_upf_inverse_paw_core_prepare

! **************************************************************************************************
!> \brief Evaluate PAW Hartree, XC and core energy and their Gaussian Hamiltonian derivative.
!> \param kinds Prepared per-kind PAW kernels. Inactive NC and USPP kinds contribute zero.
!> \param frames Native inverse frames for the complete global k mesh, identically ordered on all ranks.
!> \param density Hermitian Gaussian occupation matrices, AO by AO by global k point by spin.
!> \param kweights Normalized global k weights. They enter the projected density once.
!> \param functional Activated XC_FUNCTIONAL section.
!> \param density_cutoff XC density cutoff.
!> \param gradient_cutoff XC gradient cutoff.
!> \param energies One-center Hartree, XC and frozen-core constant, counted once per atom.
!> \param hamiltonian Unweighted Gaussian Hamiltonian correction for each global k point and spin.
!> \param potential Owned per-center projector potentials for the corresponding geometry response.
!> \param semilocal_xc Include PAW XC here unless the reconstructed fields enter a nonlocal model.
!> \param core_energy Per-kind core-core exchange constants.
!> \param core_potential Per-kind core-valence exchange operators.
!> \param xc_only Skip Hartree and frozen-core energies for the auxiliary exchange correction.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_paw_evaluate(kinds, frames, density, kweights, functional, density_cutoff, &
                                          gradient_cutoff, energies, hamiltonian, potential, semilocal_xc, core_energy, &
                                          core_potential, xc_only)
      TYPE(paw_kind_type), INTENT(IN)                    :: kinds(:)
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frames(:)
      COMPLEX(dp), INTENT(IN)                            :: density(:, :, :, :)
      REAL(dp), INTENT(IN)                               :: kweights(:)
      TYPE(section_vals_type), POINTER                   :: functional
      REAL(dp), INTENT(IN)                               :: density_cutoff, gradient_cutoff
      REAL(dp), INTENT(OUT)                              :: energies(3)
      COMPLEX(dp), INTENT(OUT)                           :: hamiltonian(:, :, :, :)
      TYPE(paw_potential_type), ALLOCATABLE, INTENT(OUT) :: potential(:)
      LOGICAL, INTENT(IN)                                :: semilocal_xc
      REAL(dp), INTENT(IN), OPTIONAL                     :: core_energy(:)
      TYPE(paw_potential_type), INTENT(IN), OPTIONAL     :: core_potential(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: xc_only

      COMPLEX(dp), ALLOCATABLE                           :: projected(:, :)
      INTEGER                                            :: center, first, ik, ikind, last, n, nao, &
                                                            nk, nproj, ns, spin
      LOGICAL                                            :: hartree
      REAL(dp)                                           :: eh, ex, hermitian_error, hermitian_limit
      REAL(dp), ALLOCATABLE                              :: dm(:, :, :), vh(:, :), vxc(:, :, :)

      CPASSERT(PRESENT(core_energy) .EQV. PRESENT(core_potential))
      IF (PRESENT(core_energy)) THEN
         CPASSERT(SIZE(core_energy) == SIZE(kinds))
         CPASSERT(SIZE(core_potential) == SIZE(kinds))
         CPASSERT(ALL(ieee_is_finite(core_energy)))
      END IF
      nk = SIZE(frames)
      CPASSERT(nk > 0 .AND. SIZE(kweights) == nk)
      nao = SIZE(frames(1)%ao%coefficients, 2)
      nproj = SIZE(frames(1)%ao%coefficients, 1)
      ns = SIZE(density, 4)
      CPASSERT(ns == 1 .OR. ns == 2)
      CPASSERT(ALL(SHAPE(density) == [nao, nao, nk, ns]))
      CPASSERT(ALL(SHAPE(hamiltonian) == SHAPE(density)))
      CPASSERT(ALL(ieee_is_finite(kweights)) .AND. ALL(kweights >= 0.0_dp))
      CPASSERT(ABS(SUM(kweights) - 1.0_dp) < 1.e-12_dp)
      DO ik = 1, nk
         CPASSERT(SIZE(frames(ik)%ao%coefficients, 1) == nproj)
         CPASSERT(SIZE(frames(ik)%ao%coefficients, 2) == nao)
         CPASSERT(ALL(frames(ik)%ao%center_atoms == frames(1)%ao%center_atoms))
         CPASSERT(ALL(frames(ik)%ao%center_kinds == frames(1)%ao%center_kinds))
         IF (.NOT. (ALL(frames(ik)%ao%projector_first == frames(1)%ao%projector_first))) THEN
            CPABORT("Inconsistent inverse PAW frame or density")
         END IF
         CPASSERT(ALL(frames(ik)%ao%projector_last == frames(1)%ao%projector_last))
         DO spin = 1, ns
            CPASSERT(ALL(ieee_is_finite(REAL(density(:, :, ik, spin), dp))))
            CPASSERT(ALL(ieee_is_finite(AIMAG(density(:, :, ik, spin)))))
            hermitian_error = MAXVAL(ABS(density(:, :, ik, spin) - CONJG(TRANSPOSE(density(:, :, ik, spin)))))
            hermitian_limit = 1.e-12_dp*(1.0_dp + MAXVAL(ABS(density(:, :, ik, spin))))
            CPASSERT(hermitian_error <= hermitian_limit)
         END DO
      END DO
      ALLOCATE (potential(SIZE(frames(1)%ao%center_atoms)))
      hartree = .TRUE.
      IF (PRESENT(xc_only)) hartree = .NOT. xc_only
      energies = 0.0_dp
      hamiltonian = 0.0_dp
      DO center = 1, SIZE(potential)
         ikind = frames(1)%ao%center_kinds(center)
         CPASSERT(ikind > 0 .AND. ikind <= SIZE(kinds))
         IF (.NOT. kinds(ikind)%active) CYCLE
         first = frames(1)%ao%projector_first(center)
         last = frames(1)%ao%projector_last(center)
         n = last - first + 1
         CPASSERT(n == kinds(ikind)%onecenter%nproj)
         ALLOCATE (potential(center)%matrix(n, n, ns), SOURCE=0.0_dp)
         ! The global density and inverse coefficients are replicated. One rank owns
         ! each atomic functional, including the core constant, independently of k groups.
         IF (MODULO(center - 1, frames(1)%ao%point_comm%num_pe) == frames(1)%ao%point_comm%mepos) THEN
            ALLOCATE (dm(n, n, ns), projected(n, n), vh(n, n), vxc(n, n, ns))
            dm = 0.0_dp
            DO spin = 1, ns
               DO ik = 1, nk
                  projected(:, :) = MATMUL(frames(ik)%ao%coefficients(first:last, :), &
                                           MATMUL(density(:, :, ik, spin), &
                                                  CONJG(TRANSPOSE(frames(ik)%ao%coefficients(first:last, :)))))
                  dm(:, :, spin) = dm(:, :, spin) + kweights(ik)*REAL(projected, dp)
               END DO
               dm(:, :, spin) = 0.5_dp*(dm(:, :, spin) + TRANSPOSE(dm(:, :, spin)))
            END DO
            eh = 0.0_dp
            vh = 0.0_dp
            IF (hartree) CALL paw_onecenter_hartree(kinds(ikind)%onecenter, SUM(dm, DIM=3), eh, vh)
            ex = 0.0_dp
            vxc = 0.0_dp
            IF (semilocal_xc) THEN
               CALL paw_xc_evaluate(kinds(ikind)%xcgrid, kinds(ikind)%onecenter, functional, dm, &
                                    density_cutoff, gradient_cutoff, ex, vxc)
            END IF
            IF (PRESENT(core_energy)) THEN
               CPASSERT(ALLOCATED(core_potential(ikind)%matrix))
               CPASSERT(ALL(SHAPE(core_potential(ikind)%matrix) == [n, n, 1]))
               CPASSERT(ALL(ieee_is_finite(core_potential(ikind)%matrix)))
               ex = ex + core_energy(ikind) + SUM(SUM(dm, DIM=3)*core_potential(ikind)%matrix(:, :, 1))
               DO spin = 1, ns
                  vxc(:, :, spin) = vxc(:, :, spin) + core_potential(ikind)%matrix(:, :, 1)
               END DO
            END IF
            energies = energies + [eh, ex, MERGE(kinds(ikind)%core_energy, 0.0_dp, hartree)]
            DO spin = 1, ns
               potential(center)%matrix(:, :, spin) = vh + vxc(:, :, spin)
            END DO
            DEALLOCATE (dm, projected, vh, vxc)
         END IF
         CALL frames(1)%ao%point_comm%sum(potential(center)%matrix)
         DO spin = 1, ns
            DO ik = 1, nk
               hamiltonian(:, :, ik, spin) = hamiltonian(:, :, ik, spin) + &
                                             MATMUL(CONJG(TRANSPOSE(frames(ik)%ao%coefficients(first:last, :))), &
                                                    MATMUL(CMPLX(potential(center)%matrix(:, :, spin), KIND=dp), &
                                                           frames(ik)%ao%coefficients(first:last, :)))
            END DO
         END DO
      END DO
      CALL frames(1)%ao%point_comm%sum(energies)
   END SUBROUTINE qs_upf_inverse_paw_evaluate

! **************************************************************************************************
!> \brief Differentiate the same PAW functional through the native inverse transformation.
!> \param frames Native frames used for the energy and projector potential.
!> \param density Fixed Gaussian occupation matrices.
!> \param kweights Normalized global k weights.
!> \param potential PAW projector derivative at this density and geometry.
!> \param atom_response Cartesian displacements of the atomic positions.
!> \param cell_response Cell response with fixed fractional grid coordinates.
!> \param reduced_k_response Response of the reduced Bloch vectors, one per global k point.
!> \param derivative Energy response. Rigid atomic quadratures have no additional measure response.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_paw_response(frames, density, kweights, potential, atom_response, cell_response, &
                                          reduced_k_response, derivative)
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frames(:)
      COMPLEX(dp), INTENT(IN)                            :: density(:, :, :, :)
      REAL(dp), INTENT(IN)                               :: kweights(:)
      TYPE(paw_potential_type), INTENT(IN)               :: potential(:)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(:, :)
      REAL(dp), INTENT(OUT)                              :: derivative

      COMPLEX(dp), ALLOCATABLE                           :: dw(:, :), projected(:, :)
      INTEGER                                            :: center, first, ik, info, last, nao, nk, &
                                                            nproj, ns, spin
      REAL(dp)                                           :: inverse_cell(3, 3), strain(3, 3), &
                                                            volume_response
      REAL(dp), ALLOCATABLE                              :: points_response(:, :), &
                                                            weights_response(:)

      nk = SIZE(frames)
      CPASSERT(nk > 0 .AND. SIZE(kweights) == nk)
      nao = SIZE(frames(1)%ao%coefficients, 2)
      nproj = SIZE(frames(1)%ao%coefficients, 1)
      ns = SIZE(density, 4)
      CPASSERT(ALL(SHAPE(density) == [nao, nao, nk, ns]))
      CPASSERT(SIZE(potential) == SIZE(frames(1)%ao%center_atoms))
      CPASSERT(ALL(SHAPE(reduced_k_response) == [3, nk]))
      CPASSERT(ALL(ieee_is_finite(kweights)) .AND. ALL(kweights >= 0.0_dp))
      CPASSERT(ABS(SUM(kweights) - 1.0_dp) < 1.e-12_dp)
      ALLOCATE (dw(nproj, nao))
      derivative = 0.0_dp
      DO ik = 1, nk
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frames(ik)%ao%positions)))
         inverse_cell = frames(ik)%ao%cell
         CALL invmat(inverse_cell, info)
         CPASSERT(info == 0)
         strain = MATMUL(cell_response, inverse_cell)
         volume_response = strain(1, 1) + strain(2, 2) + strain(3, 3)
         ALLOCATE (points_response(3, SIZE(frames(ik)%ao%weights)), &
                   weights_response(SIZE(frames(ik)%ao%weights)))
         points_response(:, :) = MATMUL(strain, frames(ik)%ao%points)
         weights_response(:) = volume_response*frames(ik)%ao%weights
         CALL qs_upf_inverse_response(frames(ik)%ao, points_response, atom_response, cell_response, &
                                      reduced_k_response(:, ik), weights_response, dw)
         DEALLOCATE (points_response, weights_response)
         DO center = 1, SIZE(potential)
            IF (.NOT. ALLOCATED(potential(center)%matrix)) CYCLE
            first = frames(ik)%ao%projector_first(center)
            last = frames(ik)%ao%projector_last(center)
            CPASSERT(SIZE(potential(center)%matrix, 1) == last - first + 1)
            CPASSERT(SIZE(potential(center)%matrix, 2) == last - first + 1)
            CPASSERT(SIZE(potential(center)%matrix, 3) == ns)
            ALLOCATE (projected(last - first + 1, last - first + 1))
            DO spin = 1, ns
               projected(:, :) = MATMUL(dw(first:last, :), MATMUL(density(:, :, ik, spin), &
                                                                  CONJG(TRANSPOSE(frames(ik)%ao%coefficients(first:last, :)))))
               derivative = derivative + 2.0_dp*kweights(ik)* &
                            SUM(potential(center)%matrix(:, :, spin)*REAL(TRANSPOSE(projected), dp))
            END DO
            DEALLOCATE (projected)
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_paw_response

! **************************************************************************************************
!> \brief Couple a scalar field to the PAW AE-minus-compensated-PS valence correction and AE core.
!>        The returned projector operator has no spin or k-point weight. The frozen-core energy
!>        is counted once, independently of the valence density. The supplied field contains no
!>        radial or angular integration weights. A field response gives the explicit derivative
!>        on the same atom-centered rule. The inverse coefficient response remains with the caller.
!> \param kind Original PAW radial products, magnetic-projector mapping and atom-centered rule.
!> \param potential Scalar field, indexed by angular point and radial node.
!> \param OPERATOR New real symmetric valence projector operator.
!> \param core_energy Frozen AE-core coupling, without subtracting the XC model core.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_paw_local_operator(kind, potential, OPERATOR, core_energy)
      TYPE(paw_kind_type), INTENT(IN)                    :: kind
      REAL(dp), INTENT(IN)                               :: potential(:, :)
      REAL(dp), INTENT(OUT)                              :: OPERATOR(:, :), core_energy

      INTEGER                                            :: ir, l, lm, p, pair, q
      REAL(dp), ALLOCATABLE                              :: harmonics(:), radial(:, :), weighted(:)

      CPASSERT(kind%active)
      ASSOCIATE (grid => kind%xcgrid, onecenter => kind%onecenter)
         CPASSERT(grid%npair == onecenter%npair .AND. grid%lmax == onecenter%lmax)
         CPASSERT(ALL(SHAPE(potential) == [grid%na, grid%nr]))
         CPASSERT(ALL(SHAPE(OPERATOR) == [onecenter%nproj, onecenter%nproj]))
         CPASSERT(ALL(ieee_is_finite(potential)))
         ALLOCATE (harmonics(SIZE(onecenter%gaunt, 3)), weighted(grid%na))
         ALLOCATE (radial(grid%npair, SIZE(harmonics)), SOURCE=0.0_dp)
         core_energy = 0.0_dp
         DO ir = 1, grid%nr
            IF (grid%wr(ir) == 0.0_dp) CYCLE
            weighted(:) = grid%wa*potential(:, ir)
            core_energy = core_energy + grid%wr(ir)*grid%core(ir, 1)*SUM(weighted)
            IF (ir > grid%nval) CYCLE
            harmonics(:) = MATMUL(TRANSPOSE(grid%harmonics), weighted)
            DO lm = 1, SIZE(harmonics)
               l = INT(SQRT(REAL(lm - 1, dp)))
               radial(:, lm) = radial(:, lm) + grid%wr(ir)*harmonics(lm)* &
                               (grid%radial(ir, :, l, 1) - grid%radial(ir, :, l, 2))
            END DO
         END DO
         OPERATOR = 0.0_dp
         DO q = 1, onecenter%nproj
            DO p = 1, onecenter%nproj
               pair = onecenter%pair_index(p, q)
               OPERATOR(p, q) = SUM(onecenter%gaunt(p, q, :)*radial(pair, :))
            END DO
         END DO
      END ASSOCIATE
   END SUBROUTINE qs_upf_inverse_paw_local_operator

END MODULE qs_upf_inverse_paw
