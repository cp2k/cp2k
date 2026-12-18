!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Neighbour screening and matrix assembly for relativistic ECP channels.
! **************************************************************************************************
MODULE grpp_methods
   USE ao_util,                         ONLY: exp_radius
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_block_p,&
                                              dbcsr_p_type
   USE kinds,                           ONLY: dp
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type,&
                                              nl_set_sub_iterator,&
                                              nl_sub_iterate
   USE relativistic_ecp,                ONLY: ecp_rel_channel,&
                                              ecp_relativistic_block
   USE virial_methods,                  ONLY: virial_pair_force
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'grpp_methods'

   PUBLIC :: build_core_grpp, extend_grpp_radius, has_grpp

CONTAINS

! **************************************************************************************************
!> \brief Include the relativistic channels and outer-core projectors in the neighbour cutoff.
!> \param channels Relativistic channels of one kind.
!> \param eps Screening threshold for the local potential.
!> \param radius Radius including the scalar potential.
! **************************************************************************************************
   SUBROUTINE extend_grpp_radius(channels, eps, radius)
      TYPE(ecp_rel_channel), INTENT(IN)                  :: channels(:)
      REAL(dp), INTENT(IN)                               :: eps
      REAL(dp), INTENT(INOUT)                            :: radius

      INTEGER                                            :: i, j

      DO i = 1, SIZE(channels)
         ASSOCIATE (ch => channels(i))
            DO j = 1, SIZE(ch%c)
               radius = MAX(radius, exp_radius(MAX(0, ch%power(j) - 2), ch%beta(j), &
                                               eps, ch%c(j), rlow=radius))
            END DO
            IF (ALLOCATED(ch%alpha)) THEN
               DO j = 1, SIZE(ch%alpha)
                  radius = MAX(radius, exp_radius(ch%l, ch%alpha(j), &
                                                  eps, ch%coeff(j), rlow=radius))
               END DO
            END IF
         END ASSOCIATE
      END DO
   END SUBROUTINE extend_grpp_radius

! **************************************************************************************************
!> \brief Whether the kind set supplies explicit relativistic ECP data.
!> \param kinds Atomic kinds.
!> \return True for one or more additional channels.
! **************************************************************************************************
   LOGICAL FUNCTION has_grpp(kinds)
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)

      INTEGER                                            :: i

      has_grpp = .TRUE.
      DO i = 1, SIZE(kinds)
         IF (ALLOCATED(kinds(i)%grpp_channels)) RETURN
      END DO
      has_grpp = .FALSE.
   END FUNCTION has_grpp

! **************************************************************************************************
!> \brief Add scalar outer-core or spin-orbit blocks on the local ECP neighbour lists.
!> \param h Hamiltonian or three real antisymmetric SOC blocks.
!> \param p Total density or the three spin-orbit derivative weights.
!> \param force Gradient accumulator.
!> \param virial Virial accumulator.
!> \param forces Contract analytic derivatives.
!> \param stress Accumulate the pair virial.
!> \param kinds Electronic kinds.
!> \param atoms Atomic kinds.
!> \param ab Orbital pairs owned by this rank.
!> \param ac Local potential neighbours.
!> \param nimages Number of real-space images.
!> \param cell_to_index Map from lattice vectors to blocks.
!> \param basis_type Orbital basis label.
!> \param soc Select the spin-dependent rather than scalar correction.
!> \param deltaR Optional displacement response.
!> \param atcore Optional atomic contributions.
! **************************************************************************************************
   SUBROUTINE build_core_grpp(h, p, force, virial, forces, stress, kinds, atoms, ab, ac, nimages, cell_to_index, &
                              basis_type, soc, deltaR, atcore)
      TYPE(dbcsr_p_type), POINTER                        :: h(:, :), p(:, :)
      TYPE(qs_force_type), POINTER                       :: force(:)
      TYPE(virial_type), POINTER                         :: virial
      LOGICAL, INTENT(IN)                                :: forces, stress
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(atomic_kind_type), POINTER                    :: atoms(:)
      TYPE(neighbor_list_set_p_type), POINTER            :: ab(:), ac(:)
      INTEGER, INTENT(IN)                                :: nimages
      INTEGER, OPTIONAL, POINTER                         :: cell_to_index(:, :, :)
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      LOGICAL, INTENT(IN)                                :: soc
      REAL(dp), INTENT(IN), OPTIONAL                     :: deltaR(:, :)
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: atcore(:)

      INTEGER                                            :: axis, cell(3), col, component, i, ik, &
                                                            img, j, jk, k, kind, l, mu, nd, row, &
                                                            slot
      INTEGER, ALLOCATABLE                               :: atom_of_kind(:), kind_of(:)
      LOGICAL                                            :: found
      REAL(dp)                                           :: col_c(3), fa(3), factor, fb(3), &
                                                            pv(3, 3), rac(3), rbc(3), row_c(3)
      REAL(dp), ALLOCATABLE                              :: v(:, :, :, :)
      REAL(dp), POINTER                                  :: dest(:, :), rho(:, :)
      TYPE(ecp_rel_channel), ALLOCATABLE                 :: channels(:)
      TYPE(gto_basis_set_type), POINTER                  :: a, b
      TYPE(neighbor_list_iterator_p_type), POINTER       :: it(:)

      CPASSERT(ASSOCIATED(ac))
      nd = MERGE(6, 0, forces .OR. PRESENT(deltaR))
      IF (forces) CALL get_atomic_kind_set(atoms, atom_of_kind=atom_of_kind, kind_of=kind_of)
      pv = 0.0_dp
      CALL neighbor_list_iterator_create(it, ac, search=.TRUE., nthread=1)
      DO kind = 1, SIZE(kinds)
         IF (.NOT. ALLOCATED(kinds(kind)%grpp_channels)) CYCLE
         ASSOCIATE (all_ch => kinds(kind)%grpp_channels)
         DO l = 0, MAXVAL(all_ch%l)
            IF (.NOT. ANY(all_ch%l == l)) CYCLE
            IF (.NOT. soc .AND. .NOT. ANY(all_ch%l == l .AND. all_ch%twice_j > 0)) CYCLE
            ALLOCATE (channels, SOURCE=PACK(all_ch, all_ch%l == l))
            DO slot = 1, ab(1)%nl_size
               ASSOCIATE (pair => ab(1)%nlist_task(slot))
                  i = pair%iatom
                  j = pair%jatom
                  ik = pair%ikind
                  jk = pair%jkind
                  cell = pair%cell
                  row = MIN(i, j)
                  col = MAX(i, j)
                  CALL get_qs_kind(kinds(MERGE(ik, jk, i <= j)), basis_type=basis_type, basis_set=a)
                  CALL get_qs_kind(kinds(MERGE(jk, ik, i <= j)), basis_type=basis_type, basis_set=b)
                  IF (.NOT. ASSOCIATED(a) .OR. .NOT. ASSOCIATED(b)) CYCLE
                  img = 1
                  IF (nimages > 1) img = cell_to_index(cell(1), cell(2), cell(3))
                  ALLOCATE (v(a%nsgf, b%nsgf, 0:3, 0:nd))
                  CALL nl_set_sub_iterator(it, ik, kind, i, mepos=0)
                  DO WHILE (nl_sub_iterate(it, mepos=0) == 0)
                     CALL get_iterator_info(it, mepos=0, jatom=k, r=rac)
                     rbc = rac - pair%r
                     row_c = MERGE(rac, rbc, i <= j)
                     col_c = MERGE(rbc, rac, i <= j)
                     IF (NORM2(row_c) > MAXVAL(a%set_radius) + kinds(kind)%sgp_potential%ppl_radius) CYCLE
                     IF (NORM2(col_c) > MAXVAL(b%set_radius) + kinds(kind)%sgp_potential%ppl_radius) CYCLE
                     CALL ecp_relativistic_block(l, channels, a, b, row_c, col_c, v)
                     IF (PRESENT(deltaR)) THEN
                        DO axis = 1, 3
                           CALL dbcsr_get_block_p(h(axis, img)%matrix, row, col, dest, found)
                           CPASSERT(found)
                           dest = dest + (deltaR(axis, row) - deltaR(axis, k))*v(:, :, 0, axis) + &
                                  (deltaR(axis, col) - deltaR(axis, k))*v(:, :, 0, axis + 3)
                        END DO
                        CYCLE
                     END IF
                     fa = 0.0_dp
                     fb = 0.0_dp
                     DO mu = 1, MERGE(3, 1, soc)
                        component = MERGE(mu, 0, soc)
                        ! CP2K rotates the projector by r cross grad, i.e. -Im(L).
                        ! The spinor builder applies the spin 1/2 separately.
                        factor = MERGE(-1.0_dp, 1.0_dp, soc)
                        CALL dbcsr_get_block_p(h(mu, img)%matrix, row, col, dest, found)
                        CPASSERT(found)
                        dest = dest + factor*v(:, :, component, 0)
                        IF (.NOT. (forces .OR. PRESENT(atcore))) CYCLE
                        NULLIFY (rho)
                        CALL dbcsr_get_block_p(p(mu, img)%matrix, row, col, rho, found)
                        IF (.NOT. ASSOCIATED(rho)) CYCLE
                        ! SOC weights already account for the transposed block.
                        IF (.NOT. soc .AND. row /= col) factor = 2.0_dp
                        IF (PRESENT(atcore)) atcore(k) = atcore(k) + factor*SUM(rho*v(:, :, component, 0))
                        IF (.NOT. forces) CYCLE
                        DO axis = 1, 3
                           fa(axis) = fa(axis) + factor*SUM(rho*v(:, :, component, axis))
                           fb(axis) = fb(axis) + factor*SUM(rho*v(:, :, component, axis + 3))
                        END DO
                     END DO
                     IF (forces) THEN
                        force(kind_of(row))%gth_ppl(:, atom_of_kind(row)) = force(kind_of(row))%gth_ppl(:, atom_of_kind(row)) + fa
                        force(kind_of(col))%gth_ppl(:, atom_of_kind(col)) = force(kind_of(col))%gth_ppl(:, atom_of_kind(col)) + fb
                        force(kind)%gth_ppl(:, atom_of_kind(k)) = force(kind)%gth_ppl(:, atom_of_kind(k)) - fa - fb
                        IF (stress) THEN
                           CALL virial_pair_force(pv, 1.0_dp, fa, row_c)
                           CALL virial_pair_force(pv, 1.0_dp, fb, col_c)
                        END IF
                     END IF
                  END DO
                  DEALLOCATE (v)
               END ASSOCIATE
            END DO
            DEALLOCATE (channels)
         END DO
         END ASSOCIATE
      END DO
      CALL neighbor_list_iterator_release(it)
      IF (forces .AND. stress) THEN
         virial%pv_ppl = virial%pv_ppl + pv
         virial%pv_virial = virial%pv_virial + pv
      END IF
   END SUBROUTINE build_core_grpp

END MODULE grpp_methods
