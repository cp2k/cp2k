!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Calculates the moment integrals <a|r^m|b>
!> \par History
!>      12.2007 [tlaino] - Splitting common routines to QS and FIST
!>      06.2009 [tlaino] - Extending to molecular dipoles (interval of atoms)
!> \author JGH (20.07.2006)
! **************************************************************************************************
MODULE moments_utils
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE distribution_1d_types,           ONLY: distribution_1d_type
   USE fist_environment_types,          ONLY: fist_env_get,&
                                              fist_environment_type
   USE input_constants,                 ONLY: use_mom_ref_coac,&
                                              use_mom_ref_com,&
                                              use_mom_ref_user,&
                                              use_mom_ref_zero
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'moments_utils'

! *** Public subroutines ***

   PUBLIC :: get_reference_point

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param rpoint ...
!> \param drpoint ...
!> \param qs_env ...
!> \param fist_env ...
!> \param reference ...
!> \param ref_point ...
!> \param ifirst ...
!> \param ilast ...
!> \param wrap_positions Fold positions into the cell before averaging (default true).
! **************************************************************************************************
   SUBROUTINE get_reference_point(rpoint, drpoint, qs_env, fist_env, reference, ref_point, &
                                  ifirst, ilast, wrap_positions)
      REAL(dp), DIMENSION(3), INTENT(OUT)                :: rpoint
      REAL(dp), DIMENSION(3), INTENT(OUT), OPTIONAL      :: drpoint
      TYPE(qs_environment_type), OPTIONAL, POINTER       :: qs_env
      TYPE(fist_environment_type), OPTIONAL, POINTER     :: fist_env
      INTEGER, INTENT(IN)                                :: reference
      REAL(KIND=dp), DIMENSION(:), OPTIONAL, POINTER     :: ref_point
      INTEGER, INTENT(IN), OPTIONAL                      :: ifirst, ilast
      LOGICAL, INTENT(IN), OPTIONAL                      :: wrap_positions

      INTEGER                                            :: akind, first_atom, ia, iatom, ikind, &
                                                            last_atom, n_kinds
      LOGICAL                                            :: do_molecule, wrap
      REAL(dp)                                           :: mass, mass_max, weight
      REAL(dp), DIMENSION(3)                             :: center, ria
      REAL(dp), DIMENSION(7)                             :: sums
      TYPE(atomic_kind_type), POINTER                    :: atomic_kind
      TYPE(cell_type), POINTER                           :: cell
      TYPE(distribution_1d_type), POINTER                :: local_particles
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CPASSERT(PRESENT(ifirst) .EQV. PRESENT(ilast))
      wrap = .TRUE.
      IF (PRESENT(wrap_positions)) wrap = wrap_positions
      NULLIFY (cell, particle_set, qs_kind_set, local_particles, para_env)
      IF (PRESENT(qs_env)) THEN
         CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set, &
                         qs_kind_set=qs_kind_set, &
                         local_particles=local_particles, para_env=para_env)
      END IF
      IF (PRESENT(fist_env)) THEN
         CALL fist_env_get(fist_env, cell=cell, particle_set=particle_set, &
                           local_particles=local_particles, para_env=para_env)
      END IF
      do_molecule = .FALSE.
      IF (PRESENT(ifirst) .AND. PRESENT(ilast)) do_molecule = .TRUE.
      IF (PRESENT(drpoint)) drpoint = 0.0_dp
      IF (reference == use_mom_ref_user .AND. (.NOT. PRESENT(ref_point))) THEN
         CPABORT("User reference point not supplied!")
      END IF
      SELECT CASE (reference)
      CASE DEFAULT
         CPABORT("Type of reference point not implemented")
      CASE (use_mom_ref_com, use_mom_ref_coac)
         sums = 0.0_dp
         center = 0.0_dp
         IF (do_molecule) THEN
            ! Fold the molecule around its heaviest atom.
            mass_max = -HUGE(mass_max)
            DO iatom = ifirst, ilast
               CALL get_atomic_kind(particle_set(iatom)%atomic_kind, mass=mass)
               IF (mass > mass_max) THEN
                  mass_max = mass
                  center = particle_set(iatom)%r
               END IF
            END DO
            n_kinds = 1
         ELSE
            n_kinds = SIZE(local_particles%n_el)
         END IF

         DO ikind = 1, n_kinds
            IF (do_molecule) THEN
               first_atom = ifirst
               last_atom = ilast
            ELSE
               first_atom = 1
               last_atom = local_particles%n_el(ikind)
            END IF
            DO ia = first_atom, last_atom
               iatom = ia
               IF (.NOT. do_molecule) iatom = local_particles%list(ikind)%array(ia)
               atomic_kind => particle_set(iatom)%atomic_kind
               IF (reference == use_mom_ref_com) THEN
                  CALL get_atomic_kind(atomic_kind, mass=weight)
               ELSE IF (ASSOCIATED(qs_kind_set)) THEN
                  CALL get_atomic_kind(atomic_kind, kind_number=akind)
                  CALL get_qs_kind(qs_kind_set(akind), core_charge=weight)
               ELSE
                  CALL get_atomic_kind(atomic_kind, qeff=weight)
               END IF
               ria = particle_set(iatom)%r
               IF (wrap) ria = pbc(ria - center, cell) + center
               sums(1:3) = sums(1:3) + weight*ria
               sums(4) = sums(4) + weight
               IF (PRESENT(drpoint)) sums(5:7) = sums(5:7) + weight*particle_set(iatom)%v
            END DO
         END DO
         IF (.NOT. do_molecule) CALL para_env%sum(sums)
         rpoint = sums(1:3)
         IF (PRESENT(drpoint)) drpoint = sums(5:7)
         IF (ABS(sums(4)) > 0.0_dp) THEN
            rpoint = rpoint/sums(4)
            IF (PRESENT(drpoint)) drpoint = drpoint/sums(4)
         END IF
      CASE (use_mom_ref_user)
         rpoint = ref_point
      CASE (use_mom_ref_zero)
         rpoint = 0._dp
      END SELECT

   END SUBROUTINE get_reference_point

END MODULE moments_utils

