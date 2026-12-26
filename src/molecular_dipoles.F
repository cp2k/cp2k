!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Set of routines handling the localization for molecular properties
! **************************************************************************************************
MODULE molecular_dipoles
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_unit_nr
   USE distribution_1d_types,           ONLY: distribution_1d_type
   USE input_constants,                 ONLY: use_mom_ref_coac,&
                                              use_mom_ref_com
   USE input_section_types,             ONLY: section_get_ival,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE molecule_kind_types,             ONLY: get_molecule_kind,&
                                              molecule_kind_type
   USE molecule_types,                  ONLY: molecule_type
   USE moments_utils,                   ONLY: get_reference_point
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: debye
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_loc_types,                    ONLY: qs_loc_env_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   ! *** Public ***
   PUBLIC :: calculate_molecular_dipole

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'molecular_dipoles'

CONTAINS

! **************************************************************************************************
!> \brief maps wfc's to molecules and also prints molecular dipoles
!> \param qs_env the qs_env in which the qs_env lives
!> \param qs_loc_env ...
!> \param loc_print_key ...
!> \param molecule_set ...
! **************************************************************************************************
   SUBROUTINE calculate_molecular_dipole(qs_env, qs_loc_env, loc_print_key, molecule_set)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_loc_env_type), INTENT(IN)                  :: qs_loc_env
      TYPE(section_vals_type), POINTER                   :: loc_print_key
      TYPE(molecule_type), POINTER                       :: molecule_set(:)

      INTEGER                                            :: akind, first_atom, i, iatom, ikind, &
                                                            imol, imol_now, iounit, ispin, istate, &
                                                            natom, nkind, nmol, nspins, reference
      LOGICAL                                            :: do_berry, floating, ghost
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: added
      REAL(KIND=dp)                                      :: dipole(3), dr(3), weight, weight_tot, &
                                                            zeff, zwfc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: charge_set, dist
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dipole_set, r_mol
      REAL(KIND=dp), DIMENSION(3)                        :: rcc
      REAL(KIND=dp), DIMENSION(:), POINTER               :: ref_point
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: center
      TYPE(atomic_kind_type), POINTER                    :: atomic_kind
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(distribution_1d_type), POINTER                :: local_molecules
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      logger => cp_get_default_logger()

      CALL get_qs_env(qs_env, dft_control=dft_control)
      nspins = dft_control%nspins

      ! Setup reference point
      reference = section_get_ival(loc_print_key, keyword_name="MOLECULAR_DIPOLES%REFERENCE")
      CALL section_vals_val_get(loc_print_key, "MOLECULAR_DIPOLES%REF_POINT", r_vals=ref_point)
      CALL section_vals_val_get(loc_print_key, "MOLECULAR_DIPOLES%PERIODIC", l_val=do_berry)

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, cell=cell)
      particle_set => qs_loc_env%particle_set
      para_env => qs_loc_env%para_env
      local_molecules => qs_loc_env%local_molecules
      nkind = SIZE(local_molecules%n_el)
      zwfc = 3.0_dp - REAL(nspins, KIND=dp)

      ALLOCATE (dipole_set(3, SIZE(molecule_set)))
      ALLOCATE (charge_set(SIZE(molecule_set)))
      dipole_set = 0.0_dp
      charge_set = 0.0_dp

      DO ikind = 1, nkind ! loop over different molecules
         nmol = SIZE(local_molecules%list(ikind)%array)
         DO imol = 1, nmol ! all the molecules of the kind
            imol_now = local_molecules%list(ikind)%array(imol) ! index in the global array
            molecule_kind => molecule_set(imol_now)%molecule_kind
            first_atom = molecule_set(imol_now)%first_atom
            CALL get_molecule_kind(molecule_kind=molecule_kind, natom=natom)

            ! Make the molecule whole: add the atoms one by one, always the one closest to the atoms added
            ! before
            ALLOCATE (added(natom), dist(natom), r_mol(3, natom))
            added = .FALSE.
            dist = HUGE(0.0_dp)
            r_mol(:, 1) = particle_set(first_atom)%r
            i = 1
            DO
               added(i) = .TRUE.
               IF (ALL(added)) EXIT
               DO iatom = 1, natom
                  IF (added(iatom)) CYCLE
                  dr = pbc(particle_set(first_atom + iatom - 1)%r - r_mol(:, i), cell)
                  IF (NORM2(dr) < dist(iatom)) THEN
                     dist(iatom) = NORM2(dr)
                     r_mol(:, iatom) = r_mol(:, i) + dr
                  END IF
               END DO
               i = MINLOC(dist, DIM=1, MASK=.NOT. added)
            END DO

            ! Get reference point for this molecule from the same positions
            IF (reference == use_mom_ref_com .OR. reference == use_mom_ref_coac) THEN
               rcc = 0.0_dp
               weight_tot = 0.0_dp
               DO iatom = 1, natom
                  atomic_kind => particle_set(first_atom + iatom - 1)%atomic_kind
                  CALL get_atomic_kind(atomic_kind, kind_number=akind, mass=weight)
                  IF (reference == use_mom_ref_coac) CALL get_qs_kind(qs_kind_set(akind), core_charge=weight)
                  rcc = rcc + weight*r_mol(:, iatom)
                  weight_tot = weight_tot + weight
               END DO
               IF (weight_tot > 0.0_dp) rcc = rcc/weight_tot
            ELSE
               CALL get_reference_point(rcc, qs_env=qs_env, reference=reference, ref_point=ref_point)
            END IF

            dipole = 0.0_dp

            ! Nuclear charges
            DO iatom = 1, natom
               i = first_atom + iatom - 1
               atomic_kind => particle_set(i)%atomic_kind
               CALL get_atomic_kind(atomic_kind, kind_number=akind)
               CALL get_qs_kind(qs_kind_set(akind), ghost=ghost, floating=floating)
               IF (.NOT. ghost .AND. .NOT. floating) THEN
                  CALL get_qs_kind(qs_kind_set(akind), core_charge=zeff)
                  charge_set(imol_now) = charge_set(imol_now) + zeff
                  dipole = dipole + zeff*(r_mol(:, iatom) - r_mol(:, 1))
               END IF
            END DO

            ! Charges of the wfc involved
            DO ispin = 1, nspins
               IF (.NOT. ASSOCIATED(molecule_set(imol_now)%lmi(ispin)%states)) CYCLE
               center => qs_loc_env%localized_wfn_control%centers_set(ispin)%array
               DO istate = 1, SIZE(molecule_set(imol_now)%lmi(ispin)%states)
                  i = molecule_set(imol_now)%lmi(ispin)%states(istate)
                  charge_set(imol_now) = charge_set(imol_now) - zwfc
                  ! Take the image of the center next to its closest atom
                  DO iatom = 1, natom
                     dr = pbc(center(1:3, i) - r_mol(:, iatom), cell)
                     dist(iatom) = NORM2(dr)
                  END DO
                  iatom = MINLOC(dist, DIM=1)
                  dr = pbc(center(1:3, i) - r_mol(:, iatom), cell)
                  dipole = dipole - zwfc*(r_mol(:, iatom) + dr - r_mol(:, 1))
               END DO
            END DO

            ! Shift the total charge to the reference point
            dipole = dipole + charge_set(imol_now)*(r_mol(:, 1) - rcc)
            ! The charges are integers: this is the same as the Berry phase formula
            IF (do_berry) dipole = pbc(dipole, cell)
            dipole_set(:, imol_now) = dipole ! a.u.
            DEALLOCATE (added, dist, r_mol)
         END DO
      END DO
      CALL para_env%sum(dipole_set)
      CALL para_env%sum(charge_set)

      iounit = cp_print_key_unit_nr(logger, loc_print_key, "MOLECULAR_DIPOLES", &
                                    extension=".MolDip", middle_name="MOLECULAR_DIPOLES")
      IF (iounit > 0) THEN
         WRITE (UNIT=iounit, FMT='(A80)') &
            "# molecule nr,      charge,           dipole vector,           dipole[Debye]"
         dipole_set(:, :) = dipole_set(:, :)*debye ! Debye
         DO I = 1, SIZE(dipole_set, 2)
            WRITE (UNIT=iounit, FMT='(T8,I6,T21,5F12.6)') I, charge_set(I), dipole_set(1:3, I), &
               NORM2(dipole_set(1:3, I))
         END DO
         WRITE (UNIT=iounit, FMT="(T2,A,T61,E20.12)") ' DIPOLE : CheckSum  =', SUM(dipole_set)
      END IF
      CALL cp_print_key_finished_output(iounit, logger, loc_print_key, &
                                        "MOLECULAR_DIPOLES")

      DEALLOCATE (dipole_set, charge_set)

   END SUBROUTINE calculate_molecular_dipole
   !------------------------------------------------------------------------------

END MODULE molecular_dipoles

