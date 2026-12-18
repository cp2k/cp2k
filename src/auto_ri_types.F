!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Input and persistent data for automatic RI basis optimization.
!> \par History
!>      09.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE auto_ri_types
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_zero
   USE physcon,                         ONLY: evolt
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'auto_ri_types'

   PUBLIC :: auto_ri_release, auto_ri_type, auto_ri_contraction_of_atom, &
             auto_ri_contraction_of_all_atoms, read_auto_ri_input, print_auto_ri_input

   TYPE auto_ri_type

      ! Input parameters.
      ! Orbitals from ε_HOMO - energy_window_below_homo to ε_LUMO + energy_window_above_lumo
      ! enter Eq. (4), empty orbitals up to ε_LUMO + energy_window_above_lumo Eq. (4a);
      ! both windows differ from OCC_EMPTY_FRONTIER_ORBITAL_WINDOW only when an RT-BSE follows
      REAL(KIND=dp)                   :: energy_window_below_homo = -1.0_dp
      REAL(KIND=dp)                   :: energy_window_above_lumo = -1.0_dp
      ! Orbital n in Eq. (4). .TRUE. (RI-RS RPA): all occupied orbitals, because the exact-exchange
      ! energy E^EXX sums over all pairs of occupied orbitals. .FALSE. (GW): orbitals of W_occ
      LOGICAL                         :: fit_all_occ_occ_pairs = .FALSE.
      LOGICAL                         :: enabled = .FALSE.
      REAL(KIND=dp)                   :: ri_ao_ratio = -1.0_dp
      ! Largest angular momentum of the reference RI pool; -1: the largest one of libint
      INTEGER                         :: lmax_reference_pool = 5
      ! An RT-BSE follows: optimize also for products of two empty orbitals, Eq. (4a)
      LOGICAL                         :: include_empty_empty_products = .FALSE.
      ! Added to the diagonal of the reference RI metric; zero for RI-RS with k-points
      REAL(KIND=dp)                   :: regularization_reference_metric = 0.0_dp

      ! Two-center matrices M_pq and V_pq of optimized RI basis set
      TYPE(cp_fm_type)                :: V_pq = cp_fm_type()
      TYPE(cp_fm_type)                :: M_pq_inv = cp_fm_type()
      LOGICAL                         :: ready = .FALSE.
      INTEGER, ALLOCATABLE            :: sizes_opt_RI(:)
      INTEGER, ALLOCATABLE            :: sizes_ref_RI(:)
      REAL(KIND=dp), ALLOCATABLE      :: U_Pp_atom(:)
      INTEGER, ALLOCATABLE            :: U_Pp_atom_offset(:)

   END TYPE auto_ri_type

CONTAINS

! **************************************************************************************************
!> \brief Releases all data owned by an optimized AUTO_RI basis.
!> \param auto_ri AUTO_RI input and optimized-basis data
! **************************************************************************************************
   SUBROUTINE auto_ri_release(auto_ri)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'auto_ri_release'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (ALLOCATED(auto_ri%sizes_opt_RI)) DEALLOCATE (auto_ri%sizes_opt_RI)
      IF (ALLOCATED(auto_ri%sizes_ref_RI)) DEALLOCATE (auto_ri%sizes_ref_RI)
      IF (ALLOCATED(auto_ri%U_Pp_atom)) DEALLOCATE (auto_ri%U_Pp_atom)
      IF (ALLOCATED(auto_ri%U_Pp_atom_offset)) DEALLOCATE (auto_ri%U_Pp_atom_offset)
      CALL cp_fm_release(auto_ri%V_pq)
      CALL cp_fm_release(auto_ri%M_pq_inv)
      auto_ri%ready = .FALSE.

      CALL timestop(handle)

   END SUBROUTINE auto_ri_release

! **************************************************************************************************
!> \brief Reads the normalized AA contraction for one atom.
!> \param auto_ri AUTO_RI settings and data
!> \param atom Atom index
!> \param U_Pp Atom-local AA contraction
! **************************************************************************************************
   SUBROUTINE auto_ri_contraction_of_atom(auto_ri, atom, U_Pp)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, INTENT(IN)                                :: atom
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: U_Pp(:, :)

      INTEGER                                            :: first, nopt, nref

      nref = auto_ri%sizes_ref_RI(atom)
      nopt = auto_ri%sizes_opt_RI(atom)
      first = auto_ri%U_Pp_atom_offset(atom)
      ALLOCATE (U_Pp(nref, nopt))
      U_Pp(:, :) = RESHAPE(auto_ri%U_Pp_atom(first:first + nref*nopt - 1), [nref, nopt])
   END SUBROUTINE auto_ri_contraction_of_atom

! **************************************************************************************************
!> \brief Assembles the q-independent, atom-diagonal AA contraction from stored coefficients.
!> \param auto_ri AUTO_RI basis
!> \param U_Pp Atom-diagonal reference-to-optimized AA contraction.
! **************************************************************************************************
   SUBROUTINE auto_ri_contraction_of_all_atoms(auto_ri, U_Pp)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: U_Pp(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'auto_ri_contraction_of_all_atoms'

      INTEGER                                            :: first, first_opt, first_ref, handle, &
                                                            iatom, last, nopt, nref

      CALL timeset(routineN, handle)

      IF (.NOT. auto_ri%ready .OR. &
          .NOT. ALLOCATED(auto_ri%sizes_ref_RI)) THEN
         CPABORT('Periodic AUTO_RI contraction is not initialized')
      END IF
      ALLOCATE (U_Pp(SUM(auto_ri%sizes_ref_RI), &
                     SUM(auto_ri%sizes_opt_RI)), source=z_zero)
      first_ref = 1
      first_opt = 1
      DO iatom = 1, SIZE(auto_ri%sizes_ref_RI)
         nref = auto_ri%sizes_ref_RI(iatom)
         nopt = auto_ri%sizes_opt_RI(iatom)
         first = auto_ri%U_Pp_atom_offset(iatom)
         last = first + nref*nopt - 1
         U_Pp(first_ref:first_ref + nref - 1, first_opt:first_opt + nopt - 1) = &
            RESHAPE(auto_ri%U_Pp_atom(first:last), [nref, nopt])
         first_ref = first_ref + nref
         first_opt = first_opt + nopt
      END DO
      IF (ANY(SUM(ABS(U_Pp)**2, DIM=1) <= TINY(1.0_dp))) THEN
         CPABORT('Periodic AUTO_RI contraction has an empty optimized direction')
      END IF

      CALL timestop(handle)

   END SUBROUTINE auto_ri_contraction_of_all_atoms

! **************************************************************************************************
!> \brief Reads and checks the automatic RI input.
!> \param auto_ri automatic RI basis optimization parameters
!> \param auto_ri_sec AUTO_RI input section
!> \param fit_all_occ_occ_pairs orbital n in Eq. (4) runs over all occupied orbitals
! **************************************************************************************************
   SUBROUTINE read_auto_ri_input(auto_ri, auto_ri_sec, fit_all_occ_occ_pairs)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(section_vals_type), POINTER                   :: auto_ri_sec
      LOGICAL, INTENT(IN)                                :: fit_all_occ_occ_pairs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'read_auto_ri_input'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL section_vals_get(auto_ri_sec, explicit=auto_ri%enabled)
      IF (.NOT. auto_ri%enabled) THEN
         CALL timestop(handle)
         RETURN
      END IF

      CALL section_vals_val_get(auto_ri_sec, "RI_AO_RATIO", r_val=auto_ri%ri_ao_ratio)
      CALL section_vals_val_get(auto_ri_sec, "REFERENCE_POOL_LMAX", i_val=auto_ri%lmax_reference_pool)
      CALL section_vals_val_get(auto_ri_sec, "OCC_EMPTY_FRONTIER_ORBITAL_WINDOW", &
                                r_val=auto_ri%energy_window_below_homo)
      auto_ri%energy_window_above_lumo = auto_ri%energy_window_below_homo
      ! RI-RS RPA: orbital n in Eq. (4) of auto_ri_basis_optimization.F runs over all occupied
      ! orbitals (exact-exchange energy E^EXX); GW: over the orbitals of the frontier window
      auto_ri%fit_all_occ_occ_pairs = fit_all_occ_occ_pairs

      IF (.NOT. (auto_ri%ri_ao_ratio > 0.0_dp)) CPABORT("AUTO_RI%RI_AO_RATIO must be positive")
      IF (auto_ri%lmax_reference_pool < -1) CPABORT("AUTO_RI%REFERENCE_POOL_LMAX must be -1 or larger")
      IF (.NOT. (auto_ri%energy_window_below_homo >= 0.0_dp)) THEN
         CPABORT("AUTO_RI%OCC_EMPTY_FRONTIER_ORBITAL_WINDOW must be nonnegative")
      END IF

      CALL timestop(handle)

   END SUBROUTINE read_auto_ri_input

! **************************************************************************************************
!> \brief Prints the automatic RI input.
!> \param auto_ri automatic RI basis optimization parameters
!> \param unit_nr output unit
! **************************************************************************************************
   SUBROUTINE print_auto_ri_input(auto_ri, unit_nr)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, INTENT(IN)                                :: unit_nr

      IF (auto_ri%enabled) THEN
         WRITE (unit_nr, '(A)') ' '
         WRITE (unit_nr, '(T2,A,T80,L1)') &
            'Input: AUTO_RI basis optimization activated:', .TRUE.
         WRITE (unit_nr, '(T2,A,T69,F12.1)') &
            'Input: AUTO_RI number of RI functions per AO function:', auto_ri%ri_ao_ratio
         IF (auto_ri%fit_all_occ_occ_pairs) THEN
            WRITE (unit_nr, '(T2,A,T60,A21)') &
               'Input: AUTO_RI orbital pairs of E^EXX:', 'all occupied-occupied'
         ELSE IF (.NOT. auto_ri%include_empty_empty_products) THEN
            WRITE (unit_nr, '(T2,A,T74,F4.1,A)') &
               'Input: AUTO_RI frontier orbital window:', auto_ri%energy_window_below_homo*evolt, ' eV'
         ELSE
            IF (auto_ri%energy_window_below_homo == HUGE(1.0_dp)) THEN
               WRITE (unit_nr, '(T2,A,T60,A)') 'Input: AUTO_RI window below HOMO (RT-BSE):', &
                  'all occupied orbitals'
            ELSE
               WRITE (unit_nr, '(T2,A,T72,F6.1,A)') 'Input: AUTO_RI window below HOMO (RT-BSE):', &
                  auto_ri%energy_window_below_homo*evolt, ' eV'
            END IF
            IF (auto_ri%energy_window_above_lumo == HUGE(1.0_dp)) THEN
               WRITE (unit_nr, '(T2,A,T63,A)') 'Input: AUTO_RI window above LUMO (RT-BSE):', &
                  'all empty orbitals'
            ELSE
               WRITE (unit_nr, '(T2,A,T72,F6.1,A)') 'Input: AUTO_RI window above LUMO (RT-BSE):', &
                  auto_ri%energy_window_above_lumo*evolt, ' eV'
            END IF
         END IF
      END IF

   END SUBROUTINE print_auto_ri_input

END MODULE auto_ri_types
