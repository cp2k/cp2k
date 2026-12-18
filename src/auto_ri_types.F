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
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_type
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_zero
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE physcon,                         ONLY: evolt
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'auto_ri_types'

   PUBLIC :: auto_ri_release, auto_ri_type, auto_ri_contraction_of_atom, &
             auto_ri_contraction_of_all_atoms, read_auto_ri_input, print_auto_ri_input, &
             auto_ri_contract_ri_matrix, auto_ri_contract_ri_vector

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
      ! Largest angular momentum of the reference RI pool; -1: largest l of the AO basis + 2
      INTEGER                         :: lmax = -1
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
!> \brief Contracts a two-centre matrix of the reference RI functions φ_P to the AUTO_RI functions
!>        φ_p = Σ_P U_Pp φ_P, for any operator and any lattice sum of the matrix:
!>
!>          A_pq = Σ_PQ U_Pp A_PQ U_Qq,   U = diag_A(U^A)  (atom-diagonal)
!>
!> \param auto_ri AUTO_RI basis with its contraction U^A of every atom A
!> \param fm_ref A_PQ, n_ref x n_ref in the reference RI functions
!> \param fm_opt A_pq, n_opt x n_opt, created by the caller in the BLACS context of fm_ref
! **************************************************************************************************
   SUBROUTINE auto_ri_contract_ri_matrix(auto_ri, fm_ref, fm_opt)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_ref, fm_opt

      CHARACTER(LEN=*), PARAMETER :: routineN = 'auto_ri_contract_ri_matrix'

      INTEGER                                            :: handle, i_col, i_row, iatom, n_opt, &
                                                            n_ref, ncol_local, nrow_local, p_ref
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_opt, first_opt, first_ref
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      TYPE(cp_fm_struct_type), POINTER                   :: struct_U
      TYPE(cp_fm_type)                                   :: fm_AU, fm_U

      CALL timeset(routineN, handle)

      CPASSERT(auto_ri%ready)
      n_ref = SUM(auto_ri%sizes_ref_RI)
      n_opt = SUM(auto_ri%sizes_opt_RI)

      ! offsets of the reference and optimized functions of every atom, atom of every function p
      ALLOCATE (first_ref(SIZE(auto_ri%sizes_ref_RI)), first_opt(SIZE(auto_ri%sizes_opt_RI)))
      ALLOCATE (atom_of_opt(n_opt))
      first_ref(1) = 0
      first_opt(1) = 0
      DO iatom = 2, SIZE(first_ref)
         first_ref(iatom) = first_ref(iatom - 1) + auto_ri%sizes_ref_RI(iatom - 1)
         first_opt(iatom) = first_opt(iatom - 1) + auto_ri%sizes_opt_RI(iatom - 1)
      END DO
      DO iatom = 1, SIZE(first_opt)
         atom_of_opt(first_opt(iatom) + 1:first_opt(iatom) + auto_ri%sizes_opt_RI(iatom)) = iatom
      END DO

      ! U_Pp, n_ref x n_opt, from the stored atom-local blocks U^A (column-major per atom)
      NULLIFY (struct_U)
      CALL cp_fm_struct_create(struct_U, context=fm_ref%matrix_struct%context, &
                               nrow_global=n_ref, ncol_global=n_opt)
      CALL cp_fm_create(fm_U, struct_U)
      CALL cp_fm_create(fm_AU, struct_U)
      CALL cp_fm_struct_release(struct_U)
      CALL cp_fm_set_all(fm_U, 0.0_dp)
      CALL cp_fm_get_info(fm_U, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         iatom = atom_of_opt(col_indices(i_col))
         DO i_row = 1, nrow_local
            p_ref = row_indices(i_row) - first_ref(iatom)
            IF (p_ref < 1 .OR. p_ref > auto_ri%sizes_ref_RI(iatom)) CYCLE
            fm_U%local_data(i_row, i_col) = auto_ri%U_Pp_atom(auto_ri%U_Pp_atom_offset(iatom) + &
                                                              p_ref - 1 + auto_ri%sizes_ref_RI(iatom)* &
                                                              (col_indices(i_col) - first_opt(iatom) - 1))
         END DO
      END DO

      ! (A U)_Pq = Σ_Q A_PQ U_Qq,  A_pq = Σ_P U_Pp (A U)_Pq
      CALL parallel_gemm('N', 'N', n_ref, n_opt, n_ref, 1.0_dp, fm_ref, fm_U, 0.0_dp, fm_AU)
      CALL parallel_gemm('T', 'N', n_opt, n_opt, n_ref, 1.0_dp, fm_U, fm_AU, 0.0_dp, fm_opt)

      CALL cp_fm_release(fm_U)
      CALL cp_fm_release(fm_AU)
      DEALLOCATE (first_ref, first_opt, atom_of_opt)

      CALL timestop(handle)

   END SUBROUTINE auto_ri_contract_ri_matrix

! **************************************************************************************************
!> \brief Contracts a vector of the reference RI functions φ_P to the AUTO_RI functions,
!>        v_p = Σ_P U_Pp v_P (e.g. the charges c_p = ∫φ_p of the AUTO_RI functions)
!> \param auto_ri AUTO_RI basis with its contraction U^A of every atom A
!> \param v_ref v_P of the reference RI functions
!> \param v_opt v_p of the AUTO_RI functions
! **************************************************************************************************
   SUBROUTINE auto_ri_contract_ri_vector(auto_ri, v_ref, v_opt)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: v_ref
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v_opt

      INTEGER                                            :: first_opt, first_ref, iatom, nopt, nref
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: U_Pp

      CPASSERT(SIZE(v_ref) == SUM(auto_ri%sizes_ref_RI))
      CPASSERT(SIZE(v_opt) == SUM(auto_ri%sizes_opt_RI))
      first_ref = 0
      first_opt = 0
      DO iatom = 1, SIZE(auto_ri%sizes_ref_RI)
         nref = auto_ri%sizes_ref_RI(iatom)
         nopt = auto_ri%sizes_opt_RI(iatom)
         CALL auto_ri_contraction_of_atom(auto_ri, iatom, U_Pp)
         v_opt(first_opt + 1:first_opt + nopt) = MATMUL(v_ref(first_ref + 1:first_ref + nref), U_Pp)
         DEALLOCATE (U_Pp)
         first_ref = first_ref + nref
         first_opt = first_opt + nopt
      END DO

   END SUBROUTINE auto_ri_contract_ri_vector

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
      CALL section_vals_val_get(auto_ri_sec, "LMAX", i_val=auto_ri%lmax)
      CALL section_vals_val_get(auto_ri_sec, "OCC_EMPTY_FRONTIER_ORBITAL_WINDOW", &
                                r_val=auto_ri%energy_window_below_homo)
      auto_ri%energy_window_above_lumo = auto_ri%energy_window_below_homo
      ! RI-RS RPA: orbital n in Eq. (4) of auto_ri_basis_optimization.F runs over all occupied
      ! orbitals (exact-exchange energy E^EXX); GW: over the orbitals of the frontier window
      auto_ri%fit_all_occ_occ_pairs = fit_all_occ_occ_pairs

      IF (.NOT. (auto_ri%ri_ao_ratio > 0.0_dp)) CPABORT("AUTO_RI%RI_AO_RATIO must be positive")
      IF (auto_ri%lmax < -1) CPABORT("AUTO_RI%LMAX must be -1 or at least 0.")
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
