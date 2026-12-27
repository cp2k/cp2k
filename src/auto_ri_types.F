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
   USE cp_blacs_env,                    ONLY: BLACS_GRID_ROW,&
                                              cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_fm_basic_linalg,              ONLY: cp_fm_transpose
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_copy_general,&
                                              cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_zero
   USE message_passing,                 ONLY: mp_para_env_type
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
      ! eigenvectors and eigenvalues of M_pq, kept for the forces of the RI-RS HFX
      TYPE(cp_fm_type)                :: metric_eigenvectors = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE      :: metric_eigenvalues(:)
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
      CALL cp_fm_release(auto_ri%metric_eigenvectors)
      IF (ALLOCATED(auto_ri%metric_eigenvalues)) DEALLOCATE (auto_ri%metric_eigenvalues)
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
!> \brief Contracts a two-centre matrix of the reference RI functions φ_P to the AUTO_RI functions,
!>        A_pq = Σ_PQ U_Pp A_PQ U_Qq with U = diag_A(U^A), as two half transformations H = Uᵀ A, B = Uᵀ Hᵀ.
!> \param auto_ri AUTO_RI basis with its contraction U^A of every atom A
!> \param fm_ref A_PQ, n_ref x n_ref in the reference RI functions
!> \param fm_opt A_pq, n_opt x n_opt, created by the caller in the BLACS context of fm_ref
! **************************************************************************************************
   SUBROUTINE auto_ri_contract_ri_matrix(auto_ri, fm_ref, fm_opt)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_ref, fm_opt

      CHARACTER(LEN=*), PARAMETER :: routineN = 'auto_ri_contract_ri_matrix'

      INTEGER                                            :: handle, n_opt, n_ref
      TYPE(cp_blacs_env_type), POINTER                   :: ctx_col
      TYPE(cp_fm_type)                                   :: fm_A, fm_B, fm_Bt, fm_H, fm_Ht
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CPASSERT(auto_ri%ready)
      n_ref = SUM(auto_ri%sizes_ref_RI)
      n_opt = SUM(auto_ri%sizes_opt_RI)

      ! BLACS grid 1 x n_proc: every rank holds complete columns, local row = global row
      para_env => fm_ref%matrix_struct%para_env
      NULLIFY (ctx_col)
      CALL cp_blacs_env_create(ctx_col, para_env, blacs_grid_layout=BLACS_GRID_ROW)
      CPASSERT(ctx_col%num_pe(1) == 1)

      ! H_pQ = Σ_P U_Pp A_PQ
      CALL create_fm_in_context(fm_A, ctx_col, n_ref, n_ref)
      CALL cp_fm_copy_general(fm_ref, fm_A, para_env)
      CALL create_fm_in_context(fm_H, ctx_col, n_opt, n_ref)
      CALL auto_ri_contract_rows(auto_ri, fm_A, fm_H)
      CALL cp_fm_release(fm_A)

      ! B_qp = Σ_Q U_Qq (Hᵀ)_Qp = A_pq
      CALL create_fm_in_context(fm_Ht, ctx_col, n_ref, n_opt)
      CALL cp_fm_transpose(fm_H, fm_Ht)
      CALL cp_fm_release(fm_H)
      CALL create_fm_in_context(fm_B, ctx_col, n_opt, n_opt)
      CALL auto_ri_contract_rows(auto_ri, fm_Ht, fm_B)
      CALL cp_fm_release(fm_Ht)

      ! A_pq = (Bᵀ)_pq into the layout of fm_opt
      CALL create_fm_in_context(fm_Bt, ctx_col, n_opt, n_opt)
      CALL cp_fm_transpose(fm_B, fm_Bt)
      CALL cp_fm_release(fm_B)
      CALL cp_fm_copy_general(fm_Bt, fm_opt, para_env)
      CALL cp_fm_release(fm_Bt)
      CALL cp_blacs_env_release(ctx_col)

      CALL timestop(handle)

   END SUBROUTINE auto_ri_contract_ri_matrix

! **************************************************************************************************
!> \brief Creates an n_row x n_col full matrix in a BLACS context
!> \param fm_matrix the matrix
!> \param context BLACS context
!> \param n_row number of rows
!> \param n_col number of columns
! **************************************************************************************************
   SUBROUTINE create_fm_in_context(fm_matrix, context, n_row, n_col)
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_matrix
      TYPE(cp_blacs_env_type), POINTER                   :: context
      INTEGER, INTENT(IN)                                :: n_row, n_col

      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct

      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, context=context, nrow_global=n_row, ncol_global=n_col)
      CALL cp_fm_create(fm_matrix, fm_struct)
      CALL cp_fm_struct_release(fm_struct)

   END SUBROUTINE create_fm_in_context

! **************************************************************************************************
!> \brief Half transformation C_pj = Σ_P U_Pp X_Pj with the atom-diagonal AUTO_RI contraction,
!>        C(p ∈ A, :) = U^Aᵀ X(P ∈ A, :) for every atom A, on complete columns.
!> \param auto_ri AUTO_RI basis with its contraction U^A of every atom A
!> \param fm_X X, n_ref rows (reference RI functions φ_P)
!> \param fm_C C, n_opt rows (AUTO_RI functions φ_p), the same columns as X
! **************************************************************************************************
   SUBROUTINE auto_ri_contract_rows(auto_ri, fm_X, fm_C)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_X, fm_C

      INTEGER                                            :: iatom, ld_C, ld_X, n_atom, ncol_local, &
                                                            ncol_local_C, nrow_local_C, &
                                                            nrow_local_X
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_opt, first_ref
      INTEGER, DIMENSION(:), POINTER                     :: row_indices_C, row_indices_X

      CALL cp_fm_get_info(fm_X, nrow_local=nrow_local_X, ncol_local=ncol_local, &
                          row_indices=row_indices_X)
      CALL cp_fm_get_info(fm_C, nrow_local=nrow_local_C, ncol_local=ncol_local_C, &
                          row_indices=row_indices_C)
      CPASSERT(nrow_local_X == SUM(auto_ri%sizes_ref_RI))
      CPASSERT(nrow_local_C == SUM(auto_ri%sizes_opt_RI))
      CPASSERT(ncol_local_C == ncol_local)
      IF (nrow_local_X > 0) THEN
         CPASSERT(row_indices_X(nrow_local_X) == nrow_local_X)
      END IF
      IF (nrow_local_C > 0) THEN
         CPASSERT(row_indices_C(nrow_local_C) == nrow_local_C)
      END IF
      IF (ncol_local == 0) RETURN

      ! offsets of the reference and AUTO_RI functions of every atom
      n_atom = SIZE(auto_ri%sizes_ref_RI)
      ALLOCATE (first_ref(n_atom), first_opt(n_atom))
      first_ref(1) = 0
      first_opt(1) = 0
      DO iatom = 2, n_atom
         first_ref(iatom) = first_ref(iatom - 1) + auto_ri%sizes_ref_RI(iatom - 1)
         first_opt(iatom) = first_opt(iatom - 1) + auto_ri%sizes_opt_RI(iatom - 1)
      END DO
      ld_X = SIZE(fm_X%local_data, 1)
      ld_C = SIZE(fm_C%local_data, 1)

      ! U^A is stored column-major, n_ref^A x n_opt^A
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
!$OMP             SHARED(auto_ri, fm_C, fm_X, first_opt, first_ref, ld_C, ld_X, n_atom, ncol_local)
      DO iatom = 1, n_atom
         IF (auto_ri%sizes_opt_RI(iatom) == 0) CYCLE
         CALL dgemm('T', 'N', auto_ri%sizes_opt_RI(iatom), ncol_local, auto_ri%sizes_ref_RI(iatom), &
                    1.0_dp, auto_ri%U_Pp_atom(auto_ri%U_Pp_atom_offset(iatom)), auto_ri%sizes_ref_RI(iatom), &
                    fm_X%local_data(first_ref(iatom) + 1, 1), ld_X, &
                    0.0_dp, fm_C%local_data(first_opt(iatom) + 1, 1), ld_C)
      END DO
!$OMP END PARALLEL DO

      DEALLOCATE (first_ref, first_opt)

   END SUBROUTINE auto_ri_contract_rows

! **************************************************************************************************
!> \brief Contracts a vector of the reference RI functions φ_P to the AUTO_RI functions,
!>        v_p = Σ_P U_Pp v_P.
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
