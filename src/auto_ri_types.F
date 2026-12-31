!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Input and persistent data for automatic RI basis optimization.
!> \par History
!>      09.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE auto_ri_types
   USE basis_set_types,                 ONLY: deallocate_gto_basis_set,&
                                              gto_basis_set_p_type
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_zero
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'auto_ri_types'

   ! MAX_ATOMS_OPTIMIZATION -1: up to this RI_AO_RATIO (the default 3 with some margin), the RI functions of an atom
   ! are optimized for this atom alone, which is faster
   REAL(KIND=dp), PARAMETER, PRIVATE :: max_ri_ao_ratio_for_atoms_alone = 3.1_dp

   PUBLIC :: orbitals_and_products_of_cluster_type, orbitals_of_cluster_type
   PUBLIC :: auto_ri_release, auto_ri_type, auto_ri_contraction_of_atom, &
             auto_ri_contraction_of_needed_functions, &
             auto_ri_contraction_of_all_atoms, read_auto_ri_input, print_auto_ri_input, &
             atom_contractions, auto_ri_contract_ri_vector, create_fm_in_context

   TYPE auto_ri_type

      ! Input parameters.
      LOGICAL                         :: enabled = .FALSE.
      REAL(KIND=dp)                   :: ri_ao_ratio = -1.0_dp
      ! Largest angular momentum of the reference RI pool; -1: largest l of the AOs plus 2, or twice
      ! the largest l of the occupied orbitals if this is larger
      INTEGER                         :: lmax = -1
      ! Largest number of atoms whose orbital products enter the optimization of the RI functions of one atom, this
      ! atom included. After read_auto_ri_input: 1: the atom alone; -1: also all nearest neighbours
      ! (atoms_of_ri_rs_cluster); n > 1: also nearest neighbours, together at most n atoms
      INTEGER                         :: max_atoms_optimization = -1
      ! Hartree-Fock: new optimization if the density matrix of an atom changes more than this during the first SCF
      REAL(KIND=dp)                   :: max_change_density_matrix = 0.0_dp
      ! REGULARIZATION_RI: μ of the smooth regularized inverse of M_pq of a molecule, relative to Tr(M)/n
      REAL(KIND=dp)                   :: regularization_RI = 0.0_dp

      ! Two-center matrices M_pq and V_pq of optimized RI basis set
      TYPE(cp_fm_type)                :: V_pq = cp_fm_type()
      TYPE(cp_fm_type)                :: M_pq_inv = cp_fm_type()
      LOGICAL                         :: ready = .FALSE.
      INTEGER, ALLOCATABLE            :: sizes_opt_RI(:)
      INTEGER, ALLOCATABLE            :: sizes_ref_RI(:)
      REAL(KIND=dp), ALLOCATABLE      :: U_Pp_atom(:)
      INTEGER, ALLOCATABLE            :: U_Pp_atom_offset(:)
      ! Functions φ_P of the pool with U_Pp /= 0 for an atom of the same kind, indexed (P, atom), and the basis
      ! set of these functions for every kind: the only ones in the integrals (μν|P)
      LOGICAL, ALLOCATABLE            :: is_needed(:, :)
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER :: basis_set_needed => NULL()

   END TYPE auto_ri_type

   ! Orbitals of one spin in the cluster of an atom A and its nearest neighbours, Eqs. (2), (3) of
   ! auto_ri_basis_optimization: C_μi and kinetic energies T_i, first the n_occ occupied orbitals, then the empty ones
   TYPE orbitals_of_cluster_type
      REAL(KIND=dp), ALLOCATABLE      :: C_mui(:, :), T_i(:)
      INTEGER                         :: n_occ = 0
   END TYPE orbitals_of_cluster_type

   ! Cluster of an atom A: its atoms (A first), their cells and positions, is_valence = .FALSE. for the core functions
   ! among its AOs, the orbitals of every spin, η of Eq. (14),
   ! and G_cd, M_cd of Eq. (16) of auto_ri_basis_optimization for the candidates χ_c of all atoms of the cluster
   TYPE orbitals_and_products_of_cluster_type
      INTEGER, ALLOCATABLE            :: atoms(:), cells(:, :)
      REAL(KIND=dp), ALLOCATABLE      :: centers(:, :)
      LOGICAL, ALLOCATABLE            :: is_valence(:)
      TYPE(orbitals_of_cluster_type), ALLOCATABLE :: orbitals(:)
      REAL(KIND=dp)                   :: eta = 0.0_dp
      REAL(KIND=dp), ALLOCATABLE      :: G_cd(:, :), M_cd(:, :)
   END TYPE orbitals_and_products_of_cluster_type

CONTAINS

! **************************************************************************************************
!> \brief Releases all data owned by an optimized AUTO_RI basis.
!> \param auto_ri AUTO_RI input and optimized-basis data
! **************************************************************************************************
   SUBROUTINE auto_ri_release(auto_ri)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'auto_ri_release'

      INTEGER                                            :: handle, ikind

      CALL timeset(routineN, handle)

      IF (ALLOCATED(auto_ri%sizes_opt_RI)) DEALLOCATE (auto_ri%sizes_opt_RI)
      IF (ALLOCATED(auto_ri%sizes_ref_RI)) DEALLOCATE (auto_ri%sizes_ref_RI)
      IF (ALLOCATED(auto_ri%U_Pp_atom)) DEALLOCATE (auto_ri%U_Pp_atom)
      IF (ALLOCATED(auto_ri%U_Pp_atom_offset)) DEALLOCATE (auto_ri%U_Pp_atom_offset)
      IF (ALLOCATED(auto_ri%is_needed)) DEALLOCATE (auto_ri%is_needed)
      IF (ASSOCIATED(auto_ri%basis_set_needed)) THEN
         DO ikind = 1, SIZE(auto_ri%basis_set_needed)
            CALL deallocate_gto_basis_set(auto_ri%basis_set_needed(ikind)%gto_basis_set)
         END DO
         DEALLOCATE (auto_ri%basis_set_needed)
      END IF
      CALL cp_fm_release(auto_ri%V_pq)
      CALL cp_fm_release(auto_ri%M_pq_inv)
      auto_ri%ready = .FALSE.

      CALL timestop(handle)

   END SUBROUTINE auto_ri_release

! **************************************************************************************************
!> \brief Contraction coefficients U_Pp of the AUTO_RI functions of one atom, Eq. (9)
!> \param auto_ri AUTO_RI settings and data
!> \param atom Atom index
!> \param U_Pp indexed (P, p)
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
!> \brief Contraction coefficients U_Pp of the AUTO_RI functions of one atom for the functions φ_P of
!>        ri_rs%basis_set_RI_3c only; all others are zero
!> \param auto_ri AUTO_RI settings and data
!> \param atom Atom index
!> \param U_Pp indexed (P, p)
! **************************************************************************************************
   SUBROUTINE auto_ri_contraction_of_needed_functions(auto_ri, atom, U_Pp)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, INTENT(IN)                                :: atom
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: U_Pp(:, :)

      INTEGER                                            :: P
      REAL(KIND=dp), ALLOCATABLE                         :: U_pool(:, :)

      CALL auto_ri_contraction_of_atom(auto_ri, atom, U_pool)
      ALLOCATE (U_Pp, SOURCE=U_pool(PACK([(P, P=1, SIZE(U_pool, 1))], &
                                         auto_ri%is_needed(:SIZE(U_pool, 1), atom)), :))

   END SUBROUTINE auto_ri_contraction_of_needed_functions

! **************************************************************************************************
!> \brief Contraction coefficients U_Pp of the AUTO_RI functions of all atoms, zero for P and p on two atoms
!> \param auto_ri AUTO_RI basis
!> \param U_Pp indexed (P, p)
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
!> \brief View the stored atom blocks without assembling a dense block-diagonal matrix.
!> \param auto_ri Optimized RI basis
!> \param contraction Left unallocated for an explicit RI basis
! **************************************************************************************************
   SUBROUTINE atom_contractions(auto_ri, contraction)
      TYPE(auto_ri_type), INTENT(IN), TARGET             :: auto_ri
      TYPE(cp_2d_r_p_type), ALLOCATABLE, INTENT(OUT)     :: contraction(:)

      INTEGER                                            :: first, i, nopt, nref

      IF (.NOT. auto_ri%enabled) RETURN
      CPASSERT(auto_ri%ready .AND. ALLOCATED(auto_ri%sizes_ref_RI))
      ALLOCATE (contraction(SIZE(auto_ri%sizes_opt_RI)))
      DO i = 1, SIZE(contraction)
         first = auto_ri%U_Pp_atom_offset(i)
         nref = auto_ri%sizes_ref_RI(i)
         nopt = auto_ri%sizes_opt_RI(i)
         contraction(i)%array(1:nref, 1:nopt) => auto_ri%U_Pp_atom(first:first + nref*nopt - 1)
         IF (ANY(SUM(contraction(i)%array**2, DIM=1) <= TINY(1.0_dp))) THEN
            CPABORT('Empty AUTO_RI contraction column')
         END IF
      END DO
   END SUBROUTINE atom_contractions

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
! **************************************************************************************************
   SUBROUTINE read_auto_ri_input(auto_ri, auto_ri_sec)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(section_vals_type), POINTER                   :: auto_ri_sec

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
      CALL section_vals_val_get(auto_ri_sec, "MAX_ATOMS_OPTIMIZATION", i_val=auto_ri%max_atoms_optimization)
      CALL section_vals_val_get(auto_ri_sec, "MAX_CHANGE_DENSITY_MATRIX", r_val=auto_ri%max_change_density_matrix)

      IF (.NOT. (auto_ri%ri_ao_ratio > 0.0_dp)) CPABORT("AUTO_RI%RI_AO_RATIO must be positive")
      IF (auto_ri%lmax < -1) CPABORT("AUTO_RI%LMAX must be -1 or at least 0.")
      IF (auto_ri%max_atoms_optimization < 1 .AND. auto_ri%max_atoms_optimization /= -1) THEN
         CPABORT("AUTO_RI%MAX_ATOMS_OPTIMIZATION must be -1 or at least 1.")
      END IF
      IF (auto_ri%max_change_density_matrix < 0.0_dp) THEN
         CPABORT("AUTO_RI%MAX_CHANGE_DENSITY_MATRIX must not be negative.")
      END IF

      ! small RI basis sets must be fast, large ones accurate
      IF (auto_ri%max_atoms_optimization == -1 .AND. &
          auto_ri%ri_ao_ratio <= max_ri_ao_ratio_for_atoms_alone) auto_ri%max_atoms_optimization = 1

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
         WRITE (unit_nr, '(T2,A,T69,F12.2)') &
            'Input: AUTO_RI number of RI functions per AO function:', auto_ri%ri_ao_ratio
      END IF

   END SUBROUTINE print_auto_ri_input

END MODULE auto_ri_types
