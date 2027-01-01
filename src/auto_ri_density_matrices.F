!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Density matrices D_μν of the occupied orbitals for the automatic RI basis: from the orbitals of a
!>        k mesh, of a molecule or of the Γ-point, and their parts for the cluster of every atom, i.e. the
!>        atom and its nearest neighbours (Eq. (2) of auto_ri_basis_optimization)
!> \par History
!>      12.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE auto_ri_density_matrices
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_array_utils,                  ONLY: cp_3d_r_p_type
   USE cp_cfm_types,                    ONLY: cp_cfm_type
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_types,                    ONLY: kpoint_type
   USE mathconstants,                   ONLY: gaussi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE ri_rs_api,                       ONLY: atoms_of_ri_rs_cluster,&
                                              mo_coefficients_of_rank,&
                                              ri_rs_env
   USE smearing_utils,                  ONLY: fermi_dirac_occupation
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'auto_ri_density_matrices'

   ! A negative radius selects the atoms of a cluster automatically: the atom and its neighbours
   REAL(KIND=dp), PARAMETER, PUBLIC :: radius_for_automatic_cluster = -1.0_dp

   PUBLIC :: density_matrix_of_bloch_orbitals, density_matrix_of_real_orbitals, &
             density_matrices_of_clusters, numbers_of_functions, aos_of_atoms, rank_of_atom

   INTERFACE density_matrices_of_clusters
      MODULE PROCEDURE density_matrices_of_clusters_k_mesh, density_matrices_of_clusters_gamma_point
   END INTERFACE density_matrices_of_clusters

CONTAINS

! **************************************************************************************************
!> \brief Occupations 0 <= f_n(k) <= 1 of the orbitals
!> \param eigenval ε_n(k), n = 1, 2, ..., of one k point and spin
!> \param n_occ number of occupied orbitals without temperature
!> \param kT k_B T of the Fermi-Dirac occupations; 0: occupations 1 or 0
!> \param chemical_potential ...
!> \return ...
! **************************************************************************************************
   FUNCTION occupations_of_orbitals(eigenval, n_occ, kT, chemical_potential) RESULT(occupation)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      INTEGER, INTENT(IN)                                :: n_occ
      REAL(KIND=dp), INTENT(IN)                          :: kT, chemical_potential
      REAL(KIND=dp), DIMENSION(SIZE(eigenval))           :: occupation

      REAL(KIND=dp), DIMENSION(SIZE(eigenval))           :: entropy_term

      IF (kT > 0.0_dp) THEN
         CALL fermi_dirac_occupation(eigenval - chemical_potential, kT, occupation, entropy_term)
      ELSE
         occupation(:n_occ) = 1.0_dp
         occupation(n_occ + 1:) = 0.0_dp
      END IF

   END FUNCTION occupations_of_orbitals

! **************************************************************************************************
!> \brief Density matrix D_μν(k) = Σ_n f_n(k) C_μn(k) C*_νn(k) of the k points of this rank
!> \param para_env ...
!> \param mo_coeff C_μn(k), indexed (k, spin)
!> \param eigenval ε_n(k), indexed (n, k, spin)
!> \param n_occ number of occupied orbitals of every spin without temperature
!> \param kT k_B T of the Fermi-Dirac occupations f_n(k); 0: occupations 1 or 0
!> \param chemical_potential chemical potential of every spin
!> \param D_kp D_μν(k), indexed (μ, ν, k point of this rank, spin)
! **************************************************************************************************
   SUBROUTINE density_matrix_of_bloch_orbitals(para_env, mo_coeff, eigenval, n_occ, kT, &
                                               chemical_potential, D_kp)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: mo_coeff
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: eigenval
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
      REAL(KIND=dp), INTENT(IN)                          :: kT
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: chemical_potential
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: D_kp(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'density_matrix_of_bloch_orbitals'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: C_munk(:, :, :, :)
      INTEGER                                            :: handle, ikp, ikp_local, ispin, n, n_ao, &
                                                            n_occupied
      REAL(KIND=dp), DIMENSION(SIZE(eigenval, 1))        :: occupation

      CALL timeset(routineN, handle)

      CALL mo_coefficients_of_rank(para_env, mo_coeff, C_munk)
      n_ao = SIZE(C_munk, 1)
      ALLOCATE (D_kp(n_ao, n_ao, SIZE(C_munk, 3), SIZE(C_munk, 4)))
      DO ispin = 1, SIZE(C_munk, 4)
         DO ikp_local = 1, SIZE(C_munk, 3)
            ! cyclic distribution of the k points in mo_coefficients_of_rank
            ikp = (ikp_local - 1)*para_env%num_pe + para_env%mepos + 1
            occupation(:) = occupations_of_orbitals(eigenval(:, ikp, ispin), n_occ(ispin), kT, &
                                                    chemical_potential(ispin))
            n_occupied = COUNT(occupation > 0.0_dp)
            DO n = 1, n_occupied
               C_munk(:, n, ikp_local, ispin) = SQRT(occupation(n))*C_munk(:, n, ikp_local, ispin)
            END DO
            CALL zgemm('N', 'C', n_ao, n_ao, n_occupied, z_one, C_munk(:, :, ikp_local, ispin), n_ao, &
                       C_munk(:, :, ikp_local, ispin), n_ao, z_zero, D_kp(:, :, ikp_local, ispin), n_ao)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE density_matrix_of_bloch_orbitals

! **************************************************************************************************
!> \brief Density matrix D_μν = Σ_n f_n C_μn C_νn of a molecule or of the Γ-point
!> \param mo_coeff C_μn of every spin
!> \param eigenval ε_n, indexed (n, spin)
!> \param n_occ number of occupied orbitals of every spin without temperature
!> \param kT k_B T of the Fermi-Dirac occupations f_n; 0: occupations 1 or 0
!> \param chemical_potential chemical potential of every spin
!> \param D_Gamma D_μν of every spin, created here
! **************************************************************************************************
   SUBROUTINE density_matrix_of_real_orbitals(mo_coeff, eigenval, n_occ, kT, chemical_potential, D_Gamma)
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: eigenval
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
      REAL(KIND=dp), INTENT(IN)                          :: kT
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: chemical_potential
      TYPE(cp_fm_type), ALLOCATABLE, INTENT(OUT)         :: D_Gamma(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'density_matrix_of_real_orbitals'

      INTEGER                                            :: handle, ispin, n_ao, n_mo
      TYPE(cp_fm_type)                                   :: C_scaled

      CALL timeset(routineN, handle)

      n_mo = SIZE(eigenval, 1)
      ALLOCATE (D_Gamma(SIZE(mo_coeff)))
      DO ispin = 1, SIZE(mo_coeff)
         CALL cp_fm_get_info(mo_coeff(ispin), nrow_global=n_ao)
         CALL cp_fm_create(D_Gamma(ispin), mo_coeff(ispin)%matrix_struct, nrow=n_ao, ncol=n_ao)
         CALL cp_fm_create(C_scaled, mo_coeff(ispin)%matrix_struct)
         CALL cp_fm_column_scale(C_scaled, SQRT(occupations_of_orbitals(eigenval(:, ispin), n_occ(ispin), kT, &
                                                                        chemical_potential(ispin))), &
                                 source=mo_coeff(ispin))
         CALL parallel_gemm('N', 'T', n_ao, n_ao, n_mo, 1.0_dp, C_scaled, C_scaled, 0.0_dp, D_Gamma(ispin))
         CALL cp_fm_release(C_scaled)
      END DO

      CALL timestop(handle)

   END SUBROUTINE density_matrix_of_real_orbitals

! **************************************************************************************************
!> \brief Numbers of AOs or RI functions of all atoms
!> \param ri_rs atoms
!> \param basis_set AO or RI basis set of every element
!> \return ...
! **************************************************************************************************
   PURE FUNCTION numbers_of_functions(ri_rs, basis_set) RESULT(n_functions)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set(:)
      INTEGER, DIMENSION(ri_rs%n_atom)                   :: n_functions

      INTEGER                                            :: iatom

      n_functions(:) = [(basis_set(ri_rs%particle_set(iatom)%atomic_kind%kind_number)%gto_basis_set%nsgf, &
                         iatom=1, ri_rs%n_atom)]

   END FUNCTION numbers_of_functions

! **************************************************************************************************
!> \brief Numbers of the AOs of some atoms among the AOs of all atoms
!> \param atoms ...
!> \param n_ao number of AOs of every atom of the system
!> \return ...
! **************************************************************************************************
   PURE FUNCTION aos_of_atoms(atoms, n_ao) RESULT(aos)
      INTEGER, INTENT(IN)                                :: atoms(:), n_ao(:)
      INTEGER, DIMENSION(SUM(n_ao(atoms)))               :: aos

      INTEGER                                            :: jatom, mu

      aos(:) = [((SUM(n_ao(:atoms(jatom) - 1)) + mu, mu=1, n_ao(atoms(jatom))), jatom=1, SIZE(atoms))]

   END FUNCTION aos_of_atoms

! **************************************************************************************************
!> \brief Density matrix of the cluster of every atom A from that of the k mesh,
!>
!>          D_μR,νR' = Σ_k w_k Re[exp(ik·(R - R')) D_μν(k)]
!>
!>        for the AOs μ in cell R and ν in cell R'. No matrix between all AOs is replicated.
!> \param ri_rs ranks and atoms (ri_rs_set_basis_and_parallel_environment)
!> \param basis_set_AO AO basis set ϕ_μ of the density matrix of every element
!> \param max_atoms largest number of atoms of a cluster (auto_ri_type)
!> \param D_kp density matrix D_μν(k) with occupations 0 <= n_i <= 1, indexed (μ, ν, k point of this rank, spin),
!>        with the k points rank + 1, rank + 1 + number of ranks, ... on every rank
!> \param kpoints k mesh without symmetry reduction and its weights
!> \param D_cluster for every atom, only on the rank that owns it, indexed (μ, ν, spin) with the atoms in the order of
!>        atoms_of_ri_rs_cluster
! **************************************************************************************************
   SUBROUTINE density_matrices_of_clusters_k_mesh(ri_rs, basis_set_AO, max_atoms, D_kp, kpoints, D_cluster)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      INTEGER, INTENT(IN)                                :: max_atoms
      COMPLEX(KIND=dp), INTENT(IN)                       :: D_kp(:, :, :, :)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_3d_r_p_type), ALLOCATABLE, INTENT(OUT)     :: D_cluster(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'density_matrices_of_clusters_k_mesh'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phase(:)
      INTEGER                                            :: handle, iatom, ikp, ikp_local, ispin, &
                                                            jatom, nu
      INTEGER, ALLOCATABLE                               :: aos(:), atoms(:), cells(:, :)
      INTEGER, DIMENSION(ri_rs%n_atom)                   :: n_ao

      CALL timeset(routineN, handle)

      n_ao(:) = numbers_of_functions(ri_rs, basis_set_AO)
      ALLOCATE (D_cluster(ri_rs%n_atom))
      DO iatom = 1, ri_rs%n_atom
         CALL atoms_of_ri_rs_cluster(ri_rs%particle_set, ri_rs%cell, iatom, radius_for_automatic_cluster, atoms, cells, &
                                     max_atoms=max_atoms)
         ALLOCATE (aos, SOURCE=aos_of_atoms(atoms, n_ao))
         ALLOCATE (phase(SIZE(aos)))
         ALLOCATE (D_cluster(iatom)%array(SIZE(aos), SIZE(aos), SIZE(D_kp, 4)), SOURCE=0.0_dp)
         ASSOCIATE (D => D_cluster(iatom)%array)
            DO ikp_local = 1, SIZE(D_kp, 3)
               ikp = (ikp_local - 1)*ri_rs%para_env%num_pe + ri_rs%para_env%mepos + 1
               phase(:) = [(SPREAD(EXP(gaussi*twopi*DOT_PRODUCT(kpoints%xkp(:, ikp), REAL(cells(:, jatom), dp))), &
                                   1, n_ao(atoms(jatom))), jatom=1, SIZE(atoms))]
               DO ispin = 1, SIZE(D_kp, 4)
                  DO nu = 1, SIZE(aos)
                     D(:, nu, ispin) = D(:, nu, ispin) + kpoints%wkp(ikp)* &
                                       REAL(phase*CONJG(phase(nu))*D_kp(aos, aos(nu), ikp_local, ispin), dp)
                  END DO
               END DO
            END DO
         END ASSOCIATE
         DEALLOCATE (aos, phase)
         CALL sum_on_rank_of_atom(iatom, ri_rs%n_atom, ri_rs%para_env, D_cluster(iatom)%array)
      END DO

      CALL timestop(handle)

   END SUBROUTINE density_matrices_of_clusters_k_mesh

! **************************************************************************************************
!> \brief Density matrix of the cluster of every atom A from that of a molecule or of the Γ-point
!> \param ri_rs ranks and atoms (ri_rs_set_basis_and_parallel_environment)
!> \param basis_set_AO AO basis set ϕ_μ of the density matrix of every element
!> \param max_atoms largest number of atoms of a cluster (auto_ri_type)
!> \param D_Gamma density matrix D_μν of every spin with occupations 0 <= n_i <= 1
!> \param D_cluster see density_matrices_of_clusters_k_mesh
! **************************************************************************************************
   SUBROUTINE density_matrices_of_clusters_gamma_point(ri_rs, basis_set_AO, max_atoms, D_Gamma, D_cluster)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      INTEGER, INTENT(IN)                                :: max_atoms
      TYPE(cp_fm_type), INTENT(IN)                       :: D_Gamma(:)
      TYPE(cp_3d_r_p_type), ALLOCATABLE, INTENT(OUT)     :: D_cluster(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'density_matrices_of_clusters_gamma_point'

      INTEGER                                            :: handle, iatom, ispin, mu, ncol_local, &
                                                            nrow_local, nu
      INTEGER, ALLOCATABLE                               :: aos(:), atoms(:), local_col(:), &
                                                            local_row(:)
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      INTEGER, DIMENSION(ri_rs%n_atom)                   :: n_ao

      CALL timeset(routineN, handle)

      n_ao(:) = numbers_of_functions(ri_rs, basis_set_AO)
      ! row and column of every AO on this rank, 0: on another rank
      CALL cp_fm_get_info(D_Gamma(1), nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      ALLOCATE (local_row(SUM(n_ao)), local_col(SUM(n_ao)), SOURCE=0)
      local_row(row_indices(:nrow_local)) = [(mu, mu=1, nrow_local)]
      local_col(col_indices(:ncol_local)) = [(nu, nu=1, ncol_local)]
      ALLOCATE (D_cluster(ri_rs%n_atom))
      DO iatom = 1, ri_rs%n_atom
         CALL atoms_of_ri_rs_cluster(ri_rs%particle_set, ri_rs%cell, iatom, radius_for_automatic_cluster, atoms, &
                                     max_atoms=max_atoms)
         ALLOCATE (aos, SOURCE=aos_of_atoms(atoms, n_ao))
         ALLOCATE (D_cluster(iatom)%array(SIZE(aos), SIZE(aos), SIZE(D_Gamma)), SOURCE=0.0_dp)
         DO ispin = 1, SIZE(D_Gamma)
            DO nu = 1, SIZE(aos)
               IF (local_col(aos(nu)) == 0) CYCLE
               DO mu = 1, SIZE(aos)
                  IF (local_row(aos(mu)) == 0) CYCLE
                  D_cluster(iatom)%array(mu, nu, ispin) = D_Gamma(ispin)%local_data(local_row(aos(mu)), local_col(aos(nu)))
               END DO
            END DO
         END DO
         DEALLOCATE (aos)
         CALL sum_on_rank_of_atom(iatom, ri_rs%n_atom, ri_rs%para_env, D_cluster(iatom)%array)
      END DO

      CALL timestop(handle)

   END SUBROUTINE density_matrices_of_clusters_gamma_point

! **************************************************************************************************
!> \brief Sums the parts of all ranks on the rank that owns the atom and deallocates them on the others
!> \param iatom ...
!> \param n_atom ...
!> \param para_env ...
!> \param D density matrix of the cluster of the atom
! **************************************************************************************************
   SUBROUTINE sum_on_rank_of_atom(iatom, n_atom, para_env, D)
      INTEGER, INTENT(IN)                                :: iatom, n_atom
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: D

      CALL para_env%sum(D, rank_of_atom(iatom, n_atom, para_env))
      IF (rank_of_atom(iatom, n_atom, para_env) /= para_env%mepos) DEALLOCATE (D)

   END SUBROUTINE sum_on_rank_of_atom

! **************************************************************************************************
!> \brief Rank that owns atom iatom: it solves the eigenvalue problem of the atom, Eq. (8). With more ranks than
!>        atoms, every atom has a block of consecutive ranks (ranks_that_share_an_atom), and this is the first one.
!>        This also holds in the communicator of the ranks that have atoms.
!> \param iatom ...
!> \param n_atom ...
!> \param para_env ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION rank_of_atom(iatom, n_atom, para_env) RESULT(rank)
      INTEGER, INTENT(IN)                                :: iatom, n_atom
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      INTEGER                                            :: rank

      IF (para_env%num_pe > n_atom) THEN
         ! the smallest rank with rank*n_atom/num_pe = iatom - 1 (integer division)
         rank = INT((INT(iatom - 1, int_8)*para_env%num_pe + n_atom - 1)/n_atom)
      ELSE
         rank = MODULO(iatom - 1, para_env%num_pe)
      END IF

   END FUNCTION rank_of_atom

END MODULE auto_ri_density_matrices
