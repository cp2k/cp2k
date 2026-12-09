!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Output of the spinors of DFT%SOC: spinor bands with spin texture along the k path of
!>        DFT%PRINT%BAND_STRUCTURE and cube files of the spinor density and spin magnetisation
!>        density, DFT%SOC%PRINT%SPINOR_CUBES.
!>
!>        Spinor j at k point k, expanded in the SCF orbitals ψ_n(k,r) (module soc_total_energy):
!>
!>          ψ_jσ(r) = Σ_n C_nσ,j(k) ψ_n(k,r),   σ = ↑, ↓   (↑, ↓ along the Cartesian z axis)
!>
!>        spin texture ⟨σ_α⟩_j = Σ_σσ' Σ_n C*_nσ,j(k) σ^α_σσ' C_nσ',j(k), α = x, y, z, with the
!>        Pauli matrices σ^α in the Cartesian axes of the cell; ⟨S_α⟩ = ħ/2 ⟨σ_α⟩.
!>
!>        In the eigenvectors of the spinor Hamiltonian of soc_total_energy, rows 1..n_AO (A) and
!>        n_AO+1..2n_AO (B), the spins along z are C_n↓,j = C^A_nj and C_n↑,j = -C^B_nj:
!>        L^α_μν(R) holds the integrals of r × ∇ = i L, so M^α = -L^α and the Hamiltonian of
!>        soc_total_energy is h = ε - L^x σ_x + L^y σ_y - L^z σ_z, which is ε + L·σ after a
!>        rotation of the spin by π about the y axis. (Check: the Rashba spin texture of a polar
!>        hexagonal crystal is perpendicular to k.)
!>        Spinor density n(r) = Σ_σ |ψ_jσ(r)|², spin magnetisation density
!>        m_α(r) = Σ_σσ' ψ*_jσ(r) σ^α_σσ' ψ_jσ'(r), with ∫ m_α = ⟨σ_α⟩_j and ∫ n = 1 (for a
!>        degenerate set: the number of its spinors).
!>
!>        Spinors with the same energy (Kramers pairs, degenerate states)
!>        can be mixed arbitrarily: their spin texture and densities are printed as the average
!>        and the sum over the degenerate set, which do not depend on the mixing.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE soc_spinor_output
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE cp_realspace_grid_cube,          ONLY: cp_pw_to_cube
   USE input_section_types,             ONLY: section_get_ivals,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE kpoint_z_vector_solver,          ONLY: bloch_matrices_from_orbital_basis,&
                                              density_matrix_rs_from_bloch_matrices,&
                                              orbital_basis_matrices_create,&
                                              orbital_basis_matrices_release
   USE mathconstants,                   ONLY: gaussi,&
                                              z_zero
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_list_types,             ONLY: particle_list_type
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_integrate_function
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_collocate_density,            ONLY: calculate_rho_elec
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_subsys_types,                 ONLY: qs_subsys_get,&
                                              qs_subsys_type
   USE soc_pseudopotential_utils,       ONLY: get_cfm_submat
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'soc_spinor_output'

   ! spinors closer in energy than this [Hartree] belong to one degenerate set
   REAL(KIND=dp), PARAMETER, PRIVATE :: degenerate_spinor_energy_tolerance = 1.0E-8_dp

   PUBLIC :: add_spin_texture_of_local_coefficients, write_spinor_bands, write_spinor_cubes

CONTAINS

! **************************************************************************************************
!> \brief Writes the spinor energies, occupations and the spin texture ⟨σ_x⟩, ⟨σ_y⟩, ⟨σ_z⟩ of
!>        the k points of one batch of DFT%PRINT%BAND_STRUCTURE, in the format of the bands
!>        without spin-orbit coupling; the spin texture is averaged over degenerate sets.
!> \param kpoint k points of the batch
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the batch
!> \param spin_texture ⟨σ_α⟩_j(k), indexed (α, j, k) for all k points of the batch
!> \param n_occupied number of occupied spinors, the number of electrons
!> \param n_printed number of spinors written per k point
!> \param bs_data_unit band structure data unit
!> \param ik_offset index of the first k point of the batch minus 1
!> \param path_weight 1 / number of k points of the path
! **************************************************************************************************
   SUBROUTINE write_spinor_bands(kpoint, spinor_energies, spin_texture, n_occupied, n_printed, &
                                 bs_data_unit, ik_offset, path_weight)
      TYPE(kpoint_type), POINTER                         :: kpoint
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :), &
                                                            spin_texture(:, :, :)
      INTEGER, INTENT(IN)                                :: n_occupied, n_printed, bs_data_unit, &
                                                            ik_offset
      REAL(KIND=dp), INTENT(IN)                          :: path_weight

      INTEGER                                            :: ikp, j, j_first, j_last, nkp
      REAL(KIND=dp)                                      :: spin_texture_of_set(3)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp

      CALL get_kpoint_info(kpoint, nkp=nkp, xkp=xkp)
      IF (bs_data_unit <= 0) RETURN

      DO ikp = 1, nkp
         WRITE (UNIT=bs_data_unit, FMT="(A,I0,T15,A,T24,3(1X,F14.8),3X,F14.8)") &
            "#  Point ", ik_offset + ikp, "  Spinors:", xkp(1:3, ikp), path_weight
         WRITE (UNIT=bs_data_unit, FMT="(A)") &
            "#   Band    Energy [eV]     Occupation    Spin x    Spin y    Spin z"
         j_first = 1
         DO WHILE (j_first <= n_printed)
            j_last = last_of_degenerate_set(spinor_energies(:, ikp), j_first)
            spin_texture_of_set(:) = SUM(spin_texture(:, j_first:j_last, ikp), DIM=2)/ &
                                     REAL(j_last - j_first + 1, dp)
            DO j = j_first, MIN(j_last, n_printed)
               WRITE (UNIT=bs_data_unit, FMT="(T2,I7,2(1X,F14.8),3(1X,F9.5))") &
                  j, spinor_energies(j, ikp)*evolt, MERGE(1.0_dp, 0.0_dp, j <= n_occupied), &
                  spin_texture_of_set
            END DO
            j_first = j_last + 1
         END DO
      END DO

   END SUBROUTINE write_spinor_bands

! **************************************************************************************************
!> \brief Adds the contribution of the local elements of the spinor coefficients C_nσ,j(k) of one
!>        k point to the spin texture (spin blocks as in the module header),
!>
!>          ⟨σ_x⟩_j = Σ_n 2 Re(C*_n↑,j C_n↓,j),   ⟨σ_y⟩_j = Σ_n 2 Im(C*_n↑,j C_n↓,j),
!>          ⟨σ_z⟩_j = Σ_n |C_n↑,j|² - |C_n↓,j|²;
!>
!>        the sum over the ranks of the k-point group gives ⟨σ_α⟩_j.
!> \param spinor_coeff_k eigenvectors of the spinor Hamiltonian of soc_total_energy
!> \param ao_square_struct layout of an n_AO x n_AO matrix of the k-point group
!> \param spin_texture_k ⟨σ_α⟩_j(k), indexed (α, j)
! **************************************************************************************************
   SUBROUTINE add_spin_texture_of_local_coefficients(spinor_coeff_k, ao_square_struct, spin_texture_k)
      TYPE(cp_cfm_type), INTENT(IN)                      :: spinor_coeff_k
      TYPE(cp_fm_struct_type), POINTER                   :: ao_square_struct
      REAL(KIND=dp), INTENT(INOUT)                       :: spin_texture_k(:, :)

      COMPLEX(KIND=dp)                                   :: up_down
      INTEGER                                            :: first_col, i_col, i_row, j, n_ao, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      TYPE(cp_cfm_type)                                  :: spin_down, spin_up

      CALL cp_cfm_get_info(spinor_coeff_k, nrow_global=n_ao)
      n_ao = n_ao/2
      CALL cp_cfm_create(spin_up, ao_square_struct)
      CALL cp_cfm_create(spin_down, ao_square_struct)
      ! columns j in two halves of n_AO columns; C_n↑,j = -C^B_nj, C_n↓,j = C^A_nj
      DO first_col = 1, n_ao + 1, n_ao
         CALL get_cfm_submat(spin_up, spinor_coeff_k, n_ao + 1, first_col)
         spin_up%local_data(:, :) = -spin_up%local_data
         CALL get_cfm_submat(spin_down, spinor_coeff_k, 1, first_col)
         CALL cp_cfm_get_info(spin_up, nrow_local=nrow_local, ncol_local=ncol_local, &
                              row_indices=row_indices, col_indices=col_indices)
         DO i_col = 1, ncol_local
            j = first_col - 1 + col_indices(i_col)
            DO i_row = 1, nrow_local
               up_down = CONJG(spin_up%local_data(i_row, i_col))*spin_down%local_data(i_row, i_col)
               spin_texture_k(1, j) = spin_texture_k(1, j) + 2.0_dp*REAL(up_down, dp)
               spin_texture_k(2, j) = spin_texture_k(2, j) + 2.0_dp*AIMAG(up_down)
               spin_texture_k(3, j) = spin_texture_k(3, j) + &
                                      ABS(spin_up%local_data(i_row, i_col))**2 - &
                                      ABS(spin_down%local_data(i_row, i_col))**2
            END DO
         END DO
      END DO
      CALL cp_cfm_release(spin_up)
      CALL cp_cfm_release(spin_down)

   END SUBROUTINE add_spin_texture_of_local_coefficients

! **************************************************************************************************
!> \brief Last spinor of the degenerate set that starts with spinor j_first; spinor energies in
!>        ascending order.
!> \param spinor_energies_k ε̃_j(k) of one k point
!> \param j_first first spinor of the set
!> \return index of the last spinor with the energy of j_first
! **************************************************************************************************
   PURE FUNCTION last_of_degenerate_set(spinor_energies_k, j_first) RESULT(j_last)
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies_k(:)
      INTEGER, INTENT(IN)                                :: j_first
      INTEGER                                            :: j_last

      j_last = j_first
      DO WHILE (j_last < SIZE(spinor_energies_k))
         IF (spinor_energies_k(j_last + 1) - spinor_energies_k(j_last) > &
             degenerate_spinor_energy_tolerance) EXIT
         j_last = j_last + 1
      END DO

   END FUNCTION last_of_degenerate_set

! **************************************************************************************************
!> \brief DFT%SOC%PRINT%SPINOR_CUBES: cube files of the spinor density n(r) and of the spin
!>        magnetisation density m_x(r), m_y(r), m_z(r) of the NHOMO highest occupied and the NLUMO
!>        lowest empty spinors at k points of the SCF, each degenerate set in one file.
!> \param qs_env ...
!> \param kpoints k points of the SCF with all orbitals C_μn(k)
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
! **************************************************************************************************
   SUBROUTINE write_spinor_cubes(qs_env, kpoints, spinor_coeff, spinor_energies)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'write_spinor_cubes'

      INTEGER                                            :: handle, i_written, ikp, ikp_homo, &
                                                            ikp_lumo, j_first, j_last, n_ao, &
                                                            nelectron, nhomo, nkp, nlumo
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kpoints_written
      INTEGER, DIMENSION(:), POINTER                     :: kpoint_list
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: cube_section

      logger => cp_get_default_logger()
      IF (.NOT. BTEST(cp_print_key_should_output(logger%iter_info, qs_env%input, &
                                                 "DFT%SOC%PRINT%SPINOR_CUBES"), cp_p_file)) RETURN

      CALL timeset(routineN, handle)

      cube_section => section_vals_get_subs_vals(qs_env%input, "DFT%SOC%PRINT%SPINOR_CUBES")
      CALL section_vals_val_get(cube_section, "NHOMO", i_val=nhomo)
      CALL section_vals_val_get(cube_section, "NLUMO", i_val=nlumo)
      CALL section_vals_val_get(cube_section, "KPOINT_INDICES", i_vals=kpoint_list)
      n_ao = kpoints%kp_env(1)%kpoint_env%mos(1)%nao
      nelectron = kpoints%kp_env(1)%kpoint_env%mos(1)%nelectron
      nkp = SIZE(spinor_energies, 2)
      IF (nhomo < 0) nhomo = nelectron
      IF (nlumo < 0) nlumo = 2*n_ao - nelectron

      IF (ALL(kpoint_list == 0)) THEN
         ! default: the k points of the highest occupied and of the lowest empty spinor
         ikp_homo = MAXLOC(spinor_energies(nelectron, :), DIM=1)
         ikp_lumo = ikp_homo
         IF (nelectron < 2*n_ao) ikp_lumo = MINLOC(spinor_energies(nelectron + 1, :), DIM=1)
         IF (ikp_lumo == ikp_homo) THEN
            ALLOCATE (kpoints_written(1))
            kpoints_written(1) = ikp_homo
         ELSE
            ALLOCATE (kpoints_written(2))
            kpoints_written(:) = [ikp_homo, ikp_lumo]
         END IF
      ELSE
         ALLOCATE (kpoints_written(SIZE(kpoint_list)))
         kpoints_written(:) = kpoint_list(:)
      END IF
      IF (ANY(kpoints_written < 1 .OR. kpoints_written > nkp)) THEN
         CPABORT("DFT%SOC%PRINT%SPINOR_CUBES%KPOINT_INDICES: index outside the k points of the SCF")
      END IF

      DO i_written = 1, SIZE(kpoints_written)
         ikp = kpoints_written(i_written)
         j_first = MAX(1, nelectron - nhomo + 1)
         DO WHILE (j_first > 1)
            IF (last_of_degenerate_set(spinor_energies(:, ikp), j_first - 1) < j_first) EXIT
            j_first = j_first - 1
         END DO
         DO WHILE (j_first <= MIN(2*n_ao, nelectron + nlumo))
            j_last = last_of_degenerate_set(spinor_energies(:, ikp), j_first)
            CALL write_cubes_of_degenerate_set(qs_env, kpoints, spinor_coeff, &
                                               spinor_energies(j_first, ikp), ikp, j_first, j_last)
            j_first = j_last + 1
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE write_spinor_cubes

! **************************************************************************************************
!> \brief Cube files of n(r), m_x(r), m_y(r), m_z(r) summed over the spinors j_first..j_last of
!>        the k point ikp, from their density matrix in the basis of the SCF orbitals,
!>
!>          Y^0 = D^↑↑ + D^↓↓,   Y^z = D^↑↑ - D^↓↓,   Y^x = D^↓↑ + D^↑↓,   Y^y = i D^↑↓ - i D^↓↑,
!>          D^σσ'_nn' = Σ_j C_nσ,j(k) C*_n'σ',j(k),
!>
!>        transformed to the atomic-orbital images P_μν(R) and collocated on the real-space grid.
!> \param qs_env ...
!> \param kpoints k points of the SCF with all orbitals C_μn(k)
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param spinor_energy ε̃_j(k) of the set
!> \param ikp index of the k point among all k points of the SCF
!> \param j_first first spinor of the set
!> \param j_last last spinor of the set
! **************************************************************************************************
   SUBROUTINE write_cubes_of_degenerate_set(qs_env, kpoints, spinor_coeff, spinor_energy, ikp, &
                                            j_first, j_last)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energy
      INTEGER, INTENT(IN)                                :: ikp, j_first, j_last

      CHARACTER(LEN=1), DIMENSION(4), PARAMETER :: component_name = ["N", "X", "Y", "Z"]

      CHARACTER(LEN=default_string_length)               :: filename, title
      INTEGER                                            :: i_component, iatom, ikind, ikp_local, &
                                                            n_ao, natom, output_unit, unit_nr
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(:), POINTER                     :: stride
      LOGICAL                                            :: ikp_in_group, mpi_io
      REAL(KIND=dp)                                      :: integral(4)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: zcharge
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      TYPE(cp_cfm_type)                                  :: density_matrix_spinor, down_down, &
                                                            down_up, up_down, up_up
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: density_matrix
      TYPE(cp_fm_struct_type), POINTER                   :: ao_square_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :, :)  :: bloch_matrices
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: density_matrix_images
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_matrix_rs
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_c1d_gs_type)                               :: density_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: density_r
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_subsys_type), POINTER                      :: subsys

      logger => cp_get_default_logger()
      CALL get_qs_env(qs_env, ks_env=ks_env, pw_env=pw_env, subsys=subsys)
      CALL qs_subsys_get(subsys, particles=particles)
      ! effective core charges of the atoms for the cube header
      CALL get_qs_env(qs_env, particle_set=particle_set, qs_kind_set=qs_kind_set, natom=natom)
      ALLOCATE (zcharge(natom))
      DO iatom = 1, natom
         CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
         CALL get_qs_kind(qs_kind_set(ikind), zeff=zcharge(iatom))
      END DO
      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)
      CALL auxbas_pw_pool%create_pw(density_r)
      CALL auxbas_pw_pool%create_pw(density_g)
      CALL get_kpoint_info(kpoints, kp_range=kp_range, wkp=wkp)
      n_ao = kpoints%kp_env(1)%kpoint_env%mos(1)%nao
      stride => section_get_ivals(qs_env%input, "DFT%SOC%PRINT%SPINOR_CUBES%STRIDE")

      ! spin blocks D^σσ'_nn'(k) of the set at the k point ikp, as in the module header
      ! D^↑↑ = D^BB, D^↓↓ = D^AA, D^↑↓ = -D^BA, D^↓↑ = -D^AB; 1/(2 w_k) cancels the factors
      ! 2 and w_k of P_μν(R)
      ikp_local = ikp - kp_range(1) + 1
      ikp_in_group = ikp >= kp_range(1) .AND. ikp <= kp_range(2)
      IF (ikp_in_group) THEN
         CALL cp_cfm_create(density_matrix_spinor, spinor_coeff(ikp_local)%matrix_struct)
         CALL parallel_gemm('N', 'C', 2*n_ao, 2*n_ao, j_last - j_first + 1, &
                            CMPLX(0.5_dp/wkp(ikp), 0.0_dp, KIND=dp), &
                            spinor_coeff(ikp_local), spinor_coeff(ikp_local), z_zero, &
                            density_matrix_spinor, a_first_col=j_first, b_first_col=j_first)
         ao_square_struct => kpoints%kp_env(ikp_local)%kpoint_env%pmat(1, 1)%matrix_struct
         CALL cp_cfm_create(up_up, ao_square_struct)
         CALL cp_cfm_create(up_down, ao_square_struct)
         CALL cp_cfm_create(down_up, ao_square_struct)
         CALL cp_cfm_create(down_down, ao_square_struct)
         CALL get_cfm_submat(up_up, density_matrix_spinor, n_ao + 1, n_ao + 1)
         CALL get_cfm_submat(up_down, density_matrix_spinor, n_ao + 1, 1)
         CALL get_cfm_submat(down_up, density_matrix_spinor, 1, n_ao + 1)
         CALL get_cfm_submat(down_down, density_matrix_spinor, 1, 1)
         CALL cp_cfm_release(density_matrix_spinor)
         up_down%local_data(:, :) = -up_down%local_data
         down_up%local_data(:, :) = -down_up%local_data
      END IF

      DO i_component = 1, 4
         ! Y_nn'(k) only at the k point ikp
         CALL orbital_basis_matrices_create(qs_env, kpoints, density_matrix)
         IF (ikp_in_group) THEN
            ASSOCIATE (y => density_matrix(ikp_local, 1)%local_data)
               SELECT CASE (i_component)
               CASE (1)
                  y(:, :) = up_up%local_data + down_down%local_data
               CASE (2)
                  y(:, :) = up_down%local_data + down_up%local_data
               CASE (3)
                  y(:, :) = gaussi*(up_down%local_data - down_up%local_data)
               CASE (4)
                  y(:, :) = up_up%local_data - down_down%local_data
               END SELECT
            END ASSOCIATE
         END IF
         CALL bloch_matrices_from_orbital_basis(kpoints, density_matrix, bloch_matrices)
         CALL orbital_basis_matrices_release(density_matrix)
         CALL density_matrix_rs_from_bloch_matrices(qs_env, kpoints, bloch_matrices, density_matrix_rs)
         CALL cp_fm_release(bloch_matrices)
         density_matrix_images => density_matrix_rs(1, :)
         CALL calculate_rho_elec(matrix_p_kp=density_matrix_images, rho=density_r, &
                                 rho_gspace=density_g, ks_env=ks_env)
         CALL dbcsr_deallocate_matrix_set(density_matrix_rs)
         integral(i_component) = pw_integrate_function(density_r)

         IF (j_first == j_last) THEN
            WRITE (filename, '(A,I0,A,I0,A)') "SPINOR_K", ikp, "_", j_first, &
               "_"//component_name(i_component)
         ELSE
            WRITE (filename, '(A,I0,A,I0,A,I0,A)') "SPINOR_K", ikp, "_", j_first, "-", j_last, &
               "_"//component_name(i_component)
         END IF
         WRITE (title, '(A,I0,A,I0,A,I0)') "k point ", ikp, " spinors ", j_first, " to ", j_last
         IF (i_component == 1) THEN
            title = "SPINOR DENSITY "//TRIM(title)
         ELSE
            title = "SPIN MAGNETISATION "//component_name(i_component)//" "//TRIM(title)
         END IF
         mpi_io = .TRUE.
         unit_nr = cp_print_key_unit_nr(logger, qs_env%input, "DFT%SOC%PRINT%SPINOR_CUBES", &
                                        extension=".cube", middle_name=TRIM(filename), &
                                        log_filename=.FALSE., mpi_io=mpi_io)
         CALL cp_pw_to_cube(density_r, unit_nr, TRIM(title), particles=particles, zeff=zcharge, &
                            stride=stride, mpi_io=mpi_io)
         CALL cp_print_key_finished_output(unit_nr, logger, qs_env%input, &
                                           "DFT%SOC%PRINT%SPINOR_CUBES", mpi_io=mpi_io)
      END DO

      output_unit = cp_logger_get_default_io_unit()
      IF (output_unit > 0) THEN
         WRITE (output_unit, '(T2,A,I6,A,I6,A,I6,A,F12.4,A)') 'SOC| Spinor cubes, k point', ikp, &
            ', spinors', j_first, ' to', j_last, ',', spinor_energy*evolt, ' eV'
         WRITE (output_unit, '(T2,A,T41,4F10.5)') 'SOC|   Integrals of n, m_x, m_y, m_z', integral
      END IF

      IF (ikp_in_group) THEN
         CALL cp_cfm_release(up_up)
         CALL cp_cfm_release(up_down)
         CALL cp_cfm_release(down_up)
         CALL cp_cfm_release(down_down)
      END IF
      CALL auxbas_pw_pool%give_back_pw(density_r)
      CALL auxbas_pw_pool%give_back_pw(density_g)

   END SUBROUTINE write_cubes_of_degenerate_set

END MODULE soc_spinor_output
