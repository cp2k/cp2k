!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Spin-orbit coupling (SOC) of the GTH pseudopotentials in the total energy, the forces and
!>        the stress, input section DFT%SOC.
!>
!>        The spinors are computed in the basis of the SCF orbitals (not of the atomic orbitals):
!>        at every k point k of the SCF, the spinor j is expanded in all scalar-relativistic SCF
!>        orbitals ψ_n(k,r) = Σ_μ C_μn(k) φ_μ(k,r) with orbital energies ε_n(k), times the spin
!>        functions σ = ↑, ↓, with spinor coefficients C_nσ,j(k) and spinor energies ε̃_j(k),
!>
!>          Σ_n'σ' h_nσ,n'σ'(k) C_n'σ',j(k) = ε̃_j(k) C_nσ,j(k)
!>
!>          h_n↑,n'↑(k) = ε_n(k) δ_nn' + M^z_nn'(k)       h_n↑,n'↓(k) = M^x_nn'(k) + i M^y_nn'(k)
!>          h_n↓,n'↓(k) = ε_n(k) δ_nn' - M^z_nn'(k)       h_n↓,n'↑(k) = M^x_nn'(k) - i M^y_nn'(k)
!>
!>          M^α_nn'(k) = i Σ_μν C*_μn(k) [ Σ_R e^{ik·R} L^α_μν(R) ] C_νn'(k),   α = x, y, z
!>
!>        L^α_μν(R): spin-orbit part of the GTH pseudopotentials in the atomic-orbital basis
!>        [Hartwigsen, Goedecker, Hutter, Phys. Rev. B 58, 3641 (1998), Eqs. (18), (19)]; spin
!>        blocks as in H_KS_spinor_kp.
!>
!>          METHOD PERTURBATIVE:    spinors once after the SCF, E = E^DFT + ΔE^SO with
!>                                  ΔE^SO = Σ_k w_k [ Σ_j^occ ε̃_j(k) - 2 Σ_n^occ ε_n(k) ]
!>
!>          METHOD SELF_CONSISTENT: spinors in every SCF step; the density matrix of the SCF is
!>                                  the spin-traced density matrix of the spinors. The total
!>                                  energy is computed in the SCF as E = E^DFT + ⟨V^SO⟩, with
!>                                  E^DFT of this density matrix and
!>                                  ⟨V^SO⟩ = Σ_k w_k [ Σ_j^occ ε̃_j(k) - 2 Σ_n ε_n(k) Y_nn(k) ]
!>                                  Y_nn'(k) = 1/2 Σ_σ Σ_j^occ C_nσ,j(k) C*_n'σ,j(k)
!>
!>        Indices: μ, ν atomic orbitals; R cells; n, n' all SCF orbitals of a k point; j spinors,
!>        the N_el lowest ones of every k point are occupied; k points k of the SCF with weights
!>        w_k. Only spin-restricted systems with a gap.
!>        Storage: matrices with indices n, n' are stored for the k points of the k-point group of
!>        kpoint_type, in the matrix layout of the group, as the orbitals C_μn(k).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE soc_total_energy
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE core_ppnl,                       ONLY: build_core_ppnl
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_get_diag
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_copy,&
                                              dbcsr_create,&
                                              dbcsr_get_block_p,&
                                              dbcsr_p_type,&
                                              dbcsr_set,&
                                              dbcsr_type_antisymmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_diag,                      ONLY: cp_fm_geeig_canon,&
                                              set_removed_eigval_to
   USE cp_fm_types,                     ONLY: cp_fm_copy_general,&
                                              cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_unit_nr
   USE input_constants,                 ONLY: diag_update_method_adiis,&
                                              soc_method_none,&
                                              soc_method_perturbative,&
                                              soc_method_self_consistent
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_env_initialize,&
                                              kpoint_initialize_mo_set,&
                                              kpoint_initialize_mos
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_create,&
                                              kpoint_env_type,&
                                              kpoint_release,&
                                              kpoint_type
   USE kpoint_z_vector_solver,          ONLY: ao_matrix_on_all_ranks_create,&
                                              ao_matrix_rs_in_orbital_basis,&
                                              density_matrix_rs_from_orbital_basis,&
                                              forces_from_relaxed_density_matrix_kp,&
                                              orbital_basis_matrices_create,&
                                              orbital_basis_matrices_release,&
                                              relaxed_density_matrix_kp_from_z_vector
   USE mathconstants,                   ONLY: gaussi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_kpp1_env_types,               ONLY: kpp1_release,&
                                              qs_kpp1_env_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              get_neighbor_list_set_p,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE qs_scf_types,                    ONLY: general_diag_method_nr,&
                                              qs_scf_env_type
   USE scf_control_types,               ONLY: scf_control_type
   USE soc_pseudopotential_methods,     ONLY: V_SOC_xyz_from_pseudopotential
   USE soc_pseudopotential_utils,       ONLY: add_cfm_submat,&
                                              cfm_add_on_diag,&
                                              create_cfm_double,&
                                              get_cfm_submat
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'soc_total_energy'

   PUBLIC :: add_spin_orbit_energy_and_forces, spinor_density_matrix_in_scf_step

CONTAINS

! **************************************************************************************************
!> \brief DFT%SOC after the SCF: spin-orbit coupling in the total energy, the forces and the virial.
!> \param qs_env ...
!> \param calc_forces ...
! **************************************************************************************************
   SUBROUTINE add_spin_orbit_energy_and_forces(qs_env, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: calc_forces

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_spin_orbit_energy_and_forces'

      INTEGER                                            :: handle
      LOGICAL                                            :: do_kpoints
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints

      CALL get_qs_env(qs_env, dft_control=dft_control, do_kpoints=do_kpoints)
      IF (dft_control%soc_method == soc_method_none) RETURN

      CALL timeset(routineN, handle)

      CALL abort_if_soc_settings_not_implemented(qs_env, calc_forces)

      ! all n_AO SCF orbitals C_μn(k) and orbital energies ε_n(k), the basis of the spinors
      CALL kpoints_with_all_scf_orbitals(qs_env, kpoints)

      SELECT CASE (dft_control%soc_method)
      CASE (soc_method_perturbative)

         ! spinors once, after the SCF without spin-orbit coupling
         !
         !      E = E^DFT + ΔE^SO,   ΔE^SO = Σ_k w_k [ Σ_j^occ ε̃_j(k) - 2 Σ_n^occ ε_n(k) ]
         !
         !    forces: -dE^DFT/dR_A from qs_force, -dΔE^SO/dR_A with the Z-vector equation
         !
         CALL perturbative_spin_orbit_energy_and_forces(qs_env, kpoints, calc_forces)

      CASE (soc_method_self_consistent)

         ! spinors in every SCF step (spinor_density_matrix_in_scf_step), the total energy has
         !
         !      ⟨V^SO⟩ = Σ_k w_k Σ_j^occ Σ_nσ,n'σ' C*_nσ,j(k) [ h_nσ,n'σ'(k) - ε_n(k) δ_nn' δ_σσ' ]
         !                                         × C_n'σ',j(k)
         !
         !    forces: qs_force with the energy-weighted density matrix of the spinors, plus the
         !    forces of L^α_μν(R); no Z-vector equation
         !
         CALL self_consistent_spin_orbit_forces(qs_env, kpoints, calc_forces)

      END SELECT

      ! Γ-only SCF: kpoints was created by kpoints_with_all_scf_orbitals
      IF (.NOT. do_kpoints) CALL kpoint_release(kpoints)

      CALL timestop(handle)

   END SUBROUTINE add_spin_orbit_energy_and_forces

! **************************************************************************************************
!> \brief DFT%SOC%METHOD PERTURBATIVE: adds the spin-orbit coupling energy ΔE^SO to the total energy
!>        and its derivative to the forces and the virial. ΔE^SO depends on the SCF orbitals, the
!>        orbital energies and L^α_μν(R); it changes with the Kohn-Sham matrix H_μν(k), the overlap
!>        matrix S_μν(k) and L^α_μν(R) as
!>
!>          dΔE^SO = 2 Σ_k w_k Σ_nn' [   P⁰_nn'(k) Σ_μν C*_μn'(k) dH_μν(k) C_νn(k)
!>                                     - W⁰_nn'(k) Σ_μν C*_μn'(k) dS_μν(k) C_νn(k) ]
!>                   + Σ_α Σ_R Σ_μν p^α_μν(R) dL^α_μν(R)
!>
!>        P⁰_nn'(k): unrelaxed density matrix of ΔE^SO = spin-traced density matrix of the spinors
!>                   minus the density matrix of the SCF, in the basis of the SCF orbitals
!>        W⁰_nn'(k): the same for the energy-weighted density matrices
!>        p^α_μν(R): spin density matrix of the spinors in the atomic-orbital basis
!>
!> \param qs_env ...
!> \param kpoints k points with all orbitals C_μn(k) and orbital energies ε_n(k) of the SCF
!> \param calc_forces ...
! **************************************************************************************************
   SUBROUTINE perturbative_spin_orbit_energy_and_forces(qs_env, kpoints, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      LOGICAL, INTENT(IN)                                :: calc_forces

      REAL(KIND=dp), ALLOCATABLE                         :: spinor_energies(:, :)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: spinor_coeff
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :) :: energy_weighted_density_matrix, &
         relaxed_density_matrix, unrelaxed_density_matrix, unrelaxed_energy_weighted_density_matrix
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kpp1_env_type)                             :: kernel_env

      ! 1. spinors
      !
      !      Σ_n'σ' h_nσ,n'σ'(k) C_n'σ',j(k) = ε̃_j(k) C_nσ,j(k)
      !
      CALL spinors_of_scf_orbitals(qs_env, kpoints, spinor_coeff, spinor_energies)

      ! 2. spin-orbit coupling energy
      !
      !      ΔE^SO = Σ_k w_k [ Σ_j^occ ε̃_j(k) - 2 Σ_n^occ ε_n(k) ]
      !
      CALL get_qs_env(qs_env, energy=energy)
      energy%soc = band_energy_change_of_spinors(qs_env, kpoints, spinor_energies)
      energy%total = energy%total + energy%soc
      CALL print_spinor_energies(qs_env, kpoints, spinor_energies)

      IF (calc_forces) THEN

         ! 3. unrelaxed density matrix P⁰ and unrelaxed energy-weighted density matrix W⁰ of ΔE^SO:
         !    spin-traced density matrix of the spinors minus density matrix of the SCF
         !
         !      P⁰_nn'(k) = 1/2 Σ_σ Σ_j^occ         C_nσ,j(k) C*_n'σ,j(k) - δ_nn' f_n
         !      W⁰_nn'(k) = 1/2 Σ_σ Σ_j^occ ε̃_j(k) C_nσ,j(k) C*_n'σ,j(k) - δ_nn' f_n ε_n(k)
         !
         !    with f_n = 1 for occupied SCF orbitals n and f_n = 0 for empty ones
         !
         CALL unrelaxed_density_matrices_of_spinors(qs_env, kpoints, spinor_coeff, &
                                                    spinor_energies, unrelaxed_density_matrix, &
                                                    unrelaxed_energy_weighted_density_matrix)

         ! 4. Z-vector equation (i occupied, a empty SCF orbitals): response Z_nn'(k) of the SCF
         !    orbitals to P⁰, relaxed density matrix P and relaxed energy-weighted density matrix W
         !
         !      (ε_a(k) - ε_i(k)) Z_ai(k) + K^Hxc_ai(k)[Z] = -K^Hxc_ai(k)[P⁰]
         !      P_nn'(k) = P⁰_nn'(k) + Z_nn'(k)
         !
         !    K^Hxc_ai(k)[Y]: change of the Kohn-Sham matrix when the density matrix changes by Y
         !
         CALL relaxed_density_matrix_kp_from_z_vector(qs_env, kpoints, kernel_env, &
                                                      unrelaxed_density_matrix, &
                                                      unrelaxed_energy_weighted_density_matrix, &
                                                      relaxed_density_matrix, &
                                                      energy_weighted_density_matrix)

         ! 5. forces from the scalar-relativistic Kohn-Sham matrix H_μν(k) and the overlap S_μν(k)
         !
         !      2 Σ_k w_k Σ_nn' [   P_nn'(k) Σ_μν C*_μn'(k) ∂H_μν(k)/∂R_A C_νn(k)
         !                        - W_nn'(k) Σ_μν C*_μn'(k) ∂S_μν(k)/∂R_A C_νn(k) ]
         !
         CALL forces_from_relaxed_density_matrix_kp(qs_env, kpoints, kernel_env, &
                                                    relaxed_density_matrix, &
                                                    energy_weighted_density_matrix)
         CALL kpp1_release(kernel_env)

         ! 6. forces from the spin-orbit part L^α_μν(R) of the pseudopotentials
         !
         !      Σ_α Σ_R Σ_μν p^α_μν(R) ∂L^α_μν(R)/∂R_A
         !
         CALL add_spin_orbit_pseudopotential_forces(qs_env, kpoints, spinor_coeff)

         CALL orbital_basis_matrices_release(unrelaxed_density_matrix)
         CALL orbital_basis_matrices_release(unrelaxed_energy_weighted_density_matrix)
         CALL orbital_basis_matrices_release(relaxed_density_matrix)
         CALL orbital_basis_matrices_release(energy_weighted_density_matrix)
      END IF
      CALL spinor_coefficients_release(spinor_coeff)

   END SUBROUTINE perturbative_spin_orbit_energy_and_forces

! **************************************************************************************************
!> \brief DFT%SOC%METHOD SELF_CONSISTENT after the SCF: the density matrix of the SCF is the
!>        spin-traced density matrix of the spinors and energy%soc = ⟨V^SO⟩ is in the total energy
!>        (spinor_density_matrix_in_scf_step). The forces of E^DFT + ⟨V^SO⟩ are the DFT forces of
!>        qs_force with the energy-weighted density matrix of the spinors, plus the forces of
!>        L^α_μν(R); no Z-vector equation.
!> \param qs_env ...
!> \param kpoints k points with all orbitals C_μn(k) and orbital energies ε_n(k) of the SCF
!> \param calc_forces ...
! **************************************************************************************************
   SUBROUTINE self_consistent_spin_orbit_forces(qs_env, kpoints, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      LOGICAL, INTENT(IN)                                :: calc_forces

      INTEGER                                            :: i_img
      REAL(KIND=dp), ALLOCATABLE                         :: spinor_energies(:, :)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: spinor_coeff
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: energy_weighted_density_matrix
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER :: energy_weighted_density_matrix_rs, matrix_w
      TYPE(dft_control_type), POINTER                    :: dft_control

      ! 1. spinors of the converged SCF, the same as in the last SCF step
      !
      !      Σ_n'σ' h_nσ,n'σ'(k) C_n'σ',j(k) = ε̃_j(k) C_nσ,j(k)
      !
      CALL spinors_of_scf_orbitals(qs_env, kpoints, spinor_coeff, spinor_energies)
      CALL print_spinor_energies(qs_env, kpoints, spinor_energies)

      IF (calc_forces) THEN

         ! 2. energy-weighted density matrix of the spinors for the overlap forces of qs_force
         !
         !      W_μν(R)  = 2 Σ_k w_k Re[ e^{-ik·R} Σ_nn' C_μn(k) Ỹ_nn'(k) C*_νn'(k) ]
         !      Ỹ_nn'(k) = 1/2 Σ_σ Σ_j^occ ε̃_j(k) C_nσ,j(k) C*_n'σ,j(k)
         !
         CALL orbital_basis_matrices_create(qs_env, kpoints, energy_weighted_density_matrix)
         CALL half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, &
                                                       energy_weighted_density_matrix(:, 1), &
                                                       spinor_energies)
         CALL density_matrix_rs_from_orbital_basis(qs_env, kpoints, &
                                                   energy_weighted_density_matrix, &
                                                   energy_weighted_density_matrix_rs)
         CALL get_qs_env(qs_env, matrix_w_kp=matrix_w, dft_control=dft_control)
         DO i_img = 1, dft_control%nimages
            CALL dbcsr_copy(matrix_w(1, i_img)%matrix, &
                            energy_weighted_density_matrix_rs(1, i_img)%matrix)
         END DO
         CALL dbcsr_deallocate_matrix_set(energy_weighted_density_matrix_rs)
         CALL orbital_basis_matrices_release(energy_weighted_density_matrix)

         ! 3. forces of the spin-orbit part of the pseudopotentials
         !
         !      Σ_α Σ_R Σ_μν p^α_μν(R) ∂L^α_μν(R)/∂R_A
         !
         CALL add_spin_orbit_pseudopotential_forces(qs_env, kpoints, spinor_coeff)
      END IF
      CALL spinor_coefficients_release(spinor_coeff)

   END SUBROUTINE self_consistent_spin_orbit_forces

! **************************************************************************************************
!> \brief DFT%SOC%METHOD SELF_CONSISTENT in every SCF step, after the diagonalisation and before the
!>        density mixing: the spin-traced density matrix of the spinors replaces the density matrix
!>        of the SCF orbitals. Only for spin-restricted, non-magnetic systems: time-reversal
!>        symmetry cancels the spin magnetisation of the spinors between k and -k, so E_xc depends
!>        on the spin-traced electron density only.
!> \param qs_env ...
!> \param scf_env ...
! **************************************************************************************************
   SUBROUTINE spinor_density_matrix_in_scf_step(qs_env, scf_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'spinor_density_matrix_in_scf_step'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: diagonal(:)
      INTEGER                                            :: handle, i_img, ikp, ikp_local, n_ao, &
                                                            nelectron, nkp
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: do_kpoints
      REAL(KIND=dp), ALLOCATABLE                         :: spinor_energies(:, :)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, wkp
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: spinor_coeff
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: density_matrix
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_matrix_rs
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL get_qs_env(qs_env, dft_control=dft_control, energy=energy, scf_control=scf_control, &
                      mos=mos, para_env=para_env, do_kpoints=do_kpoints)
      CALL timeset(routineN, handle)

      CALL abort_if_soc_settings_not_implemented(qs_env, .FALSE.)
      IF (scf_env%method /= general_diag_method_nr) THEN
         CALL cp_abort(__LOCATION__, "SOC%METHOD SELF_CONSISTENT needs SCF%DIAGONALIZATION "// &
                       "with ALGORITHM STANDARD: remove the &OT section and other ALGORITHM "// &
                       "values.")
      END IF
      IF (scf_control%diagonalization%update_method == diag_update_method_adiis) THEN
         CALL cp_abort(__LOCATION__, "SOC%METHOD SELF_CONSISTENT does not work with "// &
                       "SCF%DIAGONALIZATION%UPDATE_METHOD ADIIS: use UPDATE_METHOD MIXING.")
      END IF
      ! no DIIS: its error vector H P S - S P H is not zero for the density matrix P of the spinors
      scf_env%skip_diis = .TRUE.

      ! 1. spinors of the SCF orbitals of this SCF step
      !
      !      Σ_n'σ' h_nσ,n'σ'(k) C_n'σ',j(k) = ε̃_j(k) C_nσ,j(k)
      !
      CALL kpoints_with_all_scf_orbitals(qs_env, kpoints)
      CALL spinors_of_scf_orbitals(qs_env, kpoints, spinor_coeff, spinor_energies)

      ! 2. spin-traced density matrix of the spinors, the input of the density mixing
      !
      !      Y_nn'(k) = 1/2 Σ_σ Σ_j^occ C_nσ,j(k) C*_n'σ,j(k)
      !      P_μν(R)  = 2 Σ_k w_k Re[ e^{-ik·R} Σ_nn' C_μn(k) Y_nn'(k) C*_νn'(k) ]
      !
      CALL orbital_basis_matrices_create(qs_env, kpoints, density_matrix)
      CALL half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, density_matrix(:, 1))
      CALL density_matrix_rs_from_orbital_basis(qs_env, kpoints, density_matrix, density_matrix_rs)
      DO i_img = 1, dft_control%nimages
         CALL dbcsr_copy(scf_env%p_mix_new(1, i_img)%matrix, density_matrix_rs(1, i_img)%matrix)
      END DO
      CALL dbcsr_deallocate_matrix_set(density_matrix_rs)

      ! 3. expectation value of the spin-orbit coupling; every Kohn-Sham build adds it to the
      !    total energy
      !
      !      ⟨V^SO⟩ = Σ_k w_k Σ_j^occ Σ_nσ,n'σ' C*_nσ,j(k) [ h_nσ,n'σ'(k) - ε_n(k) δ_nn' δ_σσ' ]
      !                                         × C_n'σ',j(k)
      !             = Σ_k w_k [ Σ_j^occ ε̃_j(k) - 2 Σ_n ε_n(k) Y_nn(k) ]
      !
      CALL get_mo_set(mos(1), nao=n_ao, nelectron=nelectron)
      CALL get_kpoint_info(kpoints, nkp=nkp, kp_range=kp_range, wkp=wkp)
      ALLOCATE (diagonal(n_ao))
      energy%soc = 0.0_dp
      DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
         ikp = kp_range(1) + ikp_local - 1
         eigenvalues => kpoints%kp_env(ikp_local)%kpoint_env%mos(1)%eigenvalues
         ! orbitals removed by the canonical orthogonalisation have Y_nn(k) = 0
         CALL cp_cfm_get_diag(density_matrix(ikp_local, 1), diagonal)
         IF (kpoints%para_env_kp%mepos /= 0) CYCLE
         energy%soc = energy%soc - &
                      2.0_dp*wkp(ikp)*SUM(REAL(diagonal, dp)*eigenvalues(1:n_ao), &
                                          MASK=eigenvalues(1:n_ao) < set_removed_eigval_to)
      END DO
      CALL para_env%sum(energy%soc)
      DO ikp = 1, nkp
         energy%soc = energy%soc + wkp(ikp)*SUM(spinor_energies(1:nelectron, ikp))
      END DO

      DEALLOCATE (diagonal)
      CALL orbital_basis_matrices_release(density_matrix)
      CALL spinor_coefficients_release(spinor_coeff)
      IF (.NOT. do_kpoints) CALL kpoint_release(kpoints)

      CALL timestop(handle)

   END SUBROUTINE spinor_density_matrix_in_scf_step

! **************************************************************************************************
!> \brief Aborts if DFT%SOC is combined with a setting it is not implemented for: WF_CORRELATION,
!>        UKS/ROKS, an odd number of electrons, GAPW, hybrid functionals, forces with meta-GGA
!>        functionals, SMEAR, k points reduced by spatial symmetry, real orbitals at k points.
!> \param qs_env ...
!> \param calc_forces ...
! **************************************************************************************************
   SUBROUTINE abort_if_soc_settings_not_implemented(qs_env, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: calc_forces

      INTEGER                                            :: nelectron
      LOGICAL                                            :: do_hfx, do_kpoints
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(scf_control_type), POINTER                    :: scf_control

      NULLIFY (dft_control, kpoints, mos, scf_control)
      CALL get_qs_env(qs_env, dft_control=dft_control, scf_control=scf_control, mos=mos, &
                      do_kpoints=do_kpoints, kpoints=kpoints)
      CALL section_vals_get(section_vals_get_subs_vals(qs_env%input, "DFT%XC%HF"), explicit=do_hfx)
      IF (ASSOCIATED(qs_env%mp2_env)) THEN
         CPABORT("DFT%SOC is not implemented with DFT%XC%WF_CORRELATION")
      END IF
      IF (dft_control%nspins /= 1) THEN
         CALL cp_abort(__LOCATION__, "DFT%SOC is implemented only for spin-restricted, "// &
                       "non-magnetic systems: remove UKS and ROKS from the input.")
      END IF
      CALL get_mo_set(mos(1), nelectron=nelectron)
      IF (MODULO(nelectron, 2) /= 0) THEN
         CPABORT("DFT%SOC needs an even number of electrons (spin-restricted ground state)")
      END IF
      IF (dft_control%qs_control%gapw .OR. dft_control%qs_control%gapw_xc) THEN
         CPABORT("DFT%SOC is implemented only with METHOD GPW")
      END IF
      IF (do_hfx) CPABORT("DFT%SOC is not implemented for hybrid functionals (DFT%XC%HF)")
      IF (calc_forces .AND. dft_control%use_kinetic_energy_density) THEN
         CALL cp_abort(__LOCATION__, "Forces and stress of DFT%SOC are not implemented for "// &
                       "meta-GGA functionals: use an LDA or GGA functional.")
      END IF
      IF (scf_control%smear%do_smear) CPABORT("DFT%SOC is not implemented with SMEAR")
      IF (do_kpoints) THEN
         IF (kpoints%symmetry) THEN
            CALL cp_abort(__LOCATION__, "DFT%SOC needs k points without spatial symmetry: "// &
                          "set KPOINTS%SYMMETRY OFF (time-reversal symmetry is used).")
         END IF
         IF (kpoints%use_real_wfn) THEN
            CALL cp_abort(__LOCATION__, "DFT%SOC with k points needs complex orbitals: "// &
                          "set KPOINTS%WAVEFUNCTIONS COMPLEX.")
         END IF
         IF (ALLOCATED(kpoints%native_density)) THEN
            CPABORT("DFT%SOC does not work with the native k-point density of the SCF")
         END IF
      END IF

   END SUBROUTINE abort_if_soc_settings_not_implemented

! **************************************************************************************************
!> \brief Returns a kpoint_type with all n_AO SCF orbitals C_μn(k) and orbital energies ε_n(k) at
!>        every k point, in which the spinors are expanded.
!>        SCF with k-points: the kpoint_type of the SCF; nothing is computed (needs ADDED_MOS -1).
!>        SCF at the Γ point only: qs_env has no kpoint_type and only the occupied orbitals. A
!>        kpoint_type with the single k point Γ is created here. It gets the orbitals of the SCF
!>        if these are all n_AO orbitals (diagonalisation with ADDED_MOS -1); otherwise (OT, fewer
!>        orbitals) the Kohn-Sham matrix is diagonalised for all n_AO orbitals (canonical
!>        orthogonalisation with SCF%EPS_EIGVAL). With it, the same routines compute spinors,
!>        energy and forces with k-points and at the Γ point. The caller releases it.
!> \param qs_env ...
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE kpoints_with_all_scf_orbitals(qs_env, kpoints)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoints_with_all_scf_orbitals'

      INTEGER                                            :: handle, n_ao, n_mo
      LOGICAL                                            :: do_kpoints
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type)                                   :: fm_ks, fm_mo, fm_mo_k_group, fm_s, &
                                                            fm_work
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks, matrix_s
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)

      NULLIFY (kpoints)
      CALL get_qs_env(qs_env, do_kpoints=do_kpoints, mos=mos)
      CALL get_mo_set(mos(1), nao=n_ao)

      IF (do_kpoints) THEN
         ! the k points of the SCF
         CALL get_qs_env(qs_env, kpoints=kpoints)
         CALL get_mo_set(kpoints%kp_env(1)%kpoint_env%mos(1), nmo=n_mo)
         IF (n_mo < n_ao) THEN
            CALL cp_abort(__LOCATION__, "DFT%SOC with k points needs all orbitals of the SCF: "// &
                          "set SCF%ADDED_MOS -1.")
         END IF
      ELSE
         CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, matrix_ks=matrix_ks, &
                         matrix_s=matrix_s, scf_control=scf_control, scf_env=scf_env)
         ! a kpoint_type with the single k point Γ
         CALL kpoint_create(kpoints)
         kpoints%kp_scheme = "GAMMA"
         kpoints%nkp = 1
         ALLOCATE (kpoints%xkp(3, 1), kpoints%wkp(1))
         kpoints%xkp(:, 1) = 0.0_dp
         kpoints%wkp(1) = 1.0_dp
         CALL kpoint_env_initialize(kpoints, para_env, blacs_env)
         CALL kpoint_initialize_mos(kpoints, mos, added_mos=n_ao)
         CALL kpoint_initialize_mo_set(kpoints)
         kp => kpoints%kp_env(1)%kpoint_env

         CALL ao_matrix_on_all_ranks_create(kpoints, fm_mo)
         CALL get_mo_set(mos(1), nmo=n_mo, mo_coeff=mo_coeff, eigenvalues=eigenvalues)
         IF (n_mo == n_ao .AND. scf_env%method == general_diag_method_nr) THEN
            ! SCF by diagonalisation with ADDED_MOS -1: the SCF has all n_AO orbitals
            CALL cp_fm_to_fm(mo_coeff, fm_mo)
            kp%mos(1)%eigenvalues(:) = eigenvalues(:)
         ELSE
            ! all n_AO orbitals and orbital energies of the Kohn-Sham matrix at the Γ point
            CALL ao_matrix_on_all_ranks_create(kpoints, fm_ks)
            CALL ao_matrix_on_all_ranks_create(kpoints, fm_s)
            CALL ao_matrix_on_all_ranks_create(kpoints, fm_work)
            CALL copy_dbcsr_to_fm(matrix_ks(1)%matrix, fm_ks)
            CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fm_s)
            CALL cp_fm_geeig_canon(fm_ks, fm_s, fm_mo, kp%mos(1)%eigenvalues, fm_work, &
                                   scf_control%eps_eigval)
            CALL cp_fm_release(fm_ks)
            CALL cp_fm_release(fm_s)
            CALL cp_fm_release(fm_work)
         END IF
         CALL cp_fm_create(fm_mo_k_group, kp%mos(1)%cmo_coeff%matrix_struct)
         CALL cp_fm_copy_general(fm_mo, fm_mo_k_group, para_env)
         CALL cp_fm_to_cfm(msourcer=fm_mo_k_group, mtarget=kp%mos(1)%cmo_coeff)
         CALL cp_fm_release(fm_mo)
         CALL cp_fm_release(fm_mo_k_group)
      END IF

      CALL timestop(handle)

   END SUBROUTINE kpoints_with_all_scf_orbitals

! **************************************************************************************************
!> \brief Spinors in the basis of the SCF orbitals: diagonalises h_nσ,n'σ'(k) of the module header
!>        for the k points of the k-point group. Orbitals n removed by the canonical
!>        orthogonalisation (ε_n = set_removed_eigval_to) are not coupled, M^α_nn'(k) = 0.
!> \param qs_env ...
!> \param kpoints k points with all orbitals C_μn(k) and orbital energies ε_n(k) of the SCF
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group); rows 1..n_AO are σ = ↑
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
! **************************************************************************************************
   SUBROUTINE spinors_of_scf_orbitals(qs_env, kpoints, spinor_coeff, spinor_energies)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: spinor_coeff
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: spinor_energies(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'spinors_of_scf_orbitals'

      INTEGER                                            :: handle, i_col, i_dim, i_row, ikp, &
                                                            ikp_local, n_ao, ncol_local, nkp, &
                                                            nkp_local, nrow_local
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE                         :: spinor_energies_k(:)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues
      TYPE(cp_cfm_type)                                  :: hamiltonian
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: soc_matrix_mo
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: soc_matrix_rs
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL timeset(routineN, handle)

      CALL get_kpoint_info(kpoints, nkp=nkp, kp_range=kp_range)
      nkp_local = kp_range(2) - kp_range(1) + 1
      n_ao = kpoints%kp_env(1)%kpoint_env%mos(1)%nao

      ! 1. spin-orbit part of the pseudopotentials in the basis of the SCF orbitals
      !
      !      -i M^α_nn'(k) = Σ_μν C*_μn(k) [ Σ_R e^{ik·R} L^α_μν(R) ] C_νn'(k)
      !
      NULLIFY (soc_matrix_rs)
      CALL V_SOC_xyz_from_pseudopotential(qs_env, soc_matrix_rs)
      ALLOCATE (soc_matrix_mo(nkp_local, 3))
      DO i_dim = 1, 3
         DO ikp_local = 1, nkp_local
            CALL cp_cfm_create(soc_matrix_mo(ikp_local, i_dim), &
                               kpoints%kp_env(ikp_local)%kpoint_env%pmat(1, 1)%matrix_struct)
         END DO
         CALL ao_matrix_rs_in_orbital_basis(qs_env, kpoints, soc_matrix_rs, i_dim, 1, &
                                            soc_matrix_mo(:, i_dim))
      END DO
      CALL dbcsr_deallocate_matrix_set(soc_matrix_rs)

      ! 2. spinor Hamiltonian and its eigenvectors
      !
      !      h_n↑,n'↑(k) = ε_n(k) δ_nn' + M^z_nn'(k),      h_n↑,n'↓(k) = M^x_nn'(k) + i M^y_nn'(k)
      !      h_n↓,n'↓(k) = ε_n(k) δ_nn' - M^z_nn'(k),      h_n↓,n'↑(k) = M^x_nn'(k) - i M^y_nn'(k)
      !
      !      Σ_n'σ' h_nσ,n'σ'(k) C_n'σ',j(k) = ε̃_j(k) C_nσ,j(k)
      !
      ALLOCATE (spinor_coeff(nkp_local), spinor_energies(2*n_ao, nkp), spinor_energies_k(2*n_ao))
      spinor_energies(:, :) = 0.0_dp
      DO ikp_local = 1, nkp_local
         ikp = kp_range(1) + ikp_local - 1
         kp => kpoints%kp_env(ikp_local)%kpoint_env
         eigenvalues => kp%mos(1)%eigenvalues
         CALL cp_cfm_get_info(soc_matrix_mo(ikp_local, 1), nrow_local=nrow_local, &
                              ncol_local=ncol_local, &
                              row_indices=row_indices, col_indices=col_indices)
         DO i_dim = 1, 3
            DO i_col = 1, ncol_local
               DO i_row = 1, nrow_local
                  IF (eigenvalues(row_indices(i_row)) >= set_removed_eigval_to .OR. &
                      eigenvalues(col_indices(i_col)) >= set_removed_eigval_to) THEN
                     soc_matrix_mo(ikp_local, i_dim)%local_data(i_row, i_col) = z_zero
                  END IF
               END DO
            END DO
         END DO
         CALL create_cfm_double(hamiltonian, cfm_orig=soc_matrix_mo(ikp_local, 1))
         CALL create_cfm_double(spinor_coeff(ikp_local), cfm_orig=soc_matrix_mo(ikp_local, 1))
         CALL cfm_add_on_diag(hamiltonian, [eigenvalues(1:n_ao), eigenvalues(1:n_ao)])
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 3), 1, 1, gaussi)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 3), n_ao + 1, n_ao + 1, -gaussi)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 1), 1, n_ao + 1, gaussi)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 2), 1, n_ao + 1, -z_one)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 1), n_ao + 1, 1, gaussi)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 2), n_ao + 1, 1, z_one)
         CALL cp_cfm_heevd(hamiltonian, spinor_coeff(ikp_local), spinor_energies_k)
         ! every rank of the k-point group has ε̃_j(k): one of them gives it to all k-point groups
         IF (kpoints%para_env_kp%mepos == 0) spinor_energies(:, ikp) = spinor_energies_k
         CALL cp_cfm_release(hamiltonian)
         DO i_dim = 1, 3
            CALL cp_cfm_release(soc_matrix_mo(ikp_local, i_dim))
         END DO
      END DO
      CALL kpoints%para_env%sum(spinor_energies)
      DEALLOCATE (soc_matrix_mo, spinor_energies_k)

      CALL timestop(handle)

   END SUBROUTINE spinors_of_scf_orbitals

! **************************************************************************************************
!> \brief ...
!> \param spinor_coeff indexed (k point of the k-point group)
! **************************************************************************************************
   SUBROUTINE spinor_coefficients_release(spinor_coeff)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: spinor_coeff

      INTEGER                                            :: ikp_local

      DO ikp_local = 1, SIZE(spinor_coeff)
         CALL cp_cfm_release(spinor_coeff(ikp_local))
      END DO
      DEALLOCATE (spinor_coeff)

   END SUBROUTINE spinor_coefficients_release

! **************************************************************************************************
!> \brief ΔE^SO = Σ_k w_k [ Σ_j^occ ε̃_j(k) - 2 Σ_n^occ ε_n(k) ]
!> \param qs_env ...
!> \param kpoints k points with the orbital energies ε_n(k) of the SCF
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
!> \return ...
! **************************************************************************************************
   FUNCTION band_energy_change_of_spinors(qs_env, kpoints, &
                                          spinor_energies) RESULT(band_energy_change)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :)
      REAL(KIND=dp)                                      :: band_energy_change

      INTEGER                                            :: ikp, ikp_local, nelectron
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, wkp
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos

      CALL get_qs_env(qs_env, mos=mos)
      CALL get_mo_set(mos(1), nelectron=nelectron)
      CALL get_kpoint_info(kpoints, kp_range=kp_range, wkp=wkp)
      band_energy_change = 0.0_dp
      ! every rank of the k-point group has ε_n(k): one of them adds the k point
      IF (kpoints%para_env_kp%mepos == 0) THEN
         DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
            ikp = kp_range(1) + ikp_local - 1
            eigenvalues => kpoints%kp_env(ikp_local)%kpoint_env%mos(1)%eigenvalues
            band_energy_change = band_energy_change + wkp(ikp)* &
                                 (SUM(spinor_energies(1:nelectron, ikp)) - &
                                  2.0_dp*SUM(eigenvalues(1:nelectron/2)))
         END DO
      END IF
      CALL kpoints%para_env%sum(band_energy_change)

   END FUNCTION band_energy_change_of_spinors

! **************************************************************************************************
!> \brief Prints the spin-orbit coupling energy, the gaps of the spinors and, with the print key
!>        DFT%SOC%PRINT%SPINOR_ENERGIES, the spinor energies ε̃_j(k).
!> \param qs_env ...
!> \param kpoints ...
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
! **************************************************************************************************
   SUBROUTINE print_spinor_energies(qs_env, kpoints, spinor_energies)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :)

      INTEGER                                            :: ikp, iw, j, n_ao, nelectron, nkp, u
      REAL(KIND=dp)                                      :: direct_gap, indirect_gap
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(qs_energy_type), POINTER                      :: energy

      CALL get_qs_env(qs_env, dft_control=dft_control, energy=energy, mos=mos)
      CALL get_mo_set(mos(1), nao=n_ao, nelectron=nelectron)
      CALL get_kpoint_info(kpoints, nkp=nkp, xkp=xkp)

      direct_gap = MINVAL(spinor_energies(nelectron + 1, :) - spinor_energies(nelectron, :))
      indirect_gap = MINVAL(spinor_energies(nelectron + 1, :)) - &
                     MAXVAL(spinor_energies(nelectron, :))
      u = cp_logger_get_default_io_unit()
      IF (u > 0) THEN
         WRITE (u, '(/,T2,A)') &
            'SOC| Spin-orbit coupling of the GTH pseudopotentials, Hartwigsen et al. 1998'
         SELECT CASE (dft_control%soc_method)
         CASE (soc_method_perturbative)
            WRITE (u, '(T2,A,T61,A20)') 'SOC| Method', 'PERTURBATIVE'
         CASE (soc_method_self_consistent)
            WRITE (u, '(T2,A,T61,A20)') 'SOC| Method', 'SELF_CONSISTENT'
         END SELECT
         WRITE (u, '(T2,A,T71,I10)') 'SOC| Number of k points', nkp
         WRITE (u, '(T2,A,T71,I10)') 'SOC| Number of spinors per k point', 2*n_ao
         WRITE (u, '(T2,A,T71,I10)') 'SOC| Number of occupied spinors per k point', nelectron
         WRITE (u, '(T2,A,T56,F25.14)') 'SOC| Spin-orbit coupling energy [a.u.]', energy%soc
         WRITE (u, '(T2,A,T66,F15.3)') 'SOC| Smallest direct gap of the spinors [eV]', &
            direct_gap*evolt
         WRITE (u, '(T2,A,T66,F15.3)') 'SOC| Indirect gap of the spinors [eV]', indirect_gap*evolt
      END IF
      logger => cp_get_default_logger()
      iw = cp_print_key_unit_nr(logger, qs_env%input, "DFT%SOC%PRINT%SPINOR_ENERGIES", &
                                extension=".soc")
      IF (iw > 0) THEN
         DO ikp = 1, nkp
            WRITE (iw, '(/,T2,A,I6,T48,3F11.6)') 'SOC| Spinor energies [eV], k point', ikp, &
               xkp(:, ikp)
            DO j = 1, 2*n_ao
               WRITE (iw, '(T2,A,I8,T20,A,T66,F15.6)') 'SOC|', j, &
                  MERGE('occupied', 'empty   ', j <= nelectron), spinor_energies(j, ikp)*evolt
            END DO
         END DO
      END IF
      CALL cp_print_key_finished_output(iw, logger, qs_env%input, "DFT%SOC%PRINT%SPINOR_ENERGIES")
      IF (indirect_gap <= 0.0_dp) THEN
         CALL cp_warn(__LOCATION__, "The highest occupied spinor lies above the lowest empty "// &
                      "spinor: with spin-orbit coupling the system is a metal or semimetal, "// &
                      "and filling the same number of spinors at every k point is not its "// &
                      "ground state. DFT%SOC is meant for systems with a gap.")
      END IF

   END SUBROUTINE print_spinor_energies

! **************************************************************************************************
!> \brief Density matrix of the spinors of one k point in the basis of the SCF orbitals times spin,
!>
!>          𝐃_nσ,n'σ'(k) = Σ_j^occ C_nσ,j(k) C*_n'σ',j(k),
!>
!>        or, with spinor_energies, the energy-weighted one,
!>
!>          𝐃̃_nσ,n'σ'(k) = Σ_j^occ ε̃_j(k) C_nσ,j(k) C*_n'σ',j(k).
!>
!> \param kp k point with the number of electrons, which is the number of occupied spinors
!> \param spinor_coeff_k C_nσ,j(k)
!> \param density_matrix_spinor 𝐃_nσ,n'σ'(k) or 𝐃̃_nσ,n'σ'(k), created here
!> \param ikp index of k among all k points of the SCF
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
! **************************************************************************************************
   SUBROUTINE spinor_density_matrix(kp, spinor_coeff_k, density_matrix_spinor, ikp, &
                                    spinor_energies)
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(cp_cfm_type), INTENT(IN)                      :: spinor_coeff_k
      TYPE(cp_cfm_type), INTENT(OUT)                     :: density_matrix_spinor
      INTEGER, INTENT(IN)                                :: ikp
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: spinor_energies(:, :)

      INTEGER                                            :: n_ao, nelectron
      TYPE(cp_cfm_type)                                  :: weighted_coeff

      CALL get_mo_set(kp%mos(1), nao=n_ao, nelectron=nelectron)
      CALL cp_cfm_create(density_matrix_spinor, spinor_coeff_k%matrix_struct)
      CALL cp_cfm_create(weighted_coeff, spinor_coeff_k%matrix_struct)
      CALL cp_cfm_to_cfm(spinor_coeff_k, weighted_coeff)
      IF (PRESENT(spinor_energies)) THEN
         CALL cp_cfm_column_scale(weighted_coeff, CMPLX(spinor_energies(:, ikp), 0.0_dp, KIND=dp))
      END IF
      CALL parallel_gemm('N', 'C', 2*n_ao, 2*n_ao, nelectron, z_one, weighted_coeff, &
                         spinor_coeff_k, z_zero, density_matrix_spinor)
      CALL cp_cfm_release(weighted_coeff)

   END SUBROUTINE spinor_density_matrix

! **************************************************************************************************
!> \brief Half of the spin trace of the density matrix of the spinors,
!>
!>          Y_nn'(k) = 1/2 Σ_σ Σ_j^occ C_nσ,j(k) C*_n'σ,j(k),
!>
!>        or, with spinor_energies, of the energy-weighted one,
!>
!>          Ỹ_nn'(k) = 1/2 Σ_σ Σ_j^occ ε̃_j(k) C_nσ,j(k) C*_n'σ,j(k).
!>
!> \param kpoints ...
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param half_spin_trace Y_nn'(k) or Ỹ_nn'(k), indexed (k point of the k-point group)
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
! **************************************************************************************************
   SUBROUTINE half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, half_spin_trace, &
                                                       spinor_energies)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT)     :: half_spin_trace
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: spinor_energies(:, :)

      INTEGER                                            :: ikp_local, n_ao
      INTEGER, DIMENSION(2)                              :: kp_range
      TYPE(cp_cfm_type)                                  :: density_matrix_spinor, spin_block
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL get_kpoint_info(kpoints, kp_range=kp_range)
      DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
         kp => kpoints%kp_env(ikp_local)%kpoint_env
         n_ao = kp%mos(1)%nao
         CALL spinor_density_matrix(kp, spinor_coeff(ikp_local), density_matrix_spinor, &
                                    kp_range(1) + ikp_local - 1, spinor_energies)
         CALL cp_cfm_create(spin_block, half_spin_trace(ikp_local)%matrix_struct)
         CALL get_cfm_submat(spin_block, density_matrix_spinor, 1, 1)
         half_spin_trace(ikp_local)%local_data(:, :) = 0.5_dp*spin_block%local_data
         CALL get_cfm_submat(spin_block, density_matrix_spinor, n_ao + 1, n_ao + 1)
         half_spin_trace(ikp_local)%local_data(:, :) = half_spin_trace(ikp_local)%local_data + &
                                                       0.5_dp*spin_block%local_data
         CALL cp_cfm_release(spin_block)
         CALL cp_cfm_release(density_matrix_spinor)
      END DO

   END SUBROUTINE half_spin_trace_of_spinor_density_matrix

! **************************************************************************************************
!> \brief Unrelaxed density matrix P⁰_nn'(k) and unrelaxed energy-weighted density matrix W⁰_nn'(k)
!>        of ΔE^SO: spin-traced density matrix of the spinors minus density matrix of the SCF, in
!>        the basis of the SCF orbitals,
!>
!>          P⁰_nn'(k) = 1/2 Σ_σ Σ_j^occ         C_nσ,j(k) C*_n'σ,j(k) - δ_nn' f_n
!>          W⁰_nn'(k) = 1/2 Σ_σ Σ_j^occ ε̃_j(k) C_nσ,j(k) C*_n'σ,j(k) - δ_nn' f_n ε_n(k)
!>
!>        with f_n = 1 for occupied SCF orbitals n and f_n = 0 for empty ones.
!>
!> \param qs_env ...
!> \param kpoints k points with the orbital energies ε_n(k) of the SCF
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
!> \param unrelaxed_density_matrix P⁰_nn'(k), indexed (k point of the k-point group, 1); created
!>        here
!> \param unrelaxed_energy_weighted_density_matrix W⁰_nn'(k), same indices; created here
! **************************************************************************************************
   SUBROUTINE unrelaxed_density_matrices_of_spinors(qs_env, kpoints, spinor_coeff, &
                                                    spinor_energies, unrelaxed_density_matrix, &
                                                    unrelaxed_energy_weighted_density_matrix)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: unrelaxed_density_matrix, &
         unrelaxed_energy_weighted_density_matrix

      INTEGER                                            :: ikp_local, n_ao, n_occ, nelectron
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp), ALLOCATABLE                         :: minus_occupation(:)
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL orbital_basis_matrices_create(qs_env, kpoints, unrelaxed_density_matrix)
      CALL orbital_basis_matrices_create(qs_env, kpoints, unrelaxed_energy_weighted_density_matrix)
      CALL half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, &
                                                    unrelaxed_density_matrix(:, 1))
      CALL half_spin_trace_of_spinor_density_matrix( &
         kpoints, spinor_coeff, unrelaxed_energy_weighted_density_matrix(:, 1), spinor_energies)
      CALL get_kpoint_info(kpoints, kp_range=kp_range)
      DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
         kp => kpoints%kp_env(ikp_local)%kpoint_env
         CALL get_mo_set(kp%mos(1), nao=n_ao, nelectron=nelectron)
         n_occ = nelectron/2
         ALLOCATE (minus_occupation(n_ao), SOURCE=0.0_dp)
         minus_occupation(1:n_occ) = -1.0_dp
         CALL cfm_add_on_diag(unrelaxed_density_matrix(ikp_local, 1), minus_occupation)
         minus_occupation(1:n_occ) = -kp%mos(1)%eigenvalues(1:n_occ)
         CALL cfm_add_on_diag(unrelaxed_energy_weighted_density_matrix(ikp_local, 1), &
                              minus_occupation)
         DEALLOCATE (minus_occupation)
      END DO

   END SUBROUTINE unrelaxed_density_matrices_of_spinors

! **************************************************************************************************
!> \brief Adds the forces Σ_α Σ_R Σ_μν p^α_μν(R) ∂L^α_μν(R)/∂R_A of the spin-orbit part of the GTH
!>        pseudopotentials to the forces of qs_env, and their strain derivative to the virial.
!> \param qs_env ...
!> \param kpoints k points with the orbitals C_μn(k) of the SCF
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
! **************************************************************************************************
   SUBROUTINE add_spin_orbit_pseudopotential_forces(qs_env, kpoints, spinor_coeff)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_spin_orbit_pseudopotential_forces'

      INTEGER                                            :: handle, i_dim, i_img, nimages
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: use_virial
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_l, matrix_s, potential_scratch, &
                                                            soc_density_matrix_rs, zero_density
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb, sap_ppnl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, atomic_kind_set=atomic_kind_set, &
                      particle_set=particle_set, &
                      dft_control=dft_control, matrix_s_kp=matrix_s, sab_orb=sab_orb, &
                      sap_ppnl=sap_ppnl, force=force, virial=virial)
      CALL get_kpoint_info(kpoints, cell_to_index=cell_to_index)
      use_virial = virial%pv_availability .AND. (.NOT. virial%pv_numer)
      nimages = dft_control%nimages

      ! 1. p^α_μν(R)
      CALL spin_orbit_density_matrix_rs(qs_env, kpoints, spinor_coeff, soc_density_matrix_rs)

      ! 2. Σ_α Σ_R Σ_μν p^α_μν(R) ∂L^α_μν(R)/∂R_A; build_core_ppnl also rebuilds L^α_μν(R) and the
      !    scalar projector term into scratch matrices; a zero density matrix gives no scalar force
      NULLIFY (matrix_l, potential_scratch, zero_density)
      CALL dbcsr_allocate_matrix_set(matrix_l, 3, nimages)
      CALL dbcsr_allocate_matrix_set(potential_scratch, 1, nimages)
      CALL dbcsr_allocate_matrix_set(zero_density, 1, nimages)
      DO i_img = 1, nimages
         DO i_dim = 1, 3
            ALLOCATE (matrix_l(i_dim, i_img)%matrix)
            CALL dbcsr_create(matrix_l(i_dim, i_img)%matrix, template=matrix_s(1, 1)%matrix, &
                              matrix_type=dbcsr_type_antisymmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(matrix_l(i_dim, i_img)%matrix, sab_orb)
            CALL dbcsr_set(matrix_l(i_dim, i_img)%matrix, 0.0_dp)
         END DO
         ALLOCATE (potential_scratch(1, i_img)%matrix, zero_density(1, i_img)%matrix)
         CALL dbcsr_create(potential_scratch(1, i_img)%matrix, template=matrix_s(1, 1)%matrix)
         CALL cp_dbcsr_alloc_block_from_nbl(potential_scratch(1, i_img)%matrix, sab_orb)
         CALL dbcsr_set(potential_scratch(1, i_img)%matrix, 0.0_dp)
         CALL dbcsr_create(zero_density(1, i_img)%matrix, template=matrix_s(1, 1)%matrix)
         CALL cp_dbcsr_alloc_block_from_nbl(zero_density(1, i_img)%matrix, sab_orb)
         CALL dbcsr_set(zero_density(1, i_img)%matrix, 0.0_dp)
      END DO
      CALL build_core_ppnl(potential_scratch, zero_density, force, virial, .TRUE., use_virial, 1, &
                           qs_kind_set, atomic_kind_set, particle_set, sab_orb, sap_ppnl, &
                           dft_control%qs_control%eps_ppnl, nimages=nimages, &
                           cell_to_index=cell_to_index, &
                           basis_type="ORB", matrix_l=matrix_l, matrix_p_l=soc_density_matrix_rs)

      CALL dbcsr_deallocate_matrix_set(matrix_l)
      CALL dbcsr_deallocate_matrix_set(potential_scratch)
      CALL dbcsr_deallocate_matrix_set(zero_density)
      CALL dbcsr_deallocate_matrix_set(soc_density_matrix_rs)

      CALL timestop(handle)

   END SUBROUTINE add_spin_orbit_pseudopotential_forces

! **************************************************************************************************
!> \brief Spin density matrix p^α_μν(R) of the spinors in the atomic-orbital basis: derivative of
!>        the spinor energies with respect to the spin-orbit part L^α_μν(R) of the pseudopotentials,
!>
!>          Σ_k w_k Σ_j^occ dε̃_j(k) = Σ_α Σ_R Σ_μν p^α_μν(R) dL^α_μν(R)
!>
!>        for the stored blocks of L^α_μν(R):
!>
!>          p^α_μν(R)  = f Σ_k w_k [ cos(k·R) Im G^α_μν(k) - sin(k·R) Re G^α_μν(k) ],
!>          G^α_μν(k)  = Σ_nn' C_μn(k) D^α_nn'(k) C*_νn'(k),
!>          D^x_nn'(k) = 𝐃_n↑,n'↓(k) + 𝐃_n↓,n'↑(k),
!>          D^y_nn'(k) = i [ 𝐃_n↓,n'↑(k) - 𝐃_n↑,n'↓(k) ],
!>          D^Z_nn'(k) = 𝐃_n↑,n'↑(k) - 𝐃_n↓,n'↓(k),
!>          𝐃_nσ,n'σ'(k) = Σ_j^occ C_nσ,j(k) C*_n'σ',j(k),
!>
!>        f = 1 for μ, ν on two different atoms, f = 1/2 for μ, ν on the same atom (L^α_μν(R) is
!>        stored for one of the pairs (μ, ν, R), (ν, μ, -R) with L^α_νμ(-R) = -L^α_μν(R)); the sign
!>        of sin(k·R) changes for neighbour-list pairs that are stored transposed. This is the
!>        adjoint of the transformation Σ_R e^{ik·R} L^α_μν(R) of an antisymmetric real matrix.
!>
!> \param qs_env ...
!> \param kpoints k points with the orbitals C_μn(k) of the SCF
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param soc_density_matrix_rs p^α_μν(R), indexed (α, cell R); allocated here, the caller
!>        deallocates it
! **************************************************************************************************
   SUBROUTINE spin_orbit_density_matrix_rs(qs_env, kpoints, spinor_coeff, soc_density_matrix_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: soc_density_matrix_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'spin_orbit_density_matrix_rs'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: g_k(:, :, :)
      INTEGER                                            :: handle, i_dim, i_img, iatom, icol, ikp, &
                                                            ikp_local, irow, jatom, n_ao, natom, &
                                                            nimages, nkp
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf, last_sgf
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(3)                              :: cell
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: do_kpoints, found, symmetric
      REAL(KIND=dp)                                      :: arg, coskl, fac, sinkl
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: p_block, xkp
      TYPE(cp_cfm_type)                                  :: density_matrix_spinor, down_down, &
                                                            down_up, g_k_group, &
                                                            spin_density_matrix, up_down, up_up, &
                                                            work
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, matrix_s_kp=matrix_s, particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, &
                      natom=natom, sab_orb=sab_orb, dft_control=dft_control, &
                      do_kpoints=do_kpoints)
      CALL get_kpoint_info(kpoints, nkp=nkp, xkp=xkp, wkp=wkp, kp_range=kp_range, &
                           cell_to_index=cell_to_index)
      CALL get_neighbor_list_set_p(neighbor_list_sets=sab_orb, symmetric=symmetric)
      nimages = dft_control%nimages
      n_ao = kpoints%kp_env(1)%kpoint_env%mos(1)%nao
      ALLOCATE (first_sgf(natom), last_sgf(natom))
      CALL get_particle_set(particle_set, qs_kind_set, first_sgf=first_sgf, last_sgf=last_sgf)

      NULLIFY (soc_density_matrix_rs)
      CALL dbcsr_allocate_matrix_set(soc_density_matrix_rs, 3, nimages)
      DO i_dim = 1, 3
         DO i_img = 1, nimages
            ALLOCATE (soc_density_matrix_rs(i_dim, i_img)%matrix)
            CALL dbcsr_create(soc_density_matrix_rs(i_dim, i_img)%matrix, &
                              template=matrix_s(1, 1)%matrix, &
                              matrix_type=dbcsr_type_antisymmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(soc_density_matrix_rs(i_dim, i_img)%matrix, sab_orb)
            CALL dbcsr_set(soc_density_matrix_rs(i_dim, i_img)%matrix, 0.0_dp)
         END DO
      END DO

      ALLOCATE (g_k(n_ao, n_ao, 3))
      DO ikp = 1, nkp

         ! G^α_μν(k) from the k-point group of k, given to all k-point groups
         g_k(:, :, :) = z_zero
         IF (ikp >= kp_range(1) .AND. ikp <= kp_range(2)) THEN
            ikp_local = ikp - kp_range(1) + 1
            kp => kpoints%kp_env(ikp_local)%kpoint_env
            CALL spinor_density_matrix(kp, spinor_coeff(ikp_local), density_matrix_spinor, ikp)
            CALL cp_cfm_create(up_up, kp%pmat(1, 1)%matrix_struct)
            CALL cp_cfm_create(up_down, kp%pmat(1, 1)%matrix_struct)
            CALL cp_cfm_create(down_up, kp%pmat(1, 1)%matrix_struct)
            CALL cp_cfm_create(down_down, kp%pmat(1, 1)%matrix_struct)
            CALL cp_cfm_create(spin_density_matrix, kp%pmat(1, 1)%matrix_struct)
            CALL cp_cfm_create(work, kp%pmat(1, 1)%matrix_struct)
            CALL cp_cfm_create(g_k_group, kp%pmat(1, 1)%matrix_struct)
            CALL get_cfm_submat(up_up, density_matrix_spinor, 1, 1)
            CALL get_cfm_submat(up_down, density_matrix_spinor, 1, n_ao + 1)
            CALL get_cfm_submat(down_up, density_matrix_spinor, n_ao + 1, 1)
            CALL get_cfm_submat(down_down, density_matrix_spinor, n_ao + 1, n_ao + 1)
            DO i_dim = 1, 3
               SELECT CASE (i_dim)
               CASE (1)
                  spin_density_matrix%local_data(:, :) = up_down%local_data + down_up%local_data
               CASE (2)
                  spin_density_matrix%local_data(:, :) = &
                     gaussi*(down_up%local_data - up_down%local_data)
               CASE (3)
                  spin_density_matrix%local_data(:, :) = up_up%local_data - down_down%local_data
               END SELECT
               CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, z_one, kp%mos(1)%cmo_coeff, &
                                  spin_density_matrix, z_zero, work)
               CALL parallel_gemm('N', 'C', n_ao, n_ao, n_ao, z_one, work, kp%mos(1)%cmo_coeff, &
                                  z_zero, g_k_group)
               CALL cp_cfm_get_submatrix(g_k_group, g_k(:, :, i_dim))
            END DO
            IF (kpoints%para_env_kp%mepos /= 0) g_k(:, :, :) = z_zero
            CALL cp_cfm_release(density_matrix_spinor)
            CALL cp_cfm_release(up_up)
            CALL cp_cfm_release(up_down)
            CALL cp_cfm_release(down_up)
            CALL cp_cfm_release(down_down)
            CALL cp_cfm_release(spin_density_matrix)
            CALL cp_cfm_release(work)
            CALL cp_cfm_release(g_k_group)
         END IF
         CALL kpoints%para_env%sum(g_k)

         ! every rank adds k to its blocks of p^α_μν(R)
         CALL neighbor_list_iterator_create(nl_iterator, sab_orb)
         DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
            CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom, cell=cell)
            ! Γ-only SCF: one matrix holds p^α_μν of all cells R, at k = 0
            i_img = 1
            arg = 0.0_dp
            IF (do_kpoints) THEN
               i_img = cell_to_index(cell(1), cell(2), cell(3))
               IF (i_img < 1 .OR. i_img > nimages) CYCLE
               arg = twopi*SUM(REAL(cell, dp)*xkp(1:3, ikp))
            END IF
            coskl = COS(arg)
            sinkl = SIN(arg)
            irow = iatom
            icol = jatom
            IF (symmetric .AND. iatom > jatom) THEN
               irow = jatom
               icol = iatom
               sinkl = -sinkl
            END IF
            fac = wkp(ikp)*MERGE(0.5_dp, 1.0_dp, irow == icol)
            DO i_dim = 1, 3
               CALL dbcsr_get_block_p(soc_density_matrix_rs(i_dim, i_img)%matrix, irow, icol, &
                                      p_block, found)
               IF (.NOT. found) CYCLE
               IF (.NOT. do_kpoints) p_block(:, :) = 0.0_dp
               p_block(:, :) = p_block + &
                               fac*(coskl*AIMAG(g_k(first_sgf(irow):last_sgf(irow), &
                                                    first_sgf(icol):last_sgf(icol), i_dim)) - &
                                    sinkl*REAL(g_k(first_sgf(irow):last_sgf(irow), &
                                                   first_sgf(icol):last_sgf(icol), i_dim), dp))
            END DO
         END DO
         CALL neighbor_list_iterator_release(nl_iterator)
      END DO
      DEALLOCATE (g_k, first_sgf, last_sgf)

      CALL timestop(handle)

   END SUBROUTINE spin_orbit_density_matrix_rs

END MODULE soc_total_energy
