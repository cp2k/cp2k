!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Spin-orbit coupling (SOC) in the total energy, the forces and the stress, input section
!>        DFT%SOC: METHOD GTH, spin-orbit coupling of the pseudopotentials; METHOD X2C
!>        (all-electron atoms, RELATIVISTIC%METHOD X2C), spin-orbit coupling of the X2C Hamiltonian,
!>        total energy without SELF_CONSISTENT.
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
!>        L^α_μν(R): spin-orbit part of the pseudopotentials in the atomic-orbital basis
!>        [Hartwigsen, Goedecker, Hutter, Phys. Rev. B 58, 3641 (1998), Eqs. (18), (19)]; spin
!>        blocks as in H_KS_spinor_kp. With METHOD X2C, L^α_μν(R) are the spin-orbit
!>        matrices of the X2C Hamiltonian in the same convention (module x2c_relativistic_hamiltonian).
!>        σ = ↑, ↓ label the row blocks 1..n_AO and n_AO+1..2n_AO of h;
!>        they are the spin functions of a frame rotated by π about y. Spins along the Cartesian z
!>        axis: module soc_spinor_output.
!>
!>          SELF_CONSISTENT F:      spinors once after the SCF, E = E^DFT + ΔE^SO with
!>                                  ΔE^SO = Σ_k w_k [ Σ_j f̃_j(k) ε̃_j(k) - 2 Σ_n f_n(k) ε_n(k) ]
!>                                          - T S̃ + T S
!>
!>          SELF_CONSISTENT T:      spinors in every SCF step; the density matrix of the SCF is
!>                                  the spin-traced density matrix of the spinors. The total
!>                                  energy is computed in the SCF as E = E^DFT + ⟨V^SO⟩, with
!>                                  E^DFT of this density matrix, the entropy term -T S̃ of the
!>                                  spinors and
!>                                  ⟨V^SO⟩ = Σ_k w_k [ Σ_j f̃_j(k) ε̃_j(k) - 2 Σ_n ε_n(k) Y_nn(k) ]
!>                                  Y_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k) C_nσ,j(k) C*_n'σ,j(k)
!>
!>        Indices: μ, ν atomic orbitals; R cells; n, n' all SCF orbitals of a k point; j spinors;
!>        k points k of the SCF with weights w_k. Occupations: f_n(k) ∈ [0, 1] of the SCF orbitals,
!>        f̃_j(k) ∈ [0, 1] of the spinors. Without SCF%SMEAR the N_el lowest spinors of every k
!>        point are occupied (f̃ = 1) and the entropy terms -T S̃, -T S are zero; with SCF%SMEAR,
!>        f̃_j(k) is the smearing function of the SCF at ε̃_j(k) with one chemical potential for
!>        all k points such that Σ_k w_k Σ_j f̃_j(k) = N_el, and -T S̃ its entropy term (Mermin
!>        free energy). Only spin-restricted systems.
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
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_p_type, dbcsr_set, &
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
   USE external_potential_types,        ONLY: all_potential_type
   USE grpp_methods,                    ONLY: build_core_grpp,&
                                              has_grpp
   USE input_constants,                 ONLY: &
        diag_update_method_adiis, do_method_gpw, plus_u_lowdin, plus_u_mulliken, plus_u_tensorial, &
        rel_x2c, sic_none, smear_fermi_dirac, smear_gaussian, smear_mp, smear_mv, soc_method_gth, &
        soc_method_none, soc_method_x2c
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_val_get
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
                                              bloch_matrices_from_orbital_basis,&
                                              density_matrix_rs_from_bloch_matrices,&
                                              forces_from_relaxed_density_matrix_kp,&
                                              orbital_basis_matrices_create,&
                                              orbital_basis_matrices_release,&
                                              relaxed_density_matrix_kp_from_z_vector
   USE mathconstants,                   ONLY: gaussi,&
                                              z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_kpp1_env_types,               ONLY: kpp1_release,&
                                              qs_kpp1_env_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_scf_types,                    ONLY: general_diag_method_nr,&
                                              qs_scf_env_type
   USE scf_control_types,               ONLY: scf_control_type
   USE smearing_utils,                  ONLY: Smearkp
   USE soc_pseudopotential_methods,     ONLY: V_SOC_xyz_from_pseudopotential
   USE soc_pseudopotential_utils,       ONLY: add_cfm_submat,&
                                              cfm_add_on_diag,&
                                              create_cfm_double,&
                                              get_cfm_submat
   USE soc_spinor_output,               ONLY: add_spin_texture_of_local_coefficients,&
                                              write_spinor_cubes
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'soc_total_energy'

   PUBLIC :: abort_if_soc_settings_not_implemented, add_spin_orbit_energy_and_forces, &
             spinor_density_matrix_in_scf_step, spinors_of_scf_orbitals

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

      ! all n_AO SCF orbitals C_μn(k) and orbital energies ε_n(k), the basis of the spinors
      CALL kpoints_with_all_scf_orbitals(qs_env, kpoints)

      IF (.NOT. dft_control%soc_self_consistent) THEN

         ! spinors once, after the SCF without spin-orbit coupling
         !
         !      E = E^DFT + ΔE^SO,
         !      ΔE^SO = Σ_k w_k [ Σ_j f̃_j(k) ε̃_j(k) - 2 Σ_n f_n(k) ε_n(k) ] - T S̃ + T S
         !
         !    forces: -dE^DFT/dR_A from qs_force, -dΔE^SO/dR_A with the Z-vector equation
         !
         CALL perturbative_spin_orbit_energy_and_forces(qs_env, kpoints, calc_forces)

      ELSE

         ! spinors in every SCF step (spinor_density_matrix_in_scf_step), the total energy has
         !
         !      ⟨V^SO⟩ = Σ_k w_k Σ_j f̃_j(k) Σ_nσ,n'σ' C*_nσ,j(k) [ h_nσ,n'σ'(k)
         !                                    - ε_n(k) δ_nn' δ_σσ' ] C_n'σ',j(k)
         !
         !    forces: qs_force with the energy-weighted density matrix of the spinors, plus the
         !    forces of L^α_μν(R); no Z-vector equation
         !
         CALL self_consistent_spin_orbit_forces(qs_env, kpoints, calc_forces)

      END IF

      ! Γ-only SCF: kpoints was created by kpoints_with_all_scf_orbitals
      IF (.NOT. do_kpoints) CALL kpoint_release(kpoints)

      CALL timestop(handle)

   END SUBROUTINE add_spin_orbit_energy_and_forces

! **************************************************************************************************
!> \brief DFT%SOC without SELF_CONSISTENT: adds the spin-orbit coupling energy ΔE^SO to the total energy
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
!>        With SCF%SMEAR the occupations f̃_j(k) change with the spinor energies, but at a fixed
!>        number of electrons the free energy of the spinors changes only through the spinor
!>        energies, d[Σ_k w_k Σ_j f̃_j ε̃_j - T S̃] = Σ_k w_k Σ_j f̃_j dε̃_j (Mermin), and the same
!>        for the SCF orbitals; the change of f_n(k) with the SCF potential is in the Z-vector
!>        equation.
!>
!> \param qs_env ...
!> \param kpoints k points with all orbitals C_μn(k) and orbital energies ε_n(k) of the SCF
!> \param calc_forces ...
! **************************************************************************************************
   SUBROUTINE perturbative_spin_orbit_energy_and_forces(qs_env, kpoints, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      LOGICAL, INTENT(IN)                                :: calc_forces

      LOGICAL :: ignore_z_vector_convergence_failure, z_vector_converged
      REAL(KIND=dp)                                      :: spinor_entropy_term
      REAL(KIND=dp), ALLOCATABLE                         :: spinor_energies(:, :), &
                                                            spinor_occupations(:, :)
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
      CALL occupations_of_spinors(qs_env, kpoints, spinor_energies, spinor_occupations, &
                                  spinor_entropy_term)

      ! 2. spin-orbit coupling energy; energy%kTS = -T S of the SCF orbitals
      !
      !      ΔE^SO = Σ_k w_k [ Σ_j f̃_j(k) ε̃_j(k) - 2 Σ_n f_n(k) ε_n(k) ] - T S̃ + T S
      !
      CALL get_qs_env(qs_env, energy=energy)
      energy%soc = band_energy_change_of_spinors(kpoints, spinor_energies, spinor_occupations) + &
                   spinor_entropy_term - energy%kTS
      energy%total = energy%total + energy%soc
      CALL print_spinor_energies(qs_env, kpoints, spinor_energies, spinor_occupations)
      CALL write_spinor_cubes(qs_env, kpoints, spinor_coeff, spinor_energies)

      IF (calc_forces) THEN

         ! 3. unrelaxed density matrix P⁰ and unrelaxed energy-weighted density matrix W⁰ of ΔE^SO:
         !    spin-traced density matrix of the spinors minus density matrix of the SCF
         !
         !      P⁰_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k)         C_nσ,j(k) C*_n'σ,j(k) - δ_nn' f_n(k)
         !      W⁰_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k) ε̃_j(k) C_nσ,j(k) C*_n'σ,j(k) - δ_nn' f_n(k) ε_n(k)
         !
         CALL unrelaxed_density_matrices_of_spinors(qs_env, kpoints, spinor_coeff, &
                                                    spinor_energies, spinor_occupations, &
                                                    unrelaxed_density_matrix, &
                                                    unrelaxed_energy_weighted_density_matrix)

         ! 4. Z-vector equation (i occupied, a empty SCF orbitals; with SCF%SMEAR all pairs of
         !    orbitals with different occupations): response Z_nn'(k) of the SCF orbitals to P⁰,
         !    relaxed density matrix P and relaxed energy-weighted density matrix W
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
                                                      energy_weighted_density_matrix, &
                                                      z_vector_converged)
         IF (.NOT. z_vector_converged) THEN
            CALL section_vals_val_get(qs_env%input, &
                                      "DFT%SOC%IGNORE_Z_VECTOR_CONVERGENCE_FAILURE", &
                                      l_val=ignore_z_vector_convergence_failure)
            IF (ignore_z_vector_convergence_failure) THEN
               CALL cp_warn(__LOCATION__, "The Z-vector equation of DFT%SOC is not converged: "// &
                            "forces and stress are not reliable.")
            ELSE
               CALL cp_abort(__LOCATION__, "The Z-vector equation of DFT%SOC is not converged, "// &
                             "so forces and stress would be wrong. Check that the SCF is "// &
                             "converged tightly and that the system has a band gap. "// &
                             "DFT%SOC%IGNORE_Z_VECTOR_CONVERGENCE_FAILURE continues anyway.")
            END IF
         END IF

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
         CALL add_spin_orbit_pseudopotential_forces(qs_env, kpoints, spinor_coeff, &
                                                    spinor_occupations)

         CALL orbital_basis_matrices_release(unrelaxed_density_matrix)
         CALL orbital_basis_matrices_release(unrelaxed_energy_weighted_density_matrix)
         CALL orbital_basis_matrices_release(relaxed_density_matrix)
         CALL orbital_basis_matrices_release(energy_weighted_density_matrix)
      END IF
      CALL spinor_coefficients_release(spinor_coeff)

   END SUBROUTINE perturbative_spin_orbit_energy_and_forces

! **************************************************************************************************
!> \brief DFT%SOC%SELF_CONSISTENT after the SCF: the density matrix of the SCF is the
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
      REAL(KIND=dp)                                      :: spinor_entropy_term
      REAL(KIND=dp), ALLOCATABLE                         :: spinor_energies(:, :), &
                                                            spinor_occupations(:, :)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: spinor_coeff
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: energy_weighted_density_matrix
      TYPE(cp_fm_type), ALLOCATABLE :: energy_weighted_density_matrix_k(:, :, :)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER :: energy_weighted_density_matrix_rs, matrix_w
      TYPE(dft_control_type), POINTER                    :: dft_control

      ! 1. spinors of the converged SCF, the same as in the last SCF step
      !
      !      Σ_n'σ' h_nσ,n'σ'(k) C_n'σ',j(k) = ε̃_j(k) C_nσ,j(k)
      !
      CALL spinors_of_scf_orbitals(qs_env, kpoints, spinor_coeff, spinor_energies)
      CALL occupations_of_spinors(qs_env, kpoints, spinor_energies, spinor_occupations, &
                                  spinor_entropy_term)
      CALL print_spinor_energies(qs_env, kpoints, spinor_energies, spinor_occupations)
      CALL write_spinor_cubes(qs_env, kpoints, spinor_coeff, spinor_energies)

      IF (calc_forces) THEN

         ! 2. energy-weighted density matrix of the spinors for the overlap forces of qs_force
         !
         !      W_μν(R)  = 2 Σ_k w_k Re[ e^{-ik·R} Σ_nn' C_μn(k) Ỹ_nn'(k) C*_νn'(k) ]
         !      Ỹ_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k) ε̃_j(k) C_nσ,j(k) C*_n'σ,j(k)
         !
         CALL get_qs_env(qs_env, matrix_w_kp=matrix_w, dft_control=dft_control)
         CALL orbital_basis_matrices_create(qs_env, kpoints, energy_weighted_density_matrix)
         CALL half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, spinor_occupations, &
                                                       energy_weighted_density_matrix(:, 1), &
                                                       spinor_energies)
         CALL bloch_matrices_from_orbital_basis(kpoints, energy_weighted_density_matrix, &
                                                energy_weighted_density_matrix_k)
         CALL orbital_basis_matrices_release(energy_weighted_density_matrix)
         CALL density_matrix_rs_from_bloch_matrices(qs_env, kpoints, &
                                                    energy_weighted_density_matrix_k, &
                                                    energy_weighted_density_matrix_rs)
         CALL cp_fm_release(energy_weighted_density_matrix_k)
         DO i_img = 1, dft_control%nimages
            CALL dbcsr_copy(matrix_w(1, i_img)%matrix, &
                            energy_weighted_density_matrix_rs(1, i_img)%matrix)
         END DO
         CALL dbcsr_deallocate_matrix_set(energy_weighted_density_matrix_rs)

         ! 3. forces of the spin-orbit part of the pseudopotentials
         !
         !      Σ_α Σ_R Σ_μν p^α_μν(R) ∂L^α_μν(R)/∂R_A
         !
         CALL add_spin_orbit_pseudopotential_forces(qs_env, kpoints, spinor_coeff, &
                                                    spinor_occupations)
      END IF
      CALL spinor_coefficients_release(spinor_coeff)

   END SUBROUTINE self_consistent_spin_orbit_forces

! **************************************************************************************************
!> \brief DFT%SOC%SELF_CONSISTENT in every SCF step, after the diagonalisation and before the
!>        density mixing: the spin-traced density matrix of the spinors replaces the density matrix
!>        of the SCF orbitals, and with SCF%SMEAR the entropy term -T S̃ of the spinors replaces
!>        the one of the SCF orbitals in energy%kTS. Only for spin-restricted, non-magnetic
!>        systems: time-reversal symmetry cancels the spin magnetisation of the spinors between k
!>        and -k, so E_xc depends on the spin-traced electron density only.
!> \param qs_env ...
!> \param scf_env ...
! **************************************************************************************************
   SUBROUTINE spinor_density_matrix_in_scf_step(qs_env, scf_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'spinor_density_matrix_in_scf_step'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: diagonal(:)
      INTEGER                                            :: handle, i_img, ikp, ikp_local, n_ao, nkp
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: do_kpoints
      REAL(KIND=dp), ALLOCATABLE                         :: spinor_energies(:, :), &
                                                            spinor_occupations(:, :)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, wkp
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: spinor_coeff
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: density_matrix
      TYPE(cp_fm_type), ALLOCATABLE                      :: density_matrix_k(:, :, :)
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
         CALL cp_abort(__LOCATION__, "DFT%SOC%SELF_CONSISTENT needs SCF%DIAGONALIZATION "// &
                       "with ALGORITHM STANDARD: remove the &OT section and other ALGORITHM "// &
                       "values.")
      END IF
      IF (scf_control%diagonalization%update_method == diag_update_method_adiis) THEN
         CALL cp_abort(__LOCATION__, "DFT%SOC%SELF_CONSISTENT does not work with "// &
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
      CALL occupations_of_spinors(qs_env, kpoints, spinor_energies, spinor_occupations, energy%kTS)

      ! 2. spin-traced density matrix of the spinors, the input of the density mixing
      !
      !      Y_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k) C_nσ,j(k) C*_n'σ,j(k)
      !      P_μν(k)  = 2 Σ_nn' C_μn(k) Y_nn'(k) C*_νn'(k)
      !      P_μν(R)  = Σ_k w_k Re[ e^{-ik·R} P_μν(k) ]
      !
      CALL orbital_basis_matrices_create(qs_env, kpoints, density_matrix)
      CALL half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, spinor_occupations, &
                                                    density_matrix(:, 1))
      CALL bloch_matrices_from_orbital_basis(kpoints, density_matrix, density_matrix_k)
      CALL density_matrix_rs_from_bloch_matrices(qs_env, kpoints, density_matrix_k, &
                                                 density_matrix_rs)
      DO i_img = 1, dft_control%nimages
         CALL dbcsr_copy(scf_env%p_mix_new(1, i_img)%matrix, density_matrix_rs(1, i_img)%matrix)
      END DO
      CALL cp_fm_release(density_matrix_k)
      CALL dbcsr_deallocate_matrix_set(density_matrix_rs)

      ! 3. expectation value of the spin-orbit coupling; every Kohn-Sham build adds it to the
      !    total energy
      !
      !      ⟨V^SO⟩ = Σ_k w_k Σ_j f̃_j(k) Σ_nσ,n'σ' C*_nσ,j(k) [ h_nσ,n'σ'(k)
      !                                    - ε_n(k) δ_nn' δ_σσ' ] C_n'σ',j(k)
      !             = Σ_k w_k [ Σ_j f̃_j(k) ε̃_j(k) - 2 Σ_n ε_n(k) Y_nn(k) ]
      !
      CALL get_mo_set(mos(1), nao=n_ao)
      CALL get_kpoint_info(kpoints, nkp=nkp, kp_range=kp_range, wkp=wkp)
      ALLOCATE (diagonal(n_ao))
      energy%soc = 0.0_dp
      DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
         ikp = kp_range(1) + ikp_local - 1
         eigenvalues => kpoints%kp_env(ikp_local)%mos(1)%eigenvalues
         ! orbitals removed by the canonical orthogonalisation have Y_nn(k) = 0
         CALL cp_cfm_get_diag(density_matrix(ikp_local, 1), diagonal)
         IF (kpoints%para_env_kp%mepos /= 0) CYCLE
         energy%soc = energy%soc - &
                      2.0_dp*wkp(ikp)*SUM(REAL(diagonal, dp)*eigenvalues(1:n_ao), &
                                          MASK=eigenvalues(1:n_ao) < set_removed_eigval_to)
      END DO
      CALL para_env%sum(energy%soc)
      DO ikp = 1, nkp
         energy%soc = energy%soc + wkp(ikp)*SUM(spinor_occupations(:, ikp)*spinor_energies(:, ikp))
      END DO

      DEALLOCATE (diagonal)
      CALL orbital_basis_matrices_release(density_matrix)
      CALL spinor_coefficients_release(spinor_coeff)
      IF (.NOT. do_kpoints) CALL kpoint_release(kpoints)

      CALL timestop(handle)

   END SUBROUTINE spinor_density_matrix_in_scf_step

! **************************************************************************************************
!> \brief Aborts if DFT%SOC is combined with a setting it is not implemented for: WF_CORRELATION,
!>        UKS/ROKS, an odd number of electrons, GAPW or GAPW_XC with SELF_CONSISTENT, METHOD X2C
!>        without RELATIVISTIC%METHOD X2C and with forces, hybrid functionals, forces with meta-GGA functionals, k
!>        points reduced by spatial symmetry, real orbitals at k points. Forces with SCF%SMEAR: the
!>        Z-vector equation stops for smearing methods other than Fermi-Dirac.
!> \param qs_env ...
!> \param calc_forces ...
! **************************************************************************************************
   SUBROUTINE abort_if_soc_settings_not_implemented(qs_env, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: calc_forces

      INTEGER                                            :: ikind, nelectron, nkind
      INTEGER, DIMENSION(:), POINTER                     :: orbitals
      LOGICAL                                            :: do_hfx, do_kpoints
      TYPE(all_potential_type), POINTER                  :: all_potential
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(pw_r3d_rs_type), POINTER                      :: rho_nlcc
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(scf_control_type), POINTER                    :: scf_control

      NULLIFY (dft_control, kpoints, mos, orbitals, qs_kind_set, rho_nlcc, scf_control)
      CALL get_qs_env(qs_env, dft_control=dft_control, scf_control=scf_control, mos=mos, &
                      do_kpoints=do_kpoints, kpoints=kpoints, rho_nlcc=rho_nlcc)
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
      IF ((dft_control%qs_control%gapw .OR. dft_control%qs_control%gapw_xc) .AND. &
          dft_control%soc_self_consistent) THEN
         CALL cp_abort(__LOCATION__, "DFT%SOC%SELF_CONSISTENT is not implemented with "// &
                       "GAPW or GAPW_XC. Use SELF_CONSISTENT F.")
      END IF
      ! METHOD GTH: only the atoms with a pseudopotential contribute; METHOD X2C: the spin-orbit
      ! matrices come from the decoupling of the X2C Hamiltonian, which needs RELATIVISTIC%METHOD
      ! X2C (X2C itself aborts for atoms with a pseudopotential)
      SELECT CASE (dft_control%soc_method)
      CASE (soc_method_gth)
         IF (qs_env%rel_control%rel_method == rel_x2c) THEN
            CALL cp_abort(__LOCATION__, "RELATIVISTIC%METHOD X2C has only all-electron atoms, "// &
                          "which have no GTH spin-orbit coupling: use DFT%SOC%METHOD X2C.")
         END IF
         CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, nkind=nkind)
         DO ikind = 1, nkind
            CALL get_qs_kind(qs_kind_set(ikind), all_potential=all_potential)
            IF (ASSOCIATED(all_potential)) THEN
               CALL cp_warn(__LOCATION__, "DFT%SOC%METHOD GTH: atoms with an all-electron "// &
                            "potential get no spin-orbit coupling.")
               EXIT
            END IF
         END DO
      CASE (soc_method_x2c)
         IF (calc_forces) THEN
            CALL cp_abort(__LOCATION__, "Forces and stress of the spin-orbit coupling energy "// &
                          "are not implemented with DFT%SOC%METHOD X2C.")
         END IF
      CASE DEFAULT
         CPABORT("unknown DFT%SOC%METHOD")
      END SELECT
      IF (do_hfx) THEN
         ! the exchange of the spinors and its response come from the k-point RI-RS HFX
         ! (hfx_ri_rs_kp); DFT%XC%HF%RI_RS without DFT%KPOINTS sets do_hfx_ri_rs_gamma instead
         IF (.NOT. qs_env%x_data(1, 1)%do_hfx_ri_rs) THEN
            CALL cp_abort(__LOCATION__, "DFT%SOC with hybrid functionals (DFT%XC%HF) is "// &
                          "implemented only with DFT%XC%HF%RI_RS and DFT%KPOINTS")
         END IF
         ! the exchange of spinors needs all four spin blocks of their density matrix, also
         ! without magnetisation: the spin-traced density matrix is not enough
         IF (dft_control%soc_self_consistent) THEN
            CALL cp_abort(__LOCATION__, "DFT%SOC%SELF_CONSISTENT is not implemented with "// &
                          "hybrid functionals (DFT%XC%HF).")
         END IF
      END IF
      ! energy terms and potentials for which the forces of DFT%SOC are neither implemented in
      ! the Z-vector equation nor tested
      IF (dft_control%dft_plus_u .AND. dft_control%soc_self_consistent) THEN
         CALL cp_abort(__LOCATION__, "DFT%SOC%SELF_CONSISTENT is not implemented with "// &
                       "DFT+U: the Hubbard energy would need the on-site occupations of the "// &
                       "spinors including their spin-off-diagonal blocks.")
      END IF
      IF (dft_control%dft_plus_u) THEN
         ! LÖWDIN and TENSORIAL: the on-site occupations and potentials enter the spinors, the
         ! Z-vector equation and the forces through the Bloch projectors of the k-point SCF;
         ! MULLIKEN: through the on-site blocks of P_μν(R) and S_μν(R)
         SELECT CASE (dft_control%plus_u_method_id)
         CASE (plus_u_lowdin, plus_u_tensorial)
            IF (.NOT. do_kpoints) THEN
               CALL cp_abort(__LOCATION__, "DFT%SOC with DFT+U%METHOD LOWDIN or TENSORIAL needs "// &
                             "the k-point SCF: for the Γ point use KPOINTS%SCHEME GAMMA with "// &
                             "KPOINTS%WAVEFUNCTIONS COMPLEX, or DFT+U%METHOD MULLIKEN.")
            END IF
         CASE (plus_u_mulliken)
            CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set)
            DO ikind = 1, SIZE(qs_kind_set)
               CALL get_qs_kind(qs_kind_set(ikind), orbitals=orbitals)
               IF (ASSOCIATED(orbitals)) THEN
                  CALL cp_abort(__LOCATION__, "DFT%SOC is not implemented with "// &
                                "KIND%DFT_PLUS_U%ENFORCE_OCCUPATION.")
               END IF
            END DO
         CASE DEFAULT
            CALL cp_abort(__LOCATION__, "DFT%SOC with DFT+U is implemented for "// &
                          "DFT+U%METHOD LOWDIN, TENSORIAL and MULLIKEN.")
         END SELECT
      END IF
      IF (dft_control%do_admm) CPABORT("DFT%SOC is not implemented with ADMM")
      IF (dft_control%do_sccs) CPABORT("DFT%SOC is not implemented with DFT%SCCS")
      IF (dft_control%sic_method_id /= sic_none) CPABORT("DFT%SOC is not implemented with DFT%SIC")
      IF (ASSOCIATED(rho_nlcc)) THEN
         IF (dft_control%qs_control%method_id /= do_method_gpw .OR. dft_control%use_kinetic_energy_density) THEN
            CPABORT("DFT%SOC with NLCC requires GPW and LDA or GGA")
         END IF
      END IF
      IF (dft_control%apply_efield .OR. dft_control%apply_efield_field .OR. &
          dft_control%apply_vector_potential .OR. dft_control%apply_period_efield .OR. &
          dft_control%apply_external_potential .OR. dft_control%apply_embed_pot) THEN
         CPABORT("DFT%SOC is not implemented with external fields or potentials")
      END IF
      IF (dft_control%correct_surf_dip .OR. dft_control%correct_el_density_dip) THEN
         CPABORT("DFT%SOC is not implemented with the surface dipole correction")
      END IF
      IF (dft_control%qs_control%cdft .OR. dft_control%qs_control%ddapc_restraint .OR. &
          dft_control%qs_control%mulliken_restraint .OR. dft_control%qs_control%s2_restraint) THEN
         CPABORT("DFT%SOC is not implemented with constraints or restraints on the density")
      END IF
      IF (dft_control%qs_control%semi_empirical .OR. dft_control%qs_control%dftb .OR. &
          dft_control%qs_control%xtb .OR. dft_control%qs_control%ofgpw .OR. &
          dft_control%qs_control%lrigpw .OR. dft_control%qs_control%rigpw .OR. &
          dft_control%qs_control%do_kg) THEN
         CPABORT("DFT%SOC is implemented only for Kohn-Sham DFT with METHOD GPW, GAPW or GAPW_XC")
      END IF
      IF (calc_forces .AND. dft_control%use_kinetic_energy_density) THEN
         CALL cp_abort(__LOCATION__, "Forces and stress of DFT%SOC are not implemented for "// &
                       "meta-GGA functionals: use an LDA or GGA functional.")
      END IF
      IF (scf_control%smear%do_smear) THEN
         SELECT CASE (scf_control%smear%method)
         CASE (smear_fermi_dirac, smear_gaussian, smear_mp, smear_mv)
         CASE DEFAULT
            CALL cp_abort(__LOCATION__, "DFT%SOC with SCF%SMEAR needs SMEAR%METHOD FERMI_DIRAC, "// &
                          "GAUSSIAN, METHFESSEL_PAXTON or MARZARI_VANDERBILT.")
         END SELECT
      END IF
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
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation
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
         CALL get_mo_set(kpoints%kp_env(1)%mos(1), nmo=n_mo)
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
         kp => kpoints%kp_env(1)

         CALL ao_matrix_on_all_ranks_create(kpoints, fm_mo)
         CALL get_mo_set(mos(1), nmo=n_mo, mo_coeff=mo_coeff, eigenvalues=eigenvalues, &
                         occupation_numbers=occupation)
         ! occupations of the SCF (with SCF%SMEAR fractional); orbitals beyond n_mo are empty
         kp%mos(1)%occupation_numbers(:) = 0.0_dp
         kp%mos(1)%occupation_numbers(1:n_mo) = occupation(1:n_mo)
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
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group); rows 1..n_AO and
!>        n_AO+1..2n_AO are the two spin blocks (Cartesian spin directions: soc_spinor_output).
!>        If absent, C_nσ,j(k) of each k point is released once its spin texture is computed.
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points
!> \param spin_texture ⟨σ_α⟩_j(k), indexed (α, j, k) for all k points
! **************************************************************************************************
   SUBROUTINE spinors_of_scf_orbitals(qs_env, kpoints, spinor_coeff, spinor_energies, spin_texture)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT), OPTIONAL                           :: spinor_coeff
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: spinor_energies(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: spin_texture(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'spinors_of_scf_orbitals'

      INTEGER                                            :: handle, i_col, i_dim, i_row, ikp, &
                                                            ikp_local, n_ao, ncol_local, nkp, &
                                                            nkp_local, nrow_local
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE                         :: spinor_energies_k(:)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues
      TYPE(cp_cfm_type)                                  :: hamiltonian, spinor_coeff_k
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: soc_matrix_mo
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: soc_matrix_rs
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control)
      CALL get_kpoint_info(kpoints, nkp=nkp, kp_range=kp_range)
      nkp_local = kp_range(2) - kp_range(1) + 1
      n_ao = kpoints%kp_env(1)%mos(1)%nao

      ! 1. spin-orbit matrices L^α_μν(R) of the pseudopotentials (METHOD GTH) or of the X2C
      !    Hamiltonian (METHOD X2C, computed with the X2C Hamiltonian and stored in rel_control), in
      !    the basis of the SCF orbitals
      !
      !      -i M^α_nn'(k) = Σ_μν C*_μn(k) [ Σ_R e^{ik·R} L^α_μν(R) ] C_νn'(k)
      !
      NULLIFY (soc_matrix_rs)
      SELECT CASE (dft_control%soc_method)
      CASE (soc_method_gth)
         CALL V_SOC_xyz_from_pseudopotential(qs_env, soc_matrix_rs)
      CASE (soc_method_x2c)
         soc_matrix_rs => qs_env%rel_control%x2c_spin_orbit_matrices
      CASE DEFAULT
         CPABORT("unknown DFT%SOC%METHOD")
      END SELECT
      ALLOCATE (soc_matrix_mo(nkp_local, 3))
      DO i_dim = 1, 3
         DO ikp_local = 1, nkp_local
            CALL cp_cfm_create(soc_matrix_mo(ikp_local, i_dim), &
                               kpoints%kp_env(ikp_local)%pmat(1, 1)%matrix_struct)
         END DO
         CALL ao_matrix_rs_in_orbital_basis(qs_env, kpoints, soc_matrix_rs, i_dim, 1, &
                                            soc_matrix_mo(:, i_dim))
      END DO
      IF (dft_control%soc_method == soc_method_gth) CALL dbcsr_deallocate_matrix_set(soc_matrix_rs)

      ! 2. spinor Hamiltonian and its eigenvectors
      !
      !      h_n↑,n'↑(k) = ε_n(k) δ_nn' + M^z_nn'(k),      h_n↑,n'↓(k) = M^x_nn'(k) + i M^y_nn'(k)
      !      h_n↓,n'↓(k) = ε_n(k) δ_nn' - M^z_nn'(k),      h_n↓,n'↑(k) = M^x_nn'(k) - i M^y_nn'(k)
      !
      !      Σ_n'σ' h_nσ,n'σ'(k) C_n'σ',j(k) = ε̃_j(k) C_nσ,j(k)
      !
      ALLOCATE (spinor_energies(2*n_ao, nkp), spinor_energies_k(2*n_ao))
      spinor_energies(:, :) = 0.0_dp
      IF (PRESENT(spinor_coeff)) ALLOCATE (spinor_coeff(nkp_local))
      IF (PRESENT(spin_texture)) THEN
         ALLOCATE (spin_texture(3, 2*n_ao, nkp))
         spin_texture(:, :, :) = 0.0_dp
      END IF
      DO ikp_local = 1, nkp_local
         ikp = kp_range(1) + ikp_local - 1
         kp => kpoints%kp_env(ikp_local)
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
         CALL create_cfm_double(spinor_coeff_k, cfm_orig=soc_matrix_mo(ikp_local, 1))
         CALL cfm_add_on_diag(hamiltonian, [eigenvalues(1:n_ao), eigenvalues(1:n_ao)])
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 3), 1, 1, gaussi)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 3), n_ao + 1, n_ao + 1, -gaussi)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 1), 1, n_ao + 1, gaussi)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 2), 1, n_ao + 1, -z_one)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 1), n_ao + 1, 1, gaussi)
         CALL add_cfm_submat(hamiltonian, soc_matrix_mo(ikp_local, 2), n_ao + 1, 1, z_one)
         CALL cp_cfm_heevd(hamiltonian, spinor_coeff_k, spinor_energies_k)
         ! every rank of the k-point group has ε̃_j(k): one of them gives it to all k-point groups
         IF (kpoints%para_env_kp%mepos == 0) spinor_energies(:, ikp) = spinor_energies_k
         CALL cp_cfm_release(hamiltonian)
         IF (PRESENT(spin_texture)) THEN
            CALL add_spin_texture_of_local_coefficients(spinor_coeff_k, kp%pmat(1, 1)%matrix_struct, &
                                                        spin_texture(:, :, ikp))
         END IF
         IF (PRESENT(spinor_coeff)) THEN
            spinor_coeff(ikp_local) = spinor_coeff_k
         ELSE
            CALL cp_cfm_release(spinor_coeff_k)
         END IF
         DO i_dim = 1, 3
            CALL cp_cfm_release(soc_matrix_mo(ikp_local, i_dim))
         END DO
      END DO
      CALL kpoints%para_env%sum(spinor_energies)
      ! every rank added the local matrix elements of its k points
      IF (PRESENT(spin_texture)) CALL kpoints%para_env%sum(spin_texture)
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
!> \brief Occupations f̃_j(k) ∈ [0, 1] of the spinors and their entropy term -T S̃. Without
!>        SCF%SMEAR the N_el lowest spinors of every k point are occupied and -T S̃ = 0. With
!>        SCF%SMEAR, f̃_j(k) is the smearing function of the SCF at ε̃_j(k) with one chemical
!>        potential for all k points, Σ_k w_k Σ_j f̃_j(k) = N_el; occupations below machine
!>        precision are set to zero.
!> \param qs_env ...
!> \param kpoints ...
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
!> \param spinor_occupations f̃_j(k), indexed (j, k) for all k points of the SCF
!> \param spinor_entropy_term -T S̃
! **************************************************************************************************
   SUBROUTINE occupations_of_spinors(qs_env, kpoints, spinor_energies, spinor_occupations, &
                                     spinor_entropy_term)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: spinor_occupations(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: spinor_entropy_term

      INTEGER                                            :: nelectron
      REAL(KIND=dp)                                      :: chemical_potential, width
      REAL(KIND=dp), ALLOCATABLE                         :: occupations(:, :, :)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL get_qs_env(qs_env, mos=mos, scf_control=scf_control)
      CALL get_mo_set(mos(1), nelectron=nelectron)
      ALLOCATE (spinor_occupations, MOLD=spinor_energies)
      spinor_occupations(:, :) = 0.0_dp
      spinor_entropy_term = 0.0_dp
      IF (.NOT. scf_control%smear%do_smear) THEN
         spinor_occupations(1:nelectron, :) = 1.0_dp
         RETURN
      END IF

      CALL get_kpoint_info(kpoints, wkp=wkp)
      IF (scf_control%smear%method == smear_fermi_dirac) THEN
         width = scf_control%smear%electronic_temperature
      ELSE
         width = scf_control%smear%smearing_width
      END IF
      ALLOCATE (occupations(SIZE(spinor_energies, 1), SIZE(spinor_energies, 2), 1))
      CALL Smearkp(occupations, chemical_potential, spinor_entropy_term, &
                   RESHAPE(spinor_energies, SHAPE(occupations)), REAL(nelectron, KIND=dp), wkp, &
                   width, 1.0_dp, scf_control%smear%method)
      spinor_occupations(:, :) = MERGE(occupations(:, :, 1), 0.0_dp, &
                                       ABS(occupations(:, :, 1)) >= EPSILON(1.0_dp))

   END SUBROUTINE occupations_of_spinors

! **************************************************************************************************
!> \brief Σ_k w_k [ Σ_j f̃_j(k) ε̃_j(k) - 2 Σ_n f_n(k) ε_n(k) ]
!> \param kpoints k points with the orbital energies ε_n(k) and occupations 2 f_n(k) of the SCF
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
!> \param spinor_occupations f̃_j(k), indexed (j, k) for all k points of the SCF
!> \return ...
! **************************************************************************************************
   FUNCTION band_energy_change_of_spinors(kpoints, spinor_energies, &
                                          spinor_occupations) RESULT(band_energy_change)
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :), &
                                                            spinor_occupations(:, :)
      REAL(KIND=dp)                                      :: band_energy_change

      INTEGER                                            :: ikp, ikp_local
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      TYPE(mo_set_type), POINTER                         :: mo_set

      CALL get_kpoint_info(kpoints, kp_range=kp_range, wkp=wkp)
      band_energy_change = 0.0_dp
      ! every rank of the k-point group has ε_n(k): one of them adds the k point; orbitals removed
      ! by the canonical orthogonalisation are empty
      IF (kpoints%para_env_kp%mepos == 0) THEN
         DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
            ikp = kp_range(1) + ikp_local - 1
            mo_set => kpoints%kp_env(ikp_local)%mos(1)
            band_energy_change = band_energy_change + wkp(ikp)* &
                                 (SUM(spinor_occupations(:, ikp)*spinor_energies(:, ikp)) - &
                                  SUM(mo_set%occupation_numbers*mo_set%eigenvalues, &
                                      MASK=mo_set%occupation_numbers > 0.0_dp))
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
!> \param spinor_occupations f̃_j(k), indexed (j, k) for all k points of the SCF
! **************************************************************************************************
   SUBROUTINE print_spinor_energies(qs_env, kpoints, spinor_energies, spinor_occupations)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :), &
                                                            spinor_occupations(:, :)

      INTEGER                                            :: ikind, ikp, iw, j, n_ao, nelectron, nkp, &
                                                            u
      LOGICAL                                            :: upf_soc
      REAL(KIND=dp)                                      :: direct_gap, indirect_gap
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), POINTER                        :: qs_kind_set(:)
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL get_qs_env(qs_env, dft_control=dft_control, energy=energy, mos=mos, &
                      scf_control=scf_control, qs_kind_set=qs_kind_set)
      CALL get_mo_set(mos(1), nao=n_ao, nelectron=nelectron)
      CALL get_kpoint_info(kpoints, nkp=nkp, xkp=xkp)

      direct_gap = MINVAL(spinor_energies(nelectron + 1, :) - spinor_energies(nelectron, :))
      indirect_gap = MINVAL(spinor_energies(nelectron + 1, :)) - &
                     MAXVAL(spinor_energies(nelectron, :))
      u = cp_logger_get_default_io_unit()
      IF (u > 0) THEN
         SELECT CASE (dft_control%soc_method)
         CASE (soc_method_gth)
            upf_soc = .FALSE.
            DO ikind = 1, SIZE(qs_kind_set)
               IF (.NOT. ASSOCIATED(qs_kind_set(ikind)%sgp_potential)) CYCLE
               IF (ALLOCATED(qs_kind_set(ikind)%sgp_potential%upf_data)) THEN
                  upf_soc = upf_soc .OR. qs_kind_set(ikind)%sgp_potential%upf_data%has_so
               END IF
            END DO
            IF (upf_soc .AND. has_grpp(qs_kind_set)) THEN
               WRITE (u, '(/,T2,A)') 'SOC| Spin-orbit coupling including NC UPF projectors and explicit GRPP channels'
            ELSE IF (upf_soc) THEN
               WRITE (u, '(/,T2,A)') 'SOC| Spin-orbit coupling including fully relativistic NC UPF projectors'
            ELSE IF (has_grpp(qs_kind_set)) THEN
               WRITE (u, '(/,T2,A)') 'SOC| Spin-orbit coupling including explicit GRPP channels'
            ELSE
               WRITE (u, '(/,T2,A)') 'SOC| Spin-orbit coupling of the GTH pseudopotentials, Hartwigsen et al. 1998'
            END IF
         CASE (soc_method_x2c)
            WRITE (u, '(/,T2,A)') &
               'SOC| Spin-orbit coupling of X2C, two-electron terms of Boettger 2000'
         CASE DEFAULT
            CPABORT("unknown DFT%SOC%METHOD")
         END SELECT
         WRITE (u, '(T2,A,T80,L1)') 'SOC| Self-consistent', dft_control%soc_self_consistent
         WRITE (u, '(T2,A,T71,I10)') 'SOC| Number of k points', nkp
         WRITE (u, '(T2,A,T71,I10)') 'SOC| Number of spinors per k point', 2*n_ao
         IF (scf_control%smear%do_smear) THEN
            WRITE (u, '(T2,A,T71,I10)') 'SOC| Number of electrons, occupations from SCF%SMEAR', &
               nelectron
         ELSE
            WRITE (u, '(T2,A,T71,I10)') 'SOC| Number of occupied spinors per k point', nelectron
         END IF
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
                  MERGE('occupied', 'empty   ', spinor_occupations(j, ikp) >= 0.5_dp), &
                  spinor_energies(j, ikp)*evolt
            END DO
         END DO
      END IF
      CALL cp_print_key_finished_output(iw, logger, qs_env%input, "DFT%SOC%PRINT%SPINOR_ENERGIES")
      IF (indirect_gap <= 0.0_dp .AND. .NOT. scf_control%smear%do_smear) THEN
         CALL cp_warn(__LOCATION__, "The highest occupied spinor lies above the lowest empty "// &
                      "spinor: with spin-orbit coupling the system is a metal or semimetal, "// &
                      "and filling the same number of spinors at every k point is not its "// &
                      "ground state. Use SCF%SMEAR for metals.")
      END IF

   END SUBROUTINE print_spinor_energies

! **************************************************************************************************
!> \brief Density matrix of the spinors of one k point in the basis of the SCF orbitals times spin,
!>
!>          𝐃_nσ,n'σ'(k) = Σ_j f̃_j(k) C_nσ,j(k) C*_n'σ',j(k),
!>
!>        or, with spinor_energies, the energy-weighted one,
!>
!>          𝐃̃_nσ,n'σ'(k) = Σ_j f̃_j(k) ε̃_j(k) C_nσ,j(k) C*_n'σ',j(k).
!>
!> \param n_ao number of atomic orbitals
!> \param spinor_coeff_k C_nσ,j(k)
!> \param spinor_occupations_k f̃_j(k) of this k point, zero above the last occupied spinor
!> \param density_matrix_spinor 𝐃_nσ,n'σ'(k) or 𝐃̃_nσ,n'σ'(k), created here
!> \param spinor_energies_k ε̃_j(k) of this k point
! **************************************************************************************************
   SUBROUTINE spinor_density_matrix(n_ao, spinor_coeff_k, spinor_occupations_k, &
                                    density_matrix_spinor, spinor_energies_k)
      INTEGER, INTENT(IN)                                :: n_ao
      TYPE(cp_cfm_type), INTENT(IN)                      :: spinor_coeff_k
      REAL(KIND=dp), INTENT(IN)                          :: spinor_occupations_k(:)
      TYPE(cp_cfm_type), INTENT(OUT)                     :: density_matrix_spinor
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: spinor_energies_k(:)

      INTEGER                                            :: n_occupied
      TYPE(cp_cfm_type)                                  :: weighted_coeff

      ! the spinors are ordered by energy: f̃_j(k) = 0 for j > n_occupied
      n_occupied = FINDLOC(spinor_occupations_k /= 0.0_dp, .TRUE., DIM=1, BACK=.TRUE.)
      CALL cp_cfm_create(density_matrix_spinor, spinor_coeff_k%matrix_struct)
      CALL cp_cfm_create(weighted_coeff, spinor_coeff_k%matrix_struct)
      CALL cp_cfm_to_cfm(spinor_coeff_k, weighted_coeff)
      IF (PRESENT(spinor_energies_k)) THEN
         CALL cp_cfm_column_scale(weighted_coeff, CMPLX(spinor_occupations_k*spinor_energies_k, &
                                                        0.0_dp, KIND=dp))
      ELSE
         CALL cp_cfm_column_scale(weighted_coeff, CMPLX(spinor_occupations_k, 0.0_dp, KIND=dp))
      END IF
      CALL parallel_gemm('N', 'C', 2*n_ao, 2*n_ao, n_occupied, z_one, weighted_coeff, &
                         spinor_coeff_k, z_zero, density_matrix_spinor)
      CALL cp_cfm_release(weighted_coeff)

   END SUBROUTINE spinor_density_matrix

! **************************************************************************************************
!> \brief Half of the spin trace of the density matrix of the spinors,
!>
!>          Y_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k) C_nσ,j(k) C*_n'σ,j(k),
!>
!>        or, with spinor_energies, of the energy-weighted one,
!>
!>          Ỹ_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k) ε̃_j(k) C_nσ,j(k) C*_n'σ,j(k).
!>
!> \param kpoints ...
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param spinor_occupations f̃_j(k), indexed (j, k) for all k points of the SCF
!> \param half_spin_trace Y_nn'(k) or Ỹ_nn'(k), indexed (k point of the k-point group)
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
! **************************************************************************************************
   SUBROUTINE half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, spinor_occupations, &
                                                       half_spin_trace, spinor_energies)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      REAL(KIND=dp), INTENT(IN)                          :: spinor_occupations(:, :)
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT)     :: half_spin_trace
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: spinor_energies(:, :)

      INTEGER                                            :: ikp, ikp_local, n_ao
      INTEGER, DIMENSION(2)                              :: kp_range
      TYPE(cp_cfm_type)                                  :: density_matrix_spinor, spin_block

      CALL get_kpoint_info(kpoints, kp_range=kp_range)
      DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
         ikp = kp_range(1) + ikp_local - 1
         n_ao = kpoints%kp_env(ikp_local)%mos(1)%nao
         IF (PRESENT(spinor_energies)) THEN
            CALL spinor_density_matrix(n_ao, spinor_coeff(ikp_local), spinor_occupations(:, ikp), &
                                       density_matrix_spinor, spinor_energies(:, ikp))
         ELSE
            CALL spinor_density_matrix(n_ao, spinor_coeff(ikp_local), spinor_occupations(:, ikp), &
                                       density_matrix_spinor)
         END IF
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
!>          P⁰_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k)         C_nσ,j(k) C*_n'σ,j(k) - δ_nn' f_n(k)
!>          W⁰_nn'(k) = 1/2 Σ_σ Σ_j f̃_j(k) ε̃_j(k) C_nσ,j(k) C*_n'σ,j(k) - δ_nn' f_n(k) ε_n(k)
!>
!>        with the occupations f_n(k) ∈ [0, 1] of the SCF orbitals.
!>
!> \param qs_env ...
!> \param kpoints k points with the orbital energies ε_n(k) and occupations of the SCF
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param spinor_energies ε̃_j(k), indexed (j, k) for all k points of the SCF
!> \param spinor_occupations f̃_j(k), indexed (j, k) for all k points of the SCF
!> \param unrelaxed_density_matrix P⁰_nn'(k), indexed (k point of the k-point group, 1); created
!>        here
!> \param unrelaxed_energy_weighted_density_matrix W⁰_nn'(k), same indices; created here
! **************************************************************************************************
   SUBROUTINE unrelaxed_density_matrices_of_spinors(qs_env, kpoints, spinor_coeff, &
                                                    spinor_energies, spinor_occupations, &
                                                    unrelaxed_density_matrix, &
                                                    unrelaxed_energy_weighted_density_matrix)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      REAL(KIND=dp), INTENT(IN)                          :: spinor_energies(:, :), &
                                                            spinor_occupations(:, :)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: unrelaxed_density_matrix, &
         unrelaxed_energy_weighted_density_matrix

      INTEGER                                            :: ikp_local
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp), ALLOCATABLE                         :: minus_occupation(:)
      TYPE(mo_set_type), POINTER                         :: mo_set

      CALL orbital_basis_matrices_create(qs_env, kpoints, unrelaxed_density_matrix)
      CALL orbital_basis_matrices_create(qs_env, kpoints, unrelaxed_energy_weighted_density_matrix)
      CALL half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, spinor_occupations, &
                                                    unrelaxed_density_matrix(:, 1))
      CALL half_spin_trace_of_spinor_density_matrix(kpoints, spinor_coeff, spinor_occupations, &
                                                    unrelaxed_energy_weighted_density_matrix(:, 1), &
                                                    spinor_energies)
      CALL get_kpoint_info(kpoints, kp_range=kp_range)
      ALLOCATE (minus_occupation, MOLD=kpoints%kp_env(1)%mos(1)%occupation_numbers)
      DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
         mo_set => kpoints%kp_env(ikp_local)%mos(1)
         ! f_n(k) = 0 for orbitals removed by the canonical orthogonalisation
         minus_occupation(:) = -mo_set%occupation_numbers/mo_set%maxocc
         CALL cfm_add_on_diag(unrelaxed_density_matrix(ikp_local, 1), minus_occupation)
         minus_occupation(:) = MERGE(minus_occupation*mo_set%eigenvalues, 0.0_dp, &
                                     mo_set%occupation_numbers > 0.0_dp)
         CALL cfm_add_on_diag(unrelaxed_energy_weighted_density_matrix(ikp_local, 1), &
                              minus_occupation)
      END DO

   END SUBROUTINE unrelaxed_density_matrices_of_spinors

! **************************************************************************************************
!> \brief Adds the forces Σ_α Σ_R Σ_μν p^α_μν(R) ∂L^α_μν(R)/∂R_A of the spin-orbit part of the
!>        pseudopotentials to the forces of qs_env, and their strain derivative to the virial.
!> \param qs_env ...
!> \param kpoints k points with the orbitals C_μn(k) of the SCF
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param spinor_occupations f̃_j(k), indexed (j, k) for all k points of the SCF
! **************************************************************************************************
   SUBROUTINE add_spin_orbit_pseudopotential_forces(qs_env, kpoints, spinor_coeff, &
                                                    spinor_occupations)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      REAL(KIND=dp), INTENT(IN)                          :: spinor_occupations(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_spin_orbit_pseudopotential_forces'

      INTEGER                                            :: handle, i_dim, i_img, nimages
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: use_virial
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_l, matrix_s, potential_scratch, &
                                                            soc_density_matrix_rs, zero_density
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb, sac_ppl, sap_ppnl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, atomic_kind_set=atomic_kind_set, &
                      particle_set=particle_set, &
                      dft_control=dft_control, matrix_s_kp=matrix_s, sab_orb=sab_orb, &
                      sap_ppnl=sap_ppnl, sac_ppl=sac_ppl, force=force, virial=virial)
      CALL get_kpoint_info(kpoints, cell_to_index=cell_to_index)
      use_virial = virial%pv_availability .AND. (.NOT. virial%pv_numer)
      nimages = dft_control%nimages

      ! 1. p^α_μν(R)
      CALL spin_orbit_density_matrix_rs(qs_env, kpoints, spinor_coeff, spinor_occupations, &
                                        soc_density_matrix_rs)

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
      IF (ASSOCIATED(sap_ppnl)) CALL build_core_ppnl(potential_scratch, zero_density, force, virial, .TRUE., use_virial, 1, &
                                                     qs_kind_set, atomic_kind_set, particle_set, sab_orb, sap_ppnl, &
                                                     dft_control%qs_control%eps_ppnl, nimages=nimages, &
                                                     cell_to_index=cell_to_index, &
                                                     basis_type="ORB", matrix_l=matrix_l, matrix_p_l=soc_density_matrix_rs)
      IF (has_grpp(qs_kind_set)) THEN
         CALL build_core_grpp(matrix_l, soc_density_matrix_rs, force, virial, .TRUE., use_virial, qs_kind_set, &
                              atomic_kind_set, sab_orb, sac_ppl, nimages, cell_to_index, "ORB", .TRUE.)
      END IF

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
!>          Σ_k w_k Σ_j f̃_j(k) dε̃_j(k) = Σ_α Σ_R Σ_μν p^α_μν(R) dL^α_μν(R)
!>
!>        for the stored blocks of L^α_μν(R):
!>
!>          p^α_μν(R)  = f Σ_k w_k Re[ e^{-ik·R} (-i) Σ_nn' C_μn(k) D^α_nn'(k) C*_νn'(k) ],
!>          D^x_nn'(k) = 𝐃_n↑,n'↓(k) + 𝐃_n↓,n'↑(k),
!>          D^y_nn'(k) = i [ 𝐃_n↓,n'↑(k) - 𝐃_n↑,n'↓(k) ],
!>          D^Z_nn'(k) = 𝐃_n↑,n'↑(k) - 𝐃_n↓,n'↓(k),
!>          𝐃_nσ,n'σ'(k) = Σ_j f̃_j(k) C_nσ,j(k) C*_n'σ',j(k),
!>
!>        f = 1 for μ, ν on two different atoms, f = 1/2 for μ, ν on the same atom (L^α_μν(R) is
!>        stored for one of the pairs (μ, ν, R), (ν, μ, -R) with L^α_νμ(-R) = -L^α_μν(R)). The
!>        transformation to R is the distributed one of kpoint_density_transform.
!>
!> \param qs_env ...
!> \param kpoints k points with the orbitals C_μn(k) of the SCF
!> \param spinor_coeff C_nσ,j(k), indexed (k point of the k-point group)
!> \param spinor_occupations f̃_j(k), indexed (j, k) for all k points of the SCF
!> \param soc_density_matrix_rs p^α_μν(R), indexed (α, cell R); allocated here, the caller
!>        deallocates it
! **************************************************************************************************
   SUBROUTINE spin_orbit_density_matrix_rs(qs_env, kpoints, spinor_coeff, spinor_occupations, &
                                           soc_density_matrix_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN)        :: spinor_coeff
      REAL(KIND=dp), INTENT(IN)                          :: spinor_occupations(:, :)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: soc_density_matrix_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'spin_orbit_density_matrix_rs'

      COMPLEX(KIND=dp)                                   :: factor
      INTEGER                                            :: handle, i_dim, i_img, icol, ikp_local, &
                                                            irow, n_ao, nimages, nkp_local
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: p_block
      TYPE(cp_cfm_type)                                  :: density_matrix_spinor, down_down, &
                                                            down_up, up_down, up_up
      TYPE(cp_cfm_type), ALLOCATABLE                     :: spin_density_matrix(:, :)
      TYPE(cp_fm_type), ALLOCATABLE                      :: p_alpha_k(:, :, :)
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: p_alpha
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control)
      CALL get_kpoint_info(kpoints, kp_range=kp_range)
      nimages = dft_control%nimages
      nkp_local = kp_range(2) - kp_range(1) + 1

      ! -i D^α_nn'(k) / s, s the occupation of the SCF orbitals that bloch_matrices_from_orbital_basis
      ! multiplies with
      ALLOCATE (spin_density_matrix(nkp_local, 3))
      DO ikp_local = 1, nkp_local
         kp => kpoints%kp_env(ikp_local)
         n_ao = kp%mos(1)%nao
         factor = CMPLX(0.0_dp, -1.0_dp/kp%mos(1)%maxocc, KIND=dp)
         CALL spinor_density_matrix(n_ao, spinor_coeff(ikp_local), &
                                    spinor_occupations(:, kp_range(1) + ikp_local - 1), &
                                    density_matrix_spinor)
         CALL cp_cfm_create(up_up, kp%pmat(1, 1)%matrix_struct)
         CALL cp_cfm_create(up_down, kp%pmat(1, 1)%matrix_struct)
         CALL cp_cfm_create(down_up, kp%pmat(1, 1)%matrix_struct)
         CALL cp_cfm_create(down_down, kp%pmat(1, 1)%matrix_struct)
         CALL get_cfm_submat(up_up, density_matrix_spinor, 1, 1)
         CALL get_cfm_submat(up_down, density_matrix_spinor, 1, n_ao + 1)
         CALL get_cfm_submat(down_up, density_matrix_spinor, n_ao + 1, 1)
         CALL get_cfm_submat(down_down, density_matrix_spinor, n_ao + 1, n_ao + 1)
         DO i_dim = 1, 3
            CALL cp_cfm_create(spin_density_matrix(ikp_local, i_dim), kp%pmat(1, 1)%matrix_struct)
         END DO
         spin_density_matrix(ikp_local, 1)%local_data(:, :) = &
            factor*(up_down%local_data + down_up%local_data)
         spin_density_matrix(ikp_local, 2)%local_data(:, :) = &
            factor*gaussi*(down_up%local_data - up_down%local_data)
         spin_density_matrix(ikp_local, 3)%local_data(:, :) = &
            factor*(up_up%local_data - down_down%local_data)
         CALL cp_cfm_release(density_matrix_spinor)
         CALL cp_cfm_release(up_up)
         CALL cp_cfm_release(up_down)
         CALL cp_cfm_release(down_up)
         CALL cp_cfm_release(down_down)
      END DO

      NULLIFY (soc_density_matrix_rs)
      CALL dbcsr_allocate_matrix_set(soc_density_matrix_rs, 3, nimages)
      DO i_dim = 1, 3
         CALL bloch_matrices_from_orbital_basis(kpoints, spin_density_matrix(:, i_dim:i_dim), &
                                                p_alpha_k)
         CALL density_matrix_rs_from_bloch_matrices(qs_env, kpoints, p_alpha_k, p_alpha)
         CALL cp_fm_release(p_alpha_k)
         DO i_img = 1, nimages
            soc_density_matrix_rs(i_dim, i_img)%matrix => p_alpha(1, i_img)%matrix
            ! f = 1/2 for μ, ν on the same atom
            CALL dbcsr_iterator_start(iter, p_alpha(1, i_img)%matrix)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, irow, icol, p_block)
               IF (irow == icol) p_block(:, :) = 0.5_dp*p_block
            END DO
            CALL dbcsr_iterator_stop(iter)
         END DO
         DEALLOCATE (p_alpha)
         DO ikp_local = 1, nkp_local
            CALL cp_cfm_release(spin_density_matrix(ikp_local, i_dim))
         END DO
      END DO
      DEALLOCATE (spin_density_matrix)

      CALL timestop(handle)

   END SUBROUTINE spin_orbit_density_matrix_rs

END MODULE soc_total_energy
