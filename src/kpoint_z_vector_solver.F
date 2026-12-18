!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Z-vector equation with k-points (GPW or GAPW, LDA and GGA functionals): forces and stress
!>        of an energy that is not variational in the SCF orbitals. Designed for general use
!>        (currently used by DFT%SOC without SELF_CONSISTENT and by RI_RS_RPA).
!>
!>        A converged SCF gives the orbitals ψ_p(k,r) = Σ_μ C_μp(k) φ_μ(k,r) and orbital energies
!>        ε_p(k). An energy ΔE (e.g. the spin-orbit coupling energy) is computed from C_μp(k) and
!>        ε_p(k). The caller gives the change of ΔE with the Kohn-Sham matrix H_μν(k) and the
!>        overlap matrix S_μν(k) as two Hermitian matrices P⁰_pq(k) and W⁰_pq(k),
!>
!>          dΔE = s Σ_k w_k Σ_pq [   P⁰_pq(k) Σ_μν C*_μq(k) dH_μν(k) C_νp(k)
!>                                 - W⁰_pq(k) Σ_μν C*_μq(k) dS_μν(k) C_νp(k) ]
!>
!>          P⁰_pq(k): unrelaxed density matrix of ΔE = change of the density matrix by ΔE at fixed
!>                    SCF orbitals, in the basis of the SCF orbitals
!>          W⁰_pq(k): unrelaxed energy-weighted density matrix of ΔE
!>
!>        P⁰_pq(k) and W⁰_pq(k) are not computed in this module: their formulas depend on ΔE, and
!>        the caller computes them (DFT%SOC: unrelaxed_density_matrices_of_spinors in
!>        soc_total_energy.F, with the formulas).
!>
!>        A displaced atom changes H_μν(k) also via the electron density of the SCF. This response
!>        of the SCF orbitals is the Z-vector Z_pq(k) of the Z-vector equation. It gives
!>
!>          P_pq(k) = P⁰_pq(k) + Z_pq(k):  relaxed density matrix of ΔE
!>          W_pq(k):                       relaxed energy-weighted density matrix of ΔE
!>
!>        Z_pq(k), P_pq(k) and W_pq(k) are computed in relaxed_density_matrix_kp_from_z_vector;
!>        the formulas of W_pq(k) are in energy_weighted_density_matrix_from_z_vector. They do not
!>        depend on the kind of energy ΔE: ΔE enters only via P⁰_pq(k) and W⁰_pq(k).
!>        The force on atom A at R_A is
!>
!>          dΔE/dR_A = s Σ_k w_k Σ_pq [   P_pq(k) Σ_μν C*_μq(k) ∂H_μν(k)/∂R_A C_νp(k)
!>                                      - W_pq(k) Σ_μν C*_μq(k) ∂S_μν(k)/∂R_A C_νp(k) ]
!>
!>        with ∂H_μν(k)/∂R_A at fixed density matrix (forces_from_relaxed_density_matrix_kp).
!>        The stress is the same expression with the derivative with respect to the strain.
!>
!>        SCF with Fermi-Dirac smearing at k_B T: the occupations
!>        f_p(k) = 1/(e^{(ε_p(k)-μ)/k_BT} + 1) of the SCF orbitals are fractional, and the chemical
!>        potential μ follows from the fixed number of electrons. A change δH_pq(k) of the
!>        Kohn-Sham matrix in the basis of the SCF orbitals changes the density matrix by
!>
!>          δP_pq(k) = F_pq(k) δH_pq(k),         F_pq = (f_p - f_q)/(ε_p - ε_q)    (p ≠ q),
!>          δP_pp(k) = f'_p(k) [δH_pp(k) - δμ],  δμ = Σ_k w_k Σ_p f'_p δH_pp / Σ_k w_k Σ_p f'_p,
!>
!>        f' = df/dε; F_pq = f' for ε_p = ε_q. At T = 0, F_ai = -1/(ε_a - ε_i) for a empty and i
!>        occupied and F_pq = 0 otherwise.
!>
!>        Indices: μ, ν atomic orbitals; R cells; p, q all SCF orbitals; i, j occupied and a, b
!>        empty SCF orbitals; k points k of the SCF with weights w_k; s = 2 (spin-restricted) or 1.
!>        The spin index of the orbitals and matrices is not written; with two spin channels (UKS)
!>        the Hartree-xc kernel couples them.
!>        Storage: matrices with indices p, q are stored for the k points of the k-point group of
!>        kpoint_type, in the matrix layout of the group, as the orbitals C_μp(k).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE kpoint_z_vector_solver
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_scale_and_add,&
                                              cp_cfm_trace
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_to_fm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_copy,&
                                              dbcsr_create,&
                                              dbcsr_get_matrix_type,&
                                              dbcsr_p_type,&
                                              dbcsr_set,&
                                              dbcsr_type_antisymmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add,&
                                              cp_fm_transpose
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_copy_general,&
                                              cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE dft_plus_u,                      ONLY: plus_u_kp_apply_mo,&
                                              plus_u_kp_forces,&
                                              plus_u_kp_kernel,&
                                              plus_u_mulliken_response
   USE hartree_local_methods,           ONLY: Vh_1c_gg_integrals,&
                                              init_coulomb_local
   USE hartree_local_types,             ONLY: hartree_local_create,&
                                              hartree_local_release,&
                                              hartree_local_type
   USE input_constants,                 ONLY: do_method_gapw,&
                                              do_method_gapw_xc,&
                                              plus_u_mulliken,&
                                              smear_fermi_dirac
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_density_transform
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_integral_ab,&
                                              pw_scale,&
                                              pw_zero
   USE pw_poisson_methods,              ONLY: pw_poisson_solve
   USE pw_poisson_types,                ONLY: pw_poisson_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_collocate_density,            ONLY: calculate_rho_elec
   USE qs_core_matrices,                ONLY: core_matrices,&
                                              kinetic_energy_matrix
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type,&
                                              set_qs_env
   USE qs_gapw_densities,               ONLY: prepare_gapw_den
   USE qs_integrate_potential,          ONLY: integrate_v_rspace
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_kpoint_operators,             ONLY: kpoint_operator_context_create,&
                                              kpoint_operator_context_release,&
                                              kpoint_operator_context_type,&
                                              kpoint_operator_get,&
                                              kpoint_operator_prepare,&
                                              kpoint_slot_ks
   USE qs_kpp1_env_types,               ONLY: kpp1_release,&
                                              qs_kpp1_env_type
   USE qs_ks_atom,                      ONLY: update_ks_atom
   USE qs_ks_methods,                   ONLY: calc_rho_tot_gspace
   USE qs_ks_qmmm_methods,              ONLY: qmmm_modify_hartree_pot
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_linres_kernel,                ONLY: apply_hxc_kernel_kp
   USE qs_local_rho_types,              ONLY: local_rho_set_create,&
                                              local_rho_set_release,&
                                              local_rho_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_oce_methods,                  ONLY: build_oce_matrices
   USE qs_oce_types,                    ONLY: allocate_oce_set,&
                                              create_oce_set,&
                                              oce_matrix_type
   USE qs_overlap,                      ONLY: build_overlap_matrix
   USE qs_rho0_ggrid,                   ONLY: integrate_vhg0_rspace,&
                                              rho0_s_grid_create
   USE qs_rho0_methods,                 ONLY: init_rho0
   USE qs_rho_atom_methods,             ONLY: allocate_rho_atom_internals,&
                                              calculate_rho_atom_coeff
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_vxc,                          ONLY: qs_vxc_create
   USE qs_vxc_atom,                     ONLY: calculate_vxc_atom
   USE scf_control_types,               ONLY: scf_control_type
   USE smearing_utils,                  ONLY: smearing_separate_spin
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'kpoint_z_vector_solver'

   PUBLIC :: relaxed_density_matrix_kp_from_z_vector, forces_from_relaxed_density_matrix_kp, &
             bloch_matrices_from_orbital_basis, density_matrix_rs_from_bloch_matrices, &
             ao_matrix_rs_in_orbital_basis, orbital_basis_matrices_create, &
             orbital_basis_matrices_release, ao_matrix_on_all_ranks_create, &
             keep_electron_number_fixed, scf_electronic_temperature, &
             build_one_centre_projections_with_derivatives, create_local_rho_set_of_density_matrix

   INTEGER, PARAMETER :: max_z_iterations = 100
   REAL(KIND=dp), PARAMETER :: eps_z_residual = 1.0E-10_dp

CONTAINS

! **************************************************************************************************
!> \brief Relaxed density matrix P_pq(k) and relaxed energy-weighted density matrix W_pq(k) of the
!>        energy ΔE of the module header, from the Z-vector equation.
!>
!>        Hartree-xc kernel K^Hxc_pq(k)[Y]: change of the Kohn-Sham matrix in the basis of the SCF
!>        orbitals when the density matrix changes by a Hermitian matrix Y_pq(k),
!>
!>          D_μν(R)        = s Σ_k w_k Re[ e^{-ik·R} Σ_pq C_μp(k) Y_pq(k) C*_νq(k) ]
!>          n_Y(r)         = Σ_R Σ_μν D_μν(R) φ_μ^0(r) φ_ν^R(r)
!>          v_Y(r)         = ∫ n_Y(r')/|r-r'| dr' + ∫ f_xc(r,r') n_Y(r') dr'
!>          V_μν(R)        = ∫ φ_μ^0(r) v_Y(r) φ_ν^R(r) dr
!>          K^Hxc_pq(k)[Y] = Σ_μν C*_μp(k) [ Σ_R e^{ik·R} V_μν(R) ] C_νq(k)
!>
!>        D_μν(R): Y in the basis of the atomic orbitals φ_μ^0 (cell 0) and φ_ν^R (cell R);
!>        n_Y(r): change of the electron density; v_Y(r): change of the Hartree and xc potential,
!>        f_xc(r,r') = δ²E_xc/δn(r)δn(r') at the electron density of the SCF;
!>        V_μν(R): v_Y in the atomic-orbital basis (hxc_kernel_in_orbital_basis).
!>
!> \param qs_env Quickstep environment of the converged SCF
!> \param kpoints k points with the orbitals C_μp(k) and orbital energies ε_p(k) of the SCF
!> \param kernel_env xc kernel f_xc(r,r') of the SCF; created here, the caller releases it with
!>        kpp1_release after forces_from_relaxed_density_matrix_kp
!> \param unrelaxed_density_matrix P⁰_pq(k) of the module header, indexed (k point of the k-point
!>        group, spin)
!> \param unrelaxed_energy_weighted_density_matrix W⁰_pq(k) of the module header, same indices
!> \param relaxed_density_matrix P_pq(k), same indices, created here
!> \param energy_weighted_density_matrix W_pq(k), same indices, created here
!> \param z_vector_converged whether the Z-vector equation reached the relative residual
!>        eps_z_residual within max_z_iterations; the caller decides what happens if not
! **************************************************************************************************
   SUBROUTINE relaxed_density_matrix_kp_from_z_vector(qs_env, kpoints, kernel_env, &
                                                      unrelaxed_density_matrix, &
                                                      unrelaxed_energy_weighted_density_matrix, &
                                                      relaxed_density_matrix, &
                                                      energy_weighted_density_matrix, &
                                                      z_vector_converged)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_kpp1_env_type), INTENT(INOUT)              :: kernel_env
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN) :: unrelaxed_density_matrix, &
         unrelaxed_energy_weighted_density_matrix
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: relaxed_density_matrix, &
                                                            energy_weighted_density_matrix
      LOGICAL, INTENT(OUT)                               :: z_vector_converged

      CHARACTER(LEN=*), PARAMETER :: routineN = 'relaxed_density_matrix_kp_from_z_vector'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: kT
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: kernel_matrix, z_vector

      CALL timeset(routineN, handle)

      kT = scf_electronic_temperature(qs_env)
      CALL orbital_basis_matrices_create(qs_env, kpoints, kernel_matrix)
      CALL orbital_basis_matrices_create(qs_env, kpoints, z_vector)
      CALL orbital_basis_matrices_create(qs_env, kpoints, relaxed_density_matrix)
      CALL orbital_basis_matrices_create(qs_env, kpoints, energy_weighted_density_matrix)

      ! 1. change of the Kohn-Sham matrix by the unrelaxed density matrix P⁰ (right-hand side of 2.)
      !
      !      K^Hxc_pq(k)[P⁰]
      !
      CALL hxc_kernel_in_orbital_basis(qs_env, kpoints, kernel_env, unrelaxed_density_matrix, &
                                       kernel_matrix)

      ! 2. Z-vector equation: Z is the change δP of the density matrix (module header) caused by
      !    δH = K^Hxc[P⁰ + Z],
      !
      !      Z_pq(k) = F_pq(k) K^Hxc_pq(k)[P⁰ + Z],
      !
      !    at T = 0 (ε_a(k) - ε_i(k)) Z_ai(k) + K^Hxc_ai(k)[Z] = -K^Hxc_ai(k)[P⁰], Z_ij = Z_ab = 0
      !
      CALL solve_z_vector_equation(qs_env, kpoints, kernel_env, kT, kernel_matrix, z_vector, &
                                   z_vector_converged)

      ! 3. relaxed density matrix = unrelaxed density matrix + response Z of the SCF orbitals
      !
      !      P_pq(k) = P⁰_pq(k) + Z_pq(k)
      !
      CALL add_scaled_matrices(1.0_dp, unrelaxed_density_matrix, 1.0_dp, relaxed_density_matrix)
      CALL add_scaled_matrices(1.0_dp, z_vector, 1.0_dp, relaxed_density_matrix)

      ! 4. change of the Kohn-Sham matrix by the relaxed density matrix P (needed in 5.)
      !
      !      K^Hxc_pq(k)[P]
      !
      CALL hxc_kernel_in_orbital_basis(qs_env, kpoints, kernel_env, relaxed_density_matrix, &
                                       kernel_matrix)

      ! 5. relaxed energy-weighted density matrix, for computing the overlap forces later,
      !
      !      W_pq(k) = W⁰_pq(k) + f_p(k) K^Hxc_pq(k)[P] + ε_q(k) Z_pq(k)   with f_p(k) ≤ f_q(k)
      !
      !    (at T = 0: W_ij = W⁰_ij + K^Hxc_ij[P], W_ai = W⁰_ai + ε_i Z_ai, W_ab = W⁰_ab)
      !
      CALL energy_weighted_density_matrix_from_z_vector(kpoints, &
                                                        unrelaxed_energy_weighted_density_matrix, &
                                                        kernel_matrix, z_vector, &
                                                        energy_weighted_density_matrix)

      CALL orbital_basis_matrices_release(kernel_matrix)
      CALL orbital_basis_matrices_release(z_vector)

      CALL timestop(handle)

   END SUBROUTINE relaxed_density_matrix_kp_from_z_vector

! **************************************************************************************************
!> \brief Adds the forces dΔE/dR_A of the module header to the forces of qs_env, and the derivative
!>        of ΔE with respect to the strain to the virial.
!> \param qs_env Quickstep environment of the converged SCF
!> \param kpoints k points with the orbitals C_μp(k) of the SCF
!> \param kernel_env xc kernel f_xc(r,r') of the SCF from relaxed_density_matrix_kp_from_z_vector
!> \param relaxed_density_matrix P_pq(k), indexed (k point of the k-point group, spin)
!> \param energy_weighted_density_matrix W_pq(k), same indices
! **************************************************************************************************
   SUBROUTINE forces_from_relaxed_density_matrix_kp(qs_env, kpoints, kernel_env, &
                                                    relaxed_density_matrix, &
                                                    energy_weighted_density_matrix)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_kpp1_env_type), INTENT(INOUT)              :: kernel_env
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: relaxed_density_matrix, &
                                                            energy_weighted_density_matrix

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_from_relaxed_density_matrix_kp'

      INTEGER                                            :: handle, i_img, ispin, nimages, nspins
      LOGICAL                                            :: plus_u_with_projectors, use_virial
      REAL(KIND=dp)                                      :: edisp, exc
      REAL(KIND=dp), ALLOCATABLE                         :: occupations_p(:, :), &
                                                            potential_response(:, :), &
                                                            virial_kernel(:, :)
      TYPE(cp_fm_type), ALLOCATABLE                      :: matrix_p_k(:, :, :), matrix_w_k(:, :, :)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_p_spin, scratch_spin
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_p, matrix_p_total, matrix_s, &
                                                            matrix_w, matrix_w_total, &
                                                            potential_rs, rho_ao_kp, scratch
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(local_rho_type), POINTER                      :: local_rho_set_p, local_rho_set_scf
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: v_xc, v_xc_tau
      TYPE(pw_r3d_rs_type), POINTER                      :: v_hartree, vee
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(section_vals_type), POINTER                   :: input, xc_section
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)

      NULLIFY (local_rho_set_p, local_rho_set_scf, matrix_p_total, matrix_w_total, potential_rs, &
               scratch, v_xc, v_xc_tau, v_hartree, vee)
      CALL get_qs_env(qs_env, ks_env=ks_env, matrix_s_kp=matrix_s, sab_orb=sab_orb, rho=rho, &
                      dft_control=dft_control, input=input, pw_env=pw_env, vee=vee, virial=virial)
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      nimages = dft_control%nimages
      nspins = dft_control%nspins
      use_virial = virial%pv_availability .AND. (.NOT. virial%pv_numer)

      ! 1. density matrices in the atomic-orbital basis, for each spin and summed over the spins
      !
      !      P_μν(R) = s Σ_k w_k Re[ e^{-ik·R} Σ_pq C_μp(k) P_pq(k) C*_νq(k) ]
      !      W_μν(R) = s Σ_k w_k Re[ e^{-ik·R} Σ_pq C_μp(k) W_pq(k) C*_νq(k) ]
      !
      !    With DFT+U, W_μν(k) gets the derivative of Σ_k w_k Tr[P(k) B(k) v B(k)ᴴ] with respect to
      !    S_μν(k) through the projectors B(k): at fixed v (occupations q_m[P] of P), and through
      !    v = v(q⁰) of the SCF at fixed P⁰ (potential δv_m of the occupations q_m[P]); with
      !    Mulliken DFT+U, W_μν(R) gets the same two terms from the on-site blocks of S_μν(R)
      !
      plus_u_with_projectors = dft_control%dft_plus_u .AND. &
                               dft_control%plus_u_method_id /= plus_u_mulliken
      CALL bloch_matrices_from_orbital_basis(kpoints, relaxed_density_matrix, matrix_p_k)
      IF (plus_u_with_projectors) THEN
         ALLOCATE (occupations_p, MOLD=kpoints%hubbard_q)
         CALL plus_u_kp_kernel(qs_env, matrix_p_k, potential_response, occupations=occupations_p)
      END IF
      CALL density_matrix_rs_from_bloch_matrices(qs_env, kpoints, matrix_p_k, matrix_p)
      IF (.NOT. plus_u_with_projectors) CALL cp_fm_release(matrix_p_k)
      CALL bloch_matrices_from_orbital_basis(kpoints, energy_weighted_density_matrix, matrix_w_k)
      IF (plus_u_with_projectors) THEN
         CALL plus_u_kp_forces(kpoints, density=matrix_p_k, occupations=occupations_p, &
                               w_matrix=matrix_w_k)
         CALL plus_u_kp_forces(kpoints, potential=potential_response, w_matrix=matrix_w_k)
         CALL cp_fm_release(matrix_p_k)
      END IF
      CALL density_matrix_rs_from_bloch_matrices(qs_env, kpoints, matrix_w_k, matrix_w)
      CALL cp_fm_release(matrix_w_k)
      IF (dft_control%dft_plus_u .AND. dft_control%plus_u_method_id == plus_u_mulliken) THEN
         CALL plus_u_mulliken_response(qs_env, matrix_p, w_matrix=matrix_w)
      END IF
      CALL dbcsr_allocate_matrix_set(matrix_p_total, 1, nimages)
      CALL dbcsr_allocate_matrix_set(matrix_w_total, 1, nimages)
      CALL dbcsr_allocate_matrix_set(scratch, 1, nimages)
      DO i_img = 1, nimages
         ALLOCATE (matrix_p_total(1, i_img)%matrix, matrix_w_total(1, i_img)%matrix, &
                   scratch(1, i_img)%matrix)
         CALL dbcsr_copy(matrix_p_total(1, i_img)%matrix, matrix_p(1, i_img)%matrix)
         CALL dbcsr_copy(matrix_w_total(1, i_img)%matrix, matrix_w(1, i_img)%matrix)
         DO ispin = 2, nspins
            CALL dbcsr_add(matrix_p_total(1, i_img)%matrix, matrix_p(ispin, i_img)%matrix, &
                           1.0_dp, 1.0_dp)
            CALL dbcsr_add(matrix_w_total(1, i_img)%matrix, matrix_w(ispin, i_img)%matrix, &
                           1.0_dp, 1.0_dp)
         END DO
         CALL dbcsr_create(scratch(1, i_img)%matrix, template=matrix_s(1, i_img)%matrix)
         CALL cp_dbcsr_alloc_block_from_nbl(scratch(1, i_img)%matrix, sab_orb)
      END DO

      ! 2. overlap, kinetic energy and pseudopotential
      !
      !      Σ_R Σ_μν [ -W_μν(R) ∂S_μν(R)/∂R_A + P_μν(R) ∂T_μν(R)/∂R_A + P_μν(R) ∂V^pp_μν(R)/∂R_A ]
      !
      CALL build_overlap_matrix(ks_env, matrixkp_s=scratch, matrix_name="OVERLAP MATRIX", &
                                basis_type_a="ORB", basis_type_b="ORB", sab_nl=sab_orb, &
                                calculate_forces=.TRUE., matrixkp_p=matrix_w_total)
      CALL kinetic_energy_matrix(qs_env, matrixkp_t=scratch, matrix_p=matrix_p_total, &
                                 calculate_forces=.TRUE., &
                                 sab_orb=sab_orb, basis_type="ORB")
      CALL core_matrices(qs_env, scratch, matrix_p_total, .TRUE., 1)

      !    GAPW: one-centre densities n_A¹, ñ_A¹ and compensation charges n⁰_A of n(r) (with the
      !    nuclear charges) and of n_P(r); the one-centre expansion coefficients get their
      !    derivatives, which a caller inside qs_energies (DFT%SOC) does not have yet
      SELECT CASE (dft_control%qs_control%method_id)
      CASE (do_method_gapw, do_method_gapw_xc)
         CALL build_one_centre_projections_with_derivatives(qs_env)
         CALL create_local_rho_set_of_density_matrix(qs_env, rho_ao_kp, .TRUE., local_rho_set_scf)
         CALL create_local_rho_set_of_density_matrix(qs_env, matrix_p, .FALSE., local_rho_set_p)
      END SELECT

      ! 3. Hartree and xc potential of the electron density n(r) of the SCF (minus the external
      !    potential)
      !
      !      Σ_R Σ_μν P_μν(R) ∫ ∂[φ_μ^0(r) φ_ν^R(r)]/∂R_A (v_H[n](r) + v_xc[n](r)) dr
      !
      !    v_xc includes the potential of a non-local van der Waals functional
      !
      xc_section => section_vals_get_subs_vals(input, "DFT%XC")
      IF (dft_control%qs_control%gapw_xc) CALL get_qs_env(qs_env, rho_xc=rho)
      CALL qs_vxc_create(ks_env=ks_env, rho_struct=rho, xc_section=xc_section, vxc_rho=v_xc, &
                         vxc_tau=v_xc_tau, exc=exc, edisp=edisp, dispersion_env=qs_env%dispersion_env)
      CPASSERT(.NOT. ASSOCIATED(v_xc_tau))
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool)
      IF (.NOT. ASSOCIATED(v_xc)) THEN
         ! no xc functional (Hartree-Fock): v_xc = 0
         ALLOCATE (v_xc(nspins))
         DO ispin = 1, nspins
            CALL pool%create_pw(v_xc(ispin))
            CALL pw_zero(v_xc(ispin))
         END DO
      END IF
      IF (use_virial) THEN
         ! qs_vxc_create adds the plane-wave xc stress of E_xc[n] to pv_xc: not part of ΔE
         virial%pv_xc = 0.0_dp
         CALL add_hartree_xc_virial_of_relaxed_density_matrix(qs_env, matrix_p, v_xc, &
                                                              local_rho_set_p)
      END IF
      CALL get_ks_env(ks_env, v_hartree_rspace=v_hartree)
      scratch_spin => scratch(1, :)
      DO ispin = 1, nspins
         CALL pw_scale(v_xc(ispin), v_xc(ispin)%pw_grid%dvol)
         matrix_p_spin => matrix_p(ispin, :)
         IF (dft_control%qs_control%gapw_xc) THEN
            CALL integrate_v_rspace(v_rspace=v_hartree, hmat_kp=scratch_spin, &
                                    pmat_kp=matrix_p_spin, qs_env=qs_env, &
                                    calculate_forces=.TRUE., gapw=.FALSE.)
         ELSE
            CALL pw_axpy(v_hartree, v_xc(ispin))
         END IF
         IF (dft_control%apply_external_potential) THEN
            CALL qmmm_modify_hartree_pot(v_hartree=v_xc(ispin), v_qmmm=vee, scale=-1.0_dp)
         END IF
         CALL integrate_v_rspace(v_rspace=v_xc(ispin), hmat_kp=scratch_spin, &
                                 pmat_kp=matrix_p_spin, qs_env=qs_env, &
                                 calculate_forces=.TRUE., gapw=ASSOCIATED(local_rho_set_scf))
         CALL pool%give_back_pw(v_xc(ispin))
      END DO
      DEALLOCATE (v_xc)
      SELECT CASE (dft_control%qs_control%method_id)
      CASE (do_method_gapw, do_method_gapw_xc)
         CALL add_one_centre_forces_of_relaxed_density_matrix(qs_env, matrix_p, v_hartree, &
                                                              local_rho_set_scf, local_rho_set_p)
      END SELECT

      ! 4. change of the Hartree and xc potential with the electron density n(r) of the SCF
      !
      !      ∫∫ n_P(r) [ 1/|r-r'| + f_xc(r,r') ] ∂n(r')/∂R_A dr dr'
      !
      !    with n_P(r) = Σ_R Σ_μν P_μν(R) φ_μ^0(r) φ_ν^R(r)
      !
      ! virial_kernel is passed only if it is allocated
      IF (use_virial) ALLOCATE (virial_kernel(3, 3), SOURCE=0.0_dp)
      CALL apply_hxc_kernel_kp(qs_env, kernel_env, matrix_p, potential_rs, &
                               force_density_matrix_kp=rho_ao_kp, virial_xc=virial_kernel)
      IF (use_virial) THEN
         virial%pv_exc = virial%pv_exc + virial_kernel
         virial%pv_virial = virial%pv_virial + virial_kernel
      END IF

      CALL dbcsr_deallocate_matrix_set(potential_rs)
      CALL dbcsr_deallocate_matrix_set(scratch)
      CALL dbcsr_deallocate_matrix_set(matrix_p)
      CALL dbcsr_deallocate_matrix_set(matrix_w)
      CALL dbcsr_deallocate_matrix_set(matrix_p_total)
      CALL dbcsr_deallocate_matrix_set(matrix_w_total)

      CALL timestop(handle)

   END SUBROUTINE forces_from_relaxed_density_matrix_kp

! **************************************************************************************************
!> \brief Solves the Z-vector equation of relaxed_density_matrix_kp_from_z_vector,
!>
!>          Z_pq(k) = F_pq(k) K^Hxc_pq(k)[P⁰ + Z],
!>
!>        with F_pq(k) of the module header. At T = 0 this is
!>
!>          (ε_a(k) - ε_i(k)) Z_ai(k) + K^Hxc_ai(k)[Z] = -K^Hxc_ai(k)[P⁰],   Z_ij(k) = Z_ab(k) = 0.
!>
!>        G x denotes minus the change of the density matrix caused by a change x of the
!>        Kohn-Sham matrix (G = -F, minus_density_matrix_change); G is positive semidefinite.
!>        For the change Z of the density matrix, G⁻¹ Z is minus the Kohn-Sham matrix change that
!>        causes it, and the equation reads
!>
!>          G⁻¹ Z + K^Hxc[Z] = -K^Hxc[P⁰].
!>
!>        It is solved by conjugate gradients for Hermitian Z_pq(k), with G as preconditioner and
!>        the inner product Σ_k w_k Re Σ_pq x*_pq(k) y_pq(k). G⁻¹ is never formed: G⁻¹ d of the
!>        search direction d is updated with the same recursion as d itself. Converged when the
!>        preconditioned residual norm ⟨r, G r⟩^½ is below eps_z_residual times its start value.
!>
!> \param qs_env ...
!> \param kpoints ...
!> \param kernel_env xc kernel f_xc(r,r') of the SCF, kept between its applications
!> \param kT k_B T of the SCF, 0 without smearing
!> \param kernel_unrelaxed_density_matrix K^Hxc_pq(k)[P⁰]
!> \param z_vector Z_pq(k)
!> \param z_vector_converged whether the relative residual eps_z_residual was reached
! **************************************************************************************************
   SUBROUTINE solve_z_vector_equation(qs_env, kpoints, kernel_env, kT, &
                                      kernel_unrelaxed_density_matrix, z_vector, &
                                      z_vector_converged)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_kpp1_env_type), INTENT(INOUT)              :: kernel_env
      REAL(KIND=dp), INTENT(IN)                          :: kT
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN) :: kernel_unrelaxed_density_matrix
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(INOUT)  :: z_vector
      LOGICAL, INTENT(OUT)                               :: z_vector_converged

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_z_vector_equation'

      INTEGER                                            :: handle, i_iter, u
      REAL(KIND=dp)                                      :: alpha, beta, r_dot_z, r_dot_z_new, &
                                                            rhs_norm
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: direction, direction_ks_matrix, &
                                                            kernel_matrix, lhs_direction, &
                                                            preconditioned, residual

      CALL timeset(routineN, handle)

      CALL orbital_basis_matrices_create(qs_env, kpoints, direction)
      CALL orbital_basis_matrices_create(qs_env, kpoints, direction_ks_matrix)
      CALL orbital_basis_matrices_create(qs_env, kpoints, kernel_matrix)
      CALL orbital_basis_matrices_create(qs_env, kpoints, lhs_direction)
      CALL orbital_basis_matrices_create(qs_env, kpoints, preconditioned)
      CALL orbital_basis_matrices_create(qs_env, kpoints, residual)

      ! start Z = 0: residual r = -K^Hxc[P⁰], direction d = G r, direction_ks_matrix G⁻¹ d = r
      CALL add_scaled_matrices(-1.0_dp, kernel_unrelaxed_density_matrix, 1.0_dp, residual)
      CALL minus_density_matrix_change(kpoints, kT, residual, preconditioned)
      CALL add_scaled_matrices(1.0_dp, preconditioned, 1.0_dp, direction)
      CALL add_scaled_matrices(1.0_dp, residual, 1.0_dp, direction_ks_matrix)
      r_dot_z = weighted_inner_product(kpoints, residual, preconditioned)
      rhs_norm = SQRT(r_dot_z)

      u = cp_logger_get_default_io_unit()
      IF (u > 0) WRITE (u, '(T2,A,T66,ES15.4)') &
         'Z-VECTOR| Preconditioned norm of the right-hand side', rhs_norm
      DO i_iter = 1, max_z_iterations
         IF (rhs_norm == 0.0_dp) EXIT
         ! left-hand side of the direction: q = G⁻¹ d + K^Hxc[d]
         CALL hxc_kernel_in_orbital_basis(qs_env, kpoints, kernel_env, direction, kernel_matrix)
         CALL add_scaled_matrices(1.0_dp, direction_ks_matrix, 0.0_dp, lhs_direction)
         CALL add_scaled_matrices(1.0_dp, kernel_matrix, 1.0_dp, lhs_direction)
         alpha = r_dot_z/weighted_inner_product(kpoints, direction, lhs_direction)
         CALL add_scaled_matrices(alpha, direction, 1.0_dp, z_vector)
         CALL add_scaled_matrices(-alpha, lhs_direction, 1.0_dp, residual)
         CALL minus_density_matrix_change(kpoints, kT, residual, preconditioned)
         r_dot_z_new = weighted_inner_product(kpoints, residual, preconditioned)
         IF (u > 0) WRITE (u, '(T2,A,I4,T66,ES15.4)') 'Z-VECTOR| Iteration, relative residual', &
            i_iter, SQRT(MAX(r_dot_z_new, 0.0_dp))/rhs_norm
         IF (SQRT(MAX(r_dot_z_new, 0.0_dp)) < eps_z_residual*rhs_norm) EXIT
         beta = r_dot_z_new/r_dot_z
         r_dot_z = r_dot_z_new
         ! d ← G r + β d,  G⁻¹ d ← r + β G⁻¹ d (direction_ks_matrix)
         CALL add_scaled_matrices(1.0_dp, preconditioned, beta, direction)
         CALL add_scaled_matrices(1.0_dp, residual, beta, direction_ks_matrix)
      END DO
      z_vector_converged = i_iter <= max_z_iterations

      CALL orbital_basis_matrices_release(direction)
      CALL orbital_basis_matrices_release(direction_ks_matrix)
      CALL orbital_basis_matrices_release(kernel_matrix)
      CALL orbital_basis_matrices_release(lhs_direction)
      CALL orbital_basis_matrices_release(preconditioned)
      CALL orbital_basis_matrices_release(residual)

      CALL timestop(handle)

   END SUBROUTINE solve_z_vector_equation

! **************************************************************************************************
!> \brief Hartree-xc kernel K^Hxc_pq(k)[Y]: change of the Kohn-Sham matrix in the basis of the SCF
!>        orbitals when the density matrix changes by Y_pq(k); equations in the header of
!>        relaxed_density_matrix_kp_from_z_vector. With DFT+U, K^Hxc includes the change of the
!>        on-site potential B(k) v B(k)ᴴ with the on-site occupations.
!> \param qs_env ...
!> \param kpoints ...
!> \param kernel_env xc kernel f_xc(r,r') of the SCF, kept between its applications
!> \param matrix_mo Y_pq(k), indexed (k point of the k-point group, spin)
!> \param kernel_matrix K^Hxc_pq(k)[Y], same indices
! **************************************************************************************************
   SUBROUTINE hxc_kernel_in_orbital_basis(qs_env, kpoints, kernel_env, matrix_mo, kernel_matrix)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_kpp1_env_type), INTENT(INOUT)              :: kernel_env
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: matrix_mo
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(INOUT)  :: kernel_matrix

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hxc_kernel_in_orbital_basis'

      INTEGER                                            :: handle, ikp_local, ispin, n_ao
      REAL(KIND=dp), ALLOCATABLE                         :: potential_response(:, :)
      TYPE(cp_cfm_type)                                  :: hubbard_times_coeff
      TYPE(cp_fm_type)                                   :: transposed
      TYPE(cp_fm_type), ALLOCATABLE                      :: density_matrix_k(:, :, :)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_matrix_rs, potential_rs
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL timeset(routineN, handle)

      NULLIFY (potential_rs)
      CALL get_qs_env(qs_env, dft_control=dft_control)

      ! 1. D_μν(k) = s Σ_pq C_μp(k) Y_pq(k) C*_νq(k),  D_μν(R) = Σ_k w_k Re[ e^{-ik·R} D_μν(k) ]
      CALL bloch_matrices_from_orbital_basis(kpoints, matrix_mo, density_matrix_k)
      !    D(k) ← [D(k) + D(k)ᴴ]/2: D(R) holds only a Hermitian D(k), and the rounding errors in
      !    D(k) - D(k)ᴴ would otherwise grow from one Z-vector iteration to the next; all D(k) of
      !    the k-point group have the matrix structure of the ao_ao_fm_pool of the group
      CALL cp_fm_create(transposed, density_matrix_k(1, 1, 1)%matrix_struct)
      DO ispin = 1, dft_control%nspins
         DO ikp_local = 1, SIZE(matrix_mo, 1)
            CALL cp_fm_transpose(density_matrix_k(ikp_local, 1, ispin), transposed)
            CALL cp_fm_scale_and_add(0.5_dp, density_matrix_k(ikp_local, 1, ispin), 0.5_dp, &
                                     transposed)
            CALL cp_fm_transpose(density_matrix_k(ikp_local, 2, ispin), transposed)
            CALL cp_fm_scale_and_add(0.5_dp, density_matrix_k(ikp_local, 2, ispin), -0.5_dp, &
                                     transposed)
         END DO
      END DO
      CALL cp_fm_release(transposed)
      CALL density_matrix_rs_from_bloch_matrices(qs_env, kpoints, density_matrix_k, &
                                                 density_matrix_rs)

      ! 2. V_μν(R) = ∫ φ_μ^0(r) v_Y(r) φ_ν^R(r) dr, v_Y(r) the Hartree and xc potential of n_Y(r)
      CALL apply_hxc_kernel_kp(qs_env, kernel_env, density_matrix_rs, potential_rs)

      !    Mulliken DFT+U: V_μν(R) += δH_μν(R), the change of the on-site potential with D_μν(R)
      IF (dft_control%dft_plus_u .AND. dft_control%plus_u_method_id == plus_u_mulliken) THEN
         CALL plus_u_mulliken_response(qs_env, density_matrix_rs, hamiltonian_response=potential_rs)
      END IF

      ! 3. K^Hxc_pq(k)[Y] = Σ_μν C*_μp(k) [ Σ_R e^{ik·R} V_μν(R) ] C_νq(k)
      DO ispin = 1, dft_control%nspins
         CALL ao_matrix_rs_in_orbital_basis(qs_env, kpoints, potential_rs, ispin, ispin, &
                                            kernel_matrix(:, ispin))
      END DO

      ! 4. DFT+U LÖWDIN and TENSORIAL: δv_m = Σ_m' (∂v_m/∂q_m') q_m'[D], q_m[D] the on-site occupations of D_μν(k),
      !    K^Hxc_pq(k)[Y] += Σ_μν C*_μp(k) [ Σ_m B_μm(k) δv_m B*_νm(k) ] C_νq(k)
      IF (dft_control%dft_plus_u .AND. dft_control%plus_u_method_id /= plus_u_mulliken) THEN
         CALL plus_u_kp_kernel(qs_env, density_matrix_k, potential_response)
         DO ispin = 1, dft_control%nspins
            DO ikp_local = 1, SIZE(matrix_mo, 1)
               kp => kpoints%kp_env(ikp_local)
               n_ao = kp%mos(ispin)%nao
               CALL cp_cfm_create(hubbard_times_coeff, matrix_mo(ikp_local, ispin)%matrix_struct, &
                                  set_zero=.TRUE.)
               CALL plus_u_kp_apply_mo(kp, potential_response(:, ispin), kp%mos(ispin)%cmo_coeff, &
                                       hubbard_times_coeff)
               CALL parallel_gemm('C', 'N', n_ao, n_ao, n_ao, z_one, kp%mos(ispin)%cmo_coeff, &
                                  hubbard_times_coeff, z_one, kernel_matrix(ikp_local, ispin))
               CALL cp_cfm_release(hubbard_times_coeff)
            END DO
         END DO
      END IF

      CALL cp_fm_release(density_matrix_k)
      CALL dbcsr_deallocate_matrix_set(density_matrix_rs)
      CALL dbcsr_deallocate_matrix_set(potential_rs)

      CALL timestop(handle)

   END SUBROUTINE hxc_kernel_in_orbital_basis

! **************************************************************************************************
!> \brief Matrix in the atomic-orbital basis at the k points of the k-point group,
!>
!>          D_μν(k) = s Σ_pq C_μp(k) Y_pq(k) C*_νq(k),
!>
!>        with s the occupation of an orbital (as the Bloch density matrix of the SCF).
!> \param kpoints k points with the orbitals C_μp(k) of the SCF
!> \param matrix_mo Y_pq(k), indexed (k point of the k-point group, spin)
!> \param matrix_k real and imaginary part of D_μν(k), indexed (k point of the k-point group,
!>        1:2, spin), in the layout of the Bloch density matrix of the SCF; created here
! **************************************************************************************************
   SUBROUTINE bloch_matrices_from_orbital_basis(kpoints, matrix_mo, matrix_k)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: matrix_mo
      TYPE(cp_fm_type), ALLOCATABLE, INTENT(OUT)         :: matrix_k(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_matrices_from_orbital_basis'

      COMPLEX(KIND=dp)                                   :: spin_degeneracy
      INTEGER                                            :: handle, ikp_local, ispin, n_ao, &
                                                            nkp_local, nspins
      TYPE(cp_cfm_type)                                  :: matrix_k_complex, work
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL timeset(routineN, handle)

      nkp_local = SIZE(matrix_mo, 1)
      nspins = SIZE(matrix_mo, 2)
      ALLOCATE (matrix_k(nkp_local, 2, nspins))
      DO ispin = 1, nspins
         DO ikp_local = 1, nkp_local
            kp => kpoints%kp_env(ikp_local)
            n_ao = kp%mos(ispin)%nao
            spin_degeneracy = CMPLX(kp%mos(ispin)%maxocc, 0.0_dp, KIND=dp)
            CALL cp_cfm_create(work, matrix_mo(ikp_local, ispin)%matrix_struct)
            CALL cp_cfm_create(matrix_k_complex, matrix_mo(ikp_local, ispin)%matrix_struct)
            CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, z_one, kp%mos(ispin)%cmo_coeff, &
                               matrix_mo(ikp_local, ispin), z_zero, work)
            CALL parallel_gemm('N', 'C', n_ao, n_ao, n_ao, spin_degeneracy, work, &
                               kp%mos(ispin)%cmo_coeff, z_zero, matrix_k_complex)
            CALL cp_fm_create(matrix_k(ikp_local, 1, ispin), kp%pmat(1, ispin)%matrix_struct)
            CALL cp_fm_create(matrix_k(ikp_local, 2, ispin), kp%pmat(1, ispin)%matrix_struct)
            CALL cp_cfm_to_fm(matrix_k_complex, matrix_k(ikp_local, 1, ispin), &
                              matrix_k(ikp_local, 2, ispin))
            CALL cp_cfm_release(work)
            CALL cp_cfm_release(matrix_k_complex)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE bloch_matrices_from_orbital_basis

! **************************************************************************************************
!> \brief D_μν(R) = Σ_k w_k Re[ e^{-ik·R} D_μν(k) ] for all cells R of the SCF, with
!>        kpoint_density_transform.
!> \param qs_env ...
!> \param kpoints ...
!> \param matrix_k real and imaginary part of D_μν(k), from bloch_matrices_from_orbital_basis
!> \param density_matrix_rs D_μν(R), indexed (spin, cell R); allocated here, the caller
!>        deallocates it
! **************************************************************************************************
   SUBROUTINE density_matrix_rs_from_bloch_matrices(qs_env, kpoints, matrix_k, density_matrix_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_fm_type), DIMENSION(:, :, :), INTENT(IN)   :: matrix_k
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_matrix_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'density_matrix_rs_from_bloch_matrices'

      INTEGER                                            :: handle, i_img, ispin, nimages, nspins
      LOGICAL                                            :: do_kpoints
      TYPE(cp_fm_type), ALLOCATABLE                      :: fmwork(:)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, rho_ao_kp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, do_kpoints=do_kpoints, matrix_s_kp=matrix_s, rho=rho, &
                      dft_control=dft_control)
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      CALL get_kpoint_info(kpoints, sab_nl=sab_nl)
      nimages = dft_control%nimages
      nspins = dft_control%nspins

      NULLIFY (density_matrix_rs)
      CALL dbcsr_allocate_matrix_set(density_matrix_rs, nspins, nimages)
      DO ispin = 1, nspins
         DO i_img = 1, nimages
            ALLOCATE (density_matrix_rs(ispin, i_img)%matrix)
            CALL dbcsr_copy(density_matrix_rs(ispin, i_img)%matrix, rho_ao_kp(ispin, i_img)%matrix)
            CALL dbcsr_set(density_matrix_rs(ispin, i_img)%matrix, 0.0_dp)
         END DO
      END DO

      ALLOCATE (fmwork(2))
      CALL ao_matrix_on_all_ranks_create(kpoints, fmwork(1))
      CALL ao_matrix_on_all_ranks_create(kpoints, fmwork(2))
      IF (do_kpoints) THEN
         CALL kpoint_density_transform(kpoints, density_matrix_rs, .FALSE., matrix_s(1, 1)%matrix, &
                                       sab_nl, fmwork, pmat_ext=matrix_k)
      ELSE
         ! Γ-only SCF: the single k point is k = 0 and one matrix holds D_μν of all cells R
         DO ispin = 1, nspins
            CALL cp_fm_copy_general(matrix_k(1, 1, ispin), fmwork(1), kpoints%para_env)
            CALL copy_fm_to_dbcsr(fmwork(1), density_matrix_rs(ispin, 1)%matrix, &
                                  keep_sparsity=.TRUE.)
         END DO
      END IF
      CALL cp_fm_release(fmwork)

      CALL timestop(handle)

   END SUBROUTINE density_matrix_rs_from_bloch_matrices

! **************************************************************************************************
!> \brief Matrix in the basis of the SCF orbitals,
!>
!>          A_pq(k) = Σ_μν C*_μp(k) [ Σ_R e^{ik·R} A_μν(R) ] C_νq(k),
!>
!>        of a real matrix A_μν(R) in the atomic-orbital basis with symmetric or antisymmetric
!>        storage, A_νμ(-R) = ± A_μν(R), with the k-point operators of qs_kpoint_operators.
!>
!> \param qs_env ...
!> \param kpoints k points with the orbitals C_μp(k) of the SCF
!> \param matrix_rs A_μν(R), indexed (row, cell R)
!> \param matrix_row row of matrix_rs that is transformed
!> \param ispin spin of the orbitals C_μp(k)
!> \param matrix_mo A_pq(k), indexed (k point of the k-point group)
! **************************************************************************************************
   SUBROUTINE ao_matrix_rs_in_orbital_basis(qs_env, kpoints, matrix_rs, matrix_row, ispin, &
                                            matrix_mo)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_rs
      INTEGER, INTENT(IN)                                :: matrix_row, ispin
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT)     :: matrix_mo

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ao_matrix_rs_in_orbital_basis'

      CHARACTER                                          :: matrix_type
      INTEGER                                            :: handle, ikp_local, mirror_sign, n_ao, &
                                                            nkp_local
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: do_kpoints
      TYPE(cp_cfm_type)                                  :: work
      TYPE(cp_fm_type)                                   :: fm_all_ranks, fm_k_group
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_operator_context_type)                 :: operator_context

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, do_kpoints=do_kpoints)
      CALL get_kpoint_info(kpoints, kp_range=kp_range)
      nkp_local = kp_range(2) - kp_range(1) + 1

      ! A_μν(k) = Σ_R e^{ik·R} A_μν(R)
      IF (do_kpoints) THEN
         mirror_sign = 1
         matrix_type = dbcsr_get_matrix_type(matrix_rs(matrix_row, 1)%matrix)
         IF (matrix_type == dbcsr_type_antisymmetric) mirror_sign = -1
         CALL kpoint_operator_context_create(operator_context, kpoints, nspin=1)
         CALL kpoint_operator_prepare(operator_context, matrix_rs, kpoint_slot_ks, &
                                      matrix_row=matrix_row, &
                                      target_struct=matrix_mo(1)%matrix_struct, &
                                      mirror_sign=mirror_sign)
         ! all k-point groups take part in every round; a group without a further k point gets
         ! no matrix
         DO ikp_local = 1, MAXVAL(kpoints%kp_dist(2, :) - kpoints%kp_dist(1, :) + 1)
            CALL kpoint_operator_get(operator_context, ikp_local, 1, matrix_rs, &
                                     cmat=matrix_mo(MIN(ikp_local, nkp_local)), &
                                     matrix_row=matrix_row, &
                                     slot=kpoint_slot_ks)
         END DO
         CALL kpoint_operator_context_release(operator_context)
      ELSE
         ! Γ-only SCF: the single k point is k = 0 and one matrix holds A_μν of all cells R
         CALL ao_matrix_on_all_ranks_create(kpoints, fm_all_ranks)
         CALL cp_fm_create(fm_k_group, matrix_mo(1)%matrix_struct)
         CALL copy_dbcsr_to_fm(matrix_rs(matrix_row, 1)%matrix, fm_all_ranks)
         CALL cp_fm_copy_general(fm_all_ranks, fm_k_group, kpoints%para_env)
         CALL cp_fm_to_cfm(msourcer=fm_k_group, mtarget=matrix_mo(1))
         CALL cp_fm_release(fm_all_ranks)
         CALL cp_fm_release(fm_k_group)
      END IF

      ! A_pq(k) = Σ_μν C*_μp(k) A_μν(k) C_νq(k)
      DO ikp_local = 1, nkp_local
         kp => kpoints%kp_env(ikp_local)
         n_ao = kp%mos(ispin)%nao
         CALL cp_cfm_create(work, matrix_mo(ikp_local)%matrix_struct)
         CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, z_one, matrix_mo(ikp_local), &
                            kp%mos(ispin)%cmo_coeff, z_zero, work)
         CALL parallel_gemm('C', 'N', n_ao, n_ao, n_ao, z_one, kp%mos(ispin)%cmo_coeff, work, &
                            z_zero, matrix_mo(ikp_local))
         CALL cp_cfm_release(work)
      END DO

      CALL timestop(handle)

   END SUBROUTINE ao_matrix_rs_in_orbital_basis

! **************************************************************************************************
!> \brief Relaxed energy-weighted density matrix W_pq(k): with the divided difference
!>        (ε_p f_p - ε_q f_q)/(ε_p - ε_q) = f_p + ε_q F_pq of ε f and Z_pq = F_pq K^Hxc_pq[P],
!>
!>          W_pq(k) = W⁰_pq(k) + f_p(k) K^Hxc_pq(k)[P] + ε_q(k) Z_pq(k),
!>
!>        with p, q ordered such that f_p ≤ f_q. Both orders give the same W_pq when Z = F K^Hxc[P]
!>        holds exactly; the order f_p ≤ f_q keeps W Hermitian and gives the known expressions at
!>        T = 0: W_ij = W⁰_ij + K^Hxc_ij[P], W_ab = W⁰_ab, W_ai = W⁰_ai + ε_i Z_ai,
!>        W_ia = W⁰_ia + ε_i Z_ia (i, j occupied; a, b empty).
!>
!> \param kpoints k points with the orbital energies ε_p(k) of the SCF
!> \param unrelaxed_energy_weighted_density_matrix W⁰_pq(k), indexed (k point of the k-point
!>        group, spin)
!> \param kernel_relaxed_density_matrix K^Hxc_pq(k)[P], same indices
!> \param z_vector Z_pq(k), same indices
!> \param energy_weighted_density_matrix W_pq(k), same indices
! **************************************************************************************************
   SUBROUTINE energy_weighted_density_matrix_from_z_vector( &
      kpoints, unrelaxed_energy_weighted_density_matrix, kernel_relaxed_density_matrix, &
      z_vector, energy_weighted_density_matrix)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN) :: unrelaxed_energy_weighted_density_matrix, &
         kernel_relaxed_density_matrix, z_vector
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(INOUT)  :: energy_weighted_density_matrix

      INTEGER                                            :: i_col, i_row, ikp_local, ispin, &
                                                            ncol_local, nrow_local, p, q
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: maxocc
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation

      DO ispin = 1, SIZE(z_vector, 2)
         DO ikp_local = 1, SIZE(z_vector, 1)
            ASSOCIATE (mos => kpoints%kp_env(ikp_local)%mos(ispin))
               eigenvalues => mos%eigenvalues
               ! SCF occupations maxocc f_p(k), maxocc = 2 without spin polarisation, else 1
               occupation => mos%occupation_numbers
               maxocc = mos%maxocc
            END ASSOCIATE
            CALL cp_cfm_get_info(z_vector(ikp_local, ispin), nrow_local=nrow_local, &
                                 ncol_local=ncol_local, &
                                 row_indices=row_indices, col_indices=col_indices)
            ASSOCIATE (w_relaxed => energy_weighted_density_matrix(ikp_local, ispin)%local_data, &
                       kernel => kernel_relaxed_density_matrix(ikp_local, ispin)%local_data, &
                       z => z_vector(ikp_local, ispin)%local_data)
               w_relaxed(:, :) = &
                  unrelaxed_energy_weighted_density_matrix(ikp_local, ispin)%local_data
               DO i_col = 1, ncol_local
                  q = col_indices(i_col)
                  DO i_row = 1, nrow_local
                     p = row_indices(i_row)
                     w_relaxed(i_row, i_col) = w_relaxed(i_row, i_col) + &
                                               MIN(occupation(p), occupation(q))/maxocc* &
                                               kernel(i_row, i_col) + &
                                               eigenvalues(MERGE(q, p, occupation(p) <= &
                                                                 occupation(q)))*z(i_row, i_col)
                  END DO
               END DO
            END ASSOCIATE
         END DO
      END DO

   END SUBROUTINE energy_weighted_density_matrix_from_z_vector

! **************************************************************************************************
!> \brief y = -δP[x]: minus the change of the density matrix caused by a change x of the Kohn-Sham
!>        matrix at fixed number of electrons (module header),
!>
!>          y_pq(k) = -F_pq(k) x_pq(k),
!>
!>        followed by the change of the chemical potential of keep_electron_number_fixed. With the
!>        minus sign, x -> y is positive semidefinite in the inner product of
!>        weighted_inner_product, as conjugate gradients require. At T = 0, y_ai = x_ai/(ε_a - ε_i),
!>        y_ia = x_ia/(ε_a - ε_i) and y_pq = 0 otherwise.
!> \param kpoints k points with the orbital energies ε_p(k) and the chemical potential of the SCF
!> \param kT k_B T of the SCF, 0 without smearing
!> \param x x_pq(k), indexed (k point of the k-point group, spin)
!> \param y y_pq(k), same indices
! **************************************************************************************************
   SUBROUTINE minus_density_matrix_change(kpoints, kT, x, y)
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: kT
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: x
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(INOUT)  :: y

      INTEGER                                            :: i_col, i_row, ikp_local, ispin, &
                                                            ncol_local, nrow_local, p, q
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: maxocc
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation

      DO ispin = 1, SIZE(x, 2)
         DO ikp_local = 1, SIZE(x, 1)
            ASSOCIATE (mos => kpoints%kp_env(ikp_local)%mos(ispin))
               eigenvalues => mos%eigenvalues
               ! SCF occupations maxocc f_p(k), maxocc = 2 without spin polarisation, else 1
               occupation => mos%occupation_numbers
               maxocc = mos%maxocc
            END ASSOCIATE
            CALL cp_cfm_get_info(x(ikp_local, ispin), nrow_local=nrow_local, &
                                 ncol_local=ncol_local, &
                                 row_indices=row_indices, col_indices=col_indices)
            ASSOCIATE (x_local => x(ikp_local, ispin)%local_data, &
                       y_local => y(ikp_local, ispin)%local_data)
               DO i_col = 1, ncol_local
                  q = col_indices(i_col)
                  DO i_row = 1, nrow_local
                     p = row_indices(i_row)
                     y_local(i_row, i_col) = -occupation_divided_difference( &
                                             eigenvalues(p), eigenvalues(q), occupation(p)/maxocc, &
                                             occupation(q)/maxocc, kT)*x_local(i_row, i_col)
                  END DO
               END DO
            END ASSOCIATE
         END DO
      END DO
      CALL keep_electron_number_fixed(kpoints, kT, y)

   END SUBROUTINE minus_density_matrix_change

! **************************************************************************************************
!> \brief Changes the chemical potential μ by δμ = c so that a change P_pq(k) of the density
!>        matrix keeps the number of electrons fixed. δμ changes the diagonal of the density
!>        matrix by -f'_p δμ (module header):
!>
!>          P_pp(k) ← P_pp(k) - f'_p(k) c,   W_pp(k) ← W_pp(k) - ε_p(k) f'_p(k) c,
!>
!>          c = Σ_k w_k Σ_p Re P_pp(k) / Σ_k w_k Σ_p f'_p(k),
!>
!>        summed over both spins (one μ for both), so that Σ_k w_k Σ_p Re P_pp(k) = 0 afterwards.
!>        Without smearing (f' = 0) nothing is changed.
!> \param kpoints k points with the orbital energies ε_p(k) and the chemical potential of the SCF
!> \param kT k_B T of the SCF, 0 without smearing
!> \param density_matrix P_pq(k), indexed (k point of the k-point group, spin)
!> \param energy_weighted_density_matrix W_pq(k), same indices
! **************************************************************************************************
   SUBROUTINE keep_electron_number_fixed(kpoints, kT, density_matrix, &
                                         energy_weighted_density_matrix)
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: kT
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(INOUT)  :: density_matrix
      TYPE(cp_cfm_type), DIMENSION(:, :), &
         INTENT(INOUT), OPTIONAL                         :: energy_weighted_density_matrix

      INTEGER                                            :: i_col, i_row, i_sweep, ikp_local, ispin, &
                                                            ncol_local, nrow_local, p
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: derivative, derivative_sum, &
                                                            electron_number_change, maxocc, shift
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation, wkp

      IF (kT == 0.0_dp) RETURN
      CALL get_kpoint_info(kpoints, kp_range=kp_range, wkp=wkp)
      ! sweep 1: Σ_k w_k Σ_p Re P_pp(k) and Σ_k w_k Σ_p f'_p(k); sweep 2: change of the diagonal
      electron_number_change = 0.0_dp
      derivative_sum = 0.0_dp
      DO i_sweep = 1, 2
         DO ispin = 1, SIZE(density_matrix, 2)
            DO ikp_local = 1, SIZE(density_matrix, 1)
               ASSOCIATE (mos => kpoints%kp_env(ikp_local)%mos(ispin))
                  eigenvalues => mos%eigenvalues
                  occupation => mos%occupation_numbers
                  maxocc = mos%maxocc
               END ASSOCIATE
               CALL cp_cfm_get_info(density_matrix(ikp_local, ispin), nrow_local=nrow_local, &
                                    ncol_local=ncol_local, row_indices=row_indices, &
                                    col_indices=col_indices)
               DO i_col = 1, ncol_local
                  p = col_indices(i_col)
                  DO i_row = 1, nrow_local
                     IF (row_indices(i_row) /= p) CYCLE
                     derivative = occupation_derivative(occupation(p)/maxocc, kT)
                     ASSOCIATE (p_pp => density_matrix(ikp_local, ispin)%local_data(i_row, i_col), &
                                w_k => wkp(kp_range(1) + ikp_local - 1))
                        IF (i_sweep == 1) THEN
                           electron_number_change = electron_number_change + w_k*REAL(p_pp, dp)
                           derivative_sum = derivative_sum + w_k*derivative
                        ELSE
                           shift = -derivative*electron_number_change/derivative_sum
                           p_pp = p_pp + shift
                           IF (PRESENT(energy_weighted_density_matrix)) THEN
                              energy_weighted_density_matrix(ikp_local, ispin)% &
                                 local_data(i_row, i_col) = &
                                 energy_weighted_density_matrix(ikp_local, ispin)% &
                                 local_data(i_row, i_col) + eigenvalues(p)*shift
                           END IF
                        END IF
                     END ASSOCIATE
                  END DO
               END DO
            END DO
         END DO
         IF (i_sweep == 1) THEN
            CALL kpoints%para_env%sum(electron_number_change)
            CALL kpoints%para_env%sum(derivative_sum)
            IF (derivative_sum == 0.0_dp) RETURN
         END IF
      END DO

   END SUBROUTINE keep_electron_number_fixed

! **************************************************************************************************
!> \brief k_B T of the Fermi-Dirac smearing of the SCF, 0 without smearing. Stops for smearing
!>        methods other than Fermi-Dirac and for two chemical potentials (UKS with a fixed
!>        magnetic moment), for which the formulas of the module header do not hold.
!> \param qs_env ...
!> \return k_B T
! **************************************************************************************************
   FUNCTION scf_electronic_temperature(qs_env) RESULT(kT)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp)                                      :: kT

      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL get_qs_env(qs_env, scf_control=scf_control, dft_control=dft_control)
      kT = 0.0_dp
      IF (.NOT. scf_control%smear%do_smear) RETURN
      IF (scf_control%smear%method /= smear_fermi_dirac) THEN
         CPABORT("Z-vector equation with smearing: only SMEAR%METHOD FERMI_DIRAC is implemented")
      END IF
      IF (dft_control%nspins == 2 .AND. &
          smearing_separate_spin(scf_control%smear%fixed_mag_mom)) THEN
         CALL cp_abort(__LOCATION__, "Z-vector equation with smearing: only one chemical "// &
                       "potential for both spins is implemented (FIXED_MAGNETIC_MOMENT < -1)")
      END IF
      kT = scf_control%smear%electronic_temperature

   END FUNCTION scf_electronic_temperature

! **************************************************************************************************
!> \brief f' = df/dε = -f (1 - f)/k_BT of the Fermi-Dirac occupation, 0 at T = 0.
!> \param occupation f
!> \param kT k_B T
!> \return f'
! **************************************************************************************************
   ELEMENTAL FUNCTION occupation_derivative(occupation, kT) RESULT(derivative)
      REAL(KIND=dp), INTENT(IN)                          :: occupation, kT
      REAL(KIND=dp)                                      :: derivative

      derivative = 0.0_dp
      IF (kT > 0.0_dp) derivative = -occupation*(1.0_dp - occupation)/kT

   END FUNCTION occupation_derivative

! **************************************************************************************************
!> \brief Divided difference F_pq = (f_p - f_q)/(ε_p - ε_q) of the occupations, f' for ε_p = ε_q.
!>        Near-degenerate orbitals use f_p - f_q = -f_p (1 - f_q) (e^y - 1), y = (ε_p - ε_q)/k_BT,
!>        which has no cancellation.
!> \param e_p ε_p
!> \param e_q ε_q
!> \param f_p occupation of p
!> \param f_q occupation of q
!> \param kT k_B T, 0 without smearing
!> \return F_pq
! **************************************************************************************************
   ELEMENTAL FUNCTION occupation_divided_difference(e_p, e_q, f_p, f_q, kT) RESULT(divided)
      REAL(KIND=dp), INTENT(IN)                          :: e_p, e_q, f_p, f_q, kT
      REAL(KIND=dp)                                      :: divided

      REAL(KIND=dp)                                      :: y

      IF (kT == 0.0_dp) THEN
         divided = 0.0_dp
         IF (f_p /= f_q) divided = (f_p - f_q)/(e_p - e_q)
      ELSE
         y = (e_p - e_q)/kT
         IF (ABS(y) > 0.5_dp) THEN
            divided = (f_p - f_q)/(e_p - e_q)
         ELSE IF (ABS(y) > 1.0E-3_dp) THEN
            divided = -f_p*(1.0_dp - f_q)*(EXP(y) - 1.0_dp)/(e_p - e_q)
         ELSE
            ! (e^y - 1)/y to y^3, error below 1E-14
            divided = -f_p*(1.0_dp - f_q)*(1.0_dp + y/2.0_dp + y**2/6.0_dp + y**3/24.0_dp)/kT
         END IF
      END IF

   END FUNCTION occupation_divided_difference

! **************************************************************************************************
!> \brief y_pq(k) ← beta y_pq(k) + alpha x_pq(k)
!> \param alpha ...
!> \param x indexed (k point of the k-point group, spin)
!> \param beta ...
!> \param y same indices
! **************************************************************************************************
   SUBROUTINE add_scaled_matrices(alpha, x, beta, y)
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: x
      REAL(KIND=dp), INTENT(IN)                          :: beta
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(INOUT)  :: y

      INTEGER                                            :: ikp_local, ispin

      DO ispin = 1, SIZE(x, 2)
         DO ikp_local = 1, SIZE(x, 1)
            CALL cp_cfm_scale_and_add(CMPLX(beta, 0.0_dp, KIND=dp), y(ikp_local, ispin), &
                                      CMPLX(alpha, 0.0_dp, KIND=dp), x(ikp_local, ispin))
         END DO
      END DO

   END SUBROUTINE add_scaled_matrices

! **************************************************************************************************
!> \brief Inner product Σ_k w_k Re Σ_pq x*_pq(k) y_pq(k), summed over the spins and the k points
!>        of all k-point groups.
!> \param kpoints ...
!> \param x indexed (k point of the k-point group, spin)
!> \param y same indices
!> \return ...
! **************************************************************************************************
   FUNCTION weighted_inner_product(kpoints, x, y) RESULT(inner_product)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: x, y
      REAL(KIND=dp)                                      :: inner_product

      COMPLEX(KIND=dp)                                   :: trace
      INTEGER                                            :: ikp_local, ispin
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp

      CALL get_kpoint_info(kpoints, kp_range=kp_range, wkp=wkp)
      inner_product = 0.0_dp
      DO ispin = 1, SIZE(x, 2)
         DO ikp_local = 1, SIZE(x, 1)
            CALL cp_cfm_trace(x(ikp_local, ispin), y(ikp_local, ispin), trace, &
                              conjugate_a=.TRUE., local=.TRUE.)
            inner_product = inner_product + wkp(kp_range(1) + ikp_local - 1)*REAL(trace, dp)
         END DO
      END DO
      CALL kpoints%para_env%sum(inner_product)

   END FUNCTION weighted_inner_product

! **************************************************************************************************
!> \brief Creates matrices Y_pq(k) = 0 in the basis of the SCF orbitals, for the k points of the
!>        k-point group and the spins, in the matrix layout of the k-point group.
!> \param qs_env ...
!> \param kpoints ...
!> \param matrices indexed (k point of the k-point group, spin)
! **************************************************************************************************
   SUBROUTINE orbital_basis_matrices_create(qs_env, kpoints, matrices)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: matrices

      INTEGER                                            :: ikp_local, ispin
      INTEGER, DIMENSION(2)                              :: kp_range
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL get_qs_env(qs_env, dft_control=dft_control)
      CALL get_kpoint_info(kpoints, kp_range=kp_range)
      ALLOCATE (matrices(kp_range(2) - kp_range(1) + 1, dft_control%nspins))
      DO ispin = 1, dft_control%nspins
         DO ikp_local = 1, kp_range(2) - kp_range(1) + 1
            kp => kpoints%kp_env(ikp_local)
            CALL cp_cfm_create(matrices(ikp_local, ispin), kp%pmat(1, ispin)%matrix_struct, &
                               set_zero=.TRUE.)
         END DO
      END DO

   END SUBROUTINE orbital_basis_matrices_create

! **************************************************************************************************
!> \brief ...
!> \param matrices indexed (k point of the k-point group, spin)
! **************************************************************************************************
   SUBROUTINE orbital_basis_matrices_release(matrices)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: matrices

      INTEGER                                            :: ikp_local, ispin

      DO ispin = 1, SIZE(matrices, 2)
         DO ikp_local = 1, SIZE(matrices, 1)
            CALL cp_cfm_release(matrices(ikp_local, ispin))
         END DO
      END DO
      DEALLOCATE (matrices)

   END SUBROUTINE orbital_basis_matrices_release

! **************************************************************************************************
!> \brief Full matrix n_AO x n_AO distributed over all ranks of the k points (all k-point groups).
!> \param kpoints ...
!> \param fm_matrix created here; the caller releases it
! **************************************************************************************************
   SUBROUTINE ao_matrix_on_all_ranks_create(kpoints, fm_matrix)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_matrix

      INTEGER                                            :: n_ao
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct

      NULLIFY (fm_struct)
      n_ao = kpoints%kp_env(1)%mos(1)%nao
      CALL cp_fm_struct_create(fm_struct, context=kpoints%blacs_env_all, &
                               para_env=kpoints%para_env, &
                               nrow_global=n_ao, ncol_global=n_ao)
      CALL cp_fm_create(fm_matrix, fm_struct)
      CALL cp_fm_struct_release(fm_struct)

   END SUBROUTINE ao_matrix_on_all_ranks_create

! **************************************************************************************************
!> \brief Adds the plane-wave part of the strain derivative of
!>
!>          ∫ n_P(r) ( v_H[n + n_core](r) + v_xc[n](r) ) dr
!>          n_P(r) = Σ_R Σ_μν P_μν(R) φ_μ^0(r) φ_ν^R(r)
!>
!>        to the virial (CP2K convention of pv_virial), as in update_mp2_forces (α, β = x, y, z):
!>
!>          -δ_αβ ∫ n_P (v_H + v_xc) - 2/(4π) ∫ ∂_α v_H[n + n_core] ∂_β v_H[n_P]
!>
!>        With GAPW, n and n_P are the soft densities, and the compensation charges of n (with the
!>        nuclear charges) and of n_P enter v_H instead of n_core.
!>
!> \param qs_env ...
!> \param matrix_p P_μν(R), indexed (spin, cell R)
!> \param v_xc v^xc_σ[n] of the electron density n(r) of the SCF
!> \param local_rho_set_p GAPW: compensation charges of n_P; not associated with GPW
! **************************************************************************************************
   SUBROUTINE add_hartree_xc_virial_of_relaxed_density_matrix(qs_env, matrix_p, v_xc, &
                                                              local_rho_set_p)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_p
      TYPE(pw_r3d_rs_type), DIMENSION(:), INTENT(IN)     :: v_xc
      TYPE(local_rho_type), POINTER                      :: local_rho_set_p

      INTEGER                                            :: alpha, ispin
      REAL(KIND=dp)                                      :: e_xc, ehartree, h_stress(3, 3)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_p_spin
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(pw_c1d_gs_type)                               :: pot_g, rho_p_g, rho_p_spin_g, rho_tot_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_poisson_type), POINTER                     :: poisson_env
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type)                               :: rho_p_r
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(virial_type), POINTER                         :: virial

      CALL get_qs_env(qs_env, ks_env=ks_env, pw_env=pw_env, rho=rho, virial=virial, &
                      para_env=para_env, dft_control=dft_control)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool, poisson_env=poisson_env)
      CALL pool%create_pw(rho_p_r)
      CALL pool%create_pw(rho_p_g)
      CALL pool%create_pw(rho_p_spin_g)
      CALL pool%create_pw(pot_g)
      CALL pool%create_pw(rho_tot_g)

      ! n_P(r) and e_xc = ∫ n_P v_xc
      e_xc = 0.0_dp
      CALL pw_zero(rho_p_g)
      DO ispin = 1, dft_control%nspins
         matrix_p_spin => matrix_p(ispin, :)
         CALL calculate_rho_elec(matrix_p_kp=matrix_p_spin, rho=rho_p_r, &
                                 rho_gspace=rho_p_spin_g, ks_env=ks_env, &
                                 soft_valid=dft_control%qs_control%gapw)
         CALL pw_axpy(rho_p_spin_g, rho_p_g)
         IF (dft_control%qs_control%gapw_xc) THEN
            CALL calculate_rho_elec(matrix_p_kp=matrix_p_spin, rho=rho_p_r, &
                                    rho_gspace=rho_p_spin_g, ks_env=ks_env, soft_valid=.TRUE.)
         END IF
         e_xc = e_xc + pw_integral_ab(rho_p_r, v_xc(ispin))
      END DO
      IF (dft_control%qs_control%gapw) CALL pw_axpy(local_rho_set_p%rho0_mpole%rho0_s_gs, rho_p_g)

      ! ehartree = 1/2 ∫ n_P v_H[n + n_core],
      ! h_stress = δ_αβ ehartree - 1/(4π) ∫ ∂_α v_H[n + n_core] ∂_β v_H[n_P]
      CALL calc_rho_tot_gspace(rho_tot_g, qs_env, rho)
      CALL pw_poisson_solve(poisson_env, density=rho_p_g, ehartree=ehartree, vhartree=pot_g, &
                            h_stress=h_stress, aux_density=rho_tot_g)
      h_stress(:, :) = 2.0_dp*h_stress
      DO alpha = 1, 3
         h_stress(alpha, alpha) = h_stress(alpha, alpha) - 4.0_dp*ehartree - e_xc
      END DO
      virial%pv_ehartree = virial%pv_ehartree + h_stress/REAL(para_env%num_pe, dp)
      virial%pv_virial = virial%pv_virial + h_stress/REAL(para_env%num_pe, dp)

      CALL pool%give_back_pw(rho_p_r)
      CALL pool%give_back_pw(rho_p_g)
      CALL pool%give_back_pw(rho_p_spin_g)
      CALL pool%give_back_pw(pot_g)
      CALL pool%give_back_pw(rho_tot_g)

   END SUBROUTINE add_hartree_xc_virial_of_relaxed_density_matrix

! **************************************************************************************************
!> \brief GAPW part of step 3 of forces_from_relaxed_density_matrix_kp: the one-centre Hartree and
!>        xc potentials of the electron density n(r) of the SCF with the displaced one-centre
!>        projections of n_P(r), and the displaced compensation charges of n_P(r) in v_H[n](r),
!>
!>          Σ_A ∂/∂R_A [ E_xc[n_A¹] - E_xc[ñ_A¹] + E_H[n_A¹ + n⁰_A] - E_H[ñ_A¹ + n⁰_A] ]
!>
!>        at fixed n(r), with n_A¹, ñ_A¹, n⁰_A of n(r) and n_P(r) in the bilinear terms.
!>
!> \param qs_env ...
!> \param matrix_p P_μν(R), indexed (spin, cell R)
!> \param v_hartree v_H[n](r) of the SCF, multiplied with the volume element
!> \param local_rho_set_scf one-centre densities of n(r); released here
!> \param local_rho_set_p one-centre densities of n_P(r); released here
! **************************************************************************************************
   SUBROUTINE add_one_centre_forces_of_relaxed_density_matrix(qs_env, matrix_p, v_hartree, &
                                                              local_rho_set_scf, local_rho_set_p)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_p
      TYPE(pw_r3d_rs_type), POINTER                      :: v_hartree
      TYPE(local_rho_type), POINTER                      :: local_rho_set_scf, local_rho_set_p

      INTEGER                                            :: i_img, ispin, natom, nimages, nspins
      REAL(KIND=dp)                                      :: energy_hartree_1c, exc1
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, one_centre_matrix
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hartree_local_type), POINTER                  :: hartree_local
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb

      NULLIFY (hartree_local, one_centre_matrix)
      CALL get_qs_env(qs_env, dft_control=dft_control, matrix_s_kp=matrix_s, natom=natom, &
                      para_env=para_env, sab_orb=sab_orb)
      nimages = dft_control%nimages
      nspins = dft_control%nspins

      ! one-centre xc and Hartree potentials of n, integrals stored on local_rho_set_scf
      exc1 = 0.0_dp
      CALL calculate_vxc_atom(qs_env, .FALSE., exc1, &
                              rho_atom_set_external=local_rho_set_scf%rho_atom_set)
      IF (dft_control%qs_control%gapw) THEN
         CALL hartree_local_create(hartree_local)
         CALL init_coulomb_local(hartree_local, natom)
         CALL Vh_1c_gg_integrals(qs_env, energy_hartree_1c, hartree_local%ecoul_1c, &
                                 local_rho_set_p, para_env, tddft=.TRUE., &
                                 local_rho_set_2nd=local_rho_set_scf, core_2nd=.FALSE.)
         CALL hartree_local_release(hartree_local)

         ! displaced compensation charges of n_P in v_H[n]
         CALL integrate_vhg0_rspace(qs_env, v_hartree, para_env, calculate_forces=.TRUE., &
                                    local_rho_set=local_rho_set_p, local_rho_set_2nd=local_rho_set_scf)
      END IF

      ! displaced one-centre projections of n_P; update_ks_atom also adds the one-centre matrix
      ! elements to one_centre_matrix(spin, cell R), which are not used
      CALL dbcsr_allocate_matrix_set(one_centre_matrix, nspins, nimages)
      DO ispin = 1, nspins
         DO i_img = 1, nimages
            ALLOCATE (one_centre_matrix(ispin, i_img)%matrix)
            CALL dbcsr_create(one_centre_matrix(ispin, i_img)%matrix, &
                              template=matrix_s(1, i_img)%matrix)
            CALL cp_dbcsr_alloc_block_from_nbl(one_centre_matrix(ispin, i_img)%matrix, sab_orb)
         END DO
      END DO
      CALL update_ks_atom(qs_env, one_centre_matrix, matrix_p, forces=.TRUE., &
                          rho_atom_external=local_rho_set_scf%rho_atom_set)
      CALL dbcsr_deallocate_matrix_set(one_centre_matrix)

      CALL local_rho_set_release(local_rho_set_p)
      CALL local_rho_set_release(local_rho_set_scf)

   END SUBROUTINE add_one_centre_forces_of_relaxed_density_matrix

! **************************************************************************************************
!> \brief Rebuilds the GAPW projections ⟨p_A|ϕ_μ⟩ of the atomic orbitals ϕ_μ on the one-centre
!>        projectors p_A of the atoms A, with their derivatives with respect to the atomic
!>        positions, which a caller inside qs_energies (DFT%SOC, RI_RS_RPA) does not have yet.
!> \param qs_env Quickstep environment; its one-centre projections are replaced
! **************************************************************************************************
   SUBROUTINE build_one_centre_projections_with_derivatives(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: nkind
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sap_oce
      TYPE(oce_matrix_type), POINTER                     :: oce
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, oce=oce, sap_oce=sap_oce, qs_kind_set=qs_kind_set, &
                      particle_set=particle_set, nkind=nkind, dft_control=dft_control)
      CALL create_oce_set(oce)
      CALL allocate_oce_set(oce, nkind)
      CALL build_oce_matrices(oce%intac, .TRUE., 1, qs_kind_set, particle_set, sap_oce, &
                              dft_control%qs_control%gapw_control%eps_fit)
      CALL set_qs_env(qs_env, oce=oce)

   END SUBROUTINE build_one_centre_projections_with_derivatives

! **************************************************************************************************
!> \brief Creates local_rho_set with the GAPW one-centre densities n_A¹, ñ_A¹ and the compensation
!>        charges n⁰_A of the electron density of a density matrix D_μν(R), as the Kohn-Sham
!>        build forms them for the electron density of the SCF.
!>
!> \param qs_env ...
!> \param density_matrix D_μν(R), indexed (spin, cell R)
!> \param include_nuclear_charges n⁰_A contains the nuclear charges, as for the density of the SCF
!> \param local_rho_set created here; the caller releases it with local_rho_set_release
! **************************************************************************************************
   SUBROUTINE create_local_rho_set_of_density_matrix(qs_env, density_matrix, &
                                                     include_nuclear_charges, local_rho_set)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_matrix
      LOGICAL, INTENT(IN)                                :: include_nuclear_charges
      TYPE(local_rho_type), POINTER                      :: local_rho_set

      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(oce_matrix_type), POINTER                     :: oce
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, qs_kind_set=qs_kind_set, &
                      dft_control=dft_control, para_env=para_env, pw_env=pw_env, oce=oce, &
                      sab_orb=sab_orb)
      CALL local_rho_set_create(local_rho_set)
      CALL allocate_rho_atom_internals(local_rho_set%rho_atom_set, atomic_kind_set, qs_kind_set, &
                                       dft_control, para_env)
      IF (dft_control%qs_control%gapw) THEN
         IF (include_nuclear_charges) THEN
            CALL init_rho0(local_rho_set, qs_env, dft_control%qs_control%gapw_control)
         ELSE
            CALL init_rho0(local_rho_set, qs_env, dft_control%qs_control%gapw_control, zcore=0.0_dp)
         END IF
         CALL rho0_s_grid_create(pw_env, local_rho_set%rho0_mpole)
      END IF

      CALL calculate_rho_atom_coeff(qs_env, density_matrix, local_rho_set%rho_atom_set, &
                                    qs_kind_set, oce, sab_orb, para_env)
      CALL prepare_gapw_den(qs_env, local_rho_set, do_rho0=dft_control%qs_control%gapw)

   END SUBROUTINE create_local_rho_set_of_density_matrix

END MODULE kpoint_z_vector_solver
