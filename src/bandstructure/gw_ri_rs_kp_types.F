!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Work data of periodic RI-RS GW with full k-point sampling.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE gw_ri_rs_kp_types
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_transform,                ONLY: kp_transform_plan_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE ri_rs_kp_types,                  ONLY: ri_matrix_of_q_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_kp_types'

   PUBLIC :: rpa_forces_stress_type
   PUBLIC :: gamma_atom_projection_type, gamma_correction_type, gwkp_type, &
             sigma_projection_type
   PUBLIC :: compensation_gaussians_type, compensation_steep_pairs_type, one_centre_expansion_type

   ! Compensation Gaussians g_c of the atoms with steep AO functions (compensation_gaussians_of_atoms):
   ! atom, lm = l² + l + m + 1 and exponent of each c; index and exponent of the smooth Gaussian s(c)
   ! of the same atom and lm; atom positions folded into the cell; largest l of the one-centre
   ! expansion of each atom
   TYPE compensation_gaussians_type
      INTEGER, ALLOCATABLE       :: atom(:), lm(:), smooth_index(:), l_one_centre(:)
      REAL(KIND=dp), ALLOCATABLE :: exponent(:), smooth_exponent(:), atom_positions(:, :)
   END TYPE compensation_gaussians_type

   ! Pairs (c, h) of a compensation Gaussian c and a steep function h of the same atom, ordered by c:
   ! the steep AO functions of all atoms, and per pair h, c and the index of h in hard_aos
   TYPE compensation_steep_pairs_type
      INTEGER, ALLOCATABLE :: hard_aos(:), ao(:), comp(:), hard(:)
   END TYPE compensation_steep_pairs_type

   ! One-centre expansion of the AO functions around an atom (one_centre_expansion_of_ao_functions):
   ! l <= l_max, radial grid r_i, Coulomb kernel K_L(r_i, r_j), ∫ Y_a Y_b Y_LM dΩ, n_rad(l) radial
   ! basis functions u_lp(r_i), coefficients of the valence functions of the cells R of this rank and
   ! of the steep functions of the atom in cell 0
   TYPE one_centre_expansion_type
      INTEGER                    :: l_max = 0
      INTEGER, ALLOCATABLE       :: n_rad(:), cells(:, :)
      REAL(KIND=dp), ALLOCATABLE :: radius(:), coulomb_kernel(:, :, :), gaunt(:, :, :), &
                                    radial_basis(:, :, :), valence_cells(:, :, :), hard(:, :)
   END TYPE one_centre_expansion_type

   ! Γ-point correction of W per real-space cell R, kept factored from the grid vectors:
   ! head_cell_tau(R,τ) multiplies Z_l0 Z_l'0*, and the wing of R at τ is
   ! Σ_ω cos(τ,ω) wing_cartesian(:,:,ω) wing_cell_frequency(:,ω,R).
   TYPE :: gamma_correction_type
      COMPLEX(KIND=dp), ALLOCATABLE :: head_cell_tau(:, :), wing_cartesian(:, :, :), &
                                       wing_cell_frequency(:, :, :)
   END TYPE gamma_correction_type

   TYPE gamma_atom_projection_type
      INTEGER                    :: first = 0
      INTEGER, ALLOCATABLE       :: positions(:)
      REAL(KIND=dp), ALLOCATABLE :: values(:, :)
   END TYPE gamma_atom_projection_type

   ! One matrix job per native inversion pair; every target keeps its own orbital.
   TYPE sigma_projection_type
      INTEGER, ALLOCATABLE          :: jobs(:, :), counts(:), mesh_index(:), partner(:), &
                                       partner_slot(:)
      COMPLEX(KIND=dp), ALLOCATABLE :: partner_orbitals(:, :, :, :)
      INTEGER                       :: first_image(3) = 0, last_image(3) = 0
      REAL(KIND=dp), ALLOCATABLE    :: image_weights(:, :, :)
   END TYPE sigma_projection_type

   ! Work data shared by the periodic GW stages; input settings remain in bs_env.
   TYPE :: gwkp_type
      REAL(KIND=dp), ALLOCATABLE                 :: eigenvalues_G(:, :, :)
      COMPLEX(dp), ALLOCATABLE                  :: psi_lm_k(:, :, :, :)
      REAL(dp), ALLOCATABLE                     :: sigma_c_bands(:, :, :, :, :), sigma_x_bands(:, :, :)
      ! Band Bloch orbitals on the RI-RS grid, only of the band k points owned in the Σ ranks, MOD(k-1,P).
      COMPLEX(dp), ALLOCATABLE                  :: band_orbitals(:, :, :, :)
      TYPE(sigma_projection_type)               :: sigma_projection
      ! Charge neutralisation of the fitted densities ψ*ψ in χ(q), see compute_W0: e(q) = M(q) c/|c|
      ! and
      ! X(q,iω) = M(q) (s/N_k) Σ_k,ia d_ia m_ia* w_ia(iω) per owned q, L0(iω) = (s/N_k) Σ_k,ia |m_ia|² w_ia(iω).
      COMPLEX(dp), ALLOCATABLE                  :: leak_e(:, :), leak_x(:, :, :)
      REAL(dp), ALLOCATABLE                     :: leak_l0(:)
      ! Core functions off the grid: M(q)⁻¹ U(q), U_Pc(q) = (φ_P|v|g_c)(q) of the RI functions and the
      ! compensation Gaussians, per owned q (coulomb_of_ri_functions_and_compensation_gaussians)
      COMPLEX(dp), ALLOCATABLE                  :: compensation_fit_coulomb(:, :, :)
      ! RPA with core functions off the grid: χ over the RI functions P and the compensation Gaussians
      ! c (compensation_rows_of_bands). Rows appended to ψ on the grid: position of their atom, their c
      ! and sign ±1; Z(q) and K(q) over P and c, (grid point or row, P or c, owned q)
      REAL(dp), ALLOCATABLE                     :: compensation_row_positions(:, :), &
                                                   compensation_row_sign(:)
      INTEGER, ALLOCATABLE                      :: compensation_row_gaussian(:)
      COMPLEX(dp), ALLOCATABLE                  :: Z_lP_q_with_compensation(:, :, :), &
                                                   K_q_with_compensation(:, :, :)
      ! RPA forces and stress: W_PQ_tau then holds dE_c/dχ_PQ(q,iτ) instead of Wᶜ
      LOGICAL                                   :: rpa_derivative = .FALSE.
      ! v0 = M(0)⁻¹ c/|c| (unit charge)
      COMPLEX(dp), ALLOCATABLE                  :: leak_charge_coefficients(:)
      ! Per owned q, in the eigenbasis of M(q): dE_c/dK(q) for K = M⁻¹ V M⁻¹ (gamma_K); dE_c/dM(q)
      ! through the charge neutralisation (gamma_metric). Charge direction c/|c|, X0(iω),
      ! M(0)⁻¹ X0(iω) and χ_PQ(0,iω) of the charge neutralisation.
      COMPLEX(dp), ALLOCATABLE                  :: gamma_K(:, :, :), &
                                                   gamma_metric(:, :, :), &
                                                   leak_charge_direction(:), leak_x_zero(:, :), &
                                                   leak_x_coefficients(:, :), chi_zero(:, :, :)
      ! Bloch phases exp(i q·τ_A(P)) of the atom A(P) of RI function P per owned q, and
      ! dE_c/d(fractional τ_A) through these phases
      COMPLEX(dp), ALLOCATABLE                  :: leak_bloch_phases(:, :)
      INTEGER, ALLOCATABLE                      :: ri_function_atom(:)
      REAL(dp), ALLOCATABLE                     :: leak_bloch_phase_gradient(:, :)
      ! Even k meshes (q = 0 is not a mesh point): dE_c/dχ_PQ(0,iτ_t) on the grid is
      ! g (β_t g - h_t)ᴴ - h_t gᴴ; dE_c/dZ(0) (chi_z_adjoint_zero) and dE_c/dM(0)
      COMPLEX(dp), ALLOCATABLE                  :: chi_zero_adjoint_g(:), &
                                                   chi_zero_adjoint_h(:, :), &
                                                   chi_z_adjoint_zero(:, :), gamma_metric_zero(:, :)
      REAL(dp), ALLOCATABLE                     :: chi_zero_adjoint_beta(:)
      ! Finite temperature, terms n = m of χ(q=0) (compute_charge_leak_q0):
      ! ρ_l = (s/N_k) Σ_σ Σ_nk f_nk (1 - f_nk) |ψ_nk(r_l)|²
      REAL(dp), ALLOCATABLE                     :: density_f_one_minus_f(:)
      ! dE_c/dŶ_P with Ŷ_P = Σ_l Z*_lP(q=0) ρ_l
      COMPLEX(dp), ALLOCATABLE                  :: dE_c_d_fitted_density(:)
      ! dE_c/dN with N = (s/N_k) Σ_σ Σ_nk f_nk (1 - f_nk)
      REAL(dp)                                  :: dE_c_d_sum_f_one_minus_f = 0.0_dp
      ! t = 1/|c|, the exact value of the charge Σ_P c*_P ⟨P|ψ_nk ψ*_nk⟩ in units of |c|
      REAL(dp)                                  :: exact_ll_charge = 0.0_dp
      ! RPA correlation energy per unit cell, summed from the Cholesky factors of ε(q,iω) in compute_W0
      REAL(dp)                                  :: e_c_rpa = 0.0_dp
      ! E^EXX per unit cell without the correction of the 1/q² singularity,
      ! (1/N_k) Σ_q Tr[K(q) Φ_PQ(q)], from compute_chi_z_adjoint (runs with forces or stress)
      REAL(dp)                                  :: e_exx_from_exchange_adjoint = 0.0_dp
      TYPE(mp_para_env_type), POINTER           :: group_env => NULL()
      INTEGER                                   :: ngroups = 1, my_group = 0
      ! Progress of the χ and Σc time loops in the group of rank 0, counted in k points of G and Σ
      ! (and q points of χ); k_points_total = 0 outside these loops.
      INTEGER(KIND=int_8)                       :: k_points_done = 0, k_points_total = 0
      INTEGER                                   :: next_progress = 1
      REAL(dp)                                  :: progress_start = 0.0_dp
      CHARACTER(LEN=32)                         :: progress_label = ''
      TYPE(gamma_correction_type)               :: gamma_correction
      TYPE(ri_matrix_of_q_type), ALLOCATABLE :: chi_q_frequency(:), W_PQ_tau(:)
      ! AO image operators retained only until the Γ-point correction contraction.
      TYPE(dbcsr_p_type), POINTER               :: gamma_corr_d(:, :) => NULL(), &
                                                   gamma_corr_h(:, :) => NULL(), gamma_corr_s(:, :) => NULL()
      TYPE(kp_transform_plan_type)              :: gamma_corr_plan, gamma_corr_scf_plan
      INTEGER, POINTER                          :: gamma_corr_index_to_cell(:, :) => NULL(), &
                                                   gamma_corr_cell_to_index(:, :, :) => NULL()
   END TYPE gwkp_type

   ! RI_RS_RPA forces and stress: intermediates of add_rpa_ri_rs_forces_and_stress. Every array is
   ! allocated by the routine that computes it and released by the last routine that reads it.
   TYPE rpa_forces_stress_type
      ! dE/dR_A and strain derivative of E = E^EXX + E_c^RPA - E^xc
      REAL(dp), ALLOCATABLE                     :: dE_dR(:, :)
      REAL(dp)                                  :: virial(3, 3) = 0.0_dp
      ! -⟨ψ_pk|v^xc|ψ_qk⟩, unrelaxed density matrices Θ_pq(k), Θ̃_pq(k), dE/dϕ_μ(r_l) and the
      ! orbital coefficients C_μn(k), all for the k points of this rank and every spin
      COMPLEX(dp), ALLOCATABLE                  :: minus_xc_mo(:, :, :, :), theta(:, :, :, :), &
                                                   theta_energy(:, :, :, :), xi(:, :, :, :), &
                                                   mo_coeff(:, :, :, :)
      ! dE_c/dZ_lP(q), dE/dM_PQ(q), dE/dV_PQ(q) for the q points of this rank
      COMPLEX(dp), ALLOCATABLE                  :: chi_z_adjoint(:, :, :), gamma_M(:, :, :), &
                                                   gamma_V(:, :, :)
   END TYPE rpa_forces_stress_type

END MODULE gw_ri_rs_kp_types
