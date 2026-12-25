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
      ! Core functions with forces: ψ_nk(r_l) from the valence rows of the SCF coefficients, for E^EXX
      ! (psi_lm_k holds the orbitals projected onto the valence basis, for χ)
      COMPLEX(dp), ALLOCATABLE                  :: psi_valence_rows_lm_k(:, :, :, :)
      ! Σ^c_nn(k,±i|τ_j|), indexed (n, k, j, sign of τ, spin)
      REAL(dp), ALLOCATABLE                     :: sigma_c_bands(:, :, :, :, :), sigma_x_bands(:, :, :)
      ! Band Bloch orbitals on the RI-RS grid, only of the band k points owned in the Σ ranks, MOD(k-1,P).
      COMPLEX(dp), ALLOCATABLE                  :: band_orbitals(:, :, :, :)
      TYPE(sigma_projection_type)               :: sigma_projection
      ! Charge neutralisation of the fitted densities ψ*ψ in χ(q), see compute_W0: e(q) = M(q) c/|c|
      ! and
      ! X(q,iω) = M(q) (s/N_k) Σ_k,ia d_ia m_ia* w_ia(iω) per owned q, L0(iω) = (s/N_k) Σ_k,ia |m_ia|² w_ia(iω).
      COMPLEX(dp), ALLOCATABLE                  :: leak_e(:, :), leak_x(:, :, :)
      REAL(dp), ALLOCATABLE                     :: leak_l0(:)
      ! Charges of the Γ-point model of V_ll'(q) and W_ll'(q): for a slab the charges
      ! Σ_P Z_lP(0) [M(0)⁻¹ c]_P of the RI-fitted densities of the grid points, scaled like Z_l0(0),
      ! in 3D the exact charges Z_l0(0)
      COMPLEX(dp), ALLOCATABLE                  :: gamma_model_charges(:)
      ! Slab on a Γ-centred mesh without frozen core bands: Σˣ uses V(q = 0) in full instead of the
      ! average over the neighbours of the Γ-point
      LOGICAL                                   :: full_slab_coulomb_at_q_zero = .FALSE.
      ! Slab with a band gap on a Γ-centred mesh: q points λ m next to the Γ-point (in units of the
      ! reciprocal lattice vectors) at which Wᶜ is computed for its value at q = 0, and their
      ! weights (q_mesh_and_gamma_shell_weights)
      REAL(dp), ALLOCATABLE                     :: q_near_gamma(:, :), weights_near_gamma(:)
      ! Slab and wire: charges q_l = Σ_P Z_lP(0) [M(0)⁻¹ c]_P of the RI-fitted densities of the grid
      ! points, the weight of the q -> 0 singularity of V_ll'(q)
      COMPLEX(dp), ALLOCATABLE                  :: fitted_grid_charges(:)
      ! |c|, the norm of the charges c_P of the RI functions
      REAL(dp)                                  :: fitted_charge_norm = 0.0_dp
      ! RPA forces of a slab or wire: E^EXX contains Λ W with the weight W of the 1/|q| or ln|q| term
      ! (add_exchange_singular_weight) and Λ = c [⟨F⟩_BZ - S/N_q]; Λ ∂W/∂q_l and
      ! N_k |c| M(0)⁻¹ c/|c| for the derivative through Z(0)
      REAL(dp)                                  :: exchange_singular_weight = 0.0_dp, &
                                                   exchange_singular_prefactor = 0.0_dp
      COMPLEX(dp), ALLOCATABLE                  :: exchange_singular_charge_adjoint(:), &
                                                   exchange_singular_ri_adjoint(:)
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
      ! Finite temperature, 3D: band weights f e^{τξ} (occupied) and (1 - f) e^{-τξ} (empty) of
      ! G(iτ) of the bands near μ, (1 - s_nk) times the value at the GW k point plus s_nk times the
      ! average over its cell on the adaptive k mesh,
      ! indexed (band, k, time point 0..n_t with τ_0 = 0, occupied 1 / empty 2, spin)
      REAL(dp), ALLOCATABLE                     :: cell_averaged_band_weights(:, :, :, :, :)
      ! The same on the mesh of G in Σ (kpoints_sigma_mesh), averaged over its smaller cells, when it is
      ! finer than the k mesh; compute_Sigma_x moves it to cell_averaged_band_weights
      REAL(dp), ALLOCATABLE                     :: sigma_mesh_band_weights(:, :, :, :, :)
      ! The same as cell_averaged_band_weights for the product f_n e^{τξ_n} (1 - f_m) e^{-τξ_m} of two
      ! bands n, m near μ, with the share 1 - (1 - s_nk)(1 - s_mk) (wings of the Γ-point
      ! correction), indexed (n, m, k, time point 1..n_t, spin)
      REAL(dp), ALLOCATABLE                     :: cell_averaged_pair_weights(:, :, :, :, :)
      ! dE_c/dŶ_P with Ŷ_P = Σ_l Z*_lP(q=0) ρ_l
      COMPLEX(dp), ALLOCATABLE                  :: dE_c_d_fitted_density(:)
      ! dE_c/dN with N = (s/N_k) Σ_σ Σ_nk f_nk (1 - f_nk)
      REAL(dp)                                  :: dE_c_d_sum_f_one_minus_f = 0.0_dp
      ! t = 1/|c|, the exact value of the charge Σ_P c*_P ⟨P|ψ_nk ψ*_nk⟩ in units of |c|
      REAL(dp)                                  :: exact_ll_charge = 0.0_dp
      ! Frozen core, from compute_K_q_and_charge_neutralisation_of_chi to compute_Sigma_x_from_V:
      ! fit coefficients M(q)⁻¹ (φ_P|v|g_c)(q) of the potential of the compensation Gaussians g_c
      COMPLEX(dp), ALLOCATABLE                  :: compensation_potential_fit(:, :, :)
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
      ! Slab: zone integral of the Γ-point model of W on the cells of the mesh of G in Σ
      ! (kpoints_sigma_mesh); gamma_correction then only holds the model subtracted at the q mesh
      ! points.
      TYPE(gamma_correction_type)               :: gamma_zone_integral
      ! W_D(iτ_j) of free_carrier_part_of_gamma_correction (3D, k_BT > 0); not allocated without free
      ! carriers
      REAL(dp), ALLOCATABLE                     :: free_carrier_W_tau(:)
      TYPE(ri_matrix_of_q_type), ALLOCATABLE :: chi_q_frequency(:), W_PQ_tau(:)
      ! AO image operators retained only until the Γ-point correction contraction.
      TYPE(dbcsr_p_type), POINTER               :: gamma_corr_d(:, :) => NULL(), &
                                                   gamma_corr_h(:, :) => NULL(), gamma_corr_s(:, :) => NULL()
      TYPE(kp_transform_plan_type)              :: gamma_corr_plan, gamma_corr_scf_plan
      ! centres of the AOs, indexed (xyz, AO)
      REAL(dp), ALLOCATABLE                     :: ao_centre(:, :)
      ! Finite temperature: number of the symmetry orbit of each k point of the mesh of G in Σ, whose first
      ! points are the GW k points (symmetry_orbits_of_k_points)
      INTEGER, ALLOCATABLE                      :: symmetry_orbit_of_k(:)
      ! Finite temperature, 3D: last band of the degenerate group of each band near μ, both counted from
      ! the first of these bands, the same for k points equivalent by symmetry, indexed (band, k, spin)
      INTEGER, ALLOCATABLE                      :: degenerate_group_end(:, :, :)
      INTEGER, POINTER                          :: gamma_corr_index_to_cell(:, :) => NULL(), &
                                                   gamma_corr_cell_to_index(:, :, :) => NULL()
   END TYPE gwkp_type

   ! RI_RS_RPA forces and stress: intermediates of add_rpa_ri_rs_forces_and_stress. Every array is
   ! allocated by the routine that computes it and released by the last routine that reads it.
   TYPE rpa_forces_stress_type
      ! dE/dR_A and strain derivative of E = E^EXX + E_c^RPA - E^xc
      REAL(dp), ALLOCATABLE                     :: dE_dR(:, :)
      REAL(dp)                                  :: virial(3, 3) = 0.0_dp
      ! one-body operator ⟨ψ_pk|O|ψ_qk⟩ (-v^xc, Σˣ of the steep functions), unrelaxed density
      ! matrices Θ_pq(k), Θ̃_pq(k), dE/dϕ_μ(r_l) and the orbital coefficients C_μn(k), all for
      ! the k points of this rank and every spin
      COMPLEX(dp), ALLOCATABLE                  :: one_body_mo(:, :, :, :), theta(:, :, :, :), &
                                                   theta_energy(:, :, :, :), xi(:, :, :, :), &
                                                   mo_coeff(:, :, :, :)
      ! core functions: Ω + Ωᴴ of the projection onto the valence basis, dE_c = Re Tr[dS (Ω + Ωᴴ)]
      COMPLEX(dp), ALLOCATABLE                  :: projection_overlap(:, :, :, :)
      ! dE_c/dZ_lP(q), dE/dM_PQ(q), dE/dV_PQ(q) for the q points of this rank
      COMPLEX(dp), ALLOCATABLE                  :: chi_z_adjoint(:, :, :), gamma_M(:, :, :), &
                                                   gamma_V(:, :, :)
   END TYPE rpa_forces_stress_type

END MODULE gw_ri_rs_kp_types
