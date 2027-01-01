!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Automatic RI basis set optimization for molecular and periodic GW, RPA and HFX.
!> \par History
!>      09.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE auto_ri_basis_optimization
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind,&
                                              get_atomic_kind_set
   USE auto_basis,                      ONLY: create_ri_basis_for_ao_products
   USE auto_ri_density_matrices,        ONLY: aos_of_atoms,&
                                              numbers_of_functions,&
                                              radius_for_automatic_cluster,&
                                              rank_of_atom
   USE auto_ri_integrals,               ONLY: &
        compute_M_PQ, compute_M_pq_inv_and_V_pq_molecular, dgemm_with_threads, &
        fit_coefficients_of_ao_products, initialize_auto_ri_integrals, &
        interaction_of_candidates_with_ao_products, matrix_product, &
        orthonormal_combinations_of_functions, overlap_and_kinetic_energy_of_cluster, &
        solve_with_cholesky_factor
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom,&
                                              auto_ri_type,&
                                              orbitals_and_products_of_cluster_type,&
                                              orbitals_of_cluster_type
   USE aux_basis_set,                   ONLY: create_aux_basis
   USE basis_set_container_types,       ONLY: add_basis_set_to_container
   USE basis_set_types,                 ONLY: copy_gto_basis_set,&
                                              deallocate_gto_basis_set,&
                                              get_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type,&
                                              init_orb_basis_set
   USE coulomb_integral_interface,      ONLY: coulomb_operator_type
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type,&
                                              cp_3d_r_p_type
   USE input_constants,                 ONLY: do_potential_coulomb
   USE input_section_types,             ONLY: section_vals_val_get
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE libint_wrapper,                  ONLY: libint_max_am
   USE machine,                         ONLY: m_walltime
   USE mathlib,                         ONLY: diamat_all,&
                                              get_diag,&
                                              invmat_symm,&
                                              symmetrize_matrix
   USE message_passing,                 ONLY: mp_para_env_release,&
                                              mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers
   USE orbital_transformation_matrices, ONLY: init_spherical_harmonics
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE ri_rs_api,                       ONLY: atoms_of_ri_rs_cluster,&
                                              ri_rs_env,&
                                              three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_context_type
   USE util,                            ONLY: sort
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'auto_ri_basis_optimization'

   ! λ of Eq. (8) is positive; a negative λ of this size relative to the largest one is an error
   REAL(KIND=dp), PARAMETER :: tolerance_of_negative_lambda = SQRT(EPSILON(1.0_dp))
   ! Eigenvalues λ that agree to this relative tolerance belong to one degenerate multiplet
   ! (site symmetry of an atom, symmetry-equivalent atoms); a multiplet is kept as a whole.
   REAL(KIND=dp), PARAMETER :: degenerate_eigenval_tolerance = 1.0E-6_dp
   ! Weights w_ij of Eq. (7): α, E_0, T_0 in Hartree, β, γ, κ without unit
   REAL(KIND=dp), PARAMETER :: alpha_occupied_empty = 0.05_dp, beta_empty_empty = 0.00015_dp, &
                               gamma_low_empty = 0.3_dp, kappa_low_empty = 0.01_dp, &
                               E_0_of_weights = 1.0_dp, T_0_of_weights = 0.15_dp
   ! Eq. (4): factors f_ij of the products of the AOs of two atoms, for two occupied orbitals and with an empty orbital
   REAL(KIND=dp), PARAMETER :: two_atom_factor_occupied = 1.0_dp, two_atom_factor_empty = 0.5_dp
   ! Eqs. (15)-(19): c_max, number of steps, and relative shifts of the diagonal of N and of the eigenvalues of Q
   REAL(KIND=dp), PARAMETER :: candidates_per_function = 2.0_dp
   INTEGER, PARAMETER :: steps_of_improvement = 20
   REAL(KIND=dp), PARAMETER :: relative_shift_of_N = 1.0E-8_dp, relative_shift_of_Q = 1.0E-6_dp
   ! Position of an atom whose RI functions are regarded alone
   REAL(KIND=dp), DIMENSION(3), PARAMETER :: origin = 0.0_dp
   ! Orbitals with a smaller occupation (occupied part) or 1 - occupation (empty part) are left out
   REAL(KIND=dp), PARAMETER :: smallest_occupation = 1.0E-8_dp
   ! Rounding errors of the eigenvalues λ of Eq. (8), relative to the largest one
   REAL(KIND=dp), PARAMETER :: rounding_noise_of_lambda = 1.0E-13_dp
   ! Functions with λ below the rounding errors get new values of at most this fraction of the rounding
   ! errors, in the order of order_functions_below_noise
   REAL(KIND=dp), PARAMETER :: scale_of_lambda_below_noise = 0.1_dp
   ! The reference RI pool has at least this number of functions per requested RI function
   REAL(KIND=dp), PARAMETER :: smallest_pool_per_requested_function = 1.5_dp
   ! The exponents of the reference RI pool form a geometric series for every l. Their ratio starts at the
   ! first value; the second one is the power that makes the series denser, if the pool is too small.
   REAL(KIND=dp), PARAMETER :: first_exponent_ratio = 1.5_dp, power_for_denser_exponents = 0.8_dp
   ! η_max of Eq. (14)
   REAL(KIND=dp), PARAMETER :: largest_weight_of_linear_term = 0.1_dp
   ! η is iterated until its relative change is below the tolerance
   REAL(KIND=dp), PARAMETER :: tolerance_of_weight = 1.0E-3_dp
   INTEGER, PARAMETER :: max_steps_of_weight = 100
   ! If there are more ranks than atoms, up to this number of ranks share the functions Q of the sums (6) and (16) of an atom;
   ! every one of them stores the matrices of the cluster
   INTEGER, PARAMETER :: largest_number_of_ranks_per_atom = 8
   ! Number of columns of a matrix product that one thread computes at a time
   INTEGER, PARAMETER :: columns_per_block = 32
   ! ε of Eq. (22)
   REAL(KIND=dp), PARAMETER :: allowed_loss_of_removed_exponents = 0.5_dp
   ! The part of φ_p with one l is regarded as a rounding error if its squared norm in the RI metric is below this
   ! fraction of (φ_p|φ_p) = 1
   REAL(KIND=dp), PARAMETER :: rounding_noise_of_l_parts = 1.0E-16_dp
   ! M_ss of Eq. (20) is increased by this fraction, because functions with neighbouring exponents are nearly
   ! linearly dependent in a dense pool
   REAL(KIND=dp), PARAMETER :: relative_shift_of_M_ss = 1.0E-10_dp

   PUBLIC :: create_auto_ri_reference_pool, generate_auto_ri_basis

CONTAINS

!**************************************************************************************************!
! Theory of the automatic RI basis: the products of orbitals that Hartree-Fock, GW, RPA and        !
! coupled cluster need are fitted as well as possible with a given number of RI functions.         !
!                                                                                                  !
! The scalar product (f|g) of the RI is that of the RI metric m, the attenuated Coulomb operator:  !
!                                                                                                  !
! (f|g) = ∫dr∫dr' f(r) m(r-r') g(r'),   m(r) = erfc(ωr)/r,                                   (1)   !
!                                                                                                  !
! where ω is given in the input.                                                                   !
!                                                                                                  !
! The products are ρ_ij(r) = ψ_i(r) ψ_j(r) of two orbitals ψ_i(r) = Σ_μ C_μi ϕ_μ(r) with the       !
! atomic orbitals (AOs) ϕ_μ. For every atom A, the orbitals are those of the cluster of A and its  !
! nearest neighbours. They follow from the density matrix D_μν of the occupied orbitals in the     !
! cluster and from the overlap matrix S_μν and the kinetic energy T_μν of the AOs of the cluster:  !
!                                                                                                  !
! occupied part: Σ_i C_μi C_νi = D_μν,             Σ_μν C_μi T_μν C_νj = δ_ij T_i,           (2)   !
! empty part:    Σ_a C_μa C_νa = S⁻¹_μν - D_μν,    Σ_μν C_μa T_μν C_νb = δ_ab T_a.           (3)   !
!                                                                                                  !
! The index a numbers the orbitals of the empty part. The columns C_μi and C_μa contain the square !
! roots of the occupations n and 1-n of D_μν (compute_orbitals_from_density_matrix), so that an    !
! orbital with a small part in D_μν has small coefficients C_μi and a small T_i. Occupations n are !
! limited to 0 <= n <= 1, and orbitals with n or 1-n below smallest_occupation and nearly linearly !
! dependent combinations of AOs are left out of Eqs. (2) and (3). No orbital energies are needed:  !
! Hartree-Fock optimizes the RI basis before they are known.                                       !
!                                                                                                  !
! The RI functions of atom A have to fit the part of ρ_ij that contains AOs of A,                  !
!                                                                                                  !
! ρ^A_ij(r) = Σ_{μ∈A} (1/2 Σ_{ν∈A} + f_ij Σ_{ν∉A}) (C_μi C_νj + C_μj C_νi) ϕ_μ(r) ϕ_ν(r).    (4)   !
!                                                                                                  !
! With f_ij = 1/2, the products of the AOs of two atoms are divided equally between both atoms:    !
! for the same orbitals, the sum over all atoms A is ρ_ij. This value is used if one of the        !
! orbitals is empty. For two occupied orbitals, f_ij = 1: the exchange energy contains only their  !
! products, and it converges faster with RI_AO_RATIO if the products of two atoms have a larger    !
! weight.                                                                                          !
!                                                                                                  !
! The products of the AOs μ of A and ν of an atom B of the cluster are fitted by the functions φ_P !
! of a large reference RI basis of both atoms, with the coefficients C_Pμν                         !
! (fit_coefficients_of_ao_products). The part of the fit of ρ^A_ij on atom A is Σ_{P∈A} C_P,ij     !
! φ_P(r) with                                                                                      !
!                                                                                                  !
! C_P,ij = Σ_{μ∈A} (1/2 Σ_{ν∈A} + f_ij Σ_{ν∉A}) C_Pμν (C_μi C_νj + C_μj C_νi).               (5)   !
!                                                                                                  !
! The matrix B_PQ collects these parts of all products,                                            !
!                                                                                                  !
! B_PQ = Σ_ij w_ij C_P,ij C_Q,ij,                                                            (6)   !
!                                                                                                  !
! with weights that decrease with the kinetic energies of the orbitals:                            !
!                                                                                                  !
! w_ij = 1                                      two occupied orbitals (exchange energy),           !
! w_ia = α/(E_0 + T_i + T_a) + γ exp(-T_a/T_0)  occupied and empty orbital (exchange self-energy,  !
!                                               correlation energy),                         (7)   !
! w_ab = β/[(1 + T_a/E_0)(1 + T_b/E_0)]^(1/2) + κ exp(-(T_a + T_b)/(2 T_0))                        !
!                                               two empty orbitals (particle-particle terms).      !
!                                                                                                  !
! The parameters α, β, γ, κ, E_0 and T_0 are chosen once for all elements. The exponential         !
! functions increase the weights of the lowest empty orbitals, which determine the levels of GW.   !
!                                                                                                  !
! The most important RI functions of the atom are the eigenvectors with the largest λ_p of         !
!                                                                                                  !
! Σ_P'Q'Q M_PP' B_P'Q' M_Q'Q U_Qp = λ_p Σ_Q M_PQ U_Qp,   M_PQ = (φ_P|φ_Q),   P, Q ∈ A,       (8)   !
!                                                                                                  !
! normalized to Σ_PQ U_Pp M_PQ U_Qq = δ_pq, where λ_p is the weighted interaction (1) of the       !
! products that is lost without function p. The optimized RI basis consists of the contracted      !
! functions                                                                                        !
!                                                                                                  !
! φ_p(r) = Σ_P U_Pp φ_P(r)                                                                   (9)   !
!                                                                                                  !
! with the RI_AO_RATIO*N_AO largest eigenvalues λ_p of all atoms, where N_AO is the number of AOs  !
! on the RI-RS grid. A few more functions are taken to complete a set of degenerate λ_p and to     !
! have at least one such set on every atom, fewer if M has fewer eigenvalues above the rounding    !
! errors. Functions with λ_p below its rounding errors are ordered by Σ_P U_Pp²                    !
! (order_functions_below_noise). With spin polarization, B is summed over both spins.              !
!                                                                                                  !
! All-electron basis sets: the AOs are valence functions and core functions, and the RI-RS grid    !
! has only the products of two valence functions. The exchange of all other products (core         !
! products) is computed without this RI basis. The energy contains the interaction of both kinds   !
! of products. Let ρ^v_ij be the part of ρ_ij with two valence functions and ρ^c_ij the part of the!
! core products. Eqs. (4)-(6) contain only ρ^v_ij, which is ρ_ij if there are no core functions.   !
! The error of the RI fit of ρ^v_ij by the optimized functions φ_p,                                !
!                                                                                                  !
! d_ij(r) = ρ^v_ij(r) - Σ_p C_p,ij φ_p(r),                                                         !
! C_p,ij = Σ_q N⁻¹_pq (φ_q|ρ^v_ij),   N_pq = (φ_p|φ_q),                                      (10)  !
!                                                                                                  !
! changes this interaction by a term that is linear in d_ij. Its part in the metric (1) is         !
! 2 (d_ij|ρ^c_ij); the part of v - m, with the Coulomb interaction v(r) = 1/r, is neglected here.  !
! With the coefficients C^c_P,ij of the fit of ρ^c_ij by the reference RI basis, as in Eq. (5),    !
!                                                                                                  !
! Y_PQ = Σ_ij w_ij (C_P,ij C^c_Q,ij + C^c_P,ij C_Q,ij)                                       (11)  !
!                                                                                                  !
! gives this change for every function. Its eigenvalues can have either sign, and all with a large !
! absolute value are important. Therefore B in Eq. (8) is replaced by                              !
!                                                                                                  !
! B + |Y|,                                                                                   (12)  !
!                                                                                                  !
! where |Y| has the eigenvectors of Y in the metric M and the absolute values of its eigenvalues.  !
! With spin polarization, Y is summed over both spins.                                             !
!                                                                                                  !
! Coulomb interaction: the RI is fitted in the metric m, but the energies contain the Coulomb      !
! interaction v. With (d_ij|φ_p) = 0 for every RI function φ_p, the Coulomb energies of ρ^v_ij and !
! of its fit ρ^v_ij - d_ij differ by                                                               !
!                                                                                                  !
! (d_ij|v|d_ij) + 2 (d_ij|v-m|ρ^v_ij - d_ij),   (f|v|g) = ∫dr∫dr' f(r) v(r-r') g(r'),              !
!                                               (f|v-m|g) = (f|v|g) - (f|g).                       !
!                                                                                                  !
! The second term is linear in d_ij. It is small if the RI basis also contains the function Σ_PQ   !
! φ_P(r) K_PQ C_Q,ij, which has the same interaction with all φ_P in the metric m as the fit (5)   !
! of ρ^v_ij has in v - m, with                                                                     !
!                                                                                                  !
! K_PQ = Σ_P' M⁻¹_PP' (V_P'Q - M_P'Q),   V_PQ = (φ_P|v|φ_Q).                                 (13)  !
!                                                                                                  !
! These functions are included with a weight η: Eq. (8) contains, together with Eq. (12),          !
!                                                                                                  !
! B'_PQ = B_PQ + |Y|_PQ + η Σ_P'Q' K_PP' B_P'Q' K_QQ',   0 <= η <= η_max.                    (14)  !
!                                                                                                  !
! The part with K must not displace functions that the products themselves need. Therefore η of    !
! every atom is so small that the functions that are left out lose at most as much of the last     !
! part of Eq. (14) as of B, if RI_AO_RATIO times the number of AOs of this atom are kept, and not  !
! larger than η_max (largest_weight_of_linear_term). This condition is used without |Y|            !
! (weight_of_linear_term).                                                                         !
!                                                                                                  !
! Products of two atoms (this part is used if RI_AO_RATIO > max_ri_ao_ratio_for_atoms_alone or     !
! if MAX_ATOMS_OPTIMIZATION asks for it; otherwise every atom is treated alone and the functions   !
! (9) are the result): Eq. (8) regards the functions of one atom alone, but the products are       !
! fitted by the RI functions of all atoms, and functions of neighbouring atoms overlap. The        !
! functions of an atom are therefore improved for given functions of its neighbours. Every RI      !
! function remains a combination of functions of one atom. The candidates χ_c of an atom are its   !
! functions (9) with the largest λ_p, c_max times as many as its RI functions, and                 !
!                                                                                                  !
! φ_p = Σ_c u_cp χ_c,   χ_c = Σ_P R_Pc φ_P,   Σ_c u_cp u_cq = δ_pq,   c, p, q, P ∈ A.        (15)  !
!                                                                                                  !
! The functions of atom A are improved for the valence part of ρ^A_ij of Eq. (4), with ϕ_μ ϕ_ν     !
! replaced by the fit by the reference functions of its two atoms. It enters only by               !
!                                                                                                  !
! G_cd = Σ_ij w_ij [(χ_c|ρ^A_ij)(ρ^A_ij|χ_d) + η (χ_c|v-m|ρ^A_ij)(ρ^A_ij|v-m|χ_d)] + |Y|_cd,       !
! M_cd = (χ_c|χ_d),   c, d on all atoms of the cluster.                                      (16)  !
!                                                                                                  !
! |Y|_cd is formed as in Eq. (12), but in the metric M_cd and from the interaction of the valence  !
! and core parts of ρ^A_ij with the candidates of all atoms of the cluster,                        !
! Y_cd = Σ_ij w_ij [(χ_c|ρ^A_ij)(ρ^c,A_ij|χ_d) + (χ_c|ρ^c,A_ij)(ρ^A_ij|χ_d)]. The RI functions of  !
! the cluster fit ρ^A_ij with the coefficients C_p,ij of Eq. (10), where p and q are on all atoms  !
! of the cluster and                                                                               !
!                                                                                                  !
! N_pq = Σ_cd u_cp M_cd u_dq,   u_cp = 0 for c and p on different atoms.                     (17)  !
!                                                                                                  !
! For given C_p,ij, the coefficients u'_cp of the functions p of A with the smallest error Σ_ij    !
! w_ij (d_ij|d_ij) of the fits are, because of (χ_c|χ_d) = δ_cd on A,                              !
!                                                                                                  !
! u'_cp = u_cp + Σ_{q∈A} r_cq Q⁻¹_qp,   c, p ∈ A,                                                  !
! r_cp = Σ_ij w_ij (χ_c|d_ij) C_p,ij,   Q_pq = Σ_ij w_ij C_p,ij C_q,ij,   p, q ∈ A,          (18)  !
!                                                                                                  !
! where Q⁻¹ is the inverse of this matrix of atom A. With W_cp = Σ_q u_cq N⁻¹_qp, both matrices    !
! follow from G, with the sums over all functions of the cluster:                                  !
!                                                                                                  !
! Q_pq = Σ_cd W_cp G_cd W_dq,   r_cp = Σ_d G_cd W_dp - Σ_dq M_cd u_dq Σ_ef W_eq G_ef W_fp.   (19)  !
!                                                                                                  !
! Eq. (19) holds for every G = Σ_n h_n h_nᵀ, where h_n is the interaction of a function n with the !
! candidates. All three terms of Eq. (16) have this form, so that the functions n of all of them   !
! are fitted. The new functions of the atom are made orthonormal again, Eq. (15). All atoms do this!
! step at the same time, steps_of_improvement times, starting from the functions (9). At the end,  !
! the functions of every atom are the eigenvectors of its matrix Q with the eigenvalues as new λ_p.!
! The contraction coefficients are U_Pp = Σ_c R_Pc u_cp.                                           !
!                                                                                                  !
! Exponents: the integrals (μν|P) are needed for all functions φ_P with a coefficient U_Pp. The    !
! pool has close exponents, and most of them are not needed for the functions φ_p. φ_P with the    !
! exponent number s and the angular momentum l, m_l of an atom A is written P = (s,l,m_l). For     !
! every element and every l, the functions φ_p of all its N_at atoms are fitted by one set of      !
! these exponents. The allowed loss is the fraction ε of the λ_p of the left-out functions,        !
!                                                                                                  !
! λ_0 = ε/N_at Σ_{A,p} λ_p,   p left out by RI_AO_RATIO,                                           !
!                                                                                                  !
! and at least the rounding errors of λ_p (rounding_noise_of_lambda). First, the parts of φ_p with !
! one l whose squared norm in the metric (1) is below rounding_noise_of_l_parts are set to zero:   !
! they can be rounding errors, and multiplied by a large λ_p these could decide which exponents    !
! are removed.                                                                                     !
! With                                                                                             !
!                                                                                                  !
! M_st = (φ_slm_l|φ_tlm_l),   F^A_st = Σ_{p∈A,m_l} max(λ_p, λ_0) U_(slm_l)p U_(tlm_l)p,      (20)  !
!                                                                                                  !
! the part of the interaction (8) that atom A loses by the fit is                                  !
!                                                                                                  !
! L^A_l = Σ_st F^A_st M_st - Σ_sts't' F^A_st M_ss' M̄⁻¹_s't' M_t't,   s', t' in the set,     (21)  !
!                                                                                                  !
! where M̄_s't' is M_s't' for the exponents of the set. Starting from all exponents, the one with  !
! the smallest loss of the atom that loses most is removed, again and again, while on every atom   !
!                                                                                                  !
! L^A_l < λ_0/(l_max + 1),                                                                   (22)  !
!                                                                                                  !
! where l_max is the largest l of the pool. No function can disappear: because of max(λ_p, λ_0),   !
! the functions of an atom lose together less than 1 of their norms (φ_p|φ_p) = 1. The coefficients!
! U_Pp are those of the fit, zero for the exponents that were removed.                             !
!                                                                                                  !
! Small shifts of the diagonals of N, Q and M_st (relative_shift_of_N, _Q, _M_ss) keep the linear  !
! equations solvable if functions are nearly linearly dependent; the fit (5) has the shift         !
! metric_shift_of_ao_product_fit (auto_ri_integrals).                                              !
!                                                                                                  !
!**************************************************************************************************!

! **************************************************************************************************
!> \brief Reference RI pool of AUTO_RI: the primitive Gaussians φ_P of Eq. (5), for every kind without
!>        a user-given RI_AUX basis. The exponents get denser until the pool of these kinds is larger than
!>        their requested number RI_AO_RATIO*N_AO of RI functions by the factor
!>        smallest_pool_per_requested_function, or until a denser pool would make the RI metric of one
!>        atom numerically indefinite.
!> \param qs_env ...
!> \param basis_set_AO AOs on the RI-RS grid of every element: all AOs, or only the valence functions if the
!>        products with core functions are integrated without the RI basis (GW%SEPARATE_CORE_VALENCE_BASIS)
!> \param auto_ri AUTO_RI settings
!> \param ri_metric RI metric
!> \param unit_nr output unit
! **************************************************************************************************
   SUBROUTINE create_auto_ri_reference_pool(qs_env, basis_set_AO, auto_ri, ri_metric, unit_nr)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_auto_ri_reference_pool'

      CHARACTER(LEN=2)                                   :: element_symbol
      INTEGER                                            :: handle, ikind, n_RI_requested, nkind, &
                                                            sort_basis
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: lmax_pool_of_kind, n_AO, n_pool, &
                                                            natom_of_kind
      INTEGER, DIMENSION(:), POINTER                     :: elec_conf
      LOGICAL                                            :: pool_is_usable
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: ri_aux_given
      REAL(KIND=dp)                                      :: exponent_ratio
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: denser_pool, pool_basis
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, qs_kind_set=qs_kind_set, nkind=nkind, &
                      para_env=para_env)
      CALL section_vals_val_get(qs_env%input, "DFT%SORT_BASIS", i_val=sort_basis)
      CALL get_atomic_kind_set(atomic_kind_set, natom_of_kind=natom_of_kind)
      ALLOCATE (denser_pool(nkind), pool_basis(nkind), ri_aux_given(nkind), n_AO(nkind), n_pool(nkind))
      DO ikind = 1, nkind
         orb_basis => basis_set_AO(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(orb_basis)) THEN
            CPABORT("AUTO_RI needs AO basis functions for every element")
         END IF
         IF (orb_basis%nsgf == 0) THEN
            CPABORT("AUTO_RI needs AO basis functions for every element")
         END IF
         n_AO(ikind) = natom_of_kind(ikind)*orb_basis%nsgf
         NULLIFY (pool_basis(ikind)%gto_basis_set)
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=pool_basis(ikind)%gto_basis_set, &
                          basis_type="RI_AUX")
         ri_aux_given(ikind) = ASSOCIATED(pool_basis(ikind)%gto_basis_set)
         IF (ri_aux_given(ikind)) THEN
            IF (pool_basis(ikind)%gto_basis_set%nsgf == 0) THEN
               CPABORT("AUTO_RI: BASIS_SET RI_AUX has no functions")
            END IF
         END IF
      END DO
      n_RI_requested = NINT(auto_ri%ri_ao_ratio*REAL(SUM(n_AO), dp))
      ALLOCATE (lmax_pool_of_kind(nkind))
      DO ikind = 1, nkind
         CALL get_atomic_kind(atomic_kind_set(ikind), element_symbol=element_symbol)
         CALL get_qs_kind(qs_kind_set(ikind), elec_conf=elec_conf)
         lmax_pool_of_kind(ikind) = largest_l_of_reference_pool(basis_set_AO(ikind)%gto_basis_set, elec_conf, &
                                                                auto_ri%lmax, TRIM(element_symbol), &
                                                                ri_aux_given(ikind))
      END DO

      ! tables of the Cartesian and spherical functions up to the largest l of the pool
      CALL init_orbital_pointers(MAXVAL(lmax_pool_of_kind) + 1)
      CALL init_spherical_harmonics(MAXVAL(lmax_pool_of_kind), -1)

      ! denser and denser pools; the pool before the first unusable one is kept
      exponent_ratio = first_exponent_ratio
      DO
         CALL create_pools_with_exponent_ratio(ri_metric, basis_set_AO, ri_aux_given, exponent_ratio, &
                                               lmax_pool_of_kind, sort_basis, para_env, denser_pool, pool_is_usable)
         IF (pool_is_usable) THEN
            CALL deallocate_automatic_pools(ri_aux_given, pool_basis)
         ELSE IF (exponent_ratio >= first_exponent_ratio) THEN
            CALL cp_abort(__LOCATION__, &
                          "AUTO_RI: the functions of the reference RI pool are nearly linearly dependent. "// &
                          "Set BASIS_SET RI_AUX or a smaller LMAX.")
         ELSE
            CALL deallocate_automatic_pools(ri_aux_given, denser_pool)
            EXIT
         END IF
         DO ikind = 1, nkind
            IF (.NOT. ri_aux_given(ikind)) pool_basis(ikind)%gto_basis_set => denser_pool(ikind)%gto_basis_set
            n_pool(ikind) = natom_of_kind(ikind)*pool_basis(ikind)%gto_basis_set%nsgf
         END DO
         IF (REAL(SUM(n_pool, MASK=.NOT. ri_aux_given), dp) >= smallest_pool_per_requested_function* &
             auto_ri%ri_ao_ratio*REAL(SUM(n_AO, MASK=.NOT. ri_aux_given), dp)) EXIT
         exponent_ratio = exponent_ratio**power_for_denser_exponents
      END DO

      DO ikind = 1, nkind
         IF (.NOT. ri_aux_given(ikind)) THEN
            CALL add_basis_set_to_container(qs_kind_set(ikind)%basis_sets, &
                                            pool_basis(ikind)%gto_basis_set, "RI_AUX")
         END IF
      END DO

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A,T71,I10)') &
            'AUTO_RI| Requested number of RI functions:', n_RI_requested
         DO ikind = 1, nkind
            IF (ri_aux_given(ikind)) CYCLE
            CALL get_atomic_kind(atomic_kind_set(ikind), element_symbol=element_symbol)
            WRITE (unit_nr, '(T2,A,T71,I10)') 'AUTO_RI| Largest angular momentum of the reference '// &
               'RI pool of '//TRIM(element_symbol)//':', lmax_pool_of_kind(ikind)
         END DO
         WRITE (unit_nr, '(T2,A,T71,I10)') &
            'AUTO_RI| Functions in the reference RI pool:', SUM(n_pool)
      END IF
      IF (SUM(n_pool) < n_RI_requested) THEN
         CALL cp_warn(__LOCATION__, &
                      "AUTO_RI: the reference RI functions (BASIS_SET RI_AUX or the automatic pool) are fewer "// &
                      "than RI_AO_RATIO requests; all of them are used.")
      END IF
      DEALLOCATE (denser_pool, lmax_pool_of_kind, n_AO, n_pool, natom_of_kind, pool_basis, ri_aux_given)

      CALL timestop(handle)

   END SUBROUTINE create_auto_ri_reference_pool

! **************************************************************************************************
!> \brief Reference RI pool of every element without a RI_AUX basis for one ratio of neighbouring exponents
!> \param ri_metric RI metric
!> \param basis_set_AO AO basis set of every element
!> \param ri_aux_given elements with a RI_AUX basis
!> \param exponent_ratio ratio of two neighbouring exponents
!> \param lmax_pool_of_kind largest l of the pool of every element
!> \param sort_basis DFT%SORT_BASIS
!> \param para_env ...
!> \param pool_basis pools, created here
!> \param pool_is_usable .FALSE. if the RI metric of one pool is numerically indefinite
! **************************************************************************************************
   SUBROUTINE create_pools_with_exponent_ratio(ri_metric, basis_set_AO, ri_aux_given, exponent_ratio, &
                                               lmax_pool_of_kind, sort_basis, para_env, pool_basis, pool_is_usable)
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      LOGICAL, INTENT(IN)                                :: ri_aux_given(:)
      REAL(KIND=dp), INTENT(IN)                          :: exponent_ratio
      INTEGER, INTENT(IN)                                :: lmax_pool_of_kind(:), sort_basis
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      TYPE(gto_basis_set_p_type), INTENT(INOUT)          :: pool_basis(:)
      LOGICAL, INTENT(OUT)                               :: pool_is_usable

      INTEGER                                            :: ikind
      LOGICAL                                            :: indefinite
      REAL(KIND=dp), ALLOCATABLE                         :: M_PQ(:, :), X_Pi(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis

      pool_is_usable = .TRUE.
      DO ikind = 1, SIZE(pool_basis)
         NULLIFY (pool_basis(ikind)%gto_basis_set)
         IF (ri_aux_given(ikind)) CYCLE
         orb_basis => basis_set_AO(ikind)%gto_basis_set
         CALL create_ri_basis_for_ao_products(pool_basis(ikind)%gto_basis_set, orb_basis, exponent_ratio, &
                                              lmax_pool_of_kind(ikind), sort_basis)
         pool_basis(ikind)%gto_basis_set%norm_type = 2
         CALL init_orb_basis_set(pool_basis(ikind)%gto_basis_set)
         CALL compute_M_PQ(pool_basis(ikind)%gto_basis_set, pool_basis(ikind)%gto_basis_set, origin, origin, &
                           ri_metric, M_PQ)
         CALL orthonormal_combinations_of_functions(M_PQ, X_Pi, indefinite)
         pool_is_usable = pool_is_usable .AND. .NOT. indefinite
      END DO
      ! the same decision on all ranks
      CALL para_env%bcast(pool_is_usable, para_env%source)

   END SUBROUTINE create_pools_with_exponent_ratio

! **************************************************************************************************
!> \brief Deallocates the reference RI pools that were created automatically
!> \param ri_aux_given elements with a RI_AUX basis, which is not deallocated
!> \param pool_basis pools; not associated before the first pool
! **************************************************************************************************
   SUBROUTINE deallocate_automatic_pools(ri_aux_given, pool_basis)
      LOGICAL, INTENT(IN)                                :: ri_aux_given(:)
      TYPE(gto_basis_set_p_type), INTENT(INOUT)          :: pool_basis(:)

      INTEGER                                            :: ikind

      DO ikind = 1, SIZE(pool_basis)
         IF (ri_aux_given(ikind) .OR. .NOT. ASSOCIATED(pool_basis(ikind)%gto_basis_set)) CYCLE
         CALL deallocate_gto_basis_set(pool_basis(ikind)%gto_basis_set)
      END DO

   END SUBROUTINE deallocate_automatic_pools

! **************************************************************************************************
!> \brief Largest l of the reference RI pool of an element: AUTO_RI%LMAX, or by default the largest l of
!>        the AOs plus 2 or twice the largest l of the occupied orbitals, whichever is larger, at most the
!>        largest l of libint in this build
!> \param orb_basis AO basis set of the element
!> \param elec_conf number of electrons of the free atom with l = 0, 1, ...
!> \param lmax_input AUTO_RI%LMAX, -1 for the default
!> \param element_symbol ...
!> \param ri_aux_given the element has a RI_AUX basis and needs no pool
!> \return ...
! **************************************************************************************************
   FUNCTION largest_l_of_reference_pool(orb_basis, elec_conf, lmax_input, element_symbol, ri_aux_given) &
      RESULT(lmax_pool)
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      INTEGER, DIMENSION(:), POINTER                     :: elec_conf
      INTEGER, INTENT(IN)                                :: lmax_input
      CHARACTER(LEN=*), INTENT(IN)                       :: element_symbol
      LOGICAL, INTENT(IN)                                :: ri_aux_given
      INTEGER                                            :: lmax_pool

      CHARACTER(LEN=256)                                 :: message
      INTEGER                                            :: l_occupied, lmax_default, maxl

      IF (lmax_input > libint_max_am) THEN
         CALL cp_abort(__LOCATION__, "AUTO_RI%LMAX is larger than the largest l of libint in this "// &
                       "build; choose a smaller value.")
      END IF
      IF (lmax_input >= 0) THEN
         lmax_pool = lmax_input
         RETURN
      END IF
      CALL get_gto_basis_set(orb_basis, maxl=maxl)
      ! Products of the occupied orbitals with AOs of the largest l have mainly l up to maxl + 2; RI functions with
      ! larger l need many integrals and change the energies little. The exchange of two occupied f orbitals of one
      ! atom needs l = 6.
      l_occupied = 0
      ! not set for ghost atoms
      IF (ASSOCIATED(elec_conf)) l_occupied = FINDLOC(elec_conf > 0, .TRUE., DIM=1, BACK=.TRUE.) - 1
      lmax_default = MAX(maxl + 2, 2*l_occupied)
      lmax_pool = MIN(lmax_default, libint_max_am)
      IF (lmax_default > libint_max_am .AND. .NOT. ri_aux_given) THEN
         WRITE (message, '(A,I0,A,I0,A,I0,A)') "AUTO_RI: the RI functions of "//element_symbol// &
            " would go up to l = ", lmax_default, ", but libint of this build has only l up to ", &
            libint_max_am, ": l is limited to ", libint_max_am, ". Builds with a larger libint l "// &
            "can differ; set LMAX to avoid this."
         CALL cp_warn(__LOCATION__, TRIM(message))
      END IF

   END FUNCTION largest_l_of_reference_pool

! **************************************************************************************************
!> \brief Optimizes the AUTO_RI basis from the density matrix of the k mesh, of the Γ-point or of a
!>        molecule, Eqs. (1)-(22); for a molecule also M⁻¹ and V of the optimized basis. Later
!>        geometries keep the contraction of the first geometry and need no density matrix.
!> \param qs_env ...
!> \param auto_ri AUTO_RI settings; contraction U_Pp^A and the optimized sizes on exit. New for every geometry
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param basis_set_AO AO basis set ϕ_μ of the density matrix of every element
!> \param D_cluster density matrices of density_matrices_of_clusters; deallocated here. Not allocated for later
!>        geometries
!> \param do_periodic periodic cell (k mesh or Γ-point), otherwise a molecule
!> \param valence_aos numbers of the valence functions of basis_set_AO, if the RI-RS grid has only these
!>        (basis ri_rs%basis_set_AO); otherwise all functions are treated as valence functions
! **************************************************************************************************
   SUBROUTINE generate_auto_ri_basis(qs_env, auto_ri, ri_rs, basis_set_AO, D_cluster, do_periodic, valence_aos)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      TYPE(cp_3d_r_p_type), ALLOCATABLE, INTENT(INOUT)   :: D_cluster(:)
      LOGICAL, INTENT(IN)                                :: do_periodic
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: valence_aos

      CHARACTER(LEN=*), PARAMETER :: routineN = 'generate_auto_ri_basis'

      INTEGER                                            :: handle
      LOGICAL, ALLOCATABLE                               :: is_valence_ao(:)
      REAL(KIND=dp)                                      :: time_optimization

      CALL timeset(routineN, handle)

      CALL initialize_auto_ri_integrals(ri_rs, basis_set_AO)
      IF (ri_rs%use_auto_ri_of_first_geometry) THEN
         ! U_Pp of the first geometry (of this run or of RESTART_FILE_NAME) is kept
         IF (ri_rs%unit_nr > 0) WRITE (ri_rs%unit_nr, '(T2,A)') &
            'AUTO_RI| Contraction of the RI basis of the first geometry'
      ELSE
         time_optimization = -m_walltime()
         IF (ri_rs%unit_nr > 0) WRITE (ri_rs%unit_nr, '(T2,A)') "AUTO_RI| RI basis from the density matrix"
         ALLOCATE (is_valence_ao(SUM(numbers_of_functions(ri_rs, basis_set_AO))), SOURCE=.NOT. PRESENT(valence_aos))
         IF (PRESENT(valence_aos)) is_valence_ao(valence_aos) = .TRUE.
         ! Eqs. (2)-(22): U_Pp of every atom
         CALL compute_optimized_RI_functions(auto_ri, ri_rs, basis_set_AO, is_valence_ao, D_cluster)
         time_optimization = time_optimization + m_walltime()
         CALL ri_rs%para_env%max(time_optimization)
         IF (ri_rs%unit_nr > 0) WRITE (ri_rs%unit_nr, '(T2,A,T71,F8.1,A)') &
            'AUTO_RI| Total RI basis optimization time:', time_optimization, ' s'
      END IF
      IF (ri_rs%unit_nr > 0) WRITE (ri_rs%unit_nr, '(T2,A,T72,I9)') &
         'AUTO_RI| Number of automatic RI functions:', SUM(auto_ri%sizes_opt_RI)
      ! the functions φ_P with U_Pp /= 0 for the integrals (μν|P)
      CALL create_basis_sets_of_needed_functions(auto_ri, ri_rs)
      auto_ri%ready = .TRUE.

      ! M⁻¹ and V in the optimized RI basis of a molecule
      IF (.NOT. do_periodic) CALL compute_M_pq_inv_and_V_pq_molecular(qs_env, auto_ri, ri_rs)

      CALL timestop(handle)

   END SUBROUTINE generate_auto_ri_basis

! **************************************************************************************************
!> \brief Optimized RI functions φ_p of all atoms, Eqs. (2)-(22): first the functions of every atom alone and the
!>        candidates of every atom, then the improvement together with the neighbours
!> \param auto_ri U_Pp and the numbers of functions on exit
!> \param ri_rs atoms, reference RI pool and RI metric (ri_rs_set_basis_and_parallel_environment)
!> \param basis_set_AO ...
!> \param is_valence_ao .FALSE. for the core functions of basis_set_AO, whose products need no RI functions
!> \param D_cluster density matrices D_μν of the clusters of the atoms of this rank; deallocated here
! **************************************************************************************************
   SUBROUTINE compute_optimized_RI_functions(auto_ri, ri_rs, basis_set_AO, is_valence_ao, D_cluster)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      LOGICAL, INTENT(IN)                                :: is_valence_ao(:)
      TYPE(cp_3d_r_p_type), ALLOCATABLE, INTENT(INOUT)   :: D_cluster(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_optimized_RI_functions'

      INTEGER                                            :: handle
      REAL(KIND=dp), ALLOCATABLE                         :: lambda(:, :)
      TYPE(cp_2d_r_p_type), ALLOCATABLE                  :: R_Pc(:), u_cp(:), U_Pp(:)
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      TYPE(orbitals_and_products_of_cluster_type), &
         ALLOCATABLE                                     :: clusters(:)
      TYPE(three_centre_context_type)                    :: integral_context

      CALL timeset(routineN, handle)

      CALL ranks_that_share_an_atom(ri_rs%para_env, ri_rs%n_atom, atom_env)
      CALL three_centre_context_create(integral_context, ri_rs%ri_metric, basis_set_AO, &
                                       basis_set_AO, ri_rs%basis_set_RI, ri_rs%atomic_kind_set, &
                                       ri_rs%cell, ri_rs%n_atom, ri_rs%para_env, ri_rs%particle_set)
      ! Eqs. (2), (3): C_μi, T_i of the cluster of every atom
      CALL compute_orbitals_of_clusters(ri_rs, atom_env, basis_set_AO, is_valence_ao, auto_ri%max_atoms_optimization, &
                                        D_cluster, clusters)

      ! Eqs. (4)-(14): M B' M U = M U λ,   B' = B + |Y| + η K B K^T,   functions of every atom alone
      CALL compute_functions_of_atoms_alone(auto_ri, ri_rs, atom_env, integral_context, clusters, U_Pp, lambda)
      ! number of functions of every atom: those with the largest λ_p of all atoms
      CALL select_functions_with_largest_lambda(auto_ri, ri_rs, lambda)
      ! Eq. (15): χ_c = Σ_P R_Pc φ_P,   u_cp = δ_cp
      CALL select_candidates(auto_ri, ri_rs%para_env, lambda, U_Pp, R_Pc, u_cp)

      ! an atom without neighbours: the functions (9) with the largest λ_p are the solution
      IF (auto_ri%max_atoms_optimization /= 1) THEN
         ! Eq. (16): G_cd = Σ_ij w_ij [(χ_c|ρ^A_ij)(ρ^A_ij|χ_d) + η (χ_c|v-m|ρ^A_ij)(ρ^A_ij|v-m|χ_d)] + |Y|_cd
         CALL compute_G_cd_and_M_cd(ri_rs, atom_env, integral_context, R_Pc, clusters)
         ! Eqs. (17)-(19): u_cp and λ_p, every atom together with its neighbours
         CALL improve_functions_with_neighbours(auto_ri%sizes_opt_RI, ri_rs%para_env, clusters, u_cp, lambda)
      END IF
      CALL three_centre_context_release(integral_context)

      ! U_Pp = Σ_c R_Pc u_cp
      CALL compute_U_Pp_from_R_Pc_and_u_cp(auto_ri, R_Pc, u_cp)
      ! Eqs. (20)-(22): U_Pp = 0 for the exponents that are hardly needed
      CALL remove_unneeded_exponents(auto_ri, ri_rs, lambda)
      CALL mp_para_env_release(atom_env)

      CALL timestop(handle)

   END SUBROUTINE compute_optimized_RI_functions

! **************************************************************************************************
!> \brief Ranks that compute the same atom. With more ranks than atoms, every atom has a block of consecutive ranks.
!>        They add up large arrays, which is fast only within a node. The first one is rank_of_atom. The
!>        ranks beyond the first largest_number_of_ranks_per_atom of a block have no atom.
!> \param para_env all ranks
!> \param n_atom ...
!> \param atom_env the ranks that compute the same atom as this rank; if there are not more ranks than atoms, only this rank
! **************************************************************************************************
   SUBROUTINE ranks_that_share_an_atom(para_env, n_atom, atom_env)
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      INTEGER, INTENT(IN)                                :: n_atom
      TYPE(mp_para_env_type), POINTER                    :: atom_env

      INTEGER                                            :: group

      ALLOCATE (atom_env)
      IF (para_env%num_pe > n_atom) THEN
         ! group = atom (integer division), n_atom + 1: the ranks without an atom
         group = INT(INT(para_env%mepos, int_8)*n_atom/para_env%num_pe) + 1
         IF (para_env%mepos - rank_of_atom(group, n_atom, para_env) >= largest_number_of_ranks_per_atom) group = n_atom + 1
         CALL atom_env%from_split(para_env, group)
      ELSE
         CALL atom_env%from_split(para_env, para_env%mepos)
      END IF

   END SUBROUTINE ranks_that_share_an_atom

! **************************************************************************************************
!> \brief Atoms, AOs and orbitals, Eqs. (2), (3), of the clusters of the atoms of this rank
!> \param ri_rs atoms and ranks
!> \param atom_env ranks_that_share_an_atom
!> \param basis_set_AO ...
!> \param is_valence_ao .FALSE. for the core functions of basis_set_AO
!> \param max_atoms largest number of atoms of a cluster (auto_ri_type)
!> \param D_cluster density matrices D_μν of the atoms of this rank; deallocated here
!> \param clusters allocated here for the atoms of this rank
! **************************************************************************************************
   SUBROUTINE compute_orbitals_of_clusters(ri_rs, atom_env, basis_set_AO, is_valence_ao, max_atoms, D_cluster, &
                                           clusters)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      LOGICAL, INTENT(IN)                                :: is_valence_ao(:)
      INTEGER, INTENT(IN)                                :: max_atoms
      TYPE(cp_3d_r_p_type), ALLOCATABLE, INTENT(INOUT)   :: D_cluster(:)
      TYPE(orbitals_and_products_of_cluster_type), &
         ALLOCATABLE, INTENT(OUT)                        :: clusters(:)

      INTEGER                                            :: first_rank, iatom, iowned, ispin, nspins
      INTEGER, ALLOCATABLE                               :: owned_atoms(:)
      REAL(KIND=dp), ALLOCATABLE                         :: S_munu(:, :), T_munu(:, :)

      ! rank_of_atom is the first rank of atom_env
      first_rank = ri_rs%para_env%mepos
      CALL atom_env%bcast(first_rank, atom_env%source)
      ALLOCATE (owned_atoms, SOURCE=PACK([(iatom, iatom=1, ri_rs%n_atom)], &
                                         [(rank_of_atom(iatom, ri_rs%n_atom, ri_rs%para_env) == first_rank, &
                                           iatom=1, ri_rs%n_atom)]))
      ALLOCATE (clusters(SIZE(owned_atoms)))
      DO iowned = 1, SIZE(owned_atoms)
         iatom = owned_atoms(iowned)
         ASSOCIATE (cluster => clusters(iowned))
            CALL atoms_of_ri_rs_cluster(ri_rs%particle_set, ri_rs%cell, iatom, radius_for_automatic_cluster, &
                                        cluster%atoms, cluster%cells, cluster%centers, max_atoms=max_atoms)
            ALLOCATE (cluster%is_valence, &
                      SOURCE=is_valence_ao(aos_of_atoms(cluster%atoms, numbers_of_functions(ri_rs, basis_set_AO))))
            ! only the first rank of the atom, because degenerate orbitals of two ranks can be different linear combinations
            IF (atom_env%is_source()) THEN
               ASSOCIATE (D_munu => D_cluster(iatom)%array)
                  nspins = SIZE(D_munu, 3)
                  ALLOCATE (cluster%orbitals(nspins))
                  CALL overlap_and_kinetic_energy_of_cluster(ri_rs, basis_set_AO, cluster%atoms, cluster%centers, &
                                                             S_munu, T_munu)
                  DO ispin = 1, nspins
                     CALL compute_orbitals_from_density_matrix(D_munu(:, :, ispin), S_munu, T_munu, &
                                                               cluster%orbitals(ispin)%C_mui, cluster%orbitals(ispin)%T_i, &
                                                               cluster%orbitals(ispin)%n_occ)
                  END DO
               END ASSOCIATE
               DEALLOCATE (D_cluster(iatom)%array)
            END IF
            CALL atom_env%bcast(nspins, atom_env%source)
            IF (.NOT. atom_env%is_source()) ALLOCATE (cluster%orbitals(nspins))
            DO ispin = 1, nspins
               CALL send_orbitals_to_ranks_of_atom(atom_env, cluster%orbitals(ispin))
            END DO
         END ASSOCIATE
      END DO
      DEALLOCATE (D_cluster)

   END SUBROUTINE compute_orbitals_of_clusters

! **************************************************************************************************
!> \brief Sends the orbitals of a cluster from the first rank of an atom to its other ranks
!> \param atom_env ranks_that_share_an_atom
!> \param orbitals known on the first rank, allocated here on the others
! **************************************************************************************************
   SUBROUTINE send_orbitals_to_ranks_of_atom(atom_env, orbitals)
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env
      TYPE(orbitals_of_cluster_type), INTENT(INOUT)      :: orbitals

      INTEGER                                            :: sizes(2)

      IF (atom_env%is_source()) sizes(:) = SHAPE(orbitals%C_mui)
      CALL atom_env%bcast(sizes)
      IF (.NOT. atom_env%is_source()) ALLOCATE (orbitals%C_mui(sizes(1), sizes(2)), orbitals%T_i(sizes(2)))
      CALL atom_env%bcast(orbitals%C_mui)
      CALL atom_env%bcast(orbitals%T_i)
      CALL atom_env%bcast(orbitals%n_occ)

   END SUBROUTINE send_orbitals_to_ranks_of_atom

! **************************************************************************************************
!> \brief Eqs. (4)-(14) for every atom of this rank alone: its functions U_Pp in the order of λ_p, and η
!> \param auto_ri RI_AO_RATIO; sizes_ref_RI on exit
!> \param ri_rs atoms, reference RI pool and RI metric (ri_rs_set_basis_and_parallel_environment)
!> \param atom_env ranks_that_share_an_atom
!> \param integral_context three-centre integrals of the AOs
!> \param clusters atoms and orbitals of the clusters; η on exit
!> \param U_Pp functions of the atoms of this rank
!> \param lambda λ_p in descending order, then zeros, indexed (p, atom), of all atoms
! **************************************************************************************************
   SUBROUTINE compute_functions_of_atoms_alone(auto_ri, ri_rs, atom_env, integral_context, clusters, U_Pp, lambda)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env
      TYPE(three_centre_context_type), INTENT(IN)        :: integral_context
      TYPE(orbitals_and_products_of_cluster_type), &
         INTENT(INOUT)                                   :: clusters(:)
      TYPE(cp_2d_r_p_type), ALLOCATABLE, INTENT(OUT)     :: U_Pp(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: lambda(:, :)

      INTEGER                                            :: iatom, iowned, n_functions
      REAL(KIND=dp), ALLOCATABLE                         :: B_PQ(:, :), C_Pmunu(:, :, :), Y_PQ(:, :)

      ALLOCATE (auto_ri%sizes_ref_RI, SOURCE=numbers_of_functions(ri_rs, ri_rs%basis_set_RI))
      ALLOCATE (lambda(MAXVAL(auto_ri%sizes_ref_RI), ri_rs%n_atom), SOURCE=0.0_dp)
      ALLOCATE (U_Pp(SIZE(clusters)))
      DO iowned = 1, SIZE(clusters)
         ASSOCIATE (cluster => clusters(iowned))
            iatom = cluster%atoms(1)
            CALL fit_coefficients_of_ao_products(ri_rs, atom_env, integral_context, cluster%atoms, cluster%cells, &
                                                 cluster%centers, C_Pmunu)
            ! Eqs. (5)-(7), (11): B_PQ = Σ_ij w_ij C_P,ij C_Q,ij,   Y_PQ = Σ_ij w_ij (C_P,ij C^c_Q,ij + C^c_P,ij C_Q,ij)
            CALL sum_products_of_orbitals(atom_env, C_Pmunu, cluster%is_valence, cluster%orbitals, B_PQ, Y_PQ)
            ! Eqs. (8), (12)-(14): M B' M U = M U λ,   B' = B + |Y| + η K B K^T
            n_functions = NINT(auto_ri%ri_ao_ratio*REAL(ri_rs%sizes_AO(iatom), dp))
            CALL compute_functions_in_order_of_lambda( &
               ri_rs%basis_set_RI(ri_rs%particle_set(iatom)%atomic_kind%kind_number)%gto_basis_set, n_functions, &
               ri_rs%ri_metric, B_PQ, Y_PQ, U_Pp(iowned)%array, lambda(:, iatom), cluster%eta)
         END ASSOCIATE
      END DO
      ! λ_p of every atom only once
      IF (.NOT. atom_env%is_source()) lambda(:, :) = 0.0_dp
      CALL ri_rs%para_env%sum(lambda)

   END SUBROUTINE compute_functions_of_atoms_alone

! **************************************************************************************************
!> \brief G_cd and M_cd of Eq. (16) for the candidates χ_c of all atoms of every cluster
!> \param ri_rs atoms, reference RI pool and RI metric (ri_rs_set_basis_and_parallel_environment)
!> \param atom_env ranks_that_share_an_atom
!> \param integral_context three-centre integrals of the AOs
!> \param R_Pc χ_c = Σ_P R_Pc φ_P of all atoms
!> \param clusters atoms, orbitals and η; G_cd and M_cd on exit
! **************************************************************************************************
   SUBROUTINE compute_G_cd_and_M_cd(ri_rs, atom_env, integral_context, R_Pc, clusters)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env
      TYPE(three_centre_context_type), INTENT(IN)        :: integral_context
      TYPE(cp_2d_r_p_type), INTENT(IN)                   :: R_Pc(:)
      TYPE(orbitals_and_products_of_cluster_type), &
         INTENT(INOUT)                                   :: clusters(:)

      INTEGER                                            :: iowned
      REAL(KIND=dp), ALLOCATABLE                         :: G_v_minus_m(:, :), Int_cmunu(:, :, :), &
                                                            Int_v_minus_m(:, :, :), Y_cd(:, :)

      DO iowned = 1, SIZE(clusters)
         ASSOCIATE (cluster => clusters(iowned))
            ! (χ_c|μν), (χ_c|v-m|μν), M_cd; the fits of the products of two AOs are computed again, because those of
            ! all atoms would need too much memory
            CALL interaction_of_candidates_with_ao_products(ri_rs, atom_env, integral_context, cluster%atoms, cluster%cells, &
                                                            cluster%centers, R_Pc, Int_cmunu, Int_v_minus_m, cluster%M_cd)
            CALL sum_products_of_orbitals(atom_env, Int_cmunu, cluster%is_valence, cluster%orbitals, cluster%G_cd, Y_cd)
            CALL add_absolute_value_of_Y_cd(cluster%M_cd, Y_cd, cluster%G_cd)
            CALL sum_products_of_orbitals(atom_env, Int_v_minus_m, cluster%is_valence, cluster%orbitals, G_v_minus_m)
            cluster%G_cd(:, :) = cluster%G_cd + cluster%eta*G_v_minus_m
            DEALLOCATE (cluster%orbitals)
         END ASSOCIATE
      END DO

   END SUBROUTINE compute_G_cd_and_M_cd

! **************************************************************************************************
!> \brief Eq. (15): candidates χ_c = Σ_P R_Pc φ_P of every atom, its functions φ_p of Eq. (9) with the largest λ_p.
!>        Degenerate functions are taken together. The first functions φ_p = Σ_c u_cp χ_c are the first candidates.
!> \param auto_ri numbers of functions of every atom
!> \param para_env ...
!> \param lambda λ_p in descending order, indexed (p, atom)
!> \param U_Pp functions of the atoms of this rank; deallocated here
!> \param R_Pc candidates of all atoms, on every rank
!> \param u_cp ...
! **************************************************************************************************
   SUBROUTINE select_candidates(auto_ri, para_env, lambda, U_Pp, R_Pc, u_cp)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: lambda(:, :)
      TYPE(cp_2d_r_p_type), INTENT(INOUT)                :: U_Pp(:)
      TYPE(cp_2d_r_p_type), ALLOCATABLE, INTENT(OUT)     :: R_Pc(:), u_cp(:)

      INTEGER                                            :: iatom, iowned, n_c, n_positive, p

      ALLOCATE (R_Pc(SIZE(lambda, 2)), u_cp(SIZE(lambda, 2)))
      iowned = 0
      DO iatom = 1, SIZE(lambda, 2)
         n_positive = COUNT(lambda(:, iatom) > 0.0_dp)
         n_c = MIN(NINT(candidates_per_function*REAL(auto_ri%sizes_opt_RI(iatom), dp)), n_positive)
         DO WHILE (n_c < n_positive)
            IF (lambda(n_c + 1, iatom) < (1.0_dp - degenerate_eigenval_tolerance)*lambda(n_c, iatom)) EXIT
            n_c = n_c + 1
         END DO
         ALLOCATE (R_Pc(iatom)%array(auto_ri%sizes_ref_RI(iatom), n_c))
         IF (rank_of_atom(iatom, SIZE(lambda, 2), para_env) == para_env%mepos) THEN
            iowned = iowned + 1
            R_Pc(iatom)%array(:, :) = U_Pp(iowned)%array(:, :n_c)
         END IF
         CALL para_env%bcast(R_Pc(iatom)%array, rank_of_atom(iatom, SIZE(lambda, 2), para_env))
         ALLOCATE (u_cp(iatom)%array(n_c, auto_ri%sizes_opt_RI(iatom)), SOURCE=0.0_dp)
         DO p = 1, auto_ri%sizes_opt_RI(iatom)
            u_cp(iatom)%array(p, p) = 1.0_dp
         END DO
      END DO
      DO iowned = 1, SIZE(U_Pp)
         DEALLOCATE (U_Pp(iowned)%array)
      END DO

   END SUBROUTINE select_candidates

! **************************************************************************************************
!> \brief Eqs. (17)-(19): the functions φ_p = Σ_c u_cp χ_c of all atoms, improved steps_of_improvement times for
!>        given functions of the neighbours
!> \param n_functions number of RI functions of every atom
!> \param para_env ...
!> \param clusters G_cd and M_cd of the clusters of the atoms of this rank
!> \param u_cp functions of all atoms, on every rank
!> \param lambda λ_p of the first n_functions functions of every atom on exit
! **************************************************************************************************
   SUBROUTINE improve_functions_with_neighbours(n_functions, para_env, clusters, u_cp, lambda)
      INTEGER, INTENT(IN)                                :: n_functions(:)
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      TYPE(orbitals_and_products_of_cluster_type), &
         INTENT(IN)                                      :: clusters(:)
      TYPE(cp_2d_r_p_type), INTENT(INOUT)                :: u_cp(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: lambda(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'improve_functions_with_neighbours'

      INTEGER                                            :: handle, iatom, iowned, istep
      LOGICAL                                            :: rank_has_atoms
      TYPE(mp_para_env_type)                             :: ranks_with_atoms
      TYPE(cp_2d_r_p_type), DIMENSION(SIZE(clusters))    :: u_new

      CALL timeset(routineN, handle)

      ! During the steps, only the ranks with a central atom need the functions of the other atoms. The ranks that
      ! share a central atom all compute its functions.
      rank_has_atoms = SIZE(clusters) > 0
      CALL ranks_with_atoms%from_split(para_env, MERGE(1, 2, rank_has_atoms))
      IF (rank_has_atoms) THEN
         DO istep = 1, steps_of_improvement
            DO iowned = 1, SIZE(clusters)
               ALLOCATE (u_new(iowned)%array, MOLD=u_cp(clusters(iowned)%atoms(1))%array)
               CALL improve_functions_of_atom(clusters(iowned), u_cp, u_new(iowned)%array)
            END DO
            CALL replace_functions_of_all_atoms(ranks_with_atoms, clusters, u_new, u_cp)
         END DO
      END IF
      CALL ranks_with_atoms%free()
      ! λ_p of the improved functions; for the functions that are not used, λ_p of the first solution stays
      DO iowned = 1, SIZE(clusters)
         iatom = clusters(iowned)%atoms(1)
         ALLOCATE (u_new(iowned)%array, MOLD=u_cp(iatom)%array)
         CALL order_functions_by_eigenvalues_of_Q(clusters(iowned), u_cp, u_new(iowned)%array, &
                                                  lambda(:n_functions(iatom), iatom))
      END DO
      CALL replace_functions_of_all_atoms(para_env, clusters, u_new, u_cp)
      DO iatom = 1, SIZE(n_functions)
         CALL para_env%bcast(lambda(:n_functions(iatom), iatom), rank_of_atom(iatom, SIZE(n_functions), para_env))
      END DO

      CALL timestop(handle)

   END SUBROUTINE improve_functions_with_neighbours

! **************************************************************************************************
!> \brief New functions u_cp of all atoms on every rank of para_env
!> \param para_env all ranks, or only those with a central atom
!> \param clusters clusters of the atoms of this rank
!> \param u_new functions of the atoms of this rank; deallocated here
!> \param u_cp functions of all atoms
! **************************************************************************************************
   SUBROUTINE replace_functions_of_all_atoms(para_env, clusters, u_new, u_cp)
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      TYPE(orbitals_and_products_of_cluster_type), &
         INTENT(IN)                                      :: clusters(:)
      TYPE(cp_2d_r_p_type), INTENT(INOUT)                :: u_new(:), u_cp(:)

      INTEGER                                            :: iatom, iowned

      DO iowned = 1, SIZE(clusters)
         u_cp(clusters(iowned)%atoms(1))%array(:, :) = u_new(iowned)%array
         DEALLOCATE (u_new(iowned)%array)
      END DO
      DO iatom = 1, SIZE(u_cp)
         CALL para_env%bcast(u_cp(iatom)%array, rank_of_atom(iatom, SIZE(u_cp), para_env))
      END DO

   END SUBROUTINE replace_functions_of_all_atoms

! **************************************************************************************************
!> \brief One step of Eq. (18) for the functions of the central atom A of a cluster: u + r Q⁻¹
!> \param cluster G_cd and M_cd of the cluster
!> \param u_cp functions of all atoms
!> \param u_new functions of atom A
! **************************************************************************************************
   SUBROUTINE improve_functions_of_atom(cluster, u_cp, u_new)
      TYPE(orbitals_and_products_of_cluster_type), &
         INTENT(IN)                                      :: cluster
      TYPE(cp_2d_r_p_type), INTENT(IN)                   :: u_cp(:)
      REAL(KIND=dp), INTENT(OUT)                         :: u_new(:, :)

      INTEGER                                            :: n_p, p
      REAL(KIND=dp), ALLOCATABLE                         :: Q_pq(:, :), r_cp(:, :), r_V(:, :)
      REAL(KIND=dp), DIMENSION(SIZE(u_new, 2))           :: lambda

      CALL compute_Q_pq_and_r_cp(cluster, u_cp, Q_pq, r_cp)
      ! Q = V λ V^T; V replaces Q
      CALL diamat_all(Q_pq, lambda, dac=.TRUE.)
      n_p = SIZE(lambda)
      ALLOCATE (r_V, SOURCE=matrix_product('N', 'N', r_cp, Q_pq))
      DO p = 1, n_p
         r_V(:, p) = r_V(:, p)/(lambda(p) + relative_shift_of_Q*lambda(n_p))
      END DO
      u_new(:, :) = u_cp(cluster%atoms(1))%array + matrix_product('N', 'T', r_V, Q_pq)
      CALL orthonormalize_columns(u_new)

   END SUBROUTINE improve_functions_of_atom

! **************************************************************************************************
!> \brief Functions of the central atom of a cluster as eigenvectors of its matrix Q of Eq. (18)
!> \param cluster G_cd and M_cd of the cluster
!> \param u_cp functions of all atoms
!> \param u_new functions of the atom in the order of λ_p
!> \param lambda λ_p in descending order
! **************************************************************************************************
   SUBROUTINE order_functions_by_eigenvalues_of_Q(cluster, u_cp, u_new, lambda)
      TYPE(orbitals_and_products_of_cluster_type), &
         INTENT(IN)                                      :: cluster
      TYPE(cp_2d_r_p_type), INTENT(IN)                   :: u_cp(:)
      REAL(KIND=dp), INTENT(OUT)                         :: u_new(:, :), lambda(:)

      INTEGER                                            :: n_p
      REAL(KIND=dp), ALLOCATABLE                         :: Q_pq(:, :), r_cp(:, :)

      CALL compute_Q_pq_and_r_cp(cluster, u_cp, Q_pq, r_cp)
      CALL diamat_all(Q_pq, lambda, dac=.TRUE.)
      n_p = SIZE(lambda)
      ! descending order
      u_new(:, :) = matrix_product('N', 'N', u_cp(cluster%atoms(1))%array, Q_pq)
      u_new(:, :) = u_new(:, n_p:1:-1)
      lambda(:) = MAX(lambda(n_p:1:-1), 0.0_dp)

   END SUBROUTINE order_functions_by_eigenvalues_of_Q

! **************************************************************************************************
!> \brief Eqs. (17), (19): Q_pq and r_cp for the functions p, q and the candidates c of the central atom A of a cluster
!> \param cluster G_cd and M_cd of the cluster
!> \param u_cp functions of all atoms
!> \param Q_pq ...
!> \param r_cp ...
! **************************************************************************************************
   SUBROUTINE compute_Q_pq_and_r_cp(cluster, u_cp, Q_pq, r_cp)
      TYPE(orbitals_and_products_of_cluster_type), &
         INTENT(IN)                                      :: cluster
      TYPE(cp_2d_r_p_type), INTENT(IN)                   :: u_cp(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: Q_pq(:, :), r_cp(:, :)

      INTEGER                                            :: i, info, j, n_c, n_c_A, n_p, n_p_A
      REAL(KIND=dp), ALLOCATABLE                         :: G_W(:, :), M_u(:, :), N_pq(:, :), &
                                                            W_cp(:, :), x_qp(:, :)
      INTEGER, DIMENSION(0:SIZE(cluster%atoms))          :: last_c, last_p

      last_c(0) = 0
      last_p(0) = 0
      DO j = 1, SIZE(cluster%atoms)
         last_c(j) = last_c(j - 1) + SIZE(u_cp(cluster%atoms(j))%array, 1)
         last_p(j) = last_p(j - 1) + SIZE(u_cp(cluster%atoms(j))%array, 2)
      END DO
      n_c = last_c(SIZE(cluster%atoms))
      n_p = last_p(SIZE(cluster%atoms))
      n_c_A = last_c(1)
      n_p_A = last_p(1)
      ! Eq. (17): N_pq = Σ_cd u_cp M_cd u_dq, only p <= q; c of the atoms i <= j for q of atom j
      ALLOCATE (G_W(n_c, n_p_A), M_u(n_c, n_p), N_pq(n_p, n_p), Q_pq(n_p_A, n_p_A), r_cp(n_c_A, n_p_A), W_cp(n_c, n_p_A))
      DO j = 1, SIZE(cluster%atoms)
         ASSOCIATE (u => u_cp(cluster%atoms(j))%array)
            CALL dgemm_with_threads('N', 'N', last_c(j), SIZE(u, 2), SIZE(u, 1), cluster%M_cd(1, last_c(j - 1) + 1), n_c, &
                                    u, SIZE(u, 1), M_u(1, last_p(j - 1) + 1), n_c)
         END ASSOCIATE
         DO i = 1, j
            ASSOCIATE (u => u_cp(cluster%atoms(i))%array)
               CALL dgemm_with_threads('T', 'N', SIZE(u, 2), last_p(j) - last_p(j - 1), SIZE(u, 1), u, SIZE(u, 1), &
                                       M_u(last_c(i - 1) + 1, last_p(j - 1) + 1), n_c, &
                                       N_pq(last_p(i - 1) + 1, last_p(j - 1) + 1), n_p)
            END ASSOCIATE
         END DO
      END DO
      DO i = 1, n_p
         N_pq(i, i) = (1.0_dp + relative_shift_of_N)*N_pq(i, i)
      END DO
      ! x_qp = N⁻¹_qp for p of atom A
      ALLOCATE (x_qp(n_p, n_p_A), SOURCE=0.0_dp)
      DO i = 1, n_p_A
         x_qp(i, i) = 1.0_dp
      END DO
      CALL dpotrf('U', n_p, N_pq, n_p, info)
      IF (info /= 0) CPABORT("AUTO_RI: linearly dependent RI functions, reduce RI_AO_RATIO")
      CALL solve_with_cholesky_factor(N_pq, x_qp)
      ! W_cp = Σ_q u_cq N⁻¹_qp
      DO j = 1, SIZE(cluster%atoms)
         ASSOCIATE (u => u_cp(cluster%atoms(j))%array)
            CALL dgemm_with_threads('N', 'N', SIZE(u, 1), n_p_A, SIZE(u, 2), u, SIZE(u, 1), x_qp(last_p(j - 1) + 1, 1), n_p, &
                                    W_cp(last_c(j - 1) + 1, 1), n_c)
         END ASSOCIATE
      END DO
      ! Eq. (19): Q_pq = Σ_cd W_cp G_cd W_dq
      CALL dgemm_with_threads('N', 'N', n_c, n_p_A, n_c, cluster%G_cd, n_c, W_cp, n_c, G_W, n_c)
      CALL dgemm_with_threads('T', 'N', n_p_A, n_p_A, n_c, W_cp, n_c, G_W, n_c, Q_pq, n_p_A)
      Q_pq(:, :) = 0.5_dp*(Q_pq + TRANSPOSE(Q_pq))
      ! x_qp = Σ_ef W_eq G_ef W_fp: first Σ_ef u_eq G_ef W_fp, then N⁻¹ times it
      DO j = 1, SIZE(cluster%atoms)
         ASSOCIATE (u => u_cp(cluster%atoms(j))%array)
            CALL dgemm_with_threads('T', 'N', SIZE(u, 2), n_p_A, SIZE(u, 1), u, SIZE(u, 1), G_W(last_c(j - 1) + 1, 1), n_c, &
                                    x_qp(last_p(j - 1) + 1, 1), n_p)
         END ASSOCIATE
      END DO
      CALL solve_with_cholesky_factor(N_pq, x_qp)
      ! r_cp = Σ_d G_cd W_dp - Σ_dq M_cd u_dq x_qp
      CALL dgemm_with_threads('N', 'N', n_c_A, n_p_A, n_p, M_u, n_c, x_qp, n_p, r_cp, n_c_A)
      r_cp(:, :) = G_W(:n_c_A, :) - r_cp

   END SUBROUTINE compute_Q_pq_and_r_cp

! **************************************************************************************************
!> \brief u (u^T u)^(-1/2): the orthonormal columns closest to those of u
!> \param u ...
! **************************************************************************************************
   SUBROUTINE orthonormalize_columns(u)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: u(:, :)

      INTEGER                                            :: p
      REAL(KIND=dp), ALLOCATABLE                         :: eigenval(:), u_V(:, :), V(:, :)

      ALLOCATE (eigenval(SIZE(u, 2)))
      ALLOCATE (V, SOURCE=matrix_product('T', 'N', u, u))
      CALL diamat_all(V, eigenval, dac=.TRUE.)
      ALLOCATE (u_V, SOURCE=matrix_product('N', 'N', u, V))
      DO p = 1, SIZE(u, 2)
         u_V(:, p) = u_V(:, p)/SQRT(eigenval(p))
      END DO
      u(:, :) = matrix_product('N', 'T', u_V, V)

   END SUBROUTINE orthonormalize_columns

! **************************************************************************************************
!> \brief Orbitals of the occupied part D and of the empty part S⁻¹ - D of a cluster, Eqs. (2), (3).
!>
!>        With X^T S X = 1 and the eigenvectors V of X^T S D S X with the eigenvalues n_i, the columns
!>        n_i^½ X V_i give D and the columns (1 - n_i)^½ X V_i give S⁻¹ - D. The orbitals that
!>        diagonalize the kinetic energy are unitary combinations of the columns of each part. D is the
!>        part of the density matrix of the whole system that belongs to the cluster, or the density
!>        matrix of superposed atoms: its n_i can lie outside of 0...1 and are limited to it.
!> \param D_munu density matrix D_μν of one spin
!> \param S_munu overlap matrix
!> \param T_munu kinetic energy
!> \param C_mui C_μi, first the occupied orbitals, then the empty ones
!> \param T_i ...
!> \param n_occ number of orbitals of the occupied part
! **************************************************************************************************
   SUBROUTINE compute_orbitals_from_density_matrix(D_munu, S_munu, T_munu, C_mui, T_i, n_occ)
      REAL(KIND=dp), INTENT(IN)                          :: D_munu(:, :), S_munu(:, :), T_munu(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: C_mui(:, :), T_i(:)
      INTEGER, INTENT(OUT)                               :: n_occ

      INTEGER                                            :: first, i, ipart, last, n, n_ao, n_empty
      REAL(KIND=dp), ALLOCATABLE                         :: n_i(:), S_X(:, :), T_ij(:, :), V(:, :), &
                                                            X(:, :), X_V(:, :)

      CALL orthonormal_combinations_of_functions(S_munu, X)
      n_ao = SIZE(X, 1)
      n = SIZE(X, 2)
      ALLOCATE (S_X, SOURCE=matrix_product('N', 'N', S_munu, X))
      CALL compute_CT_A_C(S_X, D_munu, V)
      ALLOCATE (n_i(n))
      CALL diamat_all(V, n_i, dac=.TRUE.)
      n_i(:) = MIN(MAX(n_i, 0.0_dp), 1.0_dp)
      ALLOCATE (X_V, SOURCE=matrix_product('N', 'N', X, V))

      ! n_i in ascending order: the occupied orbitals are the last ones, the empty ones the first
      n_occ = COUNT(n_i > smallest_occupation)
      n_empty = COUNT(1.0_dp - n_i > smallest_occupation)
      ALLOCATE (C_mui(n_ao, n_occ + n_empty), T_i(n_occ + n_empty))
      DO i = 1, n_occ
         C_mui(:, i) = SQRT(n_i(n - n_occ + i))*X_V(:, n - n_occ + i)
      END DO
      DO i = 1, n_empty
         C_mui(:, n_occ + i) = SQRT(1.0_dp - n_i(i))*X_V(:, i)
      END DO
      DO ipart = 1, 2
         first = MERGE(1, n_occ + 1, ipart == 1)
         last = MERGE(n_occ, n_occ + n_empty, ipart == 1)
         IF (last < first) CYCLE
         ASSOCIATE (C => C_mui(:, first:last))
            CALL compute_CT_A_C(C, T_munu, T_ij)
            CALL diamat_all(T_ij, T_i(first:last), dac=.TRUE.)
            C(:, :) = matrix_product('N', 'N', C, T_ij)
         END ASSOCIATE
      END DO
      ! a kinetic energy cannot be negative, only its rounding error
      T_i(:) = MAX(T_i, 0.0_dp)

   END SUBROUTINE compute_orbitals_from_density_matrix

! **************************************************************************************************
!> \brief C^T A C for a symmetric matrix A
!> \param C ...
!> \param A ...
!> \param CT_A_C ...
! **************************************************************************************************
   SUBROUTINE compute_CT_A_C(C, A, CT_A_C)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: C(:, :), A(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: CT_A_C(:, :)

      ALLOCATE (CT_A_C, SOURCE=matrix_product('T', 'N', C, matrix_product('N', 'N', A, C)))
      CT_A_C(:, :) = 0.5_dp*(CT_A_C + TRANSPOSE(CT_A_C))

   END SUBROUTINE compute_CT_A_C

! **************************************************************************************************
!> \brief Products of all pairs of orbitals of a cluster with the weights of Eq. (7), summed over the spins:
!>
!>          B_PQ = Σ_ij w_ij C_P,ij C_Q,ij,   Y_PQ = Σ_ij w_ij (C_P,ij C^c_Q,ij + C^c_P,ij C_Q,ij)   Eqs. (6), (11)
!>
!>        or, with the interactions (χ_c|μν) instead of the fit coefficients C_Pμν, the same sums of (χ_c|ρ_ij) in
!>        Eq. (16). With neighbours, a cluster has many more pairs of orbitals than products of an AO μ of atom A and an
!>        AO ν. The sum over the pairs is therefore done for every Q alone, and only the sum over μ and ν with the matrix
!>        Z^Q_μν of weighted_products_in_ao_basis is a product of large matrices:
!>
!>          B_PQ = Σ_μν C_Pμν Z^Q_μν,   Y_PQ = Σ_μν (C^c_Pμν Z^Q_μν + C^c_Qμν Z^P_μν)
!> \param atom_env ranks_that_share_an_atom, every rank computes a part of the functions Q
!> \param C_Pmunu C_Pμν and C^c_Pμν, μ ∈ A, ν of the cluster
!> \param is_valence for the AOs of the cluster: C_Pμν if μ and ν are valence functions, otherwise C^c_Pμν
!> \param orbitals orbitals of the cluster for every spin
!> \param B_PQ ...
!> \param Y_PQ the further sum, zero without core functions
! **************************************************************************************************
   SUBROUTINE sum_products_of_orbitals(atom_env, C_Pmunu, is_valence, orbitals, B_PQ, Y_PQ)
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: C_Pmunu(:, :, :)
      LOGICAL, INTENT(IN)                                :: is_valence(:)
      TYPE(orbitals_of_cluster_type), INTENT(IN)         :: orbitals(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: B_PQ(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: Y_PQ(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sum_products_of_orbitals'

      INTEGER                                            :: first, handle, iblock, ispin, last, mu, &
                                                            n_ao, n_ao_A, n_blocks, n_ri, nu
      LOGICAL                                            :: core_products
      REAL(KIND=dp), ALLOCATABLE                         :: valence(:, :), Z_munuQ(:, :, :)
      TYPE(cp_2d_r_p_type), DIMENSION(2*SIZE(orbitals))  :: C_nui, w_ij

      CALL timeset(routineN, handle)

      n_ri = SIZE(C_Pmunu, 1)
      n_ao_A = SIZE(C_Pmunu, 2)
      n_ao = SIZE(C_Pmunu, 3)
      core_products = PRESENT(Y_PQ) .AND. .NOT. ALL(is_valence)
      ! 1 for the products of two valence functions, otherwise 0
      ALLOCATE (valence, SOURCE=RESHAPE([((MERGE(1.0_dp, 0.0_dp, is_valence(mu) .AND. is_valence(nu)), &
                                           mu=1, n_ao_A), nu=1, n_ao)], [n_ao_A, n_ao]))
      DO ispin = 1, SIZE(orbitals)
         CALL orbitals_and_weights_of_pairs(orbitals(ispin), n_ao_A, C_nui(2*ispin - 1:2*ispin), w_ij(2*ispin - 1:2*ispin))
      END DO

      ALLOCATE (B_PQ(n_ri, n_ri), SOURCE=0.0_dp)
      IF (PRESENT(Y_PQ)) ALLOCATE (Y_PQ(n_ri, n_ri), SOURCE=0.0_dp)
      n_blocks = (n_ri + columns_per_block - 1)/columns_per_block
      !$OMP PARALLEL DEFAULT(NONE) PRIVATE(iblock, first, last, Z_munuQ) &
      !$OMP SHARED(atom_env, B_PQ, C_nui, C_Pmunu, core_products, n_ao, n_ao_A, n_blocks, n_ri, valence, w_ij, Y_PQ)
      ALLOCATE (Z_munuQ(n_ao_A, n_ao, columns_per_block))
      !$OMP DO SCHEDULE(DYNAMIC)
      DO iblock = n_blocks - atom_env%mepos, 1, -atom_env%num_pe
         first = (iblock - 1)*columns_per_block + 1
         last = MIN(first + columns_per_block - 1, n_ri)
         CALL weighted_products_in_ao_basis(C_Pmunu(first:last, :, :), valence, C_nui, w_ij, Z_munuQ)
         ! only P up to the last Q of the block: B is symmetric
         CALL add_sum_over_ao_products(last, C_Pmunu, valence, Z_munuQ(:, :, :last - first + 1), B_PQ(:, first:last))
         IF (core_products) THEN
            CALL add_sum_over_ao_products(n_ri, C_Pmunu, 1.0_dp - valence, Z_munuQ(:, :, :last - first + 1), &
                                          Y_PQ(:, first:last))
         END IF
      END DO
      !$OMP END DO
      DEALLOCATE (Z_munuQ)
      !$OMP END PARALLEL
      CALL atom_env%sum(B_PQ)
      CALL symmetrize_matrix(B_PQ, "upper_to_lower")
      IF (core_products) THEN
         CALL atom_env%sum(Y_PQ)
         Y_PQ(:, :) = Y_PQ + TRANSPOSE(Y_PQ)
      END IF
      DO ispin = 1, SIZE(w_ij)
         DEALLOCATE (C_nui(ispin)%array, w_ij(ispin)%array)
      END DO

      CALL timestop(handle)

   END SUBROUTINE sum_products_of_orbitals

! **************************************************************************************************
!> \brief The pairs of orbitals of one spin in two parts with one factor f_ij of Eq. (4) each: 1. two occupied orbitals,
!>        2. all other pairs. For every part f_ν C_νi, where f_ν is 1/2 for ν ∈ A and f_ij otherwise, and the weights w_ij of
!>        Eq. (7), which are zero in the second part for two occupied orbitals.
!> \param orbitals ...
!> \param n_ao_A number of AOs of atom A, the first ones of the cluster
!> \param C_nui f_ν C_νi of the two parts
!> \param w_ij ...
! **************************************************************************************************
   SUBROUTINE orbitals_and_weights_of_pairs(orbitals, n_ao_A, C_nui, w_ij)
      TYPE(orbitals_of_cluster_type), INTENT(IN)         :: orbitals
      INTEGER, INTENT(IN)                                :: n_ao_A
      TYPE(cp_2d_r_p_type), INTENT(OUT)                  :: C_nui(2), w_ij(2)

      INTEGER                                            :: i, j, n_orb

      n_orb = SIZE(orbitals%T_i)
      ASSOCIATE (C_mui => orbitals%C_mui, T_i => orbitals%T_i, n_occ => orbitals%n_occ)
         ALLOCATE (C_nui(1)%array, SOURCE=two_atom_factor_occupied*C_mui(:, :n_occ))
         ALLOCATE (C_nui(2)%array, SOURCE=two_atom_factor_empty*C_mui)
         C_nui(1)%array(:n_ao_A, :) = 0.5_dp*C_mui(:n_ao_A, :n_occ)
         C_nui(2)%array(:n_ao_A, :) = 0.5_dp*C_mui(:n_ao_A, :)
         ALLOCATE (w_ij(1)%array(n_occ, n_occ), SOURCE=1.0_dp)
         ALLOCATE (w_ij(2)%array(n_orb, n_orb), SOURCE=0.0_dp)
         ! only i <= j
         DO j = n_occ + 1, n_orb
            DO i = 1, n_occ
               w_ij(2)%array(i, j) = alpha_occupied_empty/(E_0_of_weights + T_i(i) + T_i(j)) &
                                     + gamma_low_empty*EXP(-T_i(j)/T_0_of_weights)
            END DO
            DO i = n_occ + 1, j
               w_ij(2)%array(i, j) = beta_empty_empty/SQRT((1.0_dp + T_i(i)/E_0_of_weights)*(1.0_dp + T_i(j)/E_0_of_weights)) &
                                     + kappa_low_empty*EXP(-0.5_dp*(T_i(i) + T_i(j))/T_0_of_weights)
            END DO
         END DO
      END ASSOCIATE

   END SUBROUTINE orbitals_and_weights_of_pairs

! **************************************************************************************************
!> \brief Weighted products of the orbitals, transformed back to the products of the AOs μ of atom A and ν of the cluster,
!>
!>          Z^Q_μν = 2 Σ_ij C_μi w_ij C_Q,ij f_ν C_νj,   C_Q,ij = Σ_{μ∈A,ν} C_Qμν f_ν (C_μi C_νj + C_μj C_νi),   Eq. (5)
!>
!>        so that Σ_ij w_ij C_P,ij C_Q,ij = Σ_μν C_Pμν Z^Q_μν
!> \param C_Qmunu C_Qμν of a few functions Q
!> \param valence 1 for the products of two valence functions, otherwise 0
!> \param C_nui f_ν C_νi of all parts of the pairs (orbitals_and_weights_of_pairs)
!> \param w_ij their weights, i <= j
!> \param Z_munuQ indexed (μ, ν, Q)
! **************************************************************************************************
   SUBROUTINE weighted_products_in_ao_basis(C_Qmunu, valence, C_nui, w_ij, Z_munuQ)
      REAL(KIND=dp), INTENT(IN)                          :: C_Qmunu(:, :, :), valence(:, :)
      TYPE(cp_2d_r_p_type), INTENT(IN)                   :: C_nui(:), w_ij(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT)             :: Z_munuQ(:, :, :)

      INTEGER                                            :: ipart, j, n_ao, n_ao_A, n_orb, Q
      REAL(KIND=dp), ALLOCATABLE                         :: C_ij(:, :), C_muj(:, :), C_munu(:, :)

      n_ao_A = SIZE(valence, 1)
      n_ao = SIZE(valence, 2)
      ! allocated, because it can be too large for the stack of a thread
      ALLOCATE (C_munu(n_ao_A, n_ao))
      Z_munuQ(:, :, :) = 0.0_dp
      DO ipart = 1, SIZE(w_ij)
         n_orb = SIZE(w_ij(ipart)%array, 1)
         IF (n_orb == 0) CYCLE
         ALLOCATE (C_ij(n_orb, n_orb), C_muj(n_ao_A, n_orb))
         ! the rows μ ∈ A of f_C are C_μi/2: hence the factors 2 and 4 = 2*2 below
         ASSOCIATE (f_C => C_nui(ipart)%array, w => w_ij(ipart)%array)
            DO Q = 1, SIZE(C_Qmunu, 1)
               C_munu(:, :) = valence*C_Qmunu(Q, :, :)
               CALL dgemm('N', 'N', n_ao_A, n_orb, n_ao, 1.0_dp, C_munu, n_ao_A, f_C, n_ao, 0.0_dp, C_muj, n_ao_A)
               ! C_Q,ij for i <= j
               CALL dsyr2k('U', 'T', n_orb, n_ao_A, 2.0_dp, f_C, n_ao, C_muj, n_ao_A, 0.0_dp, C_ij, n_orb)
               DO j = 1, n_orb
                  C_ij(:j, j) = w(:j, j)*C_ij(:j, j)
               END DO
               CALL dsymm('R', 'U', n_ao_A, n_orb, 4.0_dp, C_ij, n_orb, f_C, n_ao, 0.0_dp, C_muj, n_ao_A)
               CALL dgemm('N', 'T', n_ao_A, n_ao, n_orb, 1.0_dp, C_muj, n_ao_A, f_C, n_ao, 1.0_dp, Z_munuQ(:, :, Q), n_ao_A)
            END DO
         END ASSOCIATE
         DEALLOCATE (C_ij, C_muj)
      END DO

   END SUBROUTINE weighted_products_in_ao_basis

! **************************************************************************************************
!> \brief B_PQ + Σ_μν C_Pμν Z^Q_μν of the first functions P and a few functions Q
!> \param n_P number of functions P
!> \param C_Pmunu ...
!> \param factor 1 for the products μν that are included, otherwise 0
!> \param Z_munuQ indexed (μ, ν, Q)
!> \param B_PQ ...
! **************************************************************************************************
   SUBROUTINE add_sum_over_ao_products(n_P, C_Pmunu, factor, Z_munuQ, B_PQ)
      INTEGER, INTENT(IN)                                :: n_P
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: C_Pmunu(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: factor(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Z_munuQ(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: B_PQ(:, :)

      INTEGER                                            :: n_munu, Q
      REAL(KIND=dp), ALLOCATABLE                         :: factor_Z(:, :, :)

      n_munu = SIZE(factor)
      ALLOCATE (factor_Z, MOLD=Z_munuQ)
      DO Q = 1, SIZE(Z_munuQ, 3)
         factor_Z(:, :, Q) = factor*Z_munuQ(:, :, Q)
      END DO
      CALL dgemm('N', 'N', n_P, SIZE(Z_munuQ, 3), n_munu, 1.0_dp, C_Pmunu, SIZE(C_Pmunu, 1), factor_Z, n_munu, &
                 1.0_dp, B_PQ, SIZE(B_PQ, 1))

   END SUBROUTINE add_sum_over_ao_products

! **************************************************************************************************
!> \brief RI functions p of one atom in the order of their eigenvalues λ_p,
!>
!>          M B' M U = M U λ,   B' = B + |Y| + η K B K^T,   U^T M U = 1.            Eqs. (8), (12)-(14)
!>
!>        With X^T M X = 1 and the eigenvectors W of X^T M B' M X, U = X W.
!> \param ri_basis reference RI basis φ_P of the atom
!> \param n_functions number of RI functions that RI_AO_RATIO gives for the AOs of the atom
!> \param ri_metric ...
!> \param B_PQ deallocated here
!> \param Y_PQ coupling to the core products, zero without them; deallocated here
!> \param U_Pp allocated here
!> \param lambda λ_p in descending order, then zeros
!> \param eta η of Eq. (14)
! **************************************************************************************************
   SUBROUTINE compute_functions_in_order_of_lambda(ri_basis, n_functions, ri_metric, B_PQ, Y_PQ, U_Pp, lambda, eta)
      TYPE(gto_basis_set_type), POINTER                  :: ri_basis
      INTEGER, INTENT(IN)                                :: n_functions
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: B_PQ(:, :), Y_PQ(:, :)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: U_Pp
      REAL(KIND=dp), INTENT(OUT)                         :: lambda(:), eta

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_functions_in_order_of_lambda'

      INTEGER                                            :: handle, i, rank
      LOGICAL                                            :: indefinite
      REAL(KIND=dp), ALLOCATABLE                         :: B_ij(:, :), eigenval(:), K_B_K(:, :), &
                                                            K_ij(:, :), M_PQ(:, :), M_X(:, :), &
                                                            V_PQ(:, :), X_Pi(:, :), Y_ij(:, :)
      TYPE(coulomb_operator_type)                        :: coulomb

      CALL timeset(routineN, handle)

      CALL compute_M_PQ(ri_basis, ri_basis, origin, origin, ri_metric, M_PQ)
      CALL orthonormal_combinations_of_functions(M_PQ, X_Pi, indefinite)
      IF (indefinite) CPABORT("AUTO_RI: the RI metric of an atom has a negative eigenvalue")
      rank = SIZE(X_Pi, 2)
      ALLOCATE (M_X, SOURCE=matrix_product('N', 'N', M_PQ, X_Pi))
      CALL compute_CT_A_C(M_X, B_PQ, B_ij)
      DEALLOCATE (B_PQ)
      ALLOCATE (eigenval(rank))
      ! Eq. (14) with X^T M K X = X^T V X - 1
      coulomb%potential_type = do_potential_coulomb
      CALL compute_M_PQ(ri_basis, ri_basis, origin, origin, coulomb, V_PQ)
      CALL compute_CT_A_C(X_Pi, V_PQ, K_ij)
      DO i = 1, rank
         K_ij(i, i) = K_ij(i, i) - 1.0_dp
      END DO
      CALL compute_CT_A_C(K_ij, B_ij, K_B_K)
      eta = weight_of_linear_term(B_ij, K_B_K, n_functions)
      B_ij(:, :) = B_ij + eta*K_B_K
      CALL compute_CT_A_C(M_X, Y_PQ, Y_ij)
      DEALLOCATE (Y_PQ)
      CALL add_absolute_value_of_matrix(Y_ij, B_ij)
      ! ascending eigenvalues; the eigenvectors W replace B_ij
      CALL diamat_all(B_ij, eigenval, dac=.TRUE.)
      IF (eigenval(rank) <= 0.0_dp .OR. eigenval(1) < -tolerance_of_negative_lambda*eigenval(rank)) THEN
         CPABORT("AUTO_RI: negative eigenvalue of the products of the orbitals of an atom")
      END IF
      CALL order_functions_below_noise(X_Pi, B_ij, eigenval)
      ALLOCATE (U_Pp(SIZE(X_Pi, 1), rank))
      ! descending order
      U_Pp(:, :) = matrix_product('N', 'N', X_Pi, B_ij)
      U_Pp(:, :) = U_Pp(:, rank:1:-1)
      lambda(:) = 0.0_dp
      lambda(:rank) = eigenval(rank:1:-1)

      CALL timestop(handle)

   END SUBROUTINE compute_functions_in_order_of_lambda

! **************************************************************************************************
!> \brief G_cd + |Y|_cd of Eq. (16)
!> \param M_cd (χ_c|χ_d)
!> \param Y_cd ...
!> \param G_cd ...
! **************************************************************************************************
   SUBROUTINE add_absolute_value_of_Y_cd(M_cd, Y_cd, G_cd)
      REAL(KIND=dp), INTENT(IN)                          :: M_cd(:, :), Y_cd(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: G_cd(:, :)

      REAL(KIND=dp), ALLOCATABLE                         :: absolute_Y_ij(:, :), M_X(:, :), &
                                                            X_ci(:, :), Y_ij(:, :)

      IF (ALL(Y_cd == 0.0_dp)) RETURN
      ! with X^T M X = 1: |Y| = M X |X^T Y X| X^T M
      CALL orthonormal_combinations_of_functions(M_cd, X_ci)
      CALL compute_CT_A_C(X_ci, Y_cd, Y_ij)
      ALLOCATE (absolute_Y_ij(SIZE(Y_ij, 1), SIZE(Y_ij, 1)), SOURCE=0.0_dp)
      CALL add_absolute_value_of_matrix(Y_ij, absolute_Y_ij)
      ALLOCATE (M_X, SOURCE=matrix_product('N', 'N', M_cd, X_ci))
      G_cd(:, :) = G_cd + matrix_product('N', 'N', M_X, matrix_product('N', 'T', absolute_Y_ij, M_X))

   END SUBROUTINE add_absolute_value_of_Y_cd

! **************************************************************************************************
!> \brief A + W |y| W^T with the eigenvectors W and the eigenvalues y of a symmetric matrix Y
!> \param Y_ij destroyed on exit
!> \param A_ij ...
! **************************************************************************************************
   SUBROUTINE add_absolute_value_of_matrix(Y_ij, A_ij)
      REAL(KIND=dp), INTENT(INOUT)                       :: Y_ij(:, :), A_ij(:, :)

      INTEGER                                            :: i
      REAL(KIND=dp), ALLOCATABLE                         :: y_i(:)

      ! no core products
      IF (ALL(Y_ij == 0.0_dp)) RETURN
      ALLOCATE (y_i(SIZE(Y_ij, 1)))
      CALL diamat_all(Y_ij, y_i, dac=.TRUE.)
      DO i = 1, SIZE(y_i)
         Y_ij(:, i) = SQRT(ABS(y_i(i)))*Y_ij(:, i)
      END DO
      A_ij(:, :) = A_ij + matrix_product('N', 'T', Y_ij, Y_ij)

   END SUBROUTINE add_absolute_value_of_matrix

! **************************************************************************************************
!> \brief Weight η of the second part of Eq. (14) for one atom
!> \param B_ij B of Eq. (6) in an orthonormal basis
!> \param K_B_K K B K^T in this basis
!> \param n_kept number of functions of the atom that are kept
!> \return η
! **************************************************************************************************
   FUNCTION weight_of_linear_term(B_ij, K_B_K, n_kept) RESULT(eta)
      REAL(KIND=dp), INTENT(IN)                          :: B_ij(:, :), K_B_K(:, :)
      INTEGER, INTENT(IN)                                :: n_kept
      REAL(KIND=dp)                                      :: eta

      INTEGER                                            :: istep, n_left_out
      REAL(KIND=dp)                                      :: a, b, change, smallest_a
      REAL(KIND=dp), ALLOCATABLE                         :: eigenval(:), W(:, :)

      eta = 0.0_dp
      n_left_out = SIZE(B_ij, 1) - n_kept
      IF (n_left_out <= 0) RETURN
      ! η = min(η_max, a/b),   a = Σ_ijp W_ip B_ij W_jp,   b = Σ_ijklp W_ip K_ik B_kl K_jl W_jp,
      ! with the sums over the functions p that are left out: all eigenvectors W_ip of B + η K B K^T but
      ! those with the n_kept largest eigenvalues. W depends on η: iterated from η = 0.
      ALLOCATE (eigenval(SIZE(B_ij, 1)), W(SIZE(B_ij, 1), SIZE(B_ij, 1)))
      ! a cannot be smaller than its rounding errors
      smallest_a = MAX(rounding_noise_of_lambda*SUM(get_diag(B_ij)), TINY(1.0_dp))
      DO istep = 1, max_steps_of_weight
         W(:, :) = B_ij + eta*K_B_K
         CALL diamat_all(W, eigenval, dac=.TRUE.)
         b = SUM(W(:, :n_left_out)*matrix_product('N', 'N', K_B_K, W(:, :n_left_out)))
         ! the sum of the left-out eigenvalues is a + η b
         a = MAX(smallest_a, SUM(eigenval(:n_left_out)) - eta*b)
         ! the left-out functions minimize a + η b, so that a increases and b decreases with η: η increases in every
         ! step, and a/b stays above η_max once it is there
         IF (a >= largest_weight_of_linear_term*b) THEN
            eta = largest_weight_of_linear_term
            EXIT
         END IF
         change = a/b - eta
         eta = a/b
         IF (ABS(change) <= tolerance_of_weight*eta) EXIT
      END DO
      IF (istep > max_steps_of_weight) THEN
         CPWARN("AUTO_RI: the weight of the Coulomb interaction is not converged")
      END IF

   END FUNCTION weight_of_linear_term

! **************************************************************************************************
!> \brief Orders the RI functions whose λ_p is smaller than its rounding errors.
!>
!>        These λ_p and the eigenvectors in the space of these functions are rounding noise: a selection
!>        by λ_p would change the RI basis from run to run (number of ranks and threads). The functions
!>        are still useful (e.g. for exchange) and are ordered by their coefficient norm Σ_P U_Pp²
!>        instead, the smallest norm first, i.e. first those that do not consist of large, cancelling
!>        contributions of the φ_P. In this order they get positive values λ_p below the rounding errors.
!> \param X_Pi X with X^T M X = 1
!> \param V_ip eigenvectors, U = X V, in the ascending order of λ_p
!> \param lambda λ_p in ascending order
! **************************************************************************************************
   SUBROUTINE order_functions_below_noise(X_Pi, V_ip, lambda)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X_Pi
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: V_ip
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: lambda

      INTEGER                                            :: n
      REAL(KIND=dp)                                      :: noise_floor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: coefficient_norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: U_Pp, UT_U

      noise_floor = rounding_noise_of_lambda*lambda(SIZE(lambda))
      n = COUNT(lambda < noise_floor)
      IF (n == 0) RETURN
      ALLOCATE (U_Pp, SOURCE=matrix_product('N', 'N', X_Pi, V_ip(:, :n)))
      ALLOCATE (UT_U, SOURCE=matrix_product('T', 'N', U_Pp, U_Pp))
      ALLOCATE (coefficient_norm(n))
      CALL diamat_all(UT_U, coefficient_norm, dac=.TRUE.)
      ! a norm is positive, only its rounding error is not
      coefficient_norm(:) = MAX(coefficient_norm, EPSILON(1.0_dp)*coefficient_norm(n))
      V_ip(:, :n) = matrix_product('N', 'N', V_ip(:, :n), UT_U)
      V_ip(:, :n) = V_ip(:, n:1:-1)
      lambda(:n) = scale_of_lambda_below_noise*noise_floor*coefficient_norm(1)/coefficient_norm(n:1:-1)

   END SUBROUTINE order_functions_below_noise

! **************************************************************************************************
!> \brief U_Pp = Σ_c R_Pc u_cp of all atoms, one after the other
!> \param auto_ri ...
!> \param R_Pc candidates of all atoms; deallocated here
!> \param u_cp functions of all atoms; deallocated here
! **************************************************************************************************
   SUBROUTINE compute_U_Pp_from_R_Pc_and_u_cp(auto_ri, R_Pc, u_cp)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(cp_2d_r_p_type), ALLOCATABLE, INTENT(INOUT)   :: R_Pc(:), u_cp(:)

      INTEGER                                            :: first, iatom, n_coeff

      ALLOCATE (auto_ri%U_Pp_atom_offset(SIZE(R_Pc)))
      ALLOCATE (auto_ri%U_Pp_atom(SUM(auto_ri%sizes_ref_RI*auto_ri%sizes_opt_RI)))
      first = 1
      DO iatom = 1, SIZE(R_Pc)
         n_coeff = auto_ri%sizes_ref_RI(iatom)*auto_ri%sizes_opt_RI(iatom)
         auto_ri%U_Pp_atom_offset(iatom) = first
         auto_ri%U_Pp_atom(first:first + n_coeff - 1) = RESHAPE(MATMUL(R_Pc(iatom)%array, u_cp(iatom)%array), [n_coeff])
         DEALLOCATE (R_Pc(iatom)%array, u_cp(iatom)%array)
         first = first + n_coeff
      END DO

   END SUBROUTINE compute_U_Pp_from_R_Pc_and_u_cp

! **************************************************************************************************
!> \brief Number of RI functions of every atom, at least one: the RI_AO_RATIO*N_AO functions with the
!>        largest λ_p of all atoms, down to λ_cut. Functions with λ_p equal to λ_cut within
!>        degenerate_eigenval_tolerance and the rounding noise are taken as well: a split multiplet would
!>        make the RI basis depend on the arbitrary eigenvectors inside the multiplet and break the
!>        symmetry between equivalent atoms.
!> \param auto_ri AUTO_RI settings; sizes_opt_RI on exit
!> \param ri_rs numbers of AOs on the RI-RS grid
!> \param lambda λ_p in descending order, then zeros, indexed (p, atom)
! **************************************************************************************************
   SUBROUTINE select_functions_with_largest_lambda(auto_ri, ri_rs, lambda)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), INTENT(IN)                          :: lambda(:, :)

      INTEGER                                            :: iatom, n, n_requested
      INTEGER, ALLOCATABLE                               :: indices(:)
      REAL(KIND=dp)                                      :: lambda_cut, noise_floor, smallest_lambda
      REAL(KIND=dp), ALLOCATABLE                         :: sorted_lambda(:)

      n = SIZE(lambda)
      ALLOCATE (auto_ri%sizes_opt_RI(SIZE(lambda, 2)))
      ALLOCATE (sorted_lambda, SOURCE=RESHAPE(lambda, [n]))
      ALLOCATE (indices(n))
      CALL sort(sorted_lambda, n, indices)
      n_requested = MIN(NINT(auto_ri%ri_ao_ratio*REAL(SUM(ri_rs%sizes_AO), dp)), SUM(auto_ri%sizes_ref_RI))
      lambda_cut = sorted_lambda(n + 1 - MAX(1, MIN(n_requested, COUNT(lambda > 0.0_dp))))

      DO iatom = 1, SIZE(lambda, 2)
         ! at least the multiplet with the largest λ_p of the atom
         smallest_lambda = (1.0_dp - degenerate_eigenval_tolerance)*MIN(lambda_cut, lambda(1, iatom))
         ! degenerate functions stay together although their λ_p differ by rounding errors: smaller λ_p by up to
         ! noise_floor also count, except for those that order_functions_below_noise has set without rounding errors
         noise_floor = rounding_noise_of_lambda*lambda(1, iatom)
         IF (smallest_lambda > noise_floor) THEN
            smallest_lambda = MAX(smallest_lambda - noise_floor, noise_floor)
         END IF
         auto_ri%sizes_opt_RI(iatom) = COUNT(lambda(:, iatom) >= smallest_lambda)
      END DO
      IF (SUM(auto_ri%sizes_opt_RI) < n_requested) THEN
         CALL cp_warn(__LOCATION__, &
                      "AUTO_RI: the reference RI pool has fewer linearly independent functions than "// &
                      "RI_AO_RATIO requests; all of them are used.")
      END IF

   END SUBROUTINE select_functions_with_largest_lambda

! **************************************************************************************************
!> \brief Eqs. (20)-(22): fits the functions φ_p by fewer exponents of the pool, one is removed after
!>        the other. The coefficients U_Pp of the removed exponents and of rounding errors are zero on exit.
!> \param auto_ri U_Pp of the selected functions
!> \param ri_rs RI pool of every kind and RI metric
!> \param lambda λ_p of all functions, indexed (p, atom); the selected ones are the first of every atom
! **************************************************************************************************
   SUBROUTINE remove_unneeded_exponents(auto_ri, ri_rs, lambda)
      TYPE(auto_ri_type), INTENT(INOUT), TARGET          :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), INTENT(IN)                          :: lambda(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'remove_unneeded_exponents'

      INTEGER                                            :: first, handle, i, iatom, ikind, iopt, &
                                                            iset, ishell, l, lmax, m, nopt, nref
      INTEGER, ALLOCATABLE                               :: atoms(:), kind_of_atom(:), P(:)
      REAL(KIND=dp)                                      :: lambda_0
      REAL(KIND=dp), ALLOCATABLE                         :: F_st(:, :, :), fit_st(:, :), M_PQ(:, :)
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: U_Pp(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: pool

      CALL timeset(routineN, handle)

      CALL get_atomic_kind_set(atomic_kind_set=ri_rs%atomic_kind_set, kind_of=kind_of_atom)
      DO ikind = 1, SIZE(ri_rs%basis_set_RI)
         pool => ri_rs%basis_set_RI(ikind)%gto_basis_set
         IF (.NOT. has_only_primitive_functions(pool)) CYCLE
         CALL compute_M_PQ(pool, pool, origin, origin, ri_rs%ri_metric, M_PQ)
         lmax = MAXVAL(pool%lmax)
         ALLOCATE (atoms, SOURCE=PACK([(iatom, iatom=1, ri_rs%n_atom)], kind_of_atom == ikind))
         lambda_0 = allowed_loss_of_removed_exponents/REAL(SIZE(atoms), dp)* &
                    SUM([(SUM(lambda(auto_ri%sizes_opt_RI(atoms(i)) + 1:, atoms(i))), i=1, SIZE(atoms))])
         lambda_0 = MAX(lambda_0, rounding_noise_of_lambda*MAXVAL([(lambda(1, atoms(i)), i=1, SIZE(atoms))]))
         DO l = 0, lmax
            ! P = (s, l, m = -l) of all exponents s
            ALLOCATE (P, SOURCE=[((PACK([pool%first_sgf(ishell, iset)], pool%l(ishell, iset) == l), &
                                   ishell=1, pool%nshell(iset)), iset=1, pool%nset)])
            IF (SIZE(P) == 0) THEN
               DEALLOCATE (P)
               CYCLE
            END IF
            ! F^A_st = Σ_{p∈A,m} max(λ_p, λ_0) U_(slm)p U_(tlm)p
            ALLOCATE (F_st(SIZE(P), SIZE(P), SIZE(atoms)), SOURCE=0.0_dp)
            DO i = 1, SIZE(atoms)
               nref = auto_ri%sizes_ref_RI(atoms(i))
               nopt = auto_ri%sizes_opt_RI(atoms(i))
               first = auto_ri%U_Pp_atom_offset(atoms(i))
               U_Pp(1:nref, 1:nopt) => auto_ri%U_Pp_atom(first:first + nref*nopt - 1)
               ! Rounding errors: parts of φ_p with this l that are set to zero
               DO iopt = 1, nopt
                  IF (SUM([(DOT_PRODUCT(U_Pp(P + m, iopt), MATMUL(M_PQ(P, P), U_Pp(P + m, iopt))), m=0, 2*l)]) &
                      < rounding_noise_of_l_parts) U_Pp([(P + m, m=0, 2*l)], iopt) = 0.0_dp
               END DO
               DO m = 0, 2*l
                  F_st(:, :, i) = F_st(:, :, i) + &
                                  MATMUL(U_Pp(P + m, :)*SPREAD(MAX(lambda(:nopt, atoms(i)), lambda_0), 1, SIZE(P)), &
                                         TRANSPOSE(U_Pp(P + m, :)))
               END DO
            END DO
            CALL fit_by_fewer_exponents(M_PQ(P, P), lambda_0/REAL(lmax + 1, dp), F_st, fit_st)
            DEALLOCATE (F_st)
            DO i = 1, SIZE(atoms)
               nref = auto_ri%sizes_ref_RI(atoms(i))
               nopt = auto_ri%sizes_opt_RI(atoms(i))
               first = auto_ri%U_Pp_atom_offset(atoms(i))
               U_Pp(1:nref, 1:nopt) => auto_ri%U_Pp_atom(first:first + nref*nopt - 1)
               DO m = 0, 2*l
                  U_Pp(P + m, :) = MATMUL(fit_st, U_Pp(P + m, :))
               END DO
            END DO
            DEALLOCATE (P)
         END DO
         DEALLOCATE (atoms)
      END DO
      ! the same exponents on all ranks: rounding errors could change the order of the removal
      CALL ri_rs%para_env%bcast(auto_ri%U_Pp_atom, ri_rs%para_env%source)

      CALL timestop(handle)

   END SUBROUTINE remove_unneeded_exponents

! **************************************************************************************************
!> \brief Removes exponents as long as the loss of Eq. (21) is allowed for every atom
!> \param M_st RI metric of the exponents s and t of one l, Eq. (20)
!> \param allowed_loss right-hand side of Eq. (22)
!> \param F_st F^A_st of Eq. (20), indexed (s, t, A); destroyed on exit
!> \param fit_st the function with exponent t is fitted by Σ_s fit_st (function with exponent s); zero for
!>        the removed exponents s
! **************************************************************************************************
   SUBROUTINE fit_by_fewer_exponents(M_st, allowed_loss, F_st, fit_st)
      REAL(KIND=dp), INTENT(IN)                          :: M_st(:, :), allowed_loss
      REAL(KIND=dp), INTENT(INOUT)                       :: F_st(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: fit_st(:, :)

      INTEGER                                            :: iatom, info, n, s
      INTEGER, ALLOCATABLE                               :: needed(:)
      REAL(KIND=dp), ALLOCATABLE                         :: M(:, :), M_inv(:, :), M_needed(:, :), &
                                                            rhs(:, :)
      REAL(KIND=dp)                                      :: largest_loss(SIZE(M_st, 1)), &
                                                            c_t(SIZE(M_st, 1))
      LOGICAL                                            :: is_needed(SIZE(M_st, 1))
      REAL(KIND=dp)                                      :: loss(SIZE(F_st, 3))

      n = SIZE(M_st, 1)
      is_needed(:) = .TRUE.
      loss(:) = 0.0_dp
      ALLOCATE (M, SOURCE=M_st)
      DO s = 1, n
         M(s, s) = (1.0_dp + relative_shift_of_M_ss)*M(s, s)
      END DO
      ALLOCATE (M_inv, SOURCE=M)
      CALL invmat_symm(M_inv)
      DO WHILE (ANY(is_needed))
         ! the removal of the exponent s increases the loss of an atom by F_ss/M⁻¹_ss
         largest_loss(:) = HUGE(1.0_dp)
         DO s = 1, n
            IF (is_needed(s)) largest_loss(s) = MAXVAL(loss + MAX(F_st(s, s, :), 0.0_dp)/M_inv(s, s))
         END DO
         s = MINLOC(largest_loss, DIM=1)
         IF (largest_loss(s) >= allowed_loss) EXIT
         loss(:) = loss + MAX(F_st(s, s, :), 0.0_dp)/M_inv(s, s)
         is_needed(s) = .FALSE.
         ! the fit of function s by the others is -Σ_{t≠s} c_t (function t)
         c_t(:) = M_inv(:, s)/M_inv(s, s)
         DO iatom = 1, SIZE(F_st, 3)
            F_st(:, :, iatom) = F_st(:, :, iatom) - SPREAD(c_t, 2, n)*SPREAD(F_st(s, :, iatom), 1, n)
            F_st(:, :, iatom) = F_st(:, :, iatom) - SPREAD(F_st(:, s, iatom), 2, n)*SPREAD(c_t, 1, n)
         END DO
         M_inv(:, :) = M_inv - SPREAD(c_t, 2, n)*SPREAD(M_inv(s, :), 1, n)
      END DO

      ALLOCATE (fit_st(n, n), SOURCE=0.0_dp)
      ALLOCATE (needed, SOURCE=PACK([(s, s=1, n)], is_needed))
      IF (SIZE(needed) == 0) RETURN
      IF (SIZE(needed) == n) THEN
         ! no exponent was removed
         DO s = 1, n
            fit_st(s, s) = 1.0_dp
         END DO
         RETURN
      END IF
      ALLOCATE (M_needed(SIZE(needed), SIZE(needed)), rhs(SIZE(needed), n))
      M_needed(:, :) = M(needed, needed)
      rhs(:, :) = M(needed, :)
      CALL dposv('U', SIZE(needed), n, M_needed, SIZE(needed), rhs, SIZE(needed), info)
      IF (info /= 0) THEN
         CPABORT("AUTO_RI: the RI metric of the exponents of an atom is singular")
      END IF
      fit_st(needed, :) = rhs

   END SUBROUTINE fit_by_fewer_exponents

! **************************************************************************************************
!> \brief Basis sets of the functions φ_P with U_Pp /= 0, for the integrals (μν|P). A user-given RI_AUX
!>        basis with contracted functions is copied as a whole.
!> \param auto_ri U_Pp; is_needed and basis_set_needed on exit
!> \param ri_rs RI pool of every kind; basis_set_RI_3c on exit
! **************************************************************************************************
   SUBROUTINE create_basis_sets_of_needed_functions(auto_ri, ri_rs)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs

      INTEGER                                            :: iatom, ikind, iset, ishell, n
      INTEGER, ALLOCATABLE                               :: atoms(:), kind_of_atom(:), &
                                                            n_shells(:, :), old_set(:)
      REAL(KIND=dp), ALLOCATABLE                         :: U_Pp(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: needed_basis, pool

      CALL get_atomic_kind_set(atomic_kind_set=ri_rs%atomic_kind_set, kind_of=kind_of_atom)
      ALLOCATE (auto_ri%is_needed(MAXVAL(auto_ri%sizes_ref_RI), ri_rs%n_atom), SOURCE=.FALSE.)
      ALLOCATE (auto_ri%basis_set_needed(SIZE(ri_rs%basis_set_RI)))
      DO ikind = 1, SIZE(ri_rs%basis_set_RI)
         pool => ri_rs%basis_set_RI(ikind)%gto_basis_set
         NULLIFY (needed_basis)
         ALLOCATE (atoms, SOURCE=PACK([(iatom, iatom=1, ri_rs%n_atom)], kind_of_atom == ikind))
         IF (has_only_primitive_functions(pool)) THEN
            DO iatom = 1, SIZE(atoms)
               CALL auto_ri_contraction_of_atom(auto_ri, atoms(iatom), U_Pp)
               auto_ri%is_needed(:pool%nsgf, atoms(1)) = auto_ri%is_needed(:pool%nsgf, atoms(1)) .OR. &
                                                         ANY(U_Pp /= 0.0_dp, DIM=2)
            END DO
            ! number of needed functions of every l and set, without the factor 2l+1
            ALLOCATE (n_shells(0:MAXVAL(pool%lmax), pool%nset), SOURCE=0)
            DO iset = 1, pool%nset
               DO ishell = 1, pool%nshell(iset)
                  ASSOCIATE (needed => auto_ri%is_needed(pool%first_sgf(ishell, iset): &
                                                         pool%last_sgf(ishell, iset), atoms(1)))
                     needed(:) = ANY(needed)
                     IF (needed(1)) n_shells(pool%l(ishell, iset), iset) = 1
                  END ASSOCIATE
               END DO
            END DO
            ALLOCATE (old_set, SOURCE=PACK([(iset, iset=1, pool%nset)], ANY(n_shells > 0, DIM=1)))
            n = SIZE(old_set)
            CALL create_aux_basis(needed_basis, pool%name, n, &
                                  [(FINDLOC(n_shells(:, old_set(iset)), 1, DIM=1) - 1, iset=1, n)], &
                                  [(FINDLOC(n_shells(:, old_set(iset)), 1, DIM=1, BACK=.TRUE.) - 1, iset=1, n)], &
                                  n_shells(:, old_set), pool%npgf(old_set), pool%zet(:, old_set))
            needed_basis%norm_type = pool%norm_type
            CALL init_orb_basis_set(needed_basis)
            needed_basis%set_radius(:) = pool%set_radius(old_set)
            needed_basis%kind_radius = MAXVAL(needed_basis%set_radius)
            needed_basis%pgf_radius(:, :) = pool%pgf_radius(:, old_set)
            DEALLOCATE (n_shells, old_set)
         ELSE
            auto_ri%is_needed(:pool%nsgf, atoms(1)) = .TRUE.
            CALL copy_gto_basis_set(pool, needed_basis)
         END IF
         auto_ri%is_needed(:, atoms) = SPREAD(auto_ri%is_needed(:, atoms(1)), 2, SIZE(atoms))
         auto_ri%basis_set_needed(ikind)%gto_basis_set => needed_basis
         DEALLOCATE (atoms)
      END DO
      ri_rs%basis_set_RI_3c => auto_ri%basis_set_needed

   END SUBROUTINE create_basis_sets_of_needed_functions

! **************************************************************************************************
!> \brief Whether all functions of a basis set are single Gaussians with at most one function (l, m) per
!>        exponent, as in the reference RI pool
!> \param basis ...
!> \return ...
! **************************************************************************************************
   FUNCTION has_only_primitive_functions(basis) RESULT(only_primitive)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      LOGICAL                                            :: only_primitive

      INTEGER                                            :: iset

      only_primitive = ALL(basis%npgf(:basis%nset) == 1)
      DO iset = 1, basis%nset
         ASSOCIATE (n => basis%nshell(iset))
            only_primitive = only_primitive .AND. ALL(basis%gcc(1, :n, iset) > 0.0_dp) .AND. &
                             ALL(basis%l(2:n, iset) > basis%l(:n - 1, iset))
         END ASSOCIATE
      END DO

   END FUNCTION has_only_primitive_functions

END MODULE auto_ri_basis_optimization
