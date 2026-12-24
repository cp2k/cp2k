!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief RPA correlation energy and exact exchange energy with the real-space resolution of the
!>        identity (RI-RS), input section WF_CORRELATION%RI_RS_RPA
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE rpa_ri_rs_kp
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_log_handling,                 ONLY: cp_to_string
   USE gw_ri_rs_kp_types,               ONLY: gwkp_type
   USE gw_ri_rs_kp_utils,               ONLY: &
        band_weights_follow_eigenvalues, band_weights_of_greens_function, &
        collect_band_bloch_orbitals, compute_Sigma_x, compute_W0, compute_chi, prepare_ri_rs, &
        release_gw_work, sum_of_squared_occupations
   USE gw_utils,                        ONLY: create_and_init_bs_env_for_gw,&
                                              de_init_bs_env
   USE hfx_exx,                         ONLY: remove_exc_energy
   USE input_constants,                 ONLY: cholesky_off,&
                                              ri_rs_Gamma,&
                                              ri_rs_kp,&
                                              ri_rs_non_periodic
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE post_scf_bandstructure_types,    ONLY: bs_env_release,&
                                              post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: create_and_init_bs_env
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_interactions,                 ONLY: init_interaction_radii
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_scf_types,                    ONLY: block_krylov_diag_method_nr,&
                                              general_diag_method_nr,&
                                              qs_scf_env_type
   USE ri_rs_api,                       ONLY: add_exchange_energy_singular_correction,&
                                              compute_exchange_energy_ri_rs,&
                                              grid_and_auto_ri_from_first_geometry,&
                                              store_grid_and_auto_ri_of_first_geometry
   USE rpa_ri_rs_gamma,                 ONLY: rpa_calc_ri_rs_gamma
   USE rpa_ri_rs_kp_forces_stress,      ONLY: abort_if_rpa_forces_not_implemented,&
                                              add_rpa_ri_rs_forces_and_stress
   USE scf_control_types,               ONLY: scf_control_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rpa_ri_rs_kp'

   PUBLIC :: run_ri_rs_rpa

CONTAINS

! **************************************************************************************************
!> \brief RPA total energy E = E^DFT - E^xc + E^EXX + E_c^RPA from the converged SCF orbitals:
!>        replaces E^xc by E^EXX in the energies of qs_env and returns E_c^RPA
!> \param qs_env Quickstep environment containing the converged SCF state.
!> \param e_c_rpa RPA correlation energy per unit cell (k-points) or of the cell (Γ-point, molecule)
!> \param calc_forces adds the forces and stress of E^EXX + E_c^RPA - E^xc to qs_env
! **************************************************************************************************
   SUBROUTINE run_ri_rs_rpa(qs_env, e_c_rpa, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(OUT)                         :: e_c_rpa
      LOGICAL, INTENT(IN)                                :: calc_forces

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'run_ri_rs_rpa'

      CHARACTER(LEN=default_path_length)                 :: restart_file_name
      INTEGER                                            :: handle, u
      REAL(KIND=dp)                                      :: e_exx, eps_gvg_rspace_scf, &
                                                            eps_pgf_orb_scf, eps_rho_rspace_scf
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(section_vals_type), POINTER                   :: bs_sec, input, rpa_sec

      CALL timeset(routineN, handle)

      NULLIFY (dft_control, energy, input, qs_kind_set)
      CALL get_qs_env(qs_env, energy=energy, input=input, dft_control=dft_control, &
                      qs_kind_set=qs_kind_set, para_env=para_env, particle_set=particle_set)
      bs_sec => section_vals_get_subs_vals(input, "PROPERTIES%BANDSTRUCTURE")
      rpa_sec => section_vals_get_subs_vals(input, "DFT%XC%WF_CORRELATION%RI_RS_RPA")

      eps_pgf_orb_scf = dft_control%qs_control%eps_pgf_orb
      eps_rho_rspace_scf = dft_control%qs_control%eps_rho_rspace
      eps_gvg_rspace_scf = dft_control%qs_control%eps_gvg_rspace

      CALL create_and_init_bs_env(qs_env, qs_env%bs_env, bs_sec, rpa_sec)
      CALL abort_if_scf_removed_basis_functions_that_rpa_keeps(qs_env, qs_env%bs_env)
      IF (calc_forces .AND. qs_env%bs_env%gw_implementation /= ri_rs_kp) THEN
         CALL cp_abort(__LOCATION__, "RI_RS_RPA: forces and stress are implemented only with "// &
                       "DFT%KPOINTS")
      END IF
      IF (calc_forces) CALL abort_if_rpa_forces_not_implemented(qs_env, qs_env%bs_env)
      ! MD or optimisation: all geometries use the RI-RS grid and the AUTO_RI basis of the first
      ! geometry, so that energies, forces and stress belong to one energy surface. bs_env is
      ! rebuilt at every geometry; the data of the first geometry are kept in mp2_env
      CALL section_vals_val_get(rpa_sec, "RESTART_FILE_NAME", c_val=restart_file_name)
      CALL grid_and_auto_ri_from_first_geometry(qs_env%mp2_env%ri_rs_first_geometry, &
                                                qs_env%bs_env%ri_rs, qs_env%bs_env%auto_ri, &
                                                restart_file_name, calc_forces, particle_set, &
                                                para_env)
      CALL create_and_init_bs_env_for_gw(qs_env, qs_env%bs_env, bs_sec, rpa_sec)

      SELECT CASE (qs_env%bs_env%gw_implementation)
      CASE (ri_rs_kp)
         CALL rpa_calc_ri_rs_kp(qs_env, qs_env%bs_env, calc_forces, e_exx, e_c_rpa)
      CASE (ri_rs_Gamma, ri_rs_non_periodic)
         ! periodic cell at the Γ-point (one k-point) or molecule
         CALL rpa_calc_ri_rs_gamma(qs_env, qs_env%bs_env, e_exx, e_c_rpa)
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "RI_RS_RPA cannot be combined with "// &
                       "BANDSTRUCTURE%GW%COHSEX")
      END SELECT

      CALL remove_exc_energy(energy)
      energy%ex = e_exx
      energy%total = energy%total + e_exx

      u = qs_env%bs_env%unit_nr
      IF (u > 0) THEN
         WRITE (u, '(T2,A)') ''
         WRITE (u, '(T2,A,T55,F26.10)') 'RI-RS-RPA| Exact exchange energy E^EXX:', e_exx
         WRITE (u, '(T2,A,T55,F26.10)') 'RI-RS-RPA| RPA correlation energy E_c^RPA:', e_c_rpa
         WRITE (u, '(T2,A,T55,F26.10)') 'RI-RS-RPA| Total energy E^DFT-E^xc+E^EXX+E_c^RPA:', &
            energy%total + e_c_rpa
         WRITE (u, '(T2,A)') ''
      END IF

      ! the first geometry keeps its RI-RS grid and AUTO_RI basis for all later geometries
      CALL store_grid_and_auto_ri_of_first_geometry(qs_env%mp2_env%ri_rs_first_geometry, &
                                                    qs_env%bs_env%ri_rs, &
                                                    qs_env%bs_env%auto_ri, particle_set, para_env, &
                                                    "RI_RS_RPA")
      CALL bs_env_release(qs_env%bs_env)

      ! RPA has changed the thresholds of the real-space grids and the radii of the basis functions;
      ! the SCF of the next geometry needs the ones of the SCF again
      dft_control%qs_control%eps_pgf_orb = eps_pgf_orb_scf
      dft_control%qs_control%eps_rho_rspace = eps_rho_rspace_scf
      dft_control%qs_control%eps_gvg_rspace = eps_gvg_rspace_scf
      CALL init_interaction_radii(dft_control%qs_control, qs_kind_set)

      CALL timestop(handle)

   END SUBROUTINE run_ri_rs_rpa

! **************************************************************************************************
!> \brief RPA with periodic RI-RS and full k-point sampling: the GW stages without Σᶜ and without
!>        the quasiparticle equation.
!>        E_c^RPA = 1/(2π N_k) Σ_q ∫_0^∞ dω Tr[ln ε(q,iω) - ε(q,iω) + I] is summed in compute_W0,
!>        E^EXX from compute_exchange_energy_ri_rs or, with forces, from its derivative.
!>        No q = 0 head correction of ε is applied to E_c^RPA.
!> \param qs_env Quickstep environment containing the converged SCF state.
!> \param bs_env Band-structure settings, orbitals, and RI-RS work data.
!> \param calc_forces adds the forces and stress of E^EXX + E_c^RPA - E^xc to qs_env
!> \param e_exx exact-exchange energy per unit cell
!> \param e_c_rpa RPA correlation energy per unit cell
! **************************************************************************************************
   SUBROUTINE rpa_calc_ri_rs_kp(qs_env, bs_env, calc_forces, e_exx, e_c_rpa)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL, INTENT(IN)                                :: calc_forces
      REAL(KIND=dp), INTENT(OUT)                         :: e_exx, e_c_rpa

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rpa_calc_ri_rs_kp'

      INTEGER                                            :: handle, ikp, ispin, nkp
      REAL(KIND=dp)                                      :: singular_weight
      REAL(KIND=dp), ALLOCATABLE                         :: occupations(:, :, :)
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      CALL timeset(routineN, handle)

      ! E^EXX: with 2 k-points along a_i the sum over R holds only R = 0 and the boundary cell -a_i
      IF (ANY(MOD(bs_env%nkp_grid_chi_eps_W_orig, 2) == 0 .AND. &
              bs_env%nkp_grid_chi_eps_W_orig < 4)) THEN
         CPABORT("RI_RS_RPA: E^EXX needs >= 4 k-points per direction on even meshes")
      END IF
      gwkp_env => bs_env%gwkp_env
      gwkp_env%rpa_derivative = calc_forces

      ! Z_lP(q) and ψ_nk(r_l)
      CALL prepare_ri_rs(bs_env, gwkp_env)

      ! χ_PQ(q,iω)
      CALL compute_chi(bs_env, gwkp_env)

      ! ε(q,iω), Wᶜ and E_c^RPA = 1/(2π N_k) Σ_q ∫_0^∞ dω Tr[ln ε(q,iω) - ε(q,iω) + I],
      ! stored in gwkp_env%e_c_rpa
      CALL compute_W0(qs_env, bs_env, gwkp_env)

      nkp = bs_env%nkp_scf_desymm
      IF (calc_forces) THEN
         ! forces and stress of E^EXX + E_c^RPA - E^xc; the derivative dE^EXX/dZ_lP(q) gives
         ! E^EXX = (1/N_k) Σ_q Σ_PQ V_PQ(q) Φ_QP(q), to which the correction of the 1/q²
         ! singularity is added
         CALL add_rpa_ri_rs_forces_and_stress(qs_env, bs_env, gwkp_env)
         e_exx = gwkp_env%e_exx_from_exchange_adjoint
         IF (.NOT. ALLOCATED(bs_env%valence_aos)) THEN
            singular_weight = sum_of_squared_occupations(bs_env)
            IF (ALLOCATED(gwkp_env%fitted_grid_charges)) singular_weight = gwkp_env%exchange_singular_weight
            CALL add_exchange_energy_singular_correction(bs_env%hmat, bs_env%periodic, &
                                                         bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nkp), &
                                                         singular_weight, bs_env%unit_nr, e_exx)
         END IF
      ELSE
         ! f_nk of all bands, the frozen core bands included, k of this rank
         ALLOCATE (occupations(bs_env%n_ao, (nkp - 1)/bs_env%para_env%num_pe + 1, bs_env%n_spin))
         DO ispin = 1, bs_env%n_spin
            CALL band_weights_of_greens_function(bs_env, bs_env%para_env, ispin, 0.0_dp, .TRUE., &
                                                 occupations(:, :, ispin), &
                                                 with_frozen_core_bands=.TRUE.)
         END DO
         IF (ALLOCATED(bs_env%valence_aos)) THEN
            ! E^EXX = s/(2N_k) Σ_σ Σ_nk f_nk Σˣ_nn(k) with Σˣ of all-electron GW: valence functions
            ! with RI-RS, all terms with a core function on atom-centred grids
            CALL compute_Sigma_x(bs_env, gwkp_env)
            e_exx = 0.0_dp
            DO ispin = 1, bs_env%n_spin
               DO ikp = bs_env%para_env%mepos + 1, nkp, bs_env%para_env%num_pe
                  e_exx = e_exx + SUM(occupations(:, (ikp - 1)/bs_env%para_env%num_pe + 1, ispin)* &
                                      gwkp_env%sigma_x_bands(:, ikp, ispin))
               END DO
            END DO
            CALL bs_env%para_env%sum(e_exx)
            e_exx = 0.5_dp*bs_env%spin_degeneracy*e_exx/REAL(nkp, dp)
         ELSE
            ! E^EXX = -s/2 Σ_σ Σ_R Σ_ll' V_ll'(R) D^σ_ll'(R)² + correction of the 1/q² singularity,
            ! D^σ_ll'(k) = Σ_n f_nk ψ_n(k,r_l) ψ_n*(k,r_l')
            CALL collect_band_bloch_orbitals(bs_env, bs_env%cfm_mo_coeff_kp, gwkp_env%band_orbitals)
            CALL compute_exchange_energy_ri_rs(bs_env%ri_rs_kp, gwkp_env%band_orbitals, occupations, &
                                               gwkp_env%eigenvalues_G(:, :, 1), &
                                               band_weights_follow_eigenvalues(bs_env), &
                                               bs_env%spin_degeneracy, &
                                               sum_of_squared_occupations(bs_env), &
                                               e_exx, gwkp_env%fitted_grid_charges)
         END IF
         DEALLOCATE (occupations)
      END IF

      e_c_rpa = gwkp_env%e_c_rpa

      CALL release_gw_work(bs_env)
      NULLIFY (gwkp_env)

      CALL de_init_bs_env(bs_env)

      CALL timestop(handle)

   END SUBROUTINE rpa_calc_ri_rs_kp

! **************************************************************************************************
!> \brief With STANDARD or LANCZOS diagonalization and CHOLESKY OFF, the SCF removes combinations of
!>        basis functions with an eigenvalue of the overlap matrix S(k) below SCF%EPS_EIGVAL. RPA keeps
!>        all combinations above 1e-12. If the SCF removed some of them, E^DFT - E^xc is computed with
!>        fewer basis functions than E^EXX + E_c^RPA, and energy, forces and stress are wrong: abort.
!> \param qs_env Quickstep environment containing the converged SCF state
!> \param bs_env band-structure environment after the diagonalization of H(k)
! **************************************************************************************************
   SUBROUTINE abort_if_scf_removed_basis_functions_that_rpa_keeps(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      INTEGER                                            :: cholesky_keyword
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(section_vals_type), POINTER                   :: input

      CALL get_qs_env(qs_env, input=input, scf_env=scf_env, scf_control=scf_control)
      ! the input keyword is needed: the Jacobi step of the SCF changes scf_env%cholesky_method
      CALL section_vals_val_get(input, "DFT%SCF%CHOLESKY", i_val=cholesky_keyword)

      IF (ANY(scf_env%method == [general_diag_method_nr, block_krylov_diag_method_nr]) .AND. &
          cholesky_keyword == cholesky_off .AND. &
          bs_env%min_kept_overlap_eigenvalue < scf_control%eps_eigval) THEN
         CALL cp_abort(__LOCATION__, &
                       "RI_RS_RPA: the SCF removed nearly linearly dependent combinations of basis "// &
                       "functions (overlap eigenvalues below SCF%EPS_EIGVAL = "// &
                       TRIM(ADJUSTL(cp_to_string(scf_control%eps_eigval)))//") that RI_RS_RPA "// &
                       "keeps. Energy, forces and stress can be wrong. Set EPS_EIGVAL below "// &
                       TRIM(ADJUSTL(cp_to_string(bs_env%min_kept_overlap_eigenvalue)))// &
                       ", the smallest overlap eigenvalue that RI_RS_RPA keeps. If the SCF then "// &
                       "does not converge, use a basis set with fewer diffuse functions.")
      END IF

   END SUBROUTINE abort_if_scf_removed_basis_functions_that_rpa_keeps

END MODULE rpa_ri_rs_kp
