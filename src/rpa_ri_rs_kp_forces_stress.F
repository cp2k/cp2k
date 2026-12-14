!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Forces and stress tensor of the RPA total energy E = E^DFT - E^xc + E^EXX + E_c^RPA of
!>        RI_RS_RPA with k-points. add_rpa_ri_rs_forces_and_stress is the top routine: it adds the
!>        forces and stress of E^EXX + E_c^RPA - E^xc to qs_env; qs_forces adds those of E^DFT.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE rpa_ri_rs_kp_forces_stress
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_create,&
                                              dbcsr_p_type,&
                                              dbcsr_set
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set,&
                                              dbcsr_fm_copy_plan_type
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE gw_ri_rs_kp_types,               ONLY: gwkp_type,&
                                              rpa_forces_stress_type
   USE gw_ri_rs_kp_utils,               ONLY: sum_of_squared_occupations
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE kpoint_z_vector_solver,          ONLY: forces_from_relaxed_density_matrix_kp,&
                                              keep_electron_number_fixed,&
                                              orbital_basis_matrices_create,&
                                              orbital_basis_matrices_release,&
                                              relaxed_density_matrix_kp_from_z_vector,&
                                              scf_electronic_temperature
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE mp2_types,                       ONLY: mp2_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: rsmat_to_kp
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_scale
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_integrate_potential,          ONLY: integrate_v_rspace
   USE qs_kind_types,                   ONLY: has_nlcc,&
                                              qs_kind_type
   USE qs_kpp1_env_types,               ONLY: kpp1_release,&
                                              qs_kpp1_env_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_matrix_w,                     ONLY: compute_matrix_w
   USE qs_mo_types,                     ONLY: get_mo_set
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_vxc,                          ONLY: qs_vxc_create
   USE ri_rs_api,                       ONLY: exchange_singular_correction_virial,&
                                              forces_stress_from_ao_values,&
                                              forces_stress_from_fit_coefficients,&
                                              forces_stress_from_metric_and_coulomb,&
                                              mo_coefficients_of_rank,&
                                              ri_rs_first_geometry_type,&
                                              similarity_transform
   USE rpa_ri_rs_kp_forces_stress_utils,ONLY: chi_adjoint_to_time,&
                                              compute_chi_z_adjoint,&
                                              compute_rpa_theta,&
                                              metric_coulomb_adjoint
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rpa_ri_rs_kp_forces_stress'

   PUBLIC :: abort_if_rpa_forces_not_implemented, &
             add_rpa_ri_rs_forces_and_stress, &
             keep_grid_and_auto_ri_of_first_geometry, &
             use_grid_and_auto_ri_of_first_geometry

CONTAINS

! **************************************************************************************************
!> \brief Adds the forces of E^EXX + E_c^RPA - E^xc[n] to the force of qs_env and its strain
!>        derivative to the virial, manuscript Eqs. (52)-(61). The forces of E^DFT are added in
!>        qs_forces.
!> \param qs_env Quickstep environment of the converged SCF; its forces and virial are updated
!> \param bs_env Band-structure environment: orbitals, k mesh, RI-RS grid and RI basis
!> \param gwkp_env RI-RS work data: W_PQ_tau = dE_c/dχ_PQ(q,iω) from compute_W0, Z_lP(q), ψ_nk(r_l)
! **************************************************************************************************
   SUBROUTINE add_rpa_ri_rs_forces_and_stress(qs_env, bs_env, gwkp_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_rpa_ri_rs_forces_and_stress'

      INTEGER                                            :: handle
      LOGICAL                                            :: z_vector_converged
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: energy_weighted, relaxed, unrelaxed, &
                                                            unrelaxed_energy_weighted
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_kpp1_env_type)                             :: kernel_env
      TYPE(rpa_forces_stress_type), POINTER              :: fs

      CALL timeset(routineN, handle)

      ALLOCATE (fs)

      ! 1. Derivative of E_c^RPA with respect to χ_PQ(q,iτ) from the derivative with respect to
      !    the charge-neutralised χ_PQ(q,iω) of compute_W0, with the cosine weights c_jt of
      !    χ(iτ_t) -> χ(iω_j),
      !
      !      dE_c/dχ_PQ(q,iτ_t) = Σ_j c_jt dE_c/dχ_PQ(q,iω_j)
      !
      CALL chi_adjoint_to_time(bs_env, gwkp_env)

      ! 2. Forces and stress of -E^xc[n] at the fixed SCF density matrix; -E^xc[n] enters the
      !    unrelaxed density matrix as the one-body operator -⟨ψ^σ_pk|v^xc_σ|ψ^σ_qk⟩
      !
      CALL forces_stress_and_operator_of_minus_xc_energy(qs_env, bs_env, fs%minus_xc_mo)

      ! 3. Unrelaxed density matrices Θ^σ_pq(k), Θ̃^σ_pq(k) (Eq. 49) and the adjoint Ξ of the
      !    AO values on the grid
      !
      CALL compute_rpa_theta(bs_env, gwkp_env, fs%minus_xc_mo, fs%theta, fs%theta_energy, fs%xi)

      ! 4. Forces and stress of E_c^RPA + E^EXX at fixed orbitals (Eq. 56) from the AO
      !    values ϕ_μ(r_l) on the grid; the strain derivative moves the grid points with their atoms
      !
      CALL forces_stress_from_ao_values(bs_env%ri_rs_kp, fs%xi, fs%dE_dR, fs%virial)

      ! 5. Derivative dE_c/dZ_lP(q) of E_c^RPA with respect to the fit coefficients Z_lP(q)
      !
      CALL compute_chi_z_adjoint(bs_env, gwkp_env, fs%chi_z_adjoint)

      ! 6. Derivatives Γ^M_PQ(q) = dE/dM_PQ(q), Γ^V_PQ(q) = dE/dV_PQ(q) with respect to the RI
      !    metric and the Coulomb matrix, and the forces and stress from ∂M_PQ(q), ∂V_PQ(q)
      !
      CALL metric_coulomb_adjoint(bs_env, gwkp_env, fs%gamma_M, fs%gamma_V, fs%dE_dR)
      CALL forces_stress_from_metric_and_coulomb(bs_env%ri_rs_kp, qs_env, fs%gamma_M, fs%gamma_V, &
                                                 fs%dE_dR, fs%virial)

      ! 7. Derivative of the fit coefficients Z_lP(q) (B, Eq. 59) and strain derivative of the
      !    correction of the 1/q² singularity of E^EXX
      !
      CALL forces_stress_from_fit_coefficients(bs_env%ri_rs_kp, bs_env%ri_rs_kp%Z_lP_q, fs%chi_z_adjoint, &
                                               bs_env%ri_rs_kp%Z_lP_zero, &
                                               gwkp_env%chi_z_adjoint_zero, fs%dE_dR, fs%virial)
      CALL exchange_singular_correction_virial( &
         bs_env%hmat, bs_env%kpoints_chi_eps_W%xkp(1:3, 1:PRODUCT(bs_env%nkp_grid_chi_eps_W_orig)), &
         sum_of_squared_occupations(bs_env), fs%virial)
      CALL add_forces_and_stress_to_qs_env(qs_env, bs_env, fs%dE_dR, fs%virial)

      ! 8. Unrelaxed density matrices in the basis of the SCF orbitals ψ_pk of the k points of the
      !    SCF (coefficients C^SCF_μp(k), ADDED_MOS -1), as kpoint_z_vector_solver needs them
      !
      !      P⁰_pq(k) = (N_k/s) Σ_μν [C^SCF(k)ᴴ S(k)]_pμ [C(k) Θ(k) C(k)ᴴ]_μν [S(k) C^SCF(k)]_νq
      !
      !    and W⁰_pq(k) the same with Θ̃(k); C(k): orbitals of bs_env, s: spin degeneracy
      !
      CALL get_qs_env(qs_env, kpoints=kpoints)
      CALL mo_coefficients_of_rank(bs_env%para_env, bs_env%cfm_mo_coeff_kp(1:bs_env%nkp_scf_desymm, :), &
                                   fs%mo_coeff)
      CALL unrelaxed_density_matrices_in_scf_orbitals(qs_env, bs_env, kpoints, fs%mo_coeff, &
                                                      fs%theta, fs%theta_energy, unrelaxed, &
                                                      unrelaxed_energy_weighted)
      DEALLOCATE (fs)
      !    With smearing, E_c^RPA, E^EXX and E^xc depend on ε_p(k) - μ, and μ depends on all ε_p(k)
      !    through the fixed number of electrons. The energies do not change when all ε_p(k) and μ
      !    are shifted together, so ∂E/∂μ = -s Σ_k w_k Σ_p P⁰_pp(k), and the change of μ gives
      !
      !      P⁰_pp(k) ← P⁰_pp(k) - f'_p(k) c,   W⁰_pp(k) ← W⁰_pp(k) - ε_p(k) f'_p(k) c,
      !
      !      c = Σ_k w_k Σ_p P⁰_pp(k) / Σ_k w_k Σ_p f'_p(k),   f'_p = df_p/dε_p
      !
      CALL keep_electron_number_fixed(kpoints, scf_electronic_temperature(qs_env), unrelaxed, &
                                      unrelaxed_energy_weighted)

      ! 9. Z-vector equation, relaxed density matrices P_pq(k) and W_pq(k) (Eqs. 51-55) and the
      !    force and stress
      !
      !      s Σ_k w_k Σ_pq [P_pq(k) ⟨ψ_qk|∂H(k)|ψ_pk⟩ - W_pq(k) ⟨ψ_qk|∂S(k)|ψ_pk⟩]
      !
      !    of kpoint_z_vector_solver
      !
      CALL relaxed_density_matrix_kp_from_z_vector(qs_env, kpoints, kernel_env, unrelaxed, &
                                                   unrelaxed_energy_weighted, relaxed, &
                                                   energy_weighted, z_vector_converged)
      IF (.NOT. z_vector_converged) THEN
         CPABORT("RI_RS_RPA forces and stress: the Z-vector equation did not converge")
      END IF
      CALL orbital_basis_matrices_release(unrelaxed)
      CALL orbital_basis_matrices_release(unrelaxed_energy_weighted)
      CALL forces_from_relaxed_density_matrix_kp(qs_env, kpoints, kernel_env, relaxed, &
                                                 energy_weighted)
      CALL kpp1_release(kernel_env)
      CALL orbital_basis_matrices_release(relaxed)
      CALL orbital_basis_matrices_release(energy_weighted)

      ! 10. Energy-weighted density matrix W_μν(R) of the SCF, for the forces of E^DFT in qs_forces
      !
      CALL compute_matrix_w(qs_env, .TRUE.)

      CALL timestop(handle)

   END SUBROUTINE add_rpa_ri_rs_forces_and_stress

! **************************************************************************************************
!> \brief Stops if the SCF uses a method for which the RI_RS_RPA forces and stress are not
!>        implemented, or has fewer orbitals than basis functions. The forces are the derivative
!>        of the energy with a semilocal functional: no derivative of the core correction density,
!>        of ADMM, of exact exchange in the SCF or of the DFT+U energy.
!> \param qs_env Quickstep environment of the converged SCF
!> \param bs_env Band-structure environment, tells whether the occupations are smeared
! **************************************************************************************************
   SUBROUTINE abort_if_rpa_forces_not_implemented(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      INTEGER                                            :: n_mo
      LOGICAL                                            :: hybrid_functional
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(section_vals_type), POINTER                   :: hf_section

      CALL get_qs_env(qs_env, dft_control=dft_control, qs_kind_set=qs_kind_set, kpoints=kpoints)
      ! the Z-vector equation of kpoint_z_vector_solver works in the basis of all SCF orbitals
      CALL get_mo_set(kpoints%kp_env(1)%mos(1), nmo=n_mo)
      IF (n_mo < bs_env%n_ao) THEN
         CPABORT("RI_RS_RPA forces and stress need SCF%ADDED_MOS -1 (all orbitals)")
      END IF
      IF (kpoints%symmetry) THEN
         CALL cp_abort(__LOCATION__, "RI_RS_RPA forces and stress need k points without "// &
                       "spatial symmetry: set KPOINTS%SYMMETRY OFF")
      END IF
      IF (dft_control%use_kinetic_energy_density) THEN
         CPABORT("RI_RS_RPA forces and stress: meta-GGA functionals not implemented")
      END IF
      IF (dft_control%qs_control%gapw .OR. dft_control%qs_control%gapw_xc) THEN
         CPABORT("RI_RS_RPA forces and stress are not implemented with GAPW")
      END IF
      IF (has_nlcc(qs_kind_set)) THEN
         CPABORT("RI_RS_RPA forces and stress: pseudopotentials with NLCC not implemented")
      END IF
      IF (dft_control%do_admm) THEN
         CPABORT("RI_RS_RPA forces and stress are not implemented with ADMM")
      END IF
      IF (dft_control%dft_plus_u) THEN
         CPABORT("RI_RS_RPA forces and stress are not implemented with DFT+U")
      END IF
      hf_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%HF")
      CALL section_vals_get(hf_section, explicit=hybrid_functional)
      IF (hybrid_functional) THEN
         CPABORT("RI_RS_RPA forces and stress are not implemented for hybrid functionals")
      END IF
      ! without smearing, E_c^RPA and the Z-vector contain 1/(ε_a - ε_i)
      IF (bs_env%temperature == 0.0_dp .AND. &
          bs_env%band_edges_scf%IDBG < 0.1_dp/evolt) THEN
         CALL cp_warn(__LOCATION__, &
                      "The SCF band gap on the k mesh is below 0.1 eV: RI_RS_RPA forces and "// &
                      "stress are numerically unstable for such small gaps.")
      END IF

   END SUBROUTINE abort_if_rpa_forces_not_implemented

! **************************************************************************************************
!> \brief MD or optimisation with RI_RS_RPA: gives bs_env the RI-RS grid (relative to the atoms),
!>        the AUTO_RI basis and the computation of d_lP of the first geometry. The forces and the
!>        stress do not contain the change of the grid or of the RI basis with the geometry, so
!>        all geometries have to use the same ones. bs_env is rebuilt at every geometry; the
!>        data of the first geometry are kept in mp2_env. With RESTART_FILE_NAME, the first
!>        geometry of this run takes them from the restart file of an earlier run.
!> \param qs_env Quickstep environment, its mp2_env keeps the data of the first geometry
!> \param bs_env band-structure environment of this geometry, before the RPA setup
!> \param calc_forces this geometry computes forces or the stress
! **************************************************************************************************
   SUBROUTINE use_grid_and_auto_ri_of_first_geometry(qs_env, bs_env, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL, INTENT(IN)                                :: calc_forces

      CHARACTER(LEN=default_path_length)                 :: restart_file_name
      TYPE(mp2_type), POINTER                            :: mp2_env
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(section_vals_type), POINTER                   :: input

      CALL get_qs_env(qs_env, input=input, mp2_env=mp2_env, para_env=para_env, &
                      particle_set=particle_set)
      CALL section_vals_val_get(input, "DFT%XC%WF_CORRELATION%RI_RS_RPA%RESTART_FILE_NAME", &
                                c_val=restart_file_name)
      IF (.NOT. mp2_env%ri_rs_first_geometry%available .AND. LEN_TRIM(restart_file_name) > 0) THEN
         CALL read_first_geometry_restart_file(mp2_env%ri_rs_first_geometry, &
                                               TRIM(restart_file_name), particle_set, para_env)
      END IF
      ASSOCIATE (first_geometry => mp2_env%ri_rs_first_geometry)
         ! energies without forces (line searches, finite differences) screen d_lP as the forces
         first_geometry%forces_in_run = first_geometry%forces_in_run .OR. calc_forces
         bs_env%ri_rs%forces_in_run = first_geometry%forces_in_run

         bs_env%ri_rs%use_grid_and_ri_of_first_geometry = first_geometry%available
         IF (bs_env%ri_rs%use_grid_and_ri_of_first_geometry) THEN
            bs_env%ri_rs%atomic_grids = first_geometry%atomic_grids
            ALLOCATE (bs_env%ri_rs%fractional_grid_first_geometry, &
                      SOURCE=first_geometry%fractional_grid)
            bs_env%ri_rs%d_lP_by_quadrature = first_geometry%d_lP_by_quadrature
            ! allocated with AUTO_RI
            IF (ALLOCATED(first_geometry%U_Pp_atom)) THEN
               ALLOCATE (bs_env%auto_ri%sizes_opt_RI, SOURCE=first_geometry%sizes_opt_RI)
               ALLOCATE (bs_env%auto_ri%sizes_ref_RI, SOURCE=first_geometry%sizes_ref_RI)
               ALLOCATE (bs_env%auto_ri%U_Pp_atom, SOURCE=first_geometry%U_Pp_atom)
               ALLOCATE (bs_env%auto_ri%U_Pp_atom_offset, SOURCE=first_geometry%U_Pp_atom_offset)
            END IF
         END IF
      END ASSOCIATE

   END SUBROUTINE use_grid_and_auto_ri_of_first_geometry

! **************************************************************************************************
!> \brief First geometry of an MD or optimisation with RI_RS_RPA: keeps its RI-RS grid, AUTO_RI
!>        basis and computation of d_lP in mp2_env for all later geometries
!>        (use_grid_and_auto_ri_of_first_geometry) and writes them to <PROJECT>-RI_RS_RPA.restart
!>        for later runs (RESTART_FILE_NAME).
!> \param qs_env Quickstep environment, its mp2_env keeps the data of the first geometry
!> \param bs_env band-structure environment of this geometry, after the RPA calculation
! **************************************************************************************************
   SUBROUTINE keep_grid_and_auto_ri_of_first_geometry(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      TYPE(mp2_type), POINTER                            :: mp2_env
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL get_qs_env(qs_env, mp2_env=mp2_env, para_env=para_env, particle_set=particle_set)
      ASSOCIATE (first_geometry => mp2_env%ri_rs_first_geometry)
         IF (.NOT. first_geometry%available) THEN
            first_geometry%atomic_grids = bs_env%ri_rs%atomic_grids
            ! the index of a grid point changes with the spatial order of the atoms: input order
            ALLOCATE (first_geometry%fractional_grid(3, bs_env%ri_rs%n_grid_points))
            first_geometry%fractional_grid(:, bs_env%ri_rs%grid_point_input_order) = &
               MATMUL(bs_env%ri_rs%cell%h_inv, bs_env%ri_rs%grid_points)
            first_geometry%d_lP_by_quadrature = bs_env%ri_rs%d_lP_by_quadrature
            IF (bs_env%auto_ri%enabled) THEN
               ALLOCATE (first_geometry%sizes_opt_RI, SOURCE=bs_env%auto_ri%sizes_opt_RI)
               ALLOCATE (first_geometry%sizes_ref_RI, SOURCE=bs_env%auto_ri%sizes_ref_RI)
               ALLOCATE (first_geometry%U_Pp_atom, SOURCE=bs_env%auto_ri%U_Pp_atom)
               ALLOCATE (first_geometry%U_Pp_atom_offset, SOURCE=bs_env%auto_ri%U_Pp_atom_offset)
            END IF
            first_geometry%available = .TRUE.
            IF (para_env%is_source()) THEN
               CALL write_first_geometry_restart_file(first_geometry, particle_set)
            END IF
         END IF
      END ASSOCIATE

   END SUBROUTINE keep_grid_and_auto_ri_of_first_geometry

! **************************************************************************************************
!> \brief Writes <PROJECT>-RI_RS_RPA.restart: the RI-RS grid points relative to their atoms in bohr
!>        and as fractional coordinates, the computation of d_lP, whether the run computes forces
!>        or stress (screening of d_lP) and the AUTO_RI contraction of the first geometry of the
!>        run.
!> \param first_geometry RI-RS grid, computation of d_lP and AUTO_RI contraction
!> \param particle_set atoms of the run, for the element of each atom
! **************************************************************************************************
   SUBROUTINE write_first_geometry_restart_file(first_geometry, particle_set)
      TYPE(ri_rs_first_geometry_type), INTENT(IN)        :: first_geometry
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CHARACTER(LEN=default_path_length)                 :: file_name
      INTEGER                                            :: i_atom, n_atom, unit_nr
      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()
      file_name = TRIM(logger%iter_info%project_name)//"-RI_RS_RPA.restart"
      CALL open_file(file_name=TRIM(file_name), file_status="REPLACE", file_action="WRITE", &
                     unit_number=unit_nr)
      n_atom = SIZE(first_geometry%atomic_grids)
      WRITE (unit_nr, '(A)') &
         "# RI_RS_RPA restart: RI-RS grid, computation of d_lP and AUTO_RI contraction"
      WRITE (unit_nr, '(A,1X,I0)') "NATOM", n_atom
      WRITE (unit_nr, '(A,1X,L1)') "D_LP_BY_QUADRATURE", first_geometry%d_lP_by_quadrature
      WRITE (unit_nr, '(A,1X,L1)') "FORCES_IN_RUN", first_geometry%forces_in_run
      DO i_atom = 1, n_atom
         WRITE (unit_nr, '(A,1X,I0,1X,A)') "ATOM_GRID_POINTS_BOHR", &
            SIZE(first_geometry%atomic_grids(i_atom)%raw_points, 2), &
            TRIM(particle_set(i_atom)%atomic_kind%element_symbol)
         WRITE (unit_nr, '(3ES26.17E3)') first_geometry%atomic_grids(i_atom)%raw_points
      END DO
      WRITE (unit_nr, '(A,1X,I0)') "FRACTIONAL_GRID_POINTS", SIZE(first_geometry%fractional_grid, 2)
      WRITE (unit_nr, '(3ES26.17E3)') first_geometry%fractional_grid
      IF (ALLOCATED(first_geometry%U_Pp_atom)) THEN
         WRITE (unit_nr, '(A,1X,I0)') "AUTO_RI_CONTRACTION", SIZE(first_geometry%U_Pp_atom)
         WRITE (unit_nr, '(3(1X,I0))') (first_geometry%sizes_opt_RI(i_atom), &
                                        first_geometry%sizes_ref_RI(i_atom), &
                                        first_geometry%U_Pp_atom_offset(i_atom), i_atom=1, n_atom)
         WRITE (unit_nr, '(3ES26.17E3)') first_geometry%U_Pp_atom
      ELSE
         WRITE (unit_nr, '(A,1X,I0)') "AUTO_RI_CONTRACTION", 0
      END IF
      CALL close_file(unit_number=unit_nr)

   END SUBROUTINE write_first_geometry_restart_file

! **************************************************************************************************
!> \brief Reads the file of write_first_geometry_restart_file on the source rank and broadcasts
!>        its content. The fractional coordinates of the file fix the periodic image of every
!>        grid point, as for the later geometries of one run.
!> \param first_geometry receives RI-RS grid, computation of d_lP and AUTO_RI contraction
!> \param file_name RESTART_FILE_NAME
!> \param particle_set atoms of this run
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE read_first_geometry_restart_file(first_geometry, file_name, particle_set, para_env)
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      CHARACTER(LEN=*), INTENT(IN)                       :: file_name
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CHARACTER(LEN=default_string_length)               :: element, label
      INTEGER                                            :: i_atom, n_atom, n_atom_in_file, &
                                                            n_contraction, n_grid, unit_nr
      INTEGER, ALLOCATABLE                               :: n_grid_of_atom(:), RI_sizes(:, :)

      n_atom = SIZE(particle_set)
      ALLOCATE (n_grid_of_atom(n_atom), RI_sizes(3, n_atom), first_geometry%atomic_grids(n_atom))
      RI_sizes(:, :) = 0
      IF (para_env%is_source()) THEN
         CALL open_file(file_name=file_name, file_status="OLD", file_action="READ", &
                        unit_number=unit_nr)
         READ (unit_nr, *)
         READ (unit_nr, *) label, n_atom_in_file
         IF (n_atom_in_file /= n_atom) THEN
            CPABORT("RI_RS_RPA restart file "//file_name//": other number of atoms")
         END IF
         READ (unit_nr, *) label, first_geometry%d_lP_by_quadrature
         READ (unit_nr, *) label, first_geometry%forces_in_run
         DO i_atom = 1, n_atom
            READ (unit_nr, *) label, n_grid_of_atom(i_atom), element
            IF (TRIM(element) /= TRIM(particle_set(i_atom)%atomic_kind%element_symbol)) THEN
               CPABORT("RI_RS_RPA restart file "//file_name//": other elements or order")
            END IF
            ALLOCATE (first_geometry%atomic_grids(i_atom)%raw_points(3, n_grid_of_atom(i_atom)))
            READ (unit_nr, *) first_geometry%atomic_grids(i_atom)%raw_points
         END DO
         READ (unit_nr, *) label, n_grid
         IF (n_grid /= SUM(n_grid_of_atom)) THEN
            CPABORT("RI_RS_RPA restart file "//file_name//": numbers of grid points differ")
         END IF
         ALLOCATE (first_geometry%fractional_grid(3, n_grid))
         READ (unit_nr, *) first_geometry%fractional_grid
         READ (unit_nr, *) label, n_contraction
         IF (n_contraction > 0) THEN
            ALLOCATE (first_geometry%U_Pp_atom(n_contraction))
            READ (unit_nr, *) RI_sizes
            READ (unit_nr, *) first_geometry%U_Pp_atom
         END IF
         CALL close_file(unit_number=unit_nr)
      END IF

      CALL para_env%bcast(first_geometry%d_lP_by_quadrature)
      CALL para_env%bcast(first_geometry%forces_in_run)
      CALL para_env%bcast(n_grid_of_atom)
      CALL para_env%bcast(n_grid)
      CALL para_env%bcast(n_contraction)
      CALL para_env%bcast(RI_sizes)
      IF (.NOT. para_env%is_source()) THEN
         DO i_atom = 1, n_atom
            ALLOCATE (first_geometry%atomic_grids(i_atom)%raw_points(3, n_grid_of_atom(i_atom)))
         END DO
         ALLOCATE (first_geometry%fractional_grid(3, n_grid))
         IF (n_contraction > 0) ALLOCATE (first_geometry%U_Pp_atom(n_contraction))
      END IF
      DO i_atom = 1, n_atom
         first_geometry%atomic_grids(i_atom)%npts = n_grid_of_atom(i_atom)
         CALL para_env%bcast(first_geometry%atomic_grids(i_atom)%raw_points)
      END DO
      CALL para_env%bcast(first_geometry%fractional_grid)
      IF (n_contraction > 0) THEN
         CALL para_env%bcast(first_geometry%U_Pp_atom)
         ALLOCATE (first_geometry%sizes_opt_RI, SOURCE=RI_sizes(1, :))
         ALLOCATE (first_geometry%sizes_ref_RI, SOURCE=RI_sizes(2, :))
         ALLOCATE (first_geometry%U_Pp_atom_offset, SOURCE=RI_sizes(3, :))
      END IF
      first_geometry%available = .TRUE.

   END SUBROUTINE read_first_geometry_restart_file

! **************************************************************************************************
!> \brief Adds dE/dR_A to the MP2 part of the force of qs_env and a strain derivative to
!>        its virial (CP2K convention: the force arrays hold dE/dR). Only rank 0 of bs_env adds
!>        them; the force and the virial are summed over the ranks later.
!> \param qs_env Quickstep environment whose forces and virial are updated
!> \param bs_env Band-structure environment, its para_env decides the rank that adds
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom)
!> \param virial_rirs strain derivative of the energy, added to pv_mp2 and pv_virial
! **************************************************************************************************
   SUBROUTINE add_forces_and_stress_to_qs_env(qs_env, bs_env, dE_dR, virial_rirs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: dE_dR(:, :), virial_rirs(3, 3)

      INTEGER                                            :: iatom, natom
      INTEGER, ALLOCATABLE                               :: atom_of_kind(:), kind_of(:)
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(virial_type), POINTER                         :: virial

      IF (bs_env%para_env%mepos /= 0) RETURN
      CALL get_qs_env(qs_env, force=force, atomic_kind_set=atomic_kind_set, natom=natom, &
                      virial=virial)
      CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)
      DO iatom = 1, natom
         force(kind_of(iatom))%mp2_non_sep(:, atom_of_kind(iatom)) = &
            force(kind_of(iatom))%mp2_non_sep(:, atom_of_kind(iatom)) + dE_dR(:, iatom)
      END DO
      IF (virial%pv_availability .AND. (.NOT. virial%pv_numer)) THEN
         virial%pv_mp2(:, :) = virial%pv_mp2 + virial_rirs
         virial%pv_virial(:, :) = virial%pv_virial + virial_rirs
      END IF

   END SUBROUTINE add_forces_and_stress_to_qs_env

! **************************************************************************************************
!> \brief Unrelaxed density matrices of E_c^RPA + E^EXX - E^xc[n] in the basis of the SCF orbitals
!>        ψ_pk of the k points of the SCF, as kpoint_z_vector_solver needs them,
!>
!>          P⁰_pq(k) = (N_k/s) Σ_μν [C^SCF(k)ᴴ S(k)]_pμ [C(k) Θ(k) C(k)ᴴ]_μν [S(k) C^SCF(k)]_νq,
!>
!>        and W⁰_pq(k) the same with Θ̃(k). C(k): orbitals of bs_env on the k mesh of the SCF
!>        without symmetry, C^SCF(k): all orbitals of the SCF (ADDED_MOS -1), S(k): overlap matrix,
!>        s: spin degeneracy. Θ carries the factor 1/N_k of the k sum, P⁰ the weight w_k of the SCF
!>        k point in s Σ_k w_k; an SCF k point that stands for -k too (time reversal, w_k = 2/N_k)
!>        uses Θ(-k) = Θ(k)*, which gives the same real part of the trace.
!>
!> \param qs_env Quickstep environment of the converged SCF
!> \param bs_env k mesh of bs_env, S(k), spin degeneracy and para_env that owns the k points
!> \param kpoints k points of the SCF with their orbitals C^SCF(k)
!> \param coefficients C(k) of the owned mesh k points, indexed (AO, orbital, local k, spin)
!> \param theta Θ_pq(k) of the owned mesh k points, indexed (p, q, local k, spin)
!> \param theta_energy Θ̃_pq(k), same layout
!> \param unrelaxed P⁰_pq(k), indexed (k point of the k-point group, spin), created here
!> \param unrelaxed_energy_weighted W⁰_pq(k), same indices, created here
! **************************************************************************************************
   SUBROUTINE unrelaxed_density_matrices_in_scf_orbitals(qs_env, bs_env, kpoints, coefficients, &
                                                         theta, theta_energy, unrelaxed, &
                                                         unrelaxed_energy_weighted)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      COMPLEX(KIND=dp), INTENT(IN)                       :: coefficients(:, :, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: theta(:, :, :, :), &
                                                            theta_energy(:, :, :, :)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: unrelaxed, unrelaxed_energy_weighted

      CHARACTER(LEN=*), PARAMETER :: routineN = 'unrelaxed_density_matrices_in_scf_orbitals'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: ao_matrices(:, :, :), overlap(:, :), &
                                                            s_times_c(:, :)
      INTEGER                                            :: handle, ikp_local, ikp_mesh, ikp_scf, &
                                                            ispin, jkp_mesh, n_ao, nkp_scf, owner
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp)                                      :: n_k_times_weight, scale, shift(3)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp_scf
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp_scf
      TYPE(cp_cfm_type)                                  :: ao_matrix, ao_matrix_times_c_scf

      CALL timeset(routineN, handle)

      n_ao = bs_env%n_ao
      CALL get_kpoint_info(kpoints, nkp=nkp_scf, xkp=xkp_scf, wkp=wkp_scf, kp_range=kp_range)
      CALL orbital_basis_matrices_create(qs_env, kpoints, unrelaxed)
      CALL orbital_basis_matrices_create(qs_env, kpoints, unrelaxed_energy_weighted)
      scale = REAL(bs_env%nkp_scf_desymm, dp)/bs_env%spin_degeneracy
      ALLOCATE (ao_matrices(n_ao, n_ao, 2), overlap(n_ao, n_ao), &
                s_times_c(n_ao, n_ao))
      DO ikp_scf = 1, nkp_scf
         ! k point of the mesh of bs_env that equals the SCF k point
         ikp_mesh = 0
         DO jkp_mesh = 1, bs_env%nkp_scf_desymm
            shift(:) = xkp_scf(:, ikp_scf) - bs_env%kpoints_DOS%xkp(:, jkp_mesh)
            IF (ALL(ABS(shift - ANINT(shift)) < 1.0E-8_dp)) ikp_mesh = jkp_mesh
         END DO
         IF (ikp_mesh == 0) THEN
            CPABORT("RI_RS_RPA forces: an SCF k point is not on the k mesh of RI_RS_RPA")
         END IF
         ! N_k w_k is 1, or 2 for a k point that stands for -k too (time reversal)
         n_k_times_weight = wkp_scf(ikp_scf)*bs_env%nkp_scf_desymm
         shift(:) = 2.0_dp*xkp_scf(:, ikp_scf)
         IF (ABS(n_k_times_weight - 1.0_dp) > 1.0E-8_dp .AND. &
             (ABS(n_k_times_weight - 2.0_dp) > 1.0E-8_dp .OR. &
              ALL(ABS(shift - ANINT(shift)) < 1.0E-8_dp))) THEN
            CPABORT("RI_RS_RPA forces: the SCF k-point weights are not those of a k mesh")
         END IF
         ! cp_cfm_get_submatrix is collective; the rank of bs_env that owns the mesh k point
         ! computes S C Θ Cᴴ S and S C Θ̃ Cᴴ S and sends them to all ranks
         CALL cp_cfm_get_submatrix(bs_env%cfm_s_kp(ikp_mesh), overlap)
         owner = MODULO(ikp_mesh - 1, bs_env%para_env%num_pe)
         DO ispin = 1, bs_env%n_spin
            IF (bs_env%para_env%mepos == owner) THEN
               ikp_local = (ikp_mesh - 1)/bs_env%para_env%num_pe + 1
               CALL ZGEMM("N", "N", n_ao, n_ao, n_ao, z_one, overlap, n_ao, &
                          coefficients(:, :, ikp_local, ispin), n_ao, z_zero, s_times_c, n_ao)
               CALL similarity_transform(s_times_c, .FALSE., theta(:, :, ikp_local, ispin), &
                                         ao_matrices(:, :, 1))
               CALL similarity_transform(s_times_c, .FALSE., &
                                         theta_energy(:, :, ikp_local, ispin), &
                                         ao_matrices(:, :, 2))
               ao_matrices(:, :, :) = scale*ao_matrices
            END IF
            CALL bs_env%para_env%bcast(ao_matrices, owner)
            IF (ikp_scf < kp_range(1) .OR. ikp_scf > kp_range(2)) CYCLE
            ! P⁰(k) = C^SCF(k)ᴴ [S C Θ Cᴴ S] C^SCF(k) in the k-point group of the SCF k point
            ikp_local = ikp_scf - kp_range(1) + 1
            ASSOCIATE (c_scf => kpoints%kp_env(ikp_local)%mos(ispin)%cmo_coeff)
               CALL cp_cfm_create(ao_matrix, unrelaxed(ikp_local, ispin)%matrix_struct)
               CALL cp_cfm_create(ao_matrix_times_c_scf, unrelaxed(ikp_local, ispin)%matrix_struct)
               CALL cp_cfm_set_submatrix(ao_matrix, ao_matrices(:, :, 1))
               CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, z_one, ao_matrix, c_scf, z_zero, &
                                  ao_matrix_times_c_scf)
               CALL parallel_gemm('C', 'N', n_ao, n_ao, n_ao, z_one, c_scf, ao_matrix_times_c_scf, &
                                  z_zero, unrelaxed(ikp_local, ispin))
               CALL cp_cfm_set_submatrix(ao_matrix, ao_matrices(:, :, 2))
               CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, z_one, ao_matrix, c_scf, z_zero, &
                                  ao_matrix_times_c_scf)
               CALL parallel_gemm('C', 'N', n_ao, n_ao, n_ao, z_one, c_scf, ao_matrix_times_c_scf, &
                                  z_zero, unrelaxed_energy_weighted(ikp_local, ispin))
               CALL cp_cfm_release(ao_matrix)
               CALL cp_cfm_release(ao_matrix_times_c_scf)
            END ASSOCIATE
         END DO
      END DO
      DEALLOCATE (ao_matrices, overlap, s_times_c, theta, theta_energy)

      CALL timestop(handle)

   END SUBROUTINE unrelaxed_density_matrices_in_scf_orbitals

! **************************************************************************************************
!> \brief -E^xc[n] of the SCF density n: adds its forces and stress at the fixed SCF density matrix
!>        D^σ_μν(R) to qs_env and returns its one-body operator -⟨ψ^σ_pk|v^xc_σ|ψ^σ_qk⟩ for the
!>        unrelaxed density matrix. The force is
!>
!>          -Σ_σ Σ_μν,R D^σ_μν(R) ∂/∂R_A ⟨ϕ_μ|v^xc_σ|ϕ_ν(· - R)⟩,
!>
!>        and the stress adds the plane-wave xc stress of -E^xc[n].
!>
!> \param qs_env Quickstep environment of the converged SCF; its forces and virial are updated
!> \param bs_env k mesh of the SCF without symmetry: orbitals cfm_mo_coeff_kp, para_env that owns
!>        the k points
!> \param minus_xc_mo -⟨ψ^σ_pk|v^xc_σ|ψ^σ_qk⟩, indexed (p, q, local k, spin)
! **************************************************************************************************
   SUBROUTINE forces_stress_and_operator_of_minus_xc_energy(qs_env, bs_env, minus_xc_mo)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: minus_xc_mo(:, :, :, :)

      INTEGER                                            :: i_image, ikp, ispin, n_images, &
                                                            n_kp_owned, nspins
      LOGICAL                                            :: pv_calculate, use_virial
      REAL(KIND=dp)                                      :: exc
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_p_spin, minus_xc_spin
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, minus_xc_ao, rho_ao_kp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: v_xc, v_xc_tau
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(section_vals_type), POINTER                   :: input, xc_section
      TYPE(virial_type), POINTER                         :: virial

      NULLIFY (minus_xc_ao, v_xc, v_xc_tau)
      CALL get_qs_env(qs_env, ks_env=ks_env, rho=rho, input=input, pw_env=pw_env, &
                      dft_control=dft_control, virial=virial, matrix_s_kp=matrix_s, &
                      sab_orb=sab_orb)
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      nspins = dft_control%nspins
      n_images = dft_control%nimages

      ! with pv_calculate, qs_vxc_create stores the plane-wave xc stress of E_xc[n] in pv_xc;
      ! -E_xc[n] adds it with the opposite sign of the Kohn-Sham build
      xc_section => section_vals_get_subs_vals(input, "DFT%XC")
      use_virial = virial%pv_availability .AND. (.NOT. virial%pv_numer)
      pv_calculate = virial%pv_calculate
      IF (use_virial) virial%pv_calculate = .TRUE.
      CALL qs_vxc_create(ks_env=ks_env, rho_struct=rho, xc_section=xc_section, vxc_rho=v_xc, &
                         vxc_tau=v_xc_tau, exc=exc)
      IF (use_virial) THEN
         virial%pv_exc = virial%pv_exc + virial%pv_xc
         virial%pv_virial = virial%pv_virial + virial%pv_xc
         virial%pv_xc = 0.0_dp
         virial%pv_calculate = pv_calculate
      END IF

      ! -⟨ϕ_μ|v^xc_σ|ϕ_ν(· - R)⟩, indexed (spin, image), and its force with D^σ_μν(R)
      CALL dbcsr_allocate_matrix_set(minus_xc_ao, nspins, n_images)
      DO ispin = 1, nspins
         DO i_image = 1, n_images
            ALLOCATE (minus_xc_ao(ispin, i_image)%matrix)
            CALL dbcsr_create(minus_xc_ao(ispin, i_image)%matrix, &
                              template=matrix_s(1, i_image)%matrix)
            CALL cp_dbcsr_alloc_block_from_nbl(minus_xc_ao(ispin, i_image)%matrix, sab_orb)
            CALL dbcsr_set(minus_xc_ao(ispin, i_image)%matrix, 0.0_dp)
         END DO
      END DO
      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)
      DO ispin = 1, nspins
         CALL pw_scale(v_xc(ispin), -v_xc(ispin)%pw_grid%dvol)
         matrix_p_spin => rho_ao_kp(ispin, :)
         minus_xc_spin => minus_xc_ao(ispin, :)
         CALL integrate_v_rspace(v_rspace=v_xc(ispin), hmat_kp=minus_xc_spin, &
                                 pmat_kp=matrix_p_spin, qs_env=qs_env, calculate_forces=.TRUE.)
         CALL auxbas_pw_pool%give_back_pw(v_xc(ispin))
      END DO
      DEALLOCATE (v_xc)
      n_kp_owned = COUNT([(MODULO(ikp - 1, bs_env%para_env%num_pe) == bs_env%para_env%mepos, &
                           ikp=1, bs_env%nkp_scf_desymm)])
      ALLOCATE (minus_xc_mo(bs_env%n_ao, bs_env%n_ao, n_kp_owned, nspins))
      DO ispin = 1, nspins
         CALL ao_images_in_orbital_basis(qs_env, bs_env, minus_xc_ao, ispin, &
                                         minus_xc_mo(:, :, :, ispin))
      END DO
      CALL dbcsr_deallocate_matrix_set(minus_xc_ao)

   END SUBROUTINE forces_stress_and_operator_of_minus_xc_energy

! **************************************************************************************************
!> \brief C^σ(k)ᴴ X(k) C^σ(k) of a real-space AO matrix X with images, for the k points of the SCF
!>        mesh owned in para_env, MOD(k-1,P).
!> \param qs_env Quickstep environment of the converged SCF: cell index of the images, neighbour
!>        list
!> \param bs_env SCF mesh: orbitals cfm_mo_coeff_kp, k points kpoints_DOS%xkp(:, 1:nkp_scf_desymm),
!>        para_env
!> \param images X^R, indexed (spin, image); row σ is used
!> \param ispin spin σ of the orbitals and of X^R
!> \param mo_matrices C^σ(k)ᴴ X(k) C^σ(k), indexed (p, q, local k)
! **************************************************************************************************
   SUBROUTINE ao_images_in_orbital_basis(qs_env, bs_env, images, ispin, mo_matrices)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: images
      INTEGER, INTENT(IN)                                :: ispin
      COMPLEX(KIND=dp), INTENT(OUT)                      :: mo_matrices(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE :: coefficients_k(:, :), matrix_k(:, :), &
         matrix_times_coefficients(:, :)
      INTEGER                                            :: ikp, n_ao
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(cp_cfm_type)                                  :: cfm_matrix
      TYPE(dbcsr_fm_copy_plan_type)                      :: copy_plans(2)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl

      CALL get_qs_env(qs_env, kpoints=kpoints)
      CALL get_kpoint_info(kpoints, cell_to_index=cell_to_index, sab_nl=sab_nl)
      CALL cp_cfm_create(cfm_matrix, bs_env%fm_work_mo(1)%matrix_struct)
      n_ao = bs_env%n_ao
      ALLOCATE (matrix_k(n_ao, n_ao), coefficients_k(n_ao, n_ao), &
                matrix_times_coefficients(n_ao, n_ao))
      ! rsmat_to_kp and cp_cfm_get_submatrix are collective
      DO ikp = 1, bs_env%nkp_scf_desymm
         CALL rsmat_to_kp(images, ispin, bs_env%kpoints_DOS%xkp(1:3, ikp), cell_to_index, sab_nl, &
                          bs_env, cfm_matrix, copy_plans=copy_plans)
         CALL cp_cfm_get_submatrix(cfm_matrix, matrix_k)
         CALL cp_cfm_get_submatrix(bs_env%cfm_mo_coeff_kp(ikp, ispin), coefficients_k)
         IF (MODULO(ikp - 1, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
         CALL zgemm('N', 'N', n_ao, n_ao, n_ao, z_one, matrix_k, n_ao, coefficients_k, n_ao, &
                    z_zero, matrix_times_coefficients, n_ao)
         CALL zgemm('C', 'N', n_ao, n_ao, n_ao, z_one, coefficients_k, n_ao, &
                    matrix_times_coefficients, n_ao, z_zero, &
                    mo_matrices(:, :, (ikp - 1)/bs_env%para_env%num_pe + 1), n_ao)
      END DO
      CALL cp_cfm_release(cfm_matrix)
      DEALLOCATE (matrix_k, coefficients_k, matrix_times_coefficients)

   END SUBROUTINE ao_images_in_orbital_basis

END MODULE rpa_ri_rs_kp_forces_stress
