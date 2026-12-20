!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief   Add the DFT+U contribution to the Hamiltonian matrix
!> \details The implemented methods refers to:\n
!>          S. L. Dudarev, D. Nguyen Manh, and A. P. Sutton,
!>          Philos. Mag. B \b 75, 613 (1997)\n
!>          S. L. Dudarev et al.,
!>          Phys. Rev. B \b 57, 1505 (1998)
!> \author  Matthias Krack (MK)
!> \date    14.01.2008
!> \version 1.0
! **************************************************************************************************
MODULE dft_plus_u
   USE OMP_LIB,                         ONLY: omp_get_max_threads,&
                                              omp_get_thread_num
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE bibliography,                    ONLY: Dudarev1997,&
                                              Dudarev1998,&
                                              cite_reference
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_transpose
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_to_fm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_deallocate_matrix, dbcsr_get_block_p, dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block, dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, &
        dbcsr_multiply, dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type
   USE cp_dbcsr_contrib,                ONLY: dbcsr_get_block_diag,&
                                              dbcsr_get_diag,&
                                              dbcsr_set_diag
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              cp_dbcsr_plus_fm_fm_t,&
                                              cp_dbcsr_sm_fm_multiply
   USE cp_dbcsr_output,                 ONLY: cp_dbcsr_write_sparse_matrix,&
                                              write_fm_with_basis_info
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add,&
                                              cp_fm_schur_product,&
                                              cp_fm_transpose
   USE cp_fm_diag,                      ONLY: choose_eigv_solver
   USE cp_fm_pool_types,                ONLY: fm_pool_get_el_struct
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr,&
                                              low_print_level
   USE input_constants,                 ONLY: diag_update_method_adiis,&
                                              plus_u_lowdin,&
                                              plus_u_mulliken,&
                                              plus_u_mulliken_charges,&
                                              plus_u_tensorial
   USE input_section_types,             ONLY: section_vals_type
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_types,                    ONLY: kpoint_env_type,&
                                              kpoint_type,&
                                              tensorial_shell_type
   USE local_gemm_api,                  ONLY: LOCAL_GEMM_PU_GPU,&
                                              local_gemm_ctxt_type
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE mathlib,                         ONLY: invert_matrix,&
                                              jacobi
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_symbols,                 ONLY: sgf_symbol
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              get_qs_kind_set,&
                                              qs_kind_type,&
                                              set_qs_kind
   USE qs_kpoint_operators,             ONLY: kpoint_operator_context_create,&
                                              kpoint_operator_context_release,&
                                              kpoint_operator_context_type,&
                                              kpoint_operator_get,&
                                              kpoint_operator_prepare,&
                                              kpoint_slot_s
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_scf_types,                    ONLY: qs_scf_env_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'dft_plus_u'

   INTERFACE hubbard_columns
      MODULE PROCEDURE hubbard_columns_real, hubbard_columns_complex
   END INTERFACE

   PUBLIC :: plus_u
   PUBLIC :: plus_u_kp_init, plus_u_kp_initial_density, plus_u_kp_population, plus_u_kp_apply
   PUBLIC :: plus_u_kp_apply_mo, plus_u_kp_kernel, plus_u_kp_forces
   PUBLIC :: plus_u_mulliken_response
   PUBLIC :: plus_u_kp_prepare, tensorial_kp_projectors

CONTAINS
! **************************************************************************************************
!> \brief         Add the DFT+U contribution to the Hamiltonian matrix.\n
!>                Wrapper routine for all "+U" methods
!> \param[in]     qs_env Quickstep environment
!> \param[in,out] matrix_h Hamiltonian matrices for each spin
!> \param[in,out] matrix_w Energy weighted density matrices for each spin
!> \date          14.01.2008
!> \author        Matthias Krack (MK)
!> \version       1.0
! **************************************************************************************************
   SUBROUTINE plus_u(qs_env, matrix_h, matrix_w)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_h, matrix_w

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'plus_u'

      INTEGER                                            :: handle, output_unit, print_level
      LOGICAL                                            :: do_kpoints, orthonormal_basis, &
                                                            should_output
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(section_vals_type), POINTER                   :: input

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(qs_env))

      NULLIFY (input, dft_control)

      logger => cp_get_default_logger()

      CALL get_qs_env(qs_env=qs_env, &
                      input=input, do_kpoints=do_kpoints, &
                      dft_control=dft_control)

      CALL cite_reference(Dudarev1997)
      CALL cite_reference(Dudarev1998)

      ! Later we could save here some time, if the method in use has this property
      ! which then has to be figured out here

      orthonormal_basis = .FALSE.

      ! Setup print control

      print_level = logger%iter_info%print_level
      should_output = (BTEST(cp_print_key_should_output(logger%iter_info, input, &
                                                        "DFT%PRINT%PLUS_U"), cp_p_file) .AND. &
                       (.NOT. PRESENT(matrix_w)))
      output_unit = cp_print_key_unit_nr(logger, input, "DFT%PRINT%PLUS_U", &
                                         extension=".plus_u", &
                                         ignore_should_output=should_output, &
                                         log_filename=.FALSE.)

      ! Select DFT+U method

      SELECT CASE (dft_control%plus_u_method_id)
      CASE (plus_u_lowdin)
         IF (orthonormal_basis) THEN
            ! For an orthonormal basis the Lowdin method and the Mulliken method
            ! are equivalent
            CALL mulliken(qs_env, orthonormal_basis, matrix_h, matrix_w, &
                          should_output, output_unit, print_level)
         ELSE
            CALL lowdin(qs_env, matrix_h, matrix_w, &
                        should_output, output_unit, print_level)
         END IF
      CASE (plus_u_mulliken)
         CALL mulliken(qs_env, orthonormal_basis, matrix_h, matrix_w, &
                       should_output, output_unit, print_level)
      CASE (plus_u_mulliken_charges)
         CALL mulliken_charges(qs_env, orthonormal_basis, matrix_h, matrix_w, &
                               should_output, output_unit, print_level)
      CASE (plus_u_tensorial)
         IF (do_kpoints) THEN
            CALL tensorial_kp_energy(qs_env, PRESENT(matrix_h), PRESENT(matrix_w), &
                                     should_output .AND. print_level > low_print_level, output_unit)
         ELSE
            CALL tensorial(qs_env, matrix_h, matrix_w, should_output, output_unit, print_level)
         END IF
      CASE DEFAULT
         CPABORT("Invalid DFT+U method requested")
      END SELECT

      CALL cp_print_key_finished_output(output_unit, logger, input, "DFT%PRINT%PLUS_U", &
                                        ignore_should_output=should_output)

      CALL timestop(handle)

   END SUBROUTINE plus_u

! **************************************************************************************************
!> \brief         Add a DFT+U contribution to the Hamiltonian matrix\n
!>                using a method based on Lowdin charges
!>                \f[Q = S^{1/2} P S^{1/2}\f]
!>                where \b P and \b S are the density and the
!>                overlap matrix, respectively.
!> \param[in]     qs_env Quickstep environment
!> \param[in,out] matrix_h Hamiltonian matrices for each spin
!> \param[in,out] matrix_w Energy weighted density matrices for each spin
!> \param should_output ...
!> \param output_unit ...
!> \param print_level ...
!> \date          02.07.2008
!> \par
!>  \f{eqnarray*}{
!>   E^{\rm DFT+U} & = & E^{\rm DFT} +  E^{\rm U}
!>                 & = & E^{\rm DFT} +  \frac{1}{2}(U - J)\sum_\mu (q_\mu - q_\mu^2)\\[1ex]
!>   V_{\mu\nu}^{\rm DFT+U} & = & V_{\mu\nu}^{\rm DFT} + V_{\mu\nu}^{\rm U}\\\
!>                          & = & \frac{\partial E^{\rm DFT}}
!>                                     {\partial P_{\mu\nu}} +
!>                                \frac{\partial E^{\rm U}}
!>                                     {\partial P_{\mu\nu}}\\\
!>                          & = & H_{\mu\nu} +
!>                                \frac{\partial E^{\rm U}}{\partial q_\mu}
!>                                \frac{\partial q_\mu}{\partial P_{\mu\nu}}\\\
!>  \f}
!> \author        Matthias Krack (MK)
!> \version       1.0
! **************************************************************************************************
   SUBROUTINE lowdin(qs_env, matrix_h, matrix_w, should_output, output_unit, &
                     print_level)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_h, matrix_w
      LOGICAL, INTENT(IN)                                :: should_output
      INTEGER, INTENT(IN)                                :: output_unit, print_level

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'lowdin'

      CHARACTER(LEN=10)                                  :: spin_info
      CHARACTER(LEN=6), ALLOCATABLE, DIMENSION(:)        :: symbol
      CHARACTER(LEN=default_string_length)               :: atomic_kind_name
      INTEGER :: atom_a, handle, i, i0, iatom, ikind, iorb, isb, iset, isgf, ishell, ispin, j, &
                 jsb, jsgf, lu, m, max_scf, n, natom_of_kind, nkind, norb, nsb, nsbsize, nset, nsgf, &
                 nsgf_kind, nspin
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: shell_sgf
      INTEGER, DIMENSION(1)                              :: iloc
      INTEGER, DIMENSION(:), POINTER                     :: atom_list, nshell, orbitals
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf, l, last_sgf
      LOGICAL                                            :: debug, dft_plus_u_atom, do_kpoints, &
                                                            found, if_plus_j, just_energy, smear
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: orb_occ
      REAL(KIND=dp) :: eps_scf, eps_u_ramping, fspin, hund_j, occ, perturbation_strength, sij, &
                       trq, trq2, trqxq_hund_j, u_minus_j, u_minus_j_target, u_ramping
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigval, q_eigval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: orbq, q_eigvec, q_matrix, q_opp_matrix, &
                                                            q_work, slam
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: q_block, q_opp_block, v_block, vhxc_block
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_sev, fm_work1, fm_work2, slambda
      TYPE(cp_fm_type), POINTER                          :: fm_s_half
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_vhxc
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_p, matrix_s
      TYPE(dbcsr_type)                                   :: sm_q, sm_q_opp, sm_v
      TYPE(dbcsr_type), POINTER                          :: sm_h, sm_p, sm_p_opp, sm_s, sm_vhxc, sm_w
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_scf_env_type), POINTER                     :: scf_env

      CALL timeset(routineN, handle)

      debug = .FALSE. ! Set to .TRUE. to print debug information

      NULLIFY (sm_h, sm_p, sm_p_opp, sm_s, sm_w, vhxc_block, sm_vhxc, matrix_vhxc)

      smear = .FALSE.
      max_scf = -1
      eps_scf = 1.0E30_dp
      if_plus_j = .FALSE.

      CALL get_qs_env(qs_env=qs_env, &
                      atomic_kind_set=atomic_kind_set, &
                      qs_kind_set=qs_kind_set, &
                      dft_control=dft_control, &
                      do_kpoints=do_kpoints, &
                      kpoints=kpoints, &
                      energy=energy, &
                      matrix_s_kp=matrix_s, &
                      matrix_vhxc=matrix_vhxc, &
                      rho=rho, &
                      scf_env=scf_env, &
                      para_env=para_env)

      CALL qs_rho_get(rho, rho_ao_kp=matrix_p) ! Density matrices in sparse format

      energy%dft_plus_u = 0.0_dp

      nspin = dft_control%nspins
      IF (dft_control%mtlr_dft_with_perturbation) THEN
         IF (.NOT. ASSOCIATED(matrix_vhxc)) THEN
            CPABORT("MTLR requires the projected Hxc matrix for every spin channel.")
         END IF
         IF (SIZE(matrix_vhxc) /= nspin) THEN
            CPABORT("The number of projected Hxc matrices does not match the spin channels.")
         END IF
      END IF

      IF (nspin == 2) THEN
         fspin = 1.0_dp
      ELSE
         fspin = 0.5_dp
      END IF

      ! Get the number of basis functions and atomic kinds.
      CALL get_qs_kind_set(qs_kind_set, nsgf=nsgf)

      nkind = SIZE(atomic_kind_set)

      IF (PRESENT(matrix_h) .OR. PRESENT(matrix_w)) THEN
         just_energy = .FALSE.
      ELSE
         just_energy = .TRUE.
      END IF

      ! Check if unlike spin +J correction is needed and reject an
      ! incompatible enforced occupation setup before any expensive work.
      DO ikind = 1, nkind
         NULLIFY (orbitals)
         CALL get_qs_kind(qs_kind_set(ikind), &
                          hund_j=hund_j, &
                          orbitals=orbitals)
         IF (hund_j /= 0.0_dp) THEN
            if_plus_j = .TRUE.
            IF (ASSOCIATED(orbitals)) THEN
               CALL cp_abort(__LOCATION__, "ENFORCE_OCCUPATION is incompatible with a nonzero Hund J "// &
                             "in the Lowdin DFT+U+J method.")
            END IF
         END IF
      END DO

      NULLIFY (orbitals)

      IF (.NOT. do_kpoints) THEN
         ! Retrieve S^(1/2) from the SCF environment
         fm_s_half => scf_env%s_half
         CPASSERT(ASSOCIATED(fm_s_half))
         ! work matrices
         CALL cp_fm_get_info(fm_s_half, matrix_struct=fmstruct)
         CALL cp_fm_create(matrix=fm_work1, matrix_struct=fmstruct, &
                           name="FULL WORK MATRIX 1")
         CALL cp_fm_create(matrix=fm_work2, matrix_struct=fmstruct, &
                           name="FULL WORK MATRIX 2")
      END IF

      ! Calculate S eigenvectors and Lambda matrix for forces
      ! See sTDA forces (get_lowdin_mo_coefficients in qs_tddfpt2_stda_utils
      ! A. Hehn et al JCTC 2022, 18, 4186
      IF (PRESENT(matrix_w) .AND. .NOT. do_kpoints) THEN
         CALL cp_fm_create(matrix=fm_sev, matrix_struct=fmstruct)
         CALL cp_fm_create(matrix=slambda, matrix_struct=fmstruct)
         ALLOCATE (eigval(nsgf), slam(nsgf, 1))
         sm_s => matrix_s(1, 1)%matrix
         CALL copy_dbcsr_to_fm(sm_s, fm_work1)
         CALL choose_eigv_solver(fm_work1, fm_sev, eigval)
         !
         DO i = 1, nsgf
            IF (eigval(i) > 0._dp) THEN
               slam(i, 1) = SQRT(eigval(i))
            ELSE
               CPABORT("S matrix not positive definit")
            END IF
         END DO
         DO i = 1, nsgf
            CALL cp_fm_set_submatrix(slambda, slam, 1, i, nsgf, 1, 1.0_dp, 0.0_dp)
         END DO
         DO i = 1, nsgf
            CALL cp_fm_set_submatrix(slambda, slam, i, 1, 1, nsgf, 1.0_dp, 1.0_dp, .TRUE.)
         END DO
         CALL cp_fm_get_info(slambda, local_data=local_data)
         DO i = 1, SIZE(local_data, 2)
            DO j = 1, SIZE(local_data, 1)
               sij = local_data(j, i)
               IF (sij > 0.0_dp) sij = 1.0_dp/sij
               local_data(j, i) = sij
            END DO
         END DO
         DEALLOCATE (eigval, slam)
      END IF

      ! Calculate S^(1/2)*P*S^(1/2)
      IF (do_kpoints) THEN
         ! OT and ADIIS evaluate the current trial density, including energy-only line searches.
         ! Density mixing instead owns separate accepted coordinates.
         IF (qs_env%scf_control%use_ot .OR. &
             qs_env%scf_control%diagonalization%update_method == diag_update_method_adiis .OR. PRESENT(matrix_w)) THEN
            CALL plus_u_kp_population(kpoints, alpha=1.0_dp)
         END IF
         ALLOCATE (orbq(nsgf, nspin))
         orbq = 0.0_dp
         orbq(kpoints%lowdin_orbitals, :) = kpoints%hubbard_q
      END IF

      ! Create local block diagonal matrices
      sm_s => matrix_s(1, 1)%matrix
      CALL dbcsr_get_block_diag(sm_s, sm_q)
      IF (if_plus_j .AND. nspin == 2) THEN
         CALL dbcsr_get_block_diag(sm_s, sm_q_opp)
      END IF
      CALL dbcsr_get_block_diag(sm_s, sm_v)

      ! Loop over all spins
      DO ispin = 1, nspin

         CALL dbcsr_set(sm_q, 0.0_dp)
         IF (if_plus_j .AND. nspin == 2) THEN
            CALL dbcsr_set(sm_q_opp, 0.0_dp)
         END IF
         CALL dbcsr_set(sm_v, 0.0_dp)

         IF (dft_control%mtlr_dft_with_perturbation) THEN
            IF (ispin == 1) perturbation_strength = 0.9_dp*dft_control%perturbation_strength
            IF (ispin == 2) perturbation_strength = 1.1_dp*dft_control%perturbation_strength
            IF (.NOT. ASSOCIATED(matrix_vhxc(ispin)%matrix)) THEN
               CPABORT("MTLR projected Hxc matrix is not initialized.")
            END IF
            sm_vhxc => matrix_vhxc(ispin)%matrix
         END IF

         IF (do_kpoints) THEN
            CALL dbcsr_set_diag(sm_q, orbq(:, ispin))
            IF (if_plus_j .AND. nspin == 2) CALL dbcsr_set_diag(sm_q_opp, orbq(:, 3 - ispin))
         ELSE
            ! Calculate S^(1/2)*P*S^(1/2) as a full matrix (Lowdin)
            sm_p => matrix_p(ispin, 1)%matrix
            CALL cp_dbcsr_sm_fm_multiply(sm_p, fm_s_half, fm_work1, nsgf)
            CALL parallel_gemm(transa="N", &
                               transb="N", &
                               m=nsgf, &
                               n=nsgf, &
                               k=nsgf, &
                               alpha=1.0_dp, &
                               matrix_a=fm_s_half, &
                               matrix_b=fm_work1, &
                               beta=0.0_dp, &
                               matrix_c=fm_work2)
            IF (debug) THEN
               CALL cp_dbcsr_write_sparse_matrix(sm_p, 4, 6, qs_env, para_env, &
                                                 output_unit=output_unit)
               CALL write_fm_with_basis_info(fm_s_half, 4, 6, qs_env, para_env, &
                                             output_unit=output_unit)
               CALL write_fm_with_basis_info(fm_work2, 4, 6, qs_env, para_env, &
                                             output_unit=output_unit)
            END IF ! debug
            ! Copy occupation matrix to sparse matrix format, finally we are only
            ! interested in the diagonal (atomic) blocks, i.e. the previous full
            ! matrix product is not the most efficient choice, anyway.
            CALL copy_fm_to_dbcsr(fm_work2, sm_q, keep_sparsity=.TRUE.)

            ! If nspin == 1 and one would like to add "unlike" spin +J corrections,
            ! sm_p is already enough and sm_p_opp is not needed
            IF (if_plus_j .AND. nspin == 2) THEN
               ! Calculate S^(1/2)*P*S^(1/2) for the other spin channel if
               ! unlike spin +J correction is activated.
               sm_p_opp => matrix_p(3 - ispin, 1)%matrix
               CALL cp_dbcsr_sm_fm_multiply(sm_p_opp, fm_s_half, fm_work1, nsgf)
               CALL parallel_gemm(transa="N", &
                                  transb="N", &
                                  m=nsgf, &
                                  n=nsgf, &
                                  k=nsgf, &
                                  alpha=1.0_dp, &
                                  matrix_a=fm_s_half, &
                                  matrix_b=fm_work1, &
                                  beta=0.0_dp, &
                                  matrix_c=fm_work2)
               CALL copy_fm_to_dbcsr(fm_work2, sm_q_opp, keep_sparsity=.TRUE.)
            END IF
         END IF

         ! E[DFT+U] = E[DFT] + E[U]
         !          = E[DFT] + (U - J)*(Tr(q) - Tr(q*q))/2

         ! V(i,j)[DFT+U] = V(i,j)[DFT] + V(i,j)[U]
         !               = dE[DFT]/dP(i,j) + dE[U]/dP(i,j)
         !               = dE[DFT]/dP(i,j) + (dE(U)/dq)*(dq/dP(i,j))

         ! Loop over all atomic kinds
         DO ikind = 1, nkind

            ! Load the required atomic kind data
            CALL get_atomic_kind(atomic_kind_set(ikind), &
                                 atom_list=atom_list, &
                                 name=atomic_kind_name, &
                                 natom=natom_of_kind)

            CALL get_qs_kind(qs_kind_set(ikind), &
                             dft_plus_u_atom=dft_plus_u_atom, &
                             l_of_dft_plus_u=lu, &
                             nsgf=nsgf_kind, &
                             basis_set=orb_basis_set, &
                             u_minus_j=u_minus_j, &
                             hund_j=hund_j, &
                             u_minus_j_target=u_minus_j_target, &
                             u_ramping=u_ramping, &
                             eps_u_ramping=eps_u_ramping, &
                             orbitals=orbitals, &
                             eps_scf=eps_scf, &
                             max_scf=max_scf, &
                             smear=smear)

            ! Check, if the atoms of this atomic kind need a DFT+U correction
            IF (.NOT. ASSOCIATED(orb_basis_set)) CYCLE
            IF (.NOT. dft_plus_u_atom) CYCLE
            IF (lu < 0) CYCLE

            ! Apply U ramping if requested
            IF ((ispin == 1) .AND. (u_ramping > 0.0_dp) .AND. .NOT. do_kpoints) THEN
               IF (qs_env%scf_env%iter_delta <= eps_u_ramping) THEN
                  u_minus_j = MIN(u_minus_j + u_ramping, u_minus_j_target)
                  CALL set_qs_kind(qs_kind_set(ikind), u_minus_j=u_minus_j)
               END IF
               IF (should_output .AND. (output_unit > 0)) THEN
                  WRITE (UNIT=output_unit, FMT="(T3,A,3X,A,F0.3,A)") &
                     "Kind name: "//TRIM(ADJUSTL(atomic_kind_name)), &
                     "U(eff) = ", u_minus_j*evolt, " eV"
               END IF
            END IF

            IF (u_minus_j == 0.0_dp .AND. hund_j == 0.0_dp) CYCLE

            ! Load the required Gaussian basis set data
            CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                   first_sgf=first_sgf, &
                                   l=l, &
                                   last_sgf=last_sgf, &
                                   nset=nset, &
                                   nshell=nshell)

            ! Select this kind's shell once; occupations and potentials use the same AO order.
            ALLOCATE (shell_sgf(nsgf_kind))
            n = 0
            DO iset = 1, nset
               DO ishell = 1, nshell(iset)
                  IF (l(ishell, iset) /= lu) CYCLE
                  DO isgf = first_sgf(ishell, iset), last_sgf(ishell, iset)
                     n = n + 1
                     shell_sgf(n) = isgf
                  END DO
               END DO
            END DO
            nsbsize = 2*lu + 1
            nsb = n/nsbsize

            ALLOCATE (q_matrix(n, n))
            q_matrix(:, :) = 0.0_dp

            IF (hund_j /= 0.0_dp .AND. nspin == 2) THEN
               ALLOCATE (q_opp_matrix(n, n))
               q_opp_matrix(:, :) = 0.0_dp
            END IF

            IF (dft_control%mtlr_dft_with_perturbation .AND. &
                dft_control%mtlr_ikind == ikind) THEN
               dft_control%vhxc(ispin) = 0.0_dp
               dft_control%trq(ispin) = 0.0_dp
            END IF

            ! Print headline if requested
            IF (should_output .AND. (print_level > low_print_level)) THEN
               IF (output_unit > 0) THEN
                  ALLOCATE (symbol(nsbsize))
                  DO m = -lu, lu
                     symbol(lu + m + 1) = sgf_symbol(0, lu, m)
                  END DO
                  IF (nspin > 1) THEN
                     WRITE (UNIT=spin_info, FMT="(A8,I2)") " of spin", ispin
                  ELSE
                     spin_info = ""
                  END IF
                  WRITE (UNIT=output_unit, FMT="(/,T3,A,I0,A,/,/,T5,A,10(2X,A6))") &
                     "DFT+U occupations"//TRIM(spin_info)//" for the atoms of atomic kind ", ikind, &
                     ": "//TRIM(atomic_kind_name), &
                     "Atom   Shell  ", (ADJUSTR(symbol(i)), i=1, nsbsize), " Trace"
                  DEALLOCATE (symbol)
               END IF
            END IF

            ! Loop over all atoms of the current atomic kind
            DO iatom = 1, natom_of_kind
               atom_a = atom_list(iatom)
               q_matrix(:, :) = 0.0_dp
               IF (ALLOCATED(q_opp_matrix)) THEN
                  q_opp_matrix(:, :) = 0.0_dp
               END IF

               ! Get diagonal block
               CALL dbcsr_get_block_p(matrix=sm_q, &
                                      row=atom_a, &
                                      col=atom_a, &
                                      block=q_block, &
                                      found=found)
               IF (hund_j /= 0.0_dp .AND. nspin == 2) THEN
                  CALL dbcsr_get_block_p(matrix=sm_q_opp, &
                                         row=atom_a, &
                                         col=atom_a, &
                                         block=q_opp_block, &
                                         found=found)
               END IF
               IF (dft_control%mtlr_dft_with_perturbation .AND. &
                   dft_control%mtlr_ikind == ikind .AND. &
                   qs_kind_set(ikind)%dft_plus_u%lr_atom == atom_a) THEN
                  CALL dbcsr_get_block_p(matrix=sm_vhxc, &
                                         row=atom_a, &
                                         col=atom_a, &
                                         block=vhxc_block, &
                                         found=found)
               END IF

               IF (ASSOCIATED(q_block)) THEN
                  ! Calculate energy contribution to E(U)
                  DO i = 1, n
                     isgf = shell_sgf(i)
                     q_matrix(i, i) = q_block(isgf, isgf)
                     IF (hund_j /= 0.0_dp .AND. nspin == 2 .AND. ASSOCIATED(q_opp_block)) THEN
                        q_opp_matrix(i, i) = q_opp_block(isgf, isgf)
                     END IF
                     IF (ASSOCIATED(vhxc_block) .AND. dft_control%mtlr_dft_with_perturbation .AND. &
                         dft_control%mtlr_ikind == ikind .AND. qs_kind_set(ikind)%dft_plus_u%lr_atom == atom_a) THEN
                        dft_control%vhxc(ispin) = dft_control%vhxc(ispin) + vhxc_block(isgf, isgf)
                        dft_control%trq(ispin) = dft_control%trq(ispin) + q_block(isgf, isgf)
                     END IF
                  END DO

                  ! Perform the requested manipulations of the (initial) orbital occupations
                  IF (ASSOCIATED(orbitals)) THEN
                     IF ((qs_env%scf_env%iter_delta >= eps_scf) .OR. &
                         ((qs_env%scf_env%outer_scf%iter_count == 0) .AND. &
                          (qs_env%scf_env%iter_count <= max_scf))) THEN
                        ALLOCATE (orb_occ(nsbsize))
                        ALLOCATE (q_eigval(n))
                        q_eigval(:) = 0.0_dp
                        ALLOCATE (q_eigvec(n, n))
                        q_eigvec(:, :) = 0.0_dp
                        norb = SIZE(orbitals)
                        CALL jacobi(q_matrix, q_eigval, q_eigvec)
                        q_matrix(:, :) = 0.0_dp
                        DO isb = 1, nsb
                           trq = 0.0_dp
                           DO i = (isb - 1)*nsbsize + 1, isb*nsbsize
                              trq = trq + q_eigval(i)
                           END DO
                           IF (smear) THEN
                              occ = trq/REAL(norb, KIND=dp)
                           ELSE
                              occ = 1.0_dp/fspin
                           END IF
                           orb_occ(:) = .FALSE.
                           iloc = MAXLOC(q_eigvec(:, isb*nsbsize))
                           jsb = INT((iloc(1) - 1)/nsbsize) + 1
                           i = 0
                           i0 = (jsb - 1)*nsbsize + 1
                           iorb = -1000
                           DO j = i0, jsb*nsbsize
                              i = i + 1
                              IF (i > norb) THEN
                                 DO m = -lu, lu
                                    IF (.NOT. orb_occ(lu + m + 1)) THEN
                                       iorb = i0 + lu + m
                                       orb_occ(lu + m + 1) = .TRUE.
                                    END IF
                                 END DO
                              ELSE
                                 iorb = i0 + lu + orbitals(i)
                                 orb_occ(lu + orbitals(i) + 1) = .TRUE.
                              END IF
                              CPASSERT(iorb /= -1000)
                              iloc = MAXLOC(q_eigvec(iorb, :))
                              q_eigval(iloc(1)) = MIN(occ, trq)
                              q_matrix(:, iloc(1)) = q_eigval(iloc(1))*q_eigvec(:, iloc(1)) ! backtransform left
                              trq = trq - q_eigval(iloc(1))
                           END DO
                        END DO
                        q_matrix(:, :) = MATMUL(q_matrix, TRANSPOSE(q_eigvec)) ! backtransform right
                        DEALLOCATE (orb_occ)
                        DEALLOCATE (q_eigval)
                        DEALLOCATE (q_eigvec)
                     END IF
                  END IF ! orbitals associated

                  trq = fspin*SUM([(q_matrix(i, i), i=1, n)])
                  trq2 = fspin*fspin*SUM(q_matrix*TRANSPOSE(q_matrix))
                  trqxq_hund_j = 0.0_dp
                  IF (hund_j /= 0.0_dp) THEN
                     IF (nspin == 2) THEN
                        trqxq_hund_j = SUM(q_matrix*TRANSPOSE(q_opp_matrix))
                     ELSE
                        trqxq_hund_j = SUM(q_matrix*TRANSPOSE(q_matrix))
                     END IF
                  END IF

                  ! Calculate energy contribution to E(U)
                  energy%dft_plus_u = energy%dft_plus_u + 0.5_dp*u_minus_j*(trq - trq2)/fspin
                  IF (hund_j /= 0.0_dp) THEN
                     trqxq_hund_j = fspin*fspin*trqxq_hund_j
                     energy%dft_plus_u = energy%dft_plus_u + 0.5_dp*hund_j*trqxq_hund_j/fspin
                  END IF

                  ! Calculate potential V(U) = dE(U)/dq
                  IF (.NOT. just_energy) THEN
                     CALL dbcsr_get_block_p(matrix=sm_v, &
                                            row=atom_a, &
                                            col=atom_a, &
                                            block=v_block, &
                                            found=found)
                     CPASSERT(ASSOCIATED(v_block))

                     DO j = 1, n
                        jsgf = shell_sgf(j)
                        DO i = 1, n
                           isgf = shell_sgf(i)
                           IF (i == j) THEN
                              v_block(isgf, isgf) = u_minus_j*(0.5_dp - fspin*q_matrix(i, i))
                              IF (dft_control%mtlr_dft_with_perturbation .AND. &
                                  dft_control%mtlr_ikind == ikind .AND. &
                                  qs_kind_set(ikind)%dft_plus_u%lr_atom == atom_a) THEN
                                 v_block(isgf, isgf) = v_block(isgf, isgf) + perturbation_strength
                              END IF
                           ELSE
                              CPASSERT(ABS(q_matrix(j, i)) < 1.0E-14_dp)
                              IF (hund_j /= 0.0_dp .AND. nspin == 2) THEN
                                 CPASSERT(ABS(q_opp_matrix(j, i)) < 1.0E-14_dp)
                              END IF
                              v_block(isgf, jsgf) = -u_minus_j*fspin*q_matrix(j, i)
                           END IF
                           IF (hund_j /= 0.0_dp) THEN
                              IF (nspin == 2) THEN
                                 v_block(isgf, jsgf) = v_block(isgf, jsgf) + hund_j*fspin*q_opp_matrix(j, i)
                              ELSE
                                 v_block(isgf, jsgf) = v_block(isgf, jsgf) + hund_j*fspin*q_matrix(j, i)
                              END IF
                           END IF
                        END DO
                     END DO
                  END IF ! not just energy

               END IF ! q_block associated

               ! Consider print requests
               IF (should_output .AND. (print_level > low_print_level)) THEN
                  CALL para_env%sum(q_matrix)
                  IF (output_unit > 0) THEN
                     ALLOCATE (q_work(nsb, nsbsize))
                     q_work(:, :) = 0.0_dp
                     DO isb = 1, nsb
                        j = 0
                        DO i = (isb - 1)*nsbsize + 1, isb*nsbsize
                           j = j + 1
                           q_work(isb, j) = q_matrix(i, i)
                        END DO
                     END DO
                     DO isb = 1, nsb
                        WRITE (UNIT=output_unit, FMT="(T3,I6,2X,I6,2X,10F8.3)") &
                           atom_a, isb, q_work(isb, :), SUM(q_work(isb, :))
                     END DO
                     WRITE (UNIT=output_unit, FMT="(T12,A,2X,10F8.3)") &
                        "Total", (SUM(q_work(:, i)), i=1, nsbsize), SUM(q_work)
                     WRITE (UNIT=output_unit, FMT="(A)") ""
                     DEALLOCATE (q_work)
                     IF (debug) THEN
                        ! Print the DFT+U occupation matrix
                        WRITE (UNIT=output_unit, FMT="(T9,70I10)") (i, i=1, n)
                        DO i = 1, n
                           WRITE (UNIT=output_unit, FMT="(T3,I6,70F10.6)") i, q_matrix(i, :)
                        END DO
                        ! Print the eigenvalues and eigenvectors of the occupation matrix
                        ALLOCATE (q_eigval(n))
                        q_eigval(:) = 0.0_dp
                        ALLOCATE (q_eigvec(n, n))
                        q_eigvec(:, :) = 0.0_dp
                        CALL jacobi(q_matrix, q_eigval, q_eigvec)
                        WRITE (UNIT=output_unit, FMT="(/,T9,70I10)") (i, i=1, n)
                        WRITE (UNIT=output_unit, FMT="(T9,71F10.6)") (q_eigval(i), i=1, n), &
                           SUM(q_eigval(1:n))
                        DO i = 1, n
                           WRITE (UNIT=output_unit, FMT="(T3,I6,70F10.6)") i, q_eigvec(i, :)
                        END DO
                        DEALLOCATE (q_eigval)
                        DEALLOCATE (q_eigvec)
                     END IF ! debug
                  END IF
                  IF (debug) THEN
                     ! Print the full atomic occupation matrix block
                     ALLOCATE (q_work(nsgf_kind, nsgf_kind))
                     q_work(:, :) = 0.0_dp
                     IF (ASSOCIATED(q_block)) q_work(:, :) = q_block(:, :)
                     CALL para_env%sum(q_work)
                     IF (output_unit > 0) THEN
                        norb = SIZE(q_work, 1)
                        WRITE (UNIT=output_unit, FMT="(/,T9,200I10)") (i, i=1, norb)
                        DO i = 1, norb
                           WRITE (UNIT=output_unit, FMT="(T3,I6,200F10.6)") i, q_work(i, :)
                        END DO
                        ALLOCATE (q_eigval(norb))
                        q_eigval(:) = 0.0_dp
                        ALLOCATE (q_eigvec(norb, norb))
                        q_eigvec(:, :) = 0.0_dp
                        CALL jacobi(q_work, q_eigval, q_eigvec)
                        WRITE (UNIT=output_unit, FMT="(/,T9,200I10)") (i, i=1, norb)
                        WRITE (UNIT=output_unit, FMT="(T9,201F10.6)") (q_eigval(i), i=1, norb), &
                           SUM(q_eigval(1:norb))
                        DO i = 1, norb
                           WRITE (UNIT=output_unit, FMT="(T3,I6,200F10.6)") i, q_eigvec(i, :)
                        END DO
                        DEALLOCATE (q_eigval)
                        DEALLOCATE (q_eigvec)
                     END IF
                     DEALLOCATE (q_work)
                  END IF ! debug
               END IF ! should output

            END DO ! next atom "iatom" of atomic kind "ikind"

            IF (dft_control%mtlr_dft_with_perturbation .AND. &
                dft_control%mtlr_ikind == ikind) THEN
               dft_control%vhxc(ispin) = dft_control%vhxc(ispin)/REAL(n, dp)
               CALL para_env%sum(dft_control%vhxc(ispin))
               CALL para_env%sum(dft_control%trq(ispin))
            END IF

            DEALLOCATE (shell_sgf, q_matrix)

            IF (ALLOCATED(q_opp_matrix)) THEN
               DEALLOCATE (q_opp_matrix)
            END IF

         END DO ! next atomic kind "ikind"

         ! Add V(i,j)[U] to V(i,j)[DFT]
         IF (PRESENT(matrix_h) .OR. (PRESENT(matrix_w) .AND. do_kpoints)) THEN
            IF (do_kpoints) THEN
               BLOCK
                  REAL(dp) :: diagonal(nsgf)
                  CALL dbcsr_get_diag(sm_v, diagonal)
                  CALL para_env%sum(diagonal)
                  kpoints%hubbard_v(:, ispin) = diagonal(kpoints%lowdin_orbitals)
               END BLOCK
            ELSE
               sm_h => matrix_h(ispin, 1)%matrix
               CALL cp_dbcsr_sm_fm_multiply(sm_v, fm_s_half, fm_work1, nsgf)
               CALL cp_fm_transpose(fm_work1, fm_work2)
               CALL cp_dbcsr_plus_fm_fm_t(sm_h, fm_s_half, fm_work2, nsgf)
            END IF
         END IF ! An update of the Hamiltonian matrix is requested

         ! Calculate the contribution (non-Pulay part) to the derivatives
         ! w.r.t. the nuclear positions
         IF (PRESENT(matrix_w) .AND. .NOT. do_kpoints) THEN

            sm_p => matrix_p(ispin, 1)%matrix
            sm_w => matrix_w(ispin, 1)%matrix

            CALL cp_dbcsr_sm_fm_multiply(sm_v, fm_s_half, fm_work1, nsgf)
            CALL cp_fm_transpose(fm_work1, fm_work2)
            CALL cp_dbcsr_sm_fm_multiply(sm_p, fm_work2, fm_work1, nsgf)
            CALL parallel_gemm('N', 'N', nsgf, nsgf, nsgf, 1.0_dp, fm_work1, fm_sev, 0.0_dp, fm_work2)
            CALL parallel_gemm('T', 'N', nsgf, nsgf, nsgf, 1.0_dp, fm_sev, fm_work2, 0.0_dp, fm_work1)
            CALL cp_fm_schur_product(fm_work1, slambda, fm_work2)
            CALL cp_fm_transpose(fm_work2, fm_work1)
            ! Symmetrize before projecting onto the stored triangular sparse blocks.
            CALL cp_fm_scale_and_add(alpha=1.0_dp, matrix_a=fm_work2, matrix_b=fm_work1)
            CALL parallel_gemm('N', 'N', nsgf, nsgf, nsgf, -1.0_dp, fm_sev, fm_work2, 0.0_dp, fm_work1)
            CALL cp_dbcsr_plus_fm_fm_t(sm_w, fm_work1, fm_sev, nsgf)

         END IF ! W matrix update requested

      END DO ! next spin "ispin"

      IF (PRESENT(matrix_w)) THEN
         IF (do_kpoints) CALL plus_u_kp_forces(kpoints)
         CALL cp_fm_release(matrix=fm_sev)
         CALL cp_fm_release(matrix=slambda)
      END IF

      ! Collect the energy contributions from all processes

      CALL para_env%sum(energy%dft_plus_u)

      IF (energy%dft_plus_u < 0.0_dp) THEN
         CALL cp_warn(__LOCATION__, &
                      "DFT+U energy contribution is negative possibly due "// &
                      "to unphysical Lowdin charges!")
      END IF

      ! Release (local) full matrices
      NULLIFY (fm_s_half)
      CALL cp_fm_release(matrix=fm_work1)
      CALL cp_fm_release(matrix=fm_work2)

      ! Release (local) sparse matrices
      CALL dbcsr_release(sm_q)
      CALL dbcsr_release(sm_v)

      IF (if_plus_j .AND. nspin == 2) THEN
         CALL dbcsr_release(sm_q_opp)
      END IF

      CALL timestop(handle)

   END SUBROUTINE lowdin

! **************************************************************************************************
!> \brief First spherical Gaussian function of each radial shell with angular momentum lu.
!> \param basis Orbital basis of the kind.
!> \param lu Selected angular momentum.
!> \param starts Shell starts in the atomic radial coefficient order.
! **************************************************************************************************
   SUBROUTINE shell_starts(basis, lu, starts)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      INTEGER, INTENT(IN)                                :: lu
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: starts(:)

      INTEGER                                            :: i, iset, nset
      INTEGER, POINTER                                   :: first(:, :), l(:, :), nshell(:)
      LOGICAL                                            :: selected(SUM(basis%nshell))

      CALL get_gto_basis_set(basis, first_sgf=first, l=l, nset=nset, nshell=nshell)
      selected(:) = [((l(i, iset) == lu, i=1, nshell(iset)), iset=1, nset)]
      ALLOCATE (starts(COUNT(selected)))
      starts(:) = PACK([((first(i, iset), i=1, nshell(iset)), iset=1, nset)], selected)
   END SUBROUTINE shell_starts

! **************************************************************************************************
!> \brief Select Lowdin AO columns or the radial shells of the tensorial atomic projectors.
!> \param qs_env Quickstep environment with the atomic orbitals or overlap square roots.
!> \param fmwork Global AO workspace for the Bloch overlaps.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_init(qs_env, fmwork)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fmwork

      INTEGER                                            :: i, ia, ik, ikind, lu, m, n, nao, nq, &
                                                            nshells, nspin
      INTEGER, ALLOCATABLE                               :: first_atom(:), starts(:)
      INTEGER, POINTER                                   :: atoms(:), orbitals(:)
      LOGICAL                                            :: active, tensorial
      LOGICAL, ALLOCATABLE                               :: selected(:)
      REAL(dp)                                           :: error
      REAL(dp), ALLOCATABLE                              :: metric(:)
      REAL(dp), POINTER                                  :: coef(:)
      REAL(KIND=dp)                                      :: j, u
      TYPE(atomic_kind_type), POINTER                    :: kinds_set(:)
      TYPE(dbcsr_p_type), POINTER                        :: matrix_s(:, :)
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)
      TYPE(tensorial_shell_type), ALLOCATABLE            :: shells(:)

      CALL get_qs_env(qs_env, kpoints=kpoints, atomic_kind_set=kinds_set, qs_kind_set=qs_kinds, &
                      particle_set=particles, dft_control=dft_control)
      tensorial = dft_control%plus_u_method_id == plus_u_tensorial
      IF (dft_control%mtlr_dft_with_perturbation) THEN
         CPABORT("MTLR with projected DFT+U and k-points is not implemented")
      END IF
      DO ik = 1, SIZE(kpoints%kp_sym)
         IF (kpoints%kp_sym(ik)%kpoint_sym%apply_symmetry) THEN
            CPABORT("Projected DFT+U requires a full k-point grid or time-reversal-only reduction")
         END IF
      END DO
      CALL get_qs_kind_set(qs_kinds, nsgf=nao)
      nspin = dft_control%nspins
      ALLOCATE (first_atom(SIZE(particles)))
      CALL get_particle_set(particles, qs_kinds, first_sgf=first_atom)
      IF (tensorial) THEN
         CALL check_tensorial_mesh(kpoints)
         ALLOCATE (shells(SIZE(particles)))
      ELSE
         ALLOCATE (selected(nao), source=.FALSE.)
      END IF
      nshells = 0
      nq = 0
      DO ikind = 1, SIZE(qs_kinds)
         NULLIFY (orbitals)
         CALL get_qs_kind(qs_kinds(ikind), dft_plus_u_atom=active, l_of_dft_plus_u=lu, &
                          basis_set=basis, u_minus_j_target=u, hund_j=j, orbitals=orbitals)
         IF (.NOT. active) CYCLE
         IF (ASSOCIATED(orbitals)) THEN
            CPABORT("Projected DFT+U with k-points does not support ENFORCE_OCCUPATION")
         END IF
         IF (tensorial) THEN
            IF (qs_kinds(ikind)%dft_plus_u%do_mtlr .OR. qs_kinds(ikind)%dft_plus_u%u_j_loop) THEN
               CPABORT("Self-consistent U/J with tensorial DFT+U and k-points is not implemented")
            END IF
         END IF
         IF (u == 0.0_dp .AND. j == 0.0_dp) CYCLE
         CALL get_atomic_kind(kinds_set(ikind), atom_list=atoms)
         CALL shell_starts(basis, lu, starts)
         n = 2*lu + 1
         IF (tensorial) THEN
            coef => qs_kinds(ikind)%dft_plus_u%ao_coef
            CPASSERT(ASSOCIATED(coef))
            CPASSERT(SIZE(starts) > 0 .AND. SIZE(starts) <= SIZE(coef))
         END IF
         DO ia = 1, SIZE(atoms)
            IF (tensorial) THEN
               nshells = nshells + 1
               ASSOCIATE (site => shells(nshells))
                  site%atom = atoms(ia)
                  site%kind = ikind
                  site%n = n
                  site%offset = nq
                  nq = nq + n*n
                  ALLOCATE (site%first(SIZE(starts)), site%coef(SIZE(starts)), site%inverse(n, n))
                  site%first(:) = first_atom(atoms(ia)) - 1 + starts
                  site%coef(:) = coef(:SIZE(starts))
               END ASSOCIATE
            ELSE
               DO i = 1, SIZE(starts)
                  m = first_atom(atoms(ia)) + starts(i) - 1
                  selected(m:m + n - 1) = .TRUE.
               END DO
            END IF
         END DO
      END DO
      IF (ALLOCATED(kpoints%lowdin_orbitals)) DEALLOCATE (kpoints%lowdin_orbitals)
      IF (ALLOCATED(kpoints%shells)) DEALLOCATE (kpoints%shells)
      IF (ALLOCATED(kpoints%hubbard_q)) DEALLOCATE (kpoints%hubbard_q, kpoints%hubbard_q_new, kpoints%hubbard_v)
      IF (tensorial) THEN
         ALLOCATE (kpoints%shells(nshells))
         kpoints%shells(:) = shells(:nshells)
         ALLOCATE (metric(nq), source=0.0_dp)
         CALL get_qs_env(qs_env, matrix_s_kp=matrix_s)
         CALL tensorial_kp_projectors(kpoints, kpoints, matrix_s, fmwork, metric)
         CALL kpoints%para_env%sum(metric)
         DO i = 1, nshells
            ASSOCIATE (site => kpoints%shells(i))
               n = site%n
               m = site%offset
               CALL invert_matrix(RESHAPE(metric(m + 1:m + n*n), [n, n]), site%inverse, error)
            END ASSOCIATE
         END DO
      ELSE
         ALLOCATE (kpoints%lowdin_orbitals(COUNT(selected)))
         kpoints%lowdin_orbitals(:) = PACK([(i, i=1, nao)], selected)
         nq = SIZE(kpoints%lowdin_orbitals)
         DO ik = 1, SIZE(kpoints%kp_env)
            kp => kpoints%kp_env(ik)
            CALL plus_u_kp_prepare(kp, kpoints, kpoints%use_real_wfn)
         END DO
      END IF
      ALLOCATE (kpoints%hubbard_q(nq, nspin), kpoints%hubbard_q_new(nq, nspin), kpoints%hubbard_v(nq, nspin))
      kpoints%hubbard_q = 0.0_dp
      kpoints%hubbard_q_new = 0.0_dp
      kpoints%hubbard_v = 0.0_dp
      kpoints%hubbard_density_ready = .FALSE.
      kpoints%hubbard_population_ready = .FALSE.
   END SUBROUTINE plus_u_kp_init

! **************************************************************************************************
!> \brief A static real on-site occupation includes both members of each time-reversal pair.
!> \param kpoints SCF integration mesh before or after time-reversal reduction.
! **************************************************************************************************
   SUBROUTINE check_tensorial_mesh(kpoints)
      TYPE(kpoint_type), INTENT(IN)                      :: kpoints

      REAL(dp), PARAMETER                                :: tol = 1.0e-10_dp

      INTEGER                                            :: i, j
      REAL(dp)                                           :: d(3), wminus, wplus

      SELECT CASE (kpoints%kp_scheme)
      CASE ("MONKHORST-PACK", "MACDONALD")
         d = 2.0_dp*kpoints%kp_shift*kpoints%nkp_grid
         IF (ANY(ABS(d - ANINT(d)) > tol)) THEN
            CPABORT("Tensorial DFT+U requires a mesh closed under time reversal")
         END IF
      CASE ("GENERAL")
         DO i = 1, SIZE(kpoints%wkp_input)
            wplus = 0.0_dp
            wminus = 0.0_dp
            DO j = 1, SIZE(kpoints%wkp_input)
               d = kpoints%xkp_input(:, i) - kpoints%xkp_input(:, j)
               IF (ALL(ABS(d - ANINT(d)) < tol)) wplus = wplus + kpoints%wkp_input(j)
               d = kpoints%xkp_input(:, i) + kpoints%xkp_input(:, j)
               IF (ALL(ABS(d - ANINT(d)) < tol)) wminus = wminus + kpoints%wkp_input(j)
            END DO
            IF (ABS(wplus - wminus) > tol*MAX(ABS(wplus), ABS(wminus))) THEN
               CPABORT("Tensorial DFT+U requires equal total weights at k and -k in SCHEME GENERAL")
            END IF
         END DO
      END SELECT
   END SUBROUTINE check_tensorial_mesh

! **************************************************************************************************
!> \brief Build tensorial projectors on an SCF or band grid using its Bloch overlaps.
!> \param grid Grid on which to evaluate S(k).
!> \param state SCF shell definitions.
!> \param matrix_s Real-space overlap images.
!> \param fmwork Global AO workspace.
!> \param metric Optional packed sum of the local contributions to C**T S(k) C.
! **************************************************************************************************
   SUBROUTINE tensorial_kp_projectors(grid, state, matrix_s, fmwork, metric)
      TYPE(kpoint_type), POINTER                         :: grid, state
      TYPE(dbcsr_p_type), POINTER                        :: matrix_s(:, :)
      TYPE(cp_fm_type), INTENT(IN)                       :: fmwork
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: metric(:)

      INTEGER                                            :: ik
      TYPE(cp_cfm_type)                                  :: smat
      TYPE(kpoint_operator_context_type)                 :: ctx

      IF (SIZE(state%shells) == 0) RETURN
      CALL cp_cfm_create(smat, fm_pool_get_el_struct(grid%mpools%ao_ao_fm_pool))
      CALL kpoint_operator_context_create(ctx, grid, fmwork, 1)
      CALL kpoint_operator_prepare(ctx, matrix_s, kpoint_slot_s, matrix_row=1)
      DO ik = 1, MAXVAL(grid%kp_dist(2, :) - grid%kp_dist(1, :) + 1)
         CALL kpoint_operator_get(ctx, ik, 1, matrix_s, cmat=smat, matrix_row=1, slot=kpoint_slot_s)
         IF (ik > SIZE(grid%kp_env)) CYCLE
         CALL plus_u_kp_prepare(grid%kp_env(ik), state, grid%use_real_wfn, smat, metric)
      END DO
      CALL kpoint_operator_context_release(ctx)
      CALL cp_cfm_release(smat)
   END SUBROUTINE tensorial_kp_projectors

! **************************************************************************************************
!> \brief Prepare Bloch projectors and the workspace shared by density and potential products.
!> \param kp One k point; SCF already provides its overlap square root.
!> \param state Selected Lowdin orbitals or tensorial shells of the SCF calculation.
!> \param use_real_wfn Whether to use the real overlap square root.
!> \param smat Bloch overlap for tensorial projectors or post-SCF Lowdin reconstruction.
!> \param metric Optional local contributions to the tensorial subspace metric.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_prepare(kp, state, use_real_wfn, smat, metric)
      TYPE(kpoint_env_type), INTENT(INOUT)               :: kp
      TYPE(kpoint_type), POINTER                         :: state
      LOGICAL, INTENT(IN)                                :: use_real_wfn
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: smat
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: metric(:)

      INTEGER                                            :: col, first, i, ia, ir, j, m, n, nr, row, &
                                                            width
      LOGICAL                                            :: owner
      REAL(dp), ALLOCATABLE                              :: eigenvalues(:)
      TYPE(cp_cfm_type)                                  :: evec, work
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CALL cp_fm_release(kp%hubbard_b)
      CALL cp_fm_release(kp%hubbard_work)
      CALL cp_cfm_release(kp%hubbard_cb)
      CALL cp_cfm_release(kp%hubbard_cwork)
      CALL kp%hubbard_gemm%destroy()
      NULLIFY (kp%shells)
      kp%shell_width = 1
      IF (ALLOCATED(state%shells)) THEN
         CPASSERT(PRESENT(smat))
         kp%shells => state%shells
         IF (SIZE(kp%shells) == 0) RETURN
         width = MAXVAL(kp%shells%n)
         kp%shell_width = width
         ! Keep the magnetic components of each atom together on one process column.
         CALL cp_fm_struct_create(layout, template_fmstruct=smat%matrix_struct, ncol_global=width*SIZE(kp%shells), &
                                  ncol_block=width, square_blocks=.FALSE., force_block=.TRUE.)
         CALL cp_cfm_create(kp%hubbard_cb, layout, set_zero=.TRUE.)
         CALL cp_cfm_create(kp%hubbard_cwork, layout)
         CALL cp_cfm_get_info(kp%hubbard_cb, nrow_local=nr)
         DO ia = 1, SIZE(kp%shells)
            ASSOCIATE (site => kp%shells(ia))
               n = site%n
               first = (ia - 1)*width + 1
               owner = layout%g2p_col(first) == layout%context%mepos(2)
               col = layout%g2l_col(first)
               DO ir = 1, SIZE(site%coef)
                  CALL cp_cfm_to_cfm(smat, kp%hubbard_cwork, n, site%first(ir), first)
                  IF (owner) THEN
                     kp%hubbard_cb%local_data(:nr, col:col + n - 1) = kp%hubbard_cb%local_data(:nr, col:col + n - 1) + &
                                                                     site%coef(ir)*kp%hubbard_cwork%local_data(:nr, col:col + n - 1)
                  END IF
               END DO
               IF (.NOT. PRESENT(metric) .OR. .NOT. owner) CYCLE
               DO ir = 1, SIZE(site%coef)
                  DO i = 1, n
                     j = site%first(ir) + i - 1
                     IF (layout%g2p_row(j) /= layout%context%mepos(1)) CYCLE
                     row = layout%g2l_row(j)
                     m = site%offset + i
                     metric(m:m + n*(n - 1):n) = metric(m:m + n*(n - 1):n) + &
                                                 kp%wkp*site%coef(ir)*REAL(kp%hubbard_cb%local_data(row, col:col + n - 1), dp)
                  END DO
               END DO
            END ASSOCIATE
         END DO
         IF (use_real_wfn) THEN
            CALL cp_fm_create(kp%hubbard_b, layout)
            CALL cp_fm_create(kp%hubbard_work, layout)
            CALL cp_cfm_to_fm(kp%hubbard_cb, kp%hubbard_b)
         END IF
         CALL cp_fm_struct_release(layout)
         CALL kp%hubbard_gemm%create(LOCAL_GEMM_PU_GPU, timing=.FALSE.)
         RETURN
      END IF
      m = SIZE(state%lowdin_orbitals)
      IF (m == 0) RETURN
      IF (PRESENT(smat)) THEN
         CPASSERT(.NOT. use_real_wfn)
         CALL cp_cfm_get_info(smat, nrow_global=n)
         ALLOCATE (eigenvalues(n))
         CALL cp_cfm_create(evec, smat%matrix_struct)
         CALL cp_cfm_create(work, smat%matrix_struct)
         CALL cp_cfm_release(kp%cshalf)
         CALL cp_cfm_create(kp%cshalf, smat%matrix_struct)
         CALL cp_cfm_to_cfm(smat, work)
         CALL cp_cfm_heevd(work, evec, eigenvalues)
         CPASSERT(ALL(eigenvalues >= 0.0_dp))
         CALL cp_cfm_to_cfm(evec, work)
         CALL cp_cfm_column_scale(work, CMPLX(SQRT(eigenvalues), 0.0_dp, dp))
         CALL parallel_gemm('N', 'C', n, n, n, z_one, work, evec, z_zero, kp%cshalf)
         CALL cp_cfm_release(evec)
         CALL cp_cfm_release(work)
      END IF
      CALL kp%hubbard_gemm%create(LOCAL_GEMM_PU_GPU, timing=.FALSE.)
      IF (use_real_wfn) THEN
         CALL cp_fm_create(kp%hubbard_b, kp%shalf%matrix_struct, ncol=m)
         CALL cp_fm_create(kp%hubbard_work, kp%hubbard_b%matrix_struct)
         DO i = 1, m
            CALL cp_fm_to_fm(kp%shalf, kp%hubbard_b, 1, state%lowdin_orbitals(i), i)
         END DO
         ! The real driver also uses complex storage during its ADIIS/CDIIS handover.
         CALL cp_cfm_create(kp%hubbard_cb, kp%hubbard_b%matrix_struct)
         CALL cp_fm_to_cfm(kp%hubbard_b, mtarget=kp%hubbard_cb)
      ELSE
         CALL cp_cfm_create(kp%hubbard_cb, kp%cshalf%matrix_struct, ncol=m)
         DO i = 1, m
            CALL cp_cfm_to_cfm(kp%cshalf, kp%hubbard_cb, 1, state%lowdin_orbitals(i), i)
         END DO
      END IF
      CALL cp_cfm_create(kp%hubbard_cwork, kp%hubbard_cb%matrix_struct)
      IF (PRESENT(smat)) CALL cp_cfm_release(kp%cshalf)
   END SUBROUTINE plus_u_kp_prepare

! **************************************************************************************************
!> \brief Project the initial density, including atomic guesses and density restarts.
!> \param qs_env Quickstep environment with an initialized real-space density.
!> \param fmwork Global AO matrix workspace from the SCF environment being initialized.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_initial_density(qs_env, fmwork)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fmwork

      INTEGER                                            :: ik, ispin, kplocal, kpmax
      TYPE(cp_cfm_type)                                  :: cpmat
      TYPE(cp_fm_type)                                   :: pmat
      TYPE(dbcsr_p_type), POINTER                        :: density(:, :)
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_operator_context_type)                 :: ctx
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL get_qs_env(qs_env, kpoints=kpoints, rho=rho)
      IF (.NOT. ALLOCATED(kpoints%hubbard_q)) RETURN
      IF (.NOT. kpoints%hubbard_density_ready .AND. SIZE(kpoints%hubbard_q) > 0) THEN
         ! The initial real-space guess defines a finite Fourier series. Subsequent
         ! accepted densities use their full Bloch matrices, never this sparse reconstruction.
         CALL qs_rho_get(rho, rho_ao_kp=density)
         CALL kpoint_operator_context_create(ctx, kpoints, fmwork, SIZE(density, 1))
         kp => kpoints%kp_env(1)
         IF (kpoints%use_real_wfn) THEN
            CALL cp_fm_create(pmat, kp%density_struct)
         ELSE
            CALL cp_cfm_create(cpmat, kp%density_struct)
         END IF
         kplocal = SIZE(kpoints%kp_env)
         kpmax = MAXVAL(kpoints%kp_dist(2, :) - kpoints%kp_dist(1, :) + 1)
         kpoints%hubbard_q_new(:, :) = 0.0_dp
         DO ik = 1, kpmax
            DO ispin = 1, SIZE(density, 1)
               IF (kpoints%use_real_wfn) THEN
                  CALL kpoint_operator_get(ctx, ik, ispin, density, fm_re=pmat, matrix_row=ispin)
               ELSE
                  CALL kpoint_operator_get(ctx, ik, ispin, density, cmat=cpmat, matrix_row=ispin)
               END IF
               IF (ik > kplocal) CYCLE
               kp => kpoints%kp_env(ik)
               IF (kpoints%use_real_wfn) THEN
                  CALL plus_u_kp_accumulate(kp, kpoints%hubbard_q_new(:, ispin), pmat=pmat)
               ELSE
                  CALL plus_u_kp_accumulate(kp, kpoints%hubbard_q_new(:, ispin), cpmat=cpmat)
               END IF
            END DO
         END DO
         CALL kpoints%para_env%sum(kpoints%hubbard_q_new)
         CALL kpoint_operator_context_release(ctx)
         CALL cp_fm_release(pmat)
         CALL cp_cfm_release(cpmat)
         kpoints%hubbard_population_ready = .TRUE.
      END IF
      CALL plus_u_kp_population(kpoints, alpha=1.0_dp)
   END SUBROUTINE plus_u_kp_initial_density

! **************************************************************************************************
!> \brief Cache the current occupations, optionally measure their residual and accept or mix them.
!> \param kpoints Optional k-point state; absent or inactive Hubbard state is a no-op.
!> \param delta Include the unmixed occupation residual in this convergence measure.
!> \param alpha Weight of the current occupations in the accepted state; absent leaves it unchanged.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_population(kpoints, delta, alpha)
      TYPE(kpoint_type), OPTIONAL, POINTER               :: kpoints
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: delta
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: alpha

      IF (.NOT. PRESENT(kpoints)) RETURN
      IF (.NOT. ASSOCIATED(kpoints)) RETURN
      IF (.NOT. ALLOCATED(kpoints%hubbard_q)) RETURN
      IF (.NOT. kpoints%hubbard_population_ready) THEN
         IF (SIZE(kpoints%hubbard_q) > 0) THEN
            CPASSERT(kpoints%hubbard_density_ready)
            CALL plus_u_kp_project(kpoints, kpoints%hubbard_q_new)
         END IF
         kpoints%hubbard_population_ready = .TRUE.
      END IF
      IF (PRESENT(delta)) delta = MAX(delta, MAXVAL(ABS(kpoints%hubbard_q_new - kpoints%hubbard_q)))
      IF (PRESENT(alpha)) THEN
         IF (alpha == 1.0_dp) THEN
            kpoints%hubbard_q(:, :) = kpoints%hubbard_q_new
         ELSE IF (alpha /= 0.0_dp) THEN
            kpoints%hubbard_q(:, :) = (1.0_dp - alpha)*kpoints%hubbard_q + alpha*kpoints%hubbard_q_new
         END IF
      END IF
   END SUBROUTINE plus_u_kp_population

! **************************************************************************************************
!> \brief Project and reduce a Bloch density with one accumulator and matrix workspace per worker.
!> \param kpoints Selected overlap columns and parallel distribution.
!> \param q Weighted occupations; does not change the ground-state occupation caches.
!> \param density Optional split-complex response; absent uses the current Bloch density.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_project(kpoints, q, density)
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT)             :: q(:, :)
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: density(:, :, :)

      INTEGER                                            :: handle, ik, ispin, kplocal, m, nspin, &
                                                            nworkers, thread
      TYPE(cp_cfm_type), ALLOCATABLE                     :: work(:)
      TYPE(kpoint_env_type), POINTER                     :: kp

      m = SIZE(q, 1)
      IF (m == 0) RETURN
      CALL timeset("plus_u_kp_population", handle)
      nspin = SIZE(q, 2)
      kplocal = SIZE(kpoints%kp_env)
      kp => kpoints%kp_env(1)
      nworkers = 1
!$    IF (kpoints%para_env_kp%num_pe == 1) nworkers = MIN(omp_get_max_threads(), kplocal)
      q(:, :) = 0.0_dp
      IF (PRESENT(density)) THEN
         ALLOCATE (work(nworkers))
         DO thread = 1, nworkers
            CALL cp_cfm_create(work(thread), kp%density_struct)
         END DO
      END IF
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) NUM_THREADS(nworkers) IF(nworkers > 1) &
!$OMP SHARED(kpoints,density,work,nspin,kplocal,nworkers) PRIVATE(ik,ispin,kp,thread) REDUCTION(+:q)
      DO ik = 1, kplocal
         thread = 1
!$       thread = omp_get_thread_num() + 1
         kp => kpoints%kp_env(ik)
         DO ispin = 1, nspin
            IF (PRESENT(density)) THEN
               CALL cp_fm_to_cfm(density(ik, 1, ispin), density(ik, 2, ispin), work(thread))
               CALL plus_u_kp_accumulate(kp, q(:, ispin), cpmat=work(thread))
            ELSE IF (kpoints%use_real_wfn) THEN
               CALL plus_u_kp_accumulate(kp, q(:, ispin), pmat=kp%pmat(ispin))
            ELSE
               CALL plus_u_kp_accumulate(kp, q(:, ispin), cpmat=kp%cpmat(ispin))
            END IF
         END DO
      END DO
!$OMP END PARALLEL DO
      ! Each entry is a local tile contraction: reduce once across groups AND group ranks.
      CALL kpoints%para_env%sum(q)
      IF (ALLOCATED(work)) THEN
         DO thread = 1, nworkers
            CALL cp_cfm_release(work(thread))
         END DO
      END IF
      CALL timestop(handle)
   END SUBROUTINE plus_u_kp_project

! **************************************************************************************************
!> \brief Accumulate weighted on-site blocks of B**H P B, without a full transformed density.
!> \param kp One k point, with a private reusable product workspace.
!> \param q Accumulated local contributions; the caller zeroes and reduces the worker buffers.
!> \param pmat Real Bloch density.
!> \param cpmat Complex Bloch density (exclusive with pmat).
! **************************************************************************************************
   SUBROUTINE plus_u_kp_accumulate(kp, q, pmat, cpmat)
      TYPE(kpoint_env_type), POINTER                     :: kp
      REAL(KIND=dp), INTENT(INOUT)                       :: q(:)
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: pmat
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: cpmat

      INTEGER                                            :: m, n
      LOGICAL                                            :: local

      CPASSERT(PRESENT(pmat) .NEQV. PRESENT(cpmat))
      IF (PRESENT(pmat)) THEN
         CALL cp_fm_get_info(kp%hubbard_b, nrow_global=n, ncol_global=m)
         local = PRODUCT(kp%hubbard_b%matrix_struct%context%num_pe) == 1
         IF (local) THEN
            CALL kp%hubbard_gemm%gemm('N', 'N', n, m, n, 1.0_dp, pmat%local_data, SIZE(pmat%local_data, 1), &
                                      kp%hubbard_b%local_data, SIZE(kp%hubbard_b%local_data, 1), 0.0_dp, &
                                      kp%hubbard_work%local_data, SIZE(kp%hubbard_work%local_data, 1))
         ELSE
            CALL parallel_gemm('N', 'N', n, m, n, 1.0_dp, pmat, kp%hubbard_b, 0.0_dp, kp%hubbard_work)
         END IF
         CALL hubbard_columns(kp, kp%hubbard_b, kp%hubbard_work, q=q)
      ELSE
         CALL cp_cfm_get_info(kp%hubbard_cb, nrow_global=n, ncol_global=m)
         CALL plus_u_kp_gemm('N', 'N', n, m, n, cpmat, kp%hubbard_cb, z_zero, kp%hubbard_cwork, kp%hubbard_gemm)
         CALL hubbard_columns(kp, kp%hubbard_cb, kp%hubbard_cwork, q=q)
      END IF
   END SUBROUTINE plus_u_kp_accumulate

! **************************************************************************************************
!> \brief Add B V B**H before the solver, DIIS residual, or history uses H(k).
!> \param kp One k point, with its private workspace.
!> \param v Selected orbital potentials for the same raw/mixed state as the supplied Hamiltonian.
!> \param rmat Real Hamiltonian.
!> \param cmat Complex Hamiltonian (exclusive with rmat).
! **************************************************************************************************
   SUBROUTINE plus_u_kp_apply(kp, v, rmat, cmat)
      TYPE(kpoint_env_type), INTENT(INOUT)               :: kp
      REAL(KIND=dp), INTENT(IN)                          :: v(:)
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: rmat
      TYPE(cp_cfm_type), INTENT(INOUT), OPTIONAL         :: cmat

      INTEGER                                            :: m, n
      LOGICAL                                            :: local

      IF (SIZE(v) == 0) RETURN
      IF (ALL(v == 0.0_dp)) RETURN
      CPASSERT(PRESENT(rmat) .NEQV. PRESENT(cmat))
      IF (PRESENT(rmat)) THEN
         CALL cp_fm_get_info(kp%hubbard_b, nrow_global=n, ncol_global=m)
         CALL hubbard_columns(kp, kp%hubbard_b, kp%hubbard_work, v=v)
         local = PRODUCT(kp%hubbard_b%matrix_struct%context%num_pe) == 1
         IF (local) THEN
            CALL kp%hubbard_gemm%gemm('N', 'T', n, n, m, 1.0_dp, &
                                      kp%hubbard_work%local_data, SIZE(kp%hubbard_work%local_data, 1), &
                                      kp%hubbard_b%local_data, SIZE(kp%hubbard_b%local_data, 1), 1.0_dp, &
                                      rmat%local_data, SIZE(rmat%local_data, 1))
         ELSE
            CALL parallel_gemm('N', 'T', n, n, m, 1.0_dp, kp%hubbard_work, kp%hubbard_b, 1.0_dp, rmat)
         END IF
      ELSE
         CALL cp_cfm_get_info(kp%hubbard_cb, nrow_global=n, ncol_global=m)
         CALL hubbard_columns(kp, kp%hubbard_cb, kp%hubbard_cwork, v=v)
         CALL plus_u_kp_gemm('N', 'C', n, n, m, kp%hubbard_cwork, kp%hubbard_cb, z_one, cmat, kp%hubbard_gemm)
      END IF
   END SUBROUTINE plus_u_kp_apply

   #:for label, fm in [('real', 'fm'), ('complex', 'cfm')]
! **************************************************************************************************
!> \brief Accumulate the local part of B**H P B or form B V on the same site-aligned columns.
!> \param kp K point and optional tensorial shell layout.
!> \param b Bloch projectors.
!> \param work P B on input for occupations, B V on output for the potential.
!> \param q Packed on-site occupation blocks (one element per orbital for Lowdin).
!> \param v Potential blocks in the same column-major order.
! **************************************************************************************************
      SUBROUTINE hubbard_columns_${label}$ (kp, b, work, q, v)
         TYPE(kpoint_env_type), INTENT(IN)                  :: kp
         TYPE(cp_${fm}$_type), INTENT(IN)                   :: b, work
         REAL(dp), INTENT(INOUT), OPTIONAL                  :: q(:)
         REAL(dp), INTENT(IN), OPTIONAL                     :: v(:)

         INTEGER                                            :: col, first, i, ia, j, m, n, nc, nr, &
                                                               offset
         INTEGER, POINTER                                   :: columns(:)

         CALL cp_${fm}$_get_info(b, nrow_local=nr, ncol_local=nc, col_indices=columns)
         DO j = 1, nc
            col = columns(j)
            first = j
            offset = col - 1
            n = 1
            IF (ASSOCIATED(kp%shells)) THEN
               ia = (col - 1)/kp%shell_width + 1
               m = MOD(col - 1, kp%shell_width)
               n = kp%shells(ia)%n
               IF (m >= n) THEN
                  IF (PRESENT(v)) work%local_data(:nr, j) = 0.0_dp
                  CYCLE
               END IF
               first = j - m
               offset = kp%shells(ia)%offset + m*n
            END IF
            IF (PRESENT(q)) THEN
               ! On a time-reversal pair the two complex contractions are conjugates.
               DO i = 1, n
                  q(offset + i) = q(offset + i) + kp%wkp*REAL(DOT_PRODUCT(b%local_data(:nr, first + i - 1), &
                                                                          work%local_data(:nr, j)), dp)
               END DO
            ELSE
               work%local_data(:nr, j) = v(offset + 1)*b%local_data(:nr, first)
               DO i = 2, n
                  work%local_data(:nr, j) = work%local_data(:nr, j) + v(offset + i)*b%local_data(:nr, first + i - 1)
               END DO
            END IF
         END DO
      END SUBROUTINE hubbard_columns_${label}$
   #:endfor

! **************************************************************************************************
!> \brief Add B V B**H C to the complex orbital gradient using two rectangular matrix products.
!> \param kp K point owning the selected overlap columns and a private GEMM context.
!> \param v On-site potential, without k weights or occupations (applied by the caller).
!> \param coeff Active complex orbitals.
!> \param hc H*C, updated in place.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_apply_mo(kp, v, coeff, hc)
      TYPE(kpoint_env_type), POINTER                     :: kp
      REAL(KIND=dp), INTENT(IN)                          :: v(:)
      TYPE(cp_cfm_type), INTENT(IN)                      :: coeff
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: hc

      INTEGER                                            :: m, n, nmo
      TYPE(cp_cfm_type)                                  :: projected

      IF (ALL(v == 0.0_dp)) RETURN
      CALL cp_cfm_get_info(kp%hubbard_cb, nrow_global=n, ncol_global=m)
      CALL cp_cfm_get_info(coeff, ncol_global=nmo)
      CALL cp_cfm_create(projected, coeff%matrix_struct, nrow=m)
      CALL plus_u_kp_gemm('C', 'N', m, nmo, n, kp%hubbard_cb, coeff, z_zero, projected, kp%hubbard_gemm)
      CALL hubbard_columns(kp, kp%hubbard_cb, kp%hubbard_cwork, v=v)
      CALL plus_u_kp_gemm('N', 'N', n, nmo, m, kp%hubbard_cwork, projected, z_one, hc, kp%hubbard_gemm)
      CALL cp_cfm_release(projected)
   END SUBROUTINE plus_u_kp_apply_mo

! **************************************************************************************************
!> \brief Project a Bloch density response and return its orbital potential response, including +J.
!> \param qs_env Quickstep environment with Bloch projectors and current U/J.
!> \param density Unweighted split-complex Bloch density response (local k point, component, spin).
!> \param response Globally summed on-site potential response; ground-state caches are preserved.
!> \param occupations On-site occupations of density, from which response is computed.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_kernel(qs_env, density, response, occupations)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: density(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: response(:, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: occupations(:, :)

      INTEGER                                            :: hi, i, iatom, ikind, ispin, lo, m, n, &
                                                            nspin
      INTEGER, ALLOCATABLE                               :: last(:)
      REAL(KIND=dp)                                      :: j, u
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL get_qs_env(qs_env, kpoints=kpoints, particle_set=particles, qs_kind_set=qs_kinds)
      m = SIZE(kpoints%hubbard_q, 1)
      nspin = SIZE(density, 3)
      ALLOCATE (response(m, nspin))
      response(:, :) = 0.0_dp
      IF (m == 0) RETURN
      CALL plus_u_kp_project(kpoints, response, density)
      IF (PRESENT(occupations)) occupations(:, :) = response(:, :)
      IF (ALLOCATED(kpoints%shells)) THEN
         DO i = 1, SIZE(kpoints%shells)
            ASSOCIATE (site => kpoints%shells(i))
               CALL get_qs_kind(qs_kinds(site%kind), u_minus_j=u, hund_j=j)
               n = site%n
               lo = site%offset + 1
               hi = site%offset + n*n
               response(lo:hi, :) = 0.5_dp*REAL(nspin, dp)*(j*response(lo:hi, nspin:1:-1) - u*response(lo:hi, :))
               DO ispin = 1, nspin
                  ! Differentiate the occupation-dependent potential at fixed projector metric.
                  response(lo:hi, ispin) = RESHAPE(TRANSPOSE(MATMUL(site%inverse, &
                                                             MATMUL(RESHAPE(response(lo:hi, ispin), [n, n]), site%inverse))), [n*n])
               END DO
            END ASSOCIATE
         END DO
         RETURN
      END IF
      ALLOCATE (last(SIZE(particles)))
      CALL get_particle_set(particles, qs_kinds, last_sgf=last)
      iatom = 1
      DO i = 1, m
         DO WHILE (kpoints%lowdin_orbitals(i) > last(iatom))
            iatom = iatom + 1
         END DO
         CALL get_atomic_kind(particles(iatom)%atomic_kind, kind_number=ikind)
         CALL get_qs_kind(qs_kinds(ikind), u_minus_j=u, hund_j=j)
         response(i, :) = 0.5_dp*REAL(nspin, dp)*(j*response(i, nspin:1:-1) - u*response(i, :))
      END DO
   END SUBROUTINE plus_u_kp_kernel

! **************************************************************************************************
!> \brief Add -dE_U/dS(k) to W(k), before its ordinary inverse Fourier transform.
!>        The existing overlap derivatives contract the corrected W with atomic and cell displacements.
!>        k-point weights belong to the Fourier transform and are not applied here.
!>        The optional arguments replace the Bloch density, occupations, on-site potential and W(k)
!>        of the SCF, e.g. for the response of an energy that is not variational (DFT%SOC).
!> \param kpoints Final Bloch densities, projector data and on-site potentials.
!> \param density Split-complex Bloch density (local k point, component, spin) instead of P(k).
!> \param occupations On-site occupations of density, instead of those of the SCF.
!> \param potential On-site potential, instead of the one of the SCF.
!> \param w_matrix Split-complex Bloch matrix (local k point, component, spin) updated instead of W(k).
! **************************************************************************************************
   SUBROUTINE plus_u_kp_forces(kpoints, density, occupations, potential, w_matrix)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_fm_type), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: density
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL, TARGET                                :: occupations, potential
      TYPE(cp_fm_type), DIMENSION(:, :, :), &
         INTENT(INOUT), OPTIONAL                         :: w_matrix

      INTEGER                                            :: handle, ik, ispin, iw, nworkers, thread
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: q, v
      TYPE(cp_cfm_type), ALLOCATABLE                     :: work(:, :)
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(local_gemm_ctxt_type), ALLOCATABLE            :: gemm(:)

      q => kpoints%hubbard_q
      IF (PRESENT(occupations)) q => occupations
      v => kpoints%hubbard_v
      IF (PRESENT(potential)) v => potential
      IF (SIZE(v) == 0) RETURN
      IF (ALL(v == 0.0_dp)) RETURN
      CALL timeset("plus_u_kp_forces", handle)
      nworkers = 1
!$    IF (kpoints%para_env_kp%num_pe == 1) &
!$       nworkers = MIN(omp_get_max_threads(), SIZE(kpoints%kp_env)*SIZE(v, 2))
      ALLOCATE (work(3, nworkers), gemm(nworkers))
      kp => kpoints%kp_env(1)
      DO thread = 1, nworkers
         DO iw = 1, 2
            CALL cp_cfm_create(work(iw, thread), kp%density_struct)
         END DO
         CALL cp_cfm_create(work(3, thread), kp%hubbard_cb%matrix_struct)
         CALL gemm(thread)%create(LOCAL_GEMM_PU_GPU, timing=.FALSE.)
      END DO
!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) SCHEDULE(DYNAMIC, 1) NUM_THREADS(nworkers) IF(nworkers > 1) &
!$OMP SHARED(kpoints,work,gemm,nworkers,q,v,density,w_matrix) PRIVATE(ik,ispin,thread)
      DO ispin = 1, SIZE(v, 2)
         DO ik = 1, SIZE(kpoints%kp_env)
            thread = 1
!$          thread = omp_get_thread_num() + 1
            CALL plus_u_kp_force_matrix(kpoints, ik, ispin, q(:, ispin), v(:, ispin), &
                                        work(:, thread), gemm(thread), density, w_matrix)
         END DO
      END DO
!$OMP END PARALLEL DO
      DO thread = 1, nworkers
         CALL gemm(thread)%destroy()
         DO iw = 1, 3
            CALL cp_cfm_release(work(iw, thread))
         END DO
      END DO
      CALL timestop(handle)
   END SUBROUTINE plus_u_kp_forces

! **************************************************************************************************
!> \brief One spin/k-point's Hermitian overlap derivative, factoring through the selected AO columns.
!> \param state Projector definition and Bloch matrices.
!> \param ik Local k point.
!> \param ispin Spin channel.
!> \param q Packed on-site occupations of pmat for this spin.
!> \param v Packed on-site potential for this spin.
!> \param density Optional split-complex response replacing P(k).
!> \param w_matrix Optional split-complex output replacing W(k).
!> \param work Two square matrices and selected-column scratch, private to this worker.
!> \param gemm Private local GEMM context; concurrent spins must not share the k-point context.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_force_matrix(state, ik, ispin, q, v, work, gemm, density, w_matrix)
      TYPE(kpoint_type), INTENT(IN)                      :: state
      INTEGER, INTENT(IN)                                :: ik, ispin
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: q, v
      TYPE(cp_cfm_type), INTENT(INOUT), TARGET           :: work(3)
      TYPE(local_gemm_ctxt_type), INTENT(INOUT)          :: gemm
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: density(:, :, :)
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: w_matrix(:, :, :)

      COMPLEX(KIND=dp)                                   :: value
      INTEGER                                            :: i, j, m, n, nc, nr
      INTEGER, POINTER                                   :: columns(:), rows(:)
      LOGICAL                                            :: local
      TYPE(cp_cfm_type), POINTER                         :: pmat
      TYPE(kpoint_env_type), POINTER                     :: kp

      IF (ALL(v == 0.0_dp)) RETURN
      kp => state%kp_env(ik)
      CALL cp_cfm_get_info(work(1), nrow_global=n, nrow_local=nr, ncol_local=nc, &
                           row_indices=rows, col_indices=columns)
      local = PRODUCT(work(1)%matrix_struct%context%num_pe) == 1
      pmat => work(1)
      IF (PRESENT(density)) THEN
         CALL cp_fm_to_cfm(density(ik, 1, ispin), density(ik, 2, ispin), work(1))
      ELSE IF (state%use_real_wfn) THEN
         CALL cp_fm_to_cfm(kp%pmat(ispin), mtarget=work(1))
      ELSE
         pmat => kp%cpmat(ispin)
      END IF
      IF (ASSOCIATED(kp%shells)) THEN
         CALL tensorial_kp_overlap_gradient(kp, q, v, pmat, work(2), work(3), gemm)
      ELSE
         CPASSERT(ALLOCATED(kp%lowdin_sqrt))
         CPASSERT(ASSOCIATED(kp%lowdin_evec%local_data))
         m = SIZE(state%lowdin_orbitals)
         ! The adjoint of the overlap square root divides by sqrt(s_i) + sqrt(s_j) in its eigenbasis.
         ! U**H * P * A * V * U = (U**H * P * B) * diag(v) * U(orbitals,:).
         ! Keep these products thin: only the final backtransform needs square GEMMs.
         CALL plus_u_kp_gemm('N', 'N', n, m, n, pmat, kp%hubbard_cb, z_zero, work(2), gemm)
         CALL plus_u_kp_gemm('C', 'N', n, m, n, kp%lowdin_evec, work(2), z_zero, work(1), gemm)
         DO j = 1, nc
            IF (columns(j) <= m) work(1)%local_data(:nr, j) = v(columns(j))*work(1)%local_data(:nr, j)
         END DO
         IF (local) THEN
            DO j = 1, m
               work(3)%local_data(:n, j) = CONJG(kp%lowdin_evec%local_data(state%lowdin_orbitals(j), :n))
            END DO
         ELSE
            CALL cp_cfm_transpose(kp%lowdin_evec, 'C', work(2))
            DO j = 1, m
               CALL cp_cfm_to_cfm(work(2), work(3), 1, state%lowdin_orbitals(j), j)
            END DO
         END IF
         CALL plus_u_kp_gemm('N', 'C', n, n, m, work(1), work(3), z_zero, work(2), gemm)
         ! Eigenvalue sums remain regular for equal or nearly equal overlap eigenvalues.
         DO j = 1, nc
            DO i = 1, nr
               work(2)%local_data(i, j) = work(2)%local_data(i, j)/ &
                                          (kp%lowdin_sqrt(rows(i)) + kp%lowdin_sqrt(columns(j)))
            END DO
         END DO
         CALL plus_u_kp_gemm('N', 'N', n, n, n, kp%lowdin_evec, work(2), z_zero, work(1), gemm)
         CALL plus_u_kp_gemm('N', 'C', n, n, n, work(1), kp%lowdin_evec, z_zero, work(2), gemm)
      END IF
      IF (.NOT. local) CALL cp_cfm_transpose(work(2), 'C', work(1))
      DO j = 1, nc
         DO i = 1, nr
            IF (local) THEN
               value = work(2)%local_data(i, j) + CONJG(work(2)%local_data(j, i))
            ELSE
               value = work(2)%local_data(i, j) + work(1)%local_data(i, j)
            END IF
            IF (PRESENT(w_matrix)) THEN
               w_matrix(ik, 1, ispin)%local_data(i, j) = w_matrix(ik, 1, ispin)%local_data(i, j) - REAL(value, dp)
               w_matrix(ik, 2, ispin)%local_data(i, j) = w_matrix(ik, 2, ispin)%local_data(i, j) - AIMAG(value)
            ELSE IF (state%use_real_wfn) THEN
               kp%wmat(ispin)%local_data(i, j) = kp%wmat(ispin)%local_data(i, j) - REAL(value, dp)
            ELSE
               kp%cwmat(ispin)%local_data(i, j) = kp%cwmat(ispin)%local_data(i, j) - value
            END IF
         END DO
      END DO
   END SUBROUTINE plus_u_kp_force_matrix

! **************************************************************************************************
!> \brief One half of dE/dS(k), from B = S(k) C and the inverse subspace metric.
!>        For D = sum_k w B**H P B, O = sum_k w C**H B, N = D O**(-1) and V = dE/dD,
!>        G = (P B V - C N**T V / 2) C**H. The caller subtracts G + G**H from W(k).
!> \param kp Bloch projectors and their site-aligned distribution.
!> \param d Packed covariant occupations for one spin.
!> \param v Packed on-site potential for the same spin.
!> \param pmat Bloch density.
!> \param gradient G on return.
!> \param product Projector workspace.
!> \param gemm Private worker GEMM context.
! **************************************************************************************************
   SUBROUTINE tensorial_kp_overlap_gradient(kp, d, v, pmat, gradient, product, gemm)
      TYPE(kpoint_env_type), INTENT(IN)                  :: kp
      REAL(dp), INTENT(IN)                               :: d(:), v(:)
      TYPE(cp_cfm_type), INTENT(IN)                      :: pmat
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: gradient, product
      TYPE(local_gemm_ctxt_type), INTENT(INOUT)          :: gemm

      COMPLEX(dp), ALLOCATABLE                           :: scale(:)
      INTEGER                                            :: col, first, i, ia, ir, j, lo, m, n, nao, &
                                                            nr, row
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      layout => kp%hubbard_cb%matrix_struct
      CALL cp_cfm_get_info(kp%hubbard_cb, nrow_global=nao, ncol_global=m, nrow_local=nr)
      CALL plus_u_kp_gemm('N', 'N', nao, m, nao, pmat, kp%hubbard_cb, z_zero, product, gemm)
      gradient%local_data = z_zero
      ALLOCATE (SCALE(nao), source=z_zero)
      DO ia = 1, SIZE(kp%shells)
         ASSOCIATE (site => kp%shells(ia))
            n = site%n
            lo = site%offset + 1
            first = (ia - 1)*kp%shell_width + 1
            IF (layout%g2p_col(first) == layout%context%mepos(2)) THEN
               BLOCK
                  REAL(dp) :: metric_term(n, n)

                  metric_term = 0.5_dp*TRANSPOSE(MATMUL(RESHAPE(d(lo:lo + n*n - 1), [n, n]), site%inverse))
                  col = layout%g2l_col(first)
                  DO ir = 1, SIZE(site%coef)
                     DO i = 1, n
                        j = site%first(ir) + i - 1
                        IF (layout%g2p_row(j) /= layout%context%mepos(1)) CYCLE
                        row = layout%g2l_row(j)
                        product%local_data(row, col:col + n - 1) = product%local_data(row, col:col + n - 1) - &
                                                                   site%coef(ir)*metric_term(i, :)
                     END DO
                  END DO
                  ! Right-multiply the complete site block in place, retaining one AO-by-projector workspace.
                  product%local_data(:nr, col:col + n - 1) = MATMUL(product%local_data(:nr, col:col + n - 1), &
                                                                    RESHAPE(v(lo:lo + n*n - 1), [n, n]))
               END BLOCK
            END IF
            ! C is atom-local. Scatter its radial shells instead of multiplying by a dense C**H.
            DO ir = 1, SIZE(site%coef)
               j = site%first(ir)
               CALL cp_cfm_to_cfm(product, gradient, n, first, j)
               SCALE(j:j + n - 1) = CMPLX(site%coef(ir), 0.0_dp, dp)
            END DO
         END ASSOCIATE
      END DO
      CALL cp_cfm_column_scale(gradient, scale)
   END SUBROUTINE tensorial_kp_overlap_gradient

! **************************************************************************************************
!> \brief C = op(A)*op(B) + beta*C, with a private local context or collective parallel GEMM.
!> \param ta Left transpose flag.
!> \param tb Right transpose flag.
!> \param nrow Output rows.
!> \param ncol Output columns.
!> \param inner Contraction dimension; may use only the selected columns of a square workspace.
!> \param a Left operand.
!> \param b Right operand.
!> \param beta Scale of the existing output.
!> \param c Output, distinct from both inputs.
!> \param gemm Context owned by the current k-point or force worker.
! **************************************************************************************************
   SUBROUTINE plus_u_kp_gemm(ta, tb, nrow, ncol, inner, a, b, beta, c, gemm)
      CHARACTER, INTENT(IN)                              :: ta, tb
      INTEGER, INTENT(IN)                                :: nrow, ncol, inner
      TYPE(cp_cfm_type), INTENT(IN)                      :: a, b
      COMPLEX(KIND=dp), INTENT(IN)                       :: beta
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: c
      TYPE(local_gemm_ctxt_type), INTENT(INOUT)          :: gemm

      IF (PRODUCT(c%matrix_struct%context%num_pe) == 1) THEN
         CALL gemm%gemm(ta, tb, nrow, ncol, inner, z_one, &
                        a%local_data, SIZE(a%local_data, 1), b%local_data, SIZE(b%local_data, 1), &
                        beta, c%local_data, SIZE(c%local_data, 1))
      ELSE
         CALL parallel_gemm(ta, tb, nrow, ncol, inner, z_one, a, b, beta, c)
      END IF
   END SUBROUTINE plus_u_kp_gemm

! **************************************************************************************************
!> \brief         Add a DFT+U contribution to the Hamiltonian matrix\n
!>                using a method based on the Mulliken population analysis
!>                \f[q_{\mu\nu} = \frac{1}{2} (P_{\mu\nu} S_{\nu\mu} +
!>                                             S_{\mu\nu} P_{\nu\mu})\f]
!>                where \b P and \b S are the density and the
!>                overlap matrix, respectively.
!> \param[in]     qs_env Quickstep environment
!> \param orthonormal_basis ...
!> \param[in,out] matrix_h Hamiltonian matrices for each spin
!> \param[in,out] matrix_w Energy weighted density matrices for each spin: gets -∂E^U/∂S_μν
!>                = -V_μν P_μν on the on-site blocks of all cell images, whose overlap
!>                depends on the cell
!> \param should_output ...
!> \param output_unit ...
!> \param print_level ...
!> \date          03.07.2008
!> \par
!>  \f{eqnarray*}{
!>   E^{\rm DFT+U} & = & E^{\rm DFT} + E^{\rm U}\\\
!>                 & = & E^{\rm DFT} + \frac{1}{2}\sum_A(U_A - J_A)(Tr(q_A) - Tr(q^2_A))\\[1ex]
!>   V_{\mu\nu}^{\rm DFT+U} & = & V_{\mu\nu}^{\rm DFT} + V_{\mu\nu}^{\rm U}\\\
!>                          & = & \frac{\partial E^{\rm DFT}}
!>                                     {\partial P_{\mu\nu}} +
!>                                \frac{\partial E^{\rm U}}
!>                                     {\partial P_{\mu\nu}}\\\
!>                          & = & H_{\mu\nu} + \sum_A
!>                                \frac{\partial E^{\rm U}}{\partial q_A}
!>                                \frac{\partial q_A}{\partial P_{\mu\nu}}\\\
!>  \f}
!> \author        Matthias Krack (MK)
!> \version       1.0
! **************************************************************************************************
   SUBROUTINE mulliken(qs_env, orthonormal_basis, matrix_h, matrix_w, should_output, &
                       output_unit, print_level)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: orthonormal_basis
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_h, matrix_w
      LOGICAL, INTENT(IN)                                :: should_output
      INTEGER, INTENT(IN)                                :: output_unit, print_level

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'mulliken'

      CHARACTER(LEN=10)                                  :: spin_info
      CHARACTER(LEN=6), ALLOCATABLE, DIMENSION(:)        :: symbol
      CHARACTER(LEN=default_string_length)               :: atomic_kind_name
      INTEGER :: atom_a, handle, i, i0, iatom, ic, ikind, iorb, isb, iset, isgf, ishell, ispin, j, &
                 jsb, jset, jsgf, jshell, lu, m, max_scf, n, natom, natom_of_kind, nimg, nkind, norb, nsb, &
                 nsbsize, nset, nsgf_kind, nspin
      INTEGER, DIMENSION(1)                              :: iloc
      INTEGER, DIMENSION(:), POINTER                     :: atom_list, nshell, orbitals
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf, l, last_sgf
      LOGICAL                                            :: debug, dft_plus_u_atom, found, &
                                                            just_energy, occupation_enforced, smear
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: is_plus_u_kind, orb_occ
      REAL(KIND=dp)                                      :: eps_scf, eps_u_ramping, fspin, occ, trq, &
                                                            trq2, u_minus_j, u_minus_j_target, &
                                                            u_ramping
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: q_eigval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: q_eigvec, q_matrix, q_work
      REAL(KIND=dp), DIMENSION(:), POINTER               :: nelec
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: h_block, p_block, q_block, s_block, &
                                                            v_block, w_block
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(atomic_kind_type), POINTER                    :: kind_a
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_p, matrix_s
      TYPE(dbcsr_type), POINTER                          :: sm_h, sm_p, sm_q, sm_s, sm_v
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      debug = .FALSE. ! Set to .TRUE. to print debug information

      NULLIFY (atom_list)
      NULLIFY (atomic_kind_set)
      NULLIFY (qs_kind_set)
      NULLIFY (dft_control)
      NULLIFY (energy)
      NULLIFY (first_sgf)
      NULLIFY (h_block)
      NULLIFY (matrix_p)
      NULLIFY (matrix_s)
      NULLIFY (l)
      NULLIFY (last_sgf)
      NULLIFY (nelec)
      NULLIFY (nshell)
      NULLIFY (orb_basis_set)
      NULLIFY (p_block)
      NULLIFY (particle_set)
      NULLIFY (q_block)
      NULLIFY (rho)
      NULLIFY (s_block)
      NULLIFY (orbitals)
      NULLIFY (sm_h)
      NULLIFY (sm_p)
      NULLIFY (sm_q)
      NULLIFY (sm_s)
      NULLIFY (sm_v)
      NULLIFY (v_block)
      NULLIFY (w_block)
      NULLIFY (para_env)

      smear = .FALSE.
      max_scf = -1
      eps_scf = 1.0E30_dp
      occupation_enforced = .FALSE.

      CALL get_qs_env(qs_env=qs_env, &
                      atomic_kind_set=atomic_kind_set, &
                      qs_kind_set=qs_kind_set, &
                      dft_control=dft_control, &
                      energy=energy, &
                      particle_set=particle_set, &
                      rho=rho, &
                      para_env=para_env)

      CPASSERT(ASSOCIATED(atomic_kind_set))
      CPASSERT(ASSOCIATED(dft_control))
      CPASSERT(ASSOCIATED(energy))
      CPASSERT(ASSOCIATED(particle_set))
      CPASSERT(ASSOCIATED(rho))

      IF (orthonormal_basis) THEN
         NULLIFY (sm_s)
      ELSE
         ! Get overlap matrix in sparse format
         CALL get_qs_env(qs_env=qs_env, &
                         matrix_s_kp=matrix_s)
         CPASSERT(ASSOCIATED(matrix_s))
      END IF
      nimg = dft_control%nimages

      ! Get density matrices in sparse format

      CALL qs_rho_get(rho, rho_ao_kp=matrix_p)

      energy%dft_plus_u = 0.0_dp

      nspin = dft_control%nspins

      IF (nspin == 2) THEN
         fspin = 1.0_dp
      ELSE
         fspin = 0.5_dp
      END IF

      ! Get the total number of atoms, contracted spherical Gaussian basis
      ! functions, and atomic kinds

      CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, &
                               natom=natom)

      nkind = SIZE(atomic_kind_set)

      ALLOCATE (is_plus_u_kind(nkind))
      is_plus_u_kind(:) = .FALSE.

      just_energy = .NOT. (PRESENT(matrix_h) .OR. PRESENT(matrix_w))

      ! Loop over all spins
      DO ispin = 1, nspin

         ! Loop over cell images
         DO ic = 1, nimg
            IF (.NOT. orthonormal_basis) THEN
               sm_s => matrix_s(1, ic)%matrix
            END IF

            IF (PRESENT(matrix_h)) THEN
               ! Hamiltonian matrix for spin ispin in sparse format
               sm_h => matrix_h(ispin, ic)%matrix
            ELSE
               NULLIFY (sm_h)
            END IF

            ! Get density matrix for spin ispin in sparse format

            sm_p => matrix_p(ispin, ic)%matrix

            IF (.NOT. ASSOCIATED(sm_q)) THEN
               ALLOCATE (sm_q)
               CALL dbcsr_get_block_diag(sm_p, sm_q)
            END IF
            CALL dbcsr_set(sm_q, 0.0_dp)

            IF (.NOT. ASSOCIATED(sm_v)) THEN
               ALLOCATE (sm_v)
               CALL dbcsr_get_block_diag(sm_p, sm_v)
            END IF
            CALL dbcsr_set(sm_v, 0.0_dp)

            DO iatom = 1, natom

               CALL dbcsr_get_block_p(matrix=sm_p, &
                                      row=iatom, &
                                      col=iatom, &
                                      block=p_block, &
                                      found=found)

               IF (.NOT. ASSOCIATED(p_block)) CYCLE

               CALL dbcsr_get_block_p(matrix=sm_q, &
                                      row=iatom, &
                                      col=iatom, &
                                      block=q_block, &
                                      found=found)
               CPASSERT(ASSOCIATED(q_block))

               IF (orthonormal_basis) THEN
                  ! S is the unit matrix
                  DO isgf = 1, SIZE(q_block, 1)
                     q_block(isgf, isgf) = p_block(isgf, isgf)
                  END DO
               ELSE
                  CALL dbcsr_get_block_p(matrix=sm_s, &
                                         row=iatom, &
                                         col=iatom, &
                                         block=s_block, &
                                         found=found)
                  CPASSERT(ASSOCIATED(s_block))
                  ! Exploit that P and S are symmetric
                  DO jsgf = 1, SIZE(p_block, 2)
                     DO isgf = 1, SIZE(p_block, 1)
                        q_block(isgf, jsgf) = p_block(isgf, jsgf)*s_block(isgf, jsgf)
                     END DO
                  END DO
               END IF ! orthonormal basis set

            END DO ! next atom "iatom"

            ! E[DFT+U] = E[DFT] + E[U]
            !          = E[DFT] + (U - J)*(Tr(q) - Tr(q*q))/2

            ! V(i,j)[DFT+U] = V(i,j)[DFT] + V(i,j)[U]
            !               = dE[DFT]/dP(i,j) + dE[U]/dP(i,j)
            !               = dE[DFT]/dP(i,j) + (dE(U)/dq)*(dq/dP(i,j))

            ! Loop over all atomic kinds

            DO ikind = 1, nkind

               ! Load the required atomic kind data
               CALL get_atomic_kind(atomic_kind_set(ikind), &
                                    atom_list=atom_list, &
                                    name=atomic_kind_name, &
                                    natom=natom_of_kind)

               CALL get_qs_kind(qs_kind_set(ikind), &
                                dft_plus_u_atom=dft_plus_u_atom, &
                                l_of_dft_plus_u=lu, &
                                nsgf=nsgf_kind, &
                                basis_set=orb_basis_set, &
                                u_minus_j=u_minus_j, &
                                u_minus_j_target=u_minus_j_target, &
                                u_ramping=u_ramping, &
                                eps_u_ramping=eps_u_ramping, &
                                nelec=nelec, &
                                orbitals=orbitals, &
                                eps_scf=eps_scf, &
                                max_scf=max_scf, &
                                smear=smear)

               ! Check, if the atoms of this atomic kind need a DFT+U correction
               IF (.NOT. ASSOCIATED(orb_basis_set)) CYCLE
               IF (.NOT. dft_plus_u_atom) CYCLE
               IF (lu < 0) CYCLE

               ! Apply U ramping if requested
               IF ((ispin == 1) .AND. (u_ramping > 0.0_dp)) THEN
                  IF (qs_env%scf_env%iter_delta <= eps_u_ramping) THEN
                     u_minus_j = MIN(u_minus_j + u_ramping, u_minus_j_target)
                     CALL set_qs_kind(qs_kind_set(ikind), u_minus_j=u_minus_j)
                  END IF
                  IF (should_output .AND. (output_unit > 0)) THEN
                     WRITE (UNIT=output_unit, FMT="(T3,A,3X,A,F0.3,A)") &
                        "Kind name: "//TRIM(ADJUSTL(atomic_kind_name)), &
                        "U(eff) = ", u_minus_j*evolt, " eV"
                  END IF
               END IF

               IF (u_minus_j == 0.0_dp) CYCLE

               is_plus_u_kind(ikind) = .TRUE.

               ! Load the required Gaussian basis set data
               CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                      first_sgf=first_sgf, &
                                      l=l, &
                                      last_sgf=last_sgf, &
                                      nset=nset, &
                                      nshell=nshell)

               ! Count the relevant shell blocks of this atomic kind
               nsb = 0
               DO iset = 1, nset
                  DO ishell = 1, nshell(iset)
                     IF (l(ishell, iset) == lu) nsb = nsb + 1
                  END DO
               END DO

               nsbsize = (2*lu + 1)
               n = nsb*nsbsize

               ALLOCATE (q_matrix(n, n))
               q_matrix(:, :) = 0.0_dp

               ! Print headline if requested
               IF (should_output .AND. (print_level > low_print_level)) THEN
                  IF (output_unit > 0) THEN
                     ALLOCATE (symbol(nsbsize))
                     DO m = -lu, lu
                        symbol(lu + m + 1) = sgf_symbol(0, lu, m)
                     END DO
                     IF (nspin > 1) THEN
                        WRITE (UNIT=spin_info, FMT="(A8,I2)") " of spin", ispin
                     ELSE
                        spin_info = ""
                     END IF
                     WRITE (UNIT=output_unit, FMT="(/,T3,A,I0,A,/,/,T5,A,10(2X,A6))") &
                        "DFT+U occupations"//TRIM(spin_info)//" for the atoms of atomic kind ", ikind, &
                        ": "//TRIM(atomic_kind_name), &
                        "Atom   Shell  ", (ADJUSTR(symbol(i)), i=1, nsbsize), " Trace"
                     DEALLOCATE (symbol)
                  END IF
               END IF

               ! Loop over all atoms of the current atomic kind
               DO iatom = 1, natom_of_kind

                  atom_a = atom_list(iatom)
                  q_matrix(:, :) = 0.0_dp

                  ! Get diagonal block
                  CALL dbcsr_get_block_p(matrix=sm_q, &
                                         row=atom_a, &
                                         col=atom_a, &
                                         block=q_block, &
                                         found=found)

                  ! Calculate energy contribution to E(U)
                  IF (ASSOCIATED(q_block)) THEN
                     i = 0
                     DO iset = 1, nset
                        DO ishell = 1, nshell(iset)
                           IF (l(ishell, iset) /= lu) CYCLE
                           DO isgf = first_sgf(ishell, iset), last_sgf(ishell, iset)
                              i = i + 1
                              j = 0
                              DO jset = 1, nset
                                 DO jshell = 1, nshell(jset)
                                    IF (l(jshell, jset) /= lu) CYCLE
                                    DO jsgf = first_sgf(jshell, jset), last_sgf(jshell, jset)
                                       j = j + 1
                                       q_matrix(i, j) = q_block(isgf, jsgf)
                                    END DO ! next contracted spherical Gaussian function "jsgf"
                                 END DO ! next shell "jshell"
                              END DO ! next shell set "jset"
                           END DO ! next contracted spherical Gaussian function "isgf"
                        END DO ! next shell "ishell"
                     END DO ! next shell set "iset"

                     ! Perform the requested manipulations of the (initial) orbital occupations
                     IF (ASSOCIATED(orbitals)) THEN
                        IF ((qs_env%scf_env%iter_delta >= eps_scf) .OR. &
                            ((qs_env%scf_env%outer_scf%iter_count == 0) .AND. &
                             (qs_env%scf_env%iter_count <= max_scf))) THEN
                           ALLOCATE (orb_occ(nsbsize))
                           ALLOCATE (q_eigval(n))
                           q_eigval(:) = 0.0_dp
                           ALLOCATE (q_eigvec(n, n))
                           q_eigvec(:, :) = 0.0_dp
                           norb = SIZE(orbitals)
                           CALL jacobi(q_matrix, q_eigval, q_eigvec)
                           q_matrix(:, :) = 0.0_dp
                           IF (nelec(ispin) >= 0.5_dp) THEN
                              trq = nelec(ispin)/SUM(q_eigval(1:n))
                              q_eigval(1:n) = trq*q_eigval(1:n)
                           END IF
                           DO isb = 1, nsb
                              trq = 0.0_dp
                              DO i = (isb - 1)*nsbsize + 1, isb*nsbsize
                                 trq = trq + q_eigval(i)
                              END DO
                              IF (smear) THEN
                                 occ = trq/REAL(norb, KIND=dp)
                              ELSE
                                 occ = 1.0_dp/fspin
                              END IF
                              orb_occ(:) = .FALSE.
                              iloc = MAXLOC(q_eigvec(:, isb*nsbsize))
                              jsb = INT((iloc(1) - 1)/nsbsize) + 1
                              i = 0
                              i0 = (jsb - 1)*nsbsize + 1
                              iorb = -1000
                              DO j = i0, jsb*nsbsize
                                 i = i + 1
                                 IF (i > norb) THEN
                                    DO m = -lu, lu
                                       IF (.NOT. orb_occ(lu + m + 1)) THEN
                                          iorb = i0 + lu + m
                                          orb_occ(lu + m + 1) = .TRUE.
                                       END IF
                                    END DO
                                 ELSE
                                    iorb = i0 + lu + orbitals(i)
                                    orb_occ(lu + orbitals(i) + 1) = .TRUE.
                                 END IF
                                 CPASSERT(iorb /= -1000)
                                 iloc = MAXLOC(q_eigvec(iorb, :))
                                 q_eigval(iloc(1)) = MIN(occ, trq)
                                 q_matrix(:, iloc(1)) = q_eigval(iloc(1))*q_eigvec(:, iloc(1)) ! backtransform left
                                 trq = trq - q_eigval(iloc(1))
                              END DO
                           END DO
                           q_matrix(:, :) = MATMUL(q_matrix, TRANSPOSE(q_eigvec)) ! backtransform right
                           DEALLOCATE (orb_occ)
                           DEALLOCATE (q_eigval)
                           DEALLOCATE (q_eigvec)
                           occupation_enforced = .TRUE.
                        END IF
                     END IF ! orbitals associated

                     trq = 0.0_dp
                     trq2 = 0.0_dp

                     DO i = 1, n
                        trq = trq + q_matrix(i, i)
                        DO j = 1, n
                           trq2 = trq2 + q_matrix(i, j)*q_matrix(j, i)
                        END DO
                     END DO

                     trq = fspin*trq
                     trq2 = fspin*fspin*trq2

                     ! Calculate energy contribution to E(U)
                     energy%dft_plus_u = energy%dft_plus_u + 0.5_dp*u_minus_j*(trq - trq2)/fspin

                     ! Calculate potential V(U) = dE(U)/dq
                     IF (.NOT. just_energy) THEN
                        CALL dbcsr_get_block_p(matrix=sm_v, &
                                               row=atom_a, &
                                               col=atom_a, &
                                               block=v_block, &
                                               found=found)
                        CPASSERT(ASSOCIATED(v_block))

                        i = 0
                        DO iset = 1, nset
                           DO ishell = 1, nshell(iset)
                              IF (l(ishell, iset) /= lu) CYCLE
                              DO isgf = first_sgf(ishell, iset), last_sgf(ishell, iset)
                                 i = i + 1
                                 j = 0
                                 DO jset = 1, nset
                                    DO jshell = 1, nshell(jset)
                                       IF (l(jshell, jset) /= lu) CYCLE
                                       DO jsgf = first_sgf(jshell, jset), last_sgf(jshell, jset)
                                          j = j + 1
                                          IF (isgf == jsgf) THEN
                                             v_block(isgf, isgf) = u_minus_j*(0.5_dp - fspin*q_matrix(i, i))
                                          ELSE
                                             v_block(isgf, jsgf) = -u_minus_j*fspin*q_matrix(j, i)
                                          END IF
                                       END DO ! next contracted spherical Gaussian function "jsgf"
                                    END DO ! next shell "jshell"
                                 END DO ! next shell set "jset"
                              END DO ! next contracted spherical Gaussian function "isgf"
                           END DO ! next shell "ishell"
                        END DO ! next shell set "iset"
                     END IF ! not just energy

                  END IF ! q_block associated

                  ! Consider print requests
                  IF (should_output .AND. (print_level > low_print_level)) THEN
                     CALL para_env%sum(q_matrix)
                     IF (output_unit > 0) THEN
                        ALLOCATE (q_work(nsb, nsbsize))
                        q_work(:, :) = 0.0_dp
                        DO isb = 1, nsb
                           j = 0
                           DO i = (isb - 1)*nsbsize + 1, isb*nsbsize
                              j = j + 1
                              q_work(isb, j) = q_matrix(i, i)
                           END DO
                        END DO
                        DO isb = 1, nsb
                           WRITE (UNIT=output_unit, FMT="(T3,I6,2X,I6,2X,10F8.3)") &
                              atom_a, isb, q_work(isb, :), SUM(q_work(isb, :))
                        END DO
                        WRITE (UNIT=output_unit, FMT="(T12,A,2X,10F8.3)") &
                           "Total", (SUM(q_work(:, i)), i=1, nsbsize), SUM(q_work)
                        WRITE (UNIT=output_unit, FMT="(A)") ""
                        DEALLOCATE (q_work)
                        IF (debug) THEN
                           ! Print the DFT+U occupation matrix
                           WRITE (UNIT=output_unit, FMT="(T9,70I10)") (i, i=1, n)
                           DO i = 1, n
                              WRITE (UNIT=output_unit, FMT="(T3,I6,70F10.6)") i, q_matrix(i, :)
                           END DO
                           ! Print the eigenvalues and eigenvectors of the occupation matrix
                           ALLOCATE (q_eigval(n))
                           q_eigval(:) = 0.0_dp
                           ALLOCATE (q_eigvec(n, n))
                           q_eigvec(:, :) = 0.0_dp
                           CALL jacobi(q_matrix, q_eigval, q_eigvec)
                           WRITE (UNIT=output_unit, FMT="(/,T9,70I10)") (i, i=1, n)
                           WRITE (UNIT=output_unit, FMT="(T9,71F10.6)") (q_eigval(i), i=1, n), &
                              SUM(q_eigval(1:n))
                           DO i = 1, n
                              WRITE (UNIT=output_unit, FMT="(T3,I6,70F10.6)") i, q_eigvec(i, :)
                           END DO
                           DEALLOCATE (q_eigval)
                           DEALLOCATE (q_eigvec)
                        END IF ! debug
                     END IF
                     IF (debug) THEN
                        ! Print the full atomic occupation matrix block
                        ALLOCATE (q_work(nsgf_kind, nsgf_kind))
                        q_work(:, :) = 0.0_dp
                        IF (ASSOCIATED(q_block)) q_work(:, :) = q_block(:, :)
                        CALL para_env%sum(q_work)
                        IF (output_unit > 0) THEN
                           norb = SIZE(q_work, 1)
                           WRITE (UNIT=output_unit, FMT="(/,T9,200I10)") (i, i=1, norb)
                           DO i = 1, norb
                              WRITE (UNIT=output_unit, FMT="(T3,I6,200F10.6)") i, q_work(i, :)
                           END DO
                           ALLOCATE (q_eigval(norb))
                           q_eigval(:) = 0.0_dp
                           ALLOCATE (q_eigvec(norb, norb))
                           q_eigvec(:, :) = 0.0_dp
                           CALL jacobi(q_work, q_eigval, q_eigvec)
                           WRITE (UNIT=output_unit, FMT="(/,T9,200I10)") (i, i=1, norb)
                           WRITE (UNIT=output_unit, FMT="(T9,201F10.6)") (q_eigval(i), i=1, norb), &
                              SUM(q_eigval(1:norb))
                           DO i = 1, norb
                              WRITE (UNIT=output_unit, FMT="(T3,I6,200F10.6)") i, q_eigvec(i, :)
                           END DO
                           DEALLOCATE (q_eigval)
                           DEALLOCATE (q_eigvec)
                        END IF
                        DEALLOCATE (q_work)
                     END IF ! debug
                  END IF ! should output

               END DO ! next atom "iatom" of atomic kind "ikind"

               IF (ALLOCATED(q_matrix)) THEN
                  DEALLOCATE (q_matrix)
               END IF

            END DO ! next atomic kind "ikind"

            ! Add V(i,j)[U] to V(i,j)[DFT]

            IF (ASSOCIATED(sm_h)) THEN
               DO ikind = 1, nkind
                  IF (.NOT. is_plus_u_kind(ikind)) CYCLE

                  kind_a => atomic_kind_set(ikind)
                  CALL get_atomic_kind(atomic_kind=kind_a, &
                                       atom_list=atom_list, &
                                       natom=natom_of_kind)

                  DO iatom = 1, natom_of_kind
                     atom_a = atom_list(iatom)
                     CALL dbcsr_get_block_p(matrix=sm_h, &
                                            row=atom_a, &
                                            col=atom_a, &
                                            block=h_block, &
                                            found=found)

                     IF (.NOT. ASSOCIATED(h_block)) CYCLE

                     CALL dbcsr_get_block_p(matrix=sm_v, &
                                            row=atom_a, &
                                            col=atom_a, &
                                            block=v_block, &
                                            found=found)
                     CPASSERT(ASSOCIATED(v_block))

                     IF (orthonormal_basis) THEN
                        DO isgf = 1, SIZE(h_block, 1)
                           h_block(isgf, isgf) = h_block(isgf, isgf) + v_block(isgf, isgf)
                        END DO
                     ELSE
                        CALL dbcsr_get_block_p(matrix=sm_s, &
                                               row=atom_a, &
                                               col=atom_a, &
                                               block=s_block, &
                                               found=found)
                        CPASSERT(ASSOCIATED(s_block))
                        DO jsgf = 1, SIZE(h_block, 2)
                           DO isgf = 1, SIZE(h_block, 1)
                              h_block(isgf, jsgf) = h_block(isgf, jsgf) + v_block(isgf, jsgf)*s_block(isgf, jsgf)
                           END DO
                        END DO
                     END IF ! orthonormal basis set
                  END DO ! next atom "iatom" of atomic kind "ikind"
               END DO ! Next atomic kind "ikind"
            END IF ! An update of the Hamiltonian matrix is requested

            ! W(i,j) -= dE[U]/dS(i,j) = V(i,j)[U]*P(i,j): the on-site block of an atom and its
            ! periodic image depends on the cell

            IF (PRESENT(matrix_w) .AND. .NOT. orthonormal_basis) THEN
               DO ikind = 1, nkind
                  IF (.NOT. is_plus_u_kind(ikind)) CYCLE
                  CALL get_atomic_kind(atomic_kind=atomic_kind_set(ikind), atom_list=atom_list, &
                                       natom=natom_of_kind)
                  DO iatom = 1, natom_of_kind
                     atom_a = atom_list(iatom)
                     CALL dbcsr_get_block_p(matrix=matrix_w(ispin, ic)%matrix, row=atom_a, &
                                            col=atom_a, block=w_block, found=found)
                     IF (.NOT. ASSOCIATED(w_block)) CYCLE
                     CALL dbcsr_get_block_p(matrix=sm_v, row=atom_a, col=atom_a, block=v_block, &
                                            found=found)
                     CALL dbcsr_get_block_p(matrix=sm_p, row=atom_a, col=atom_a, block=p_block, &
                                            found=found)
                     CPASSERT(ASSOCIATED(v_block) .AND. ASSOCIATED(p_block))
                     w_block(:, :) = w_block(:, :) - v_block(:, :)*p_block(:, :)
                  END DO
               END DO
            END IF
         END DO ! next cell image
      END DO ! next spin "ispin"

      ! Collect the energy contributions from all processes

      CALL para_env%sum(energy%dft_plus_u)

      IF (energy%dft_plus_u < 0.0_dp) THEN
         IF (.NOT. occupation_enforced) THEN
            CALL cp_warn(__LOCATION__, &
                         "DFT+U energy contribution is negative possibly due "// &
                         "to unphysical Mulliken charges!")
         END IF
      END IF

      CALL dbcsr_deallocate_matrix(sm_q)
      CALL dbcsr_deallocate_matrix(sm_v)

      CALL timestop(handle)

   END SUBROUTINE mulliken

! **************************************************************************************************
!> \brief Linear response of Mulliken DFT+U to a change D_μν(R) of the density matrix. On the atoms
!>        with U, for the functions μ, ν of angular momentum L, the routine mulliken builds
!>        q_μν = P_μν S_μν, adds V_μν S_μν to the Kohn-Sham matrix and -V_μν P_μν to W_μν, with
!>        V_μν = (U-J)(δ_μν/2 - f q_νμ) and f = 1/2 (one spin) or 1 (two spins); hence
!>          δH_μν(R) = δV_μν S_μν(R),   δV_μν = -(U-J) f D_νμ(R) S_νμ(R),
!>          δW_μν(R) = -V_μν D_μν(R) - δV_μν P_μν(R),
!>        with P_μν(R) the density matrix of the SCF.
!> \param qs_env ...
!> \param density_response D_μν(R), indexed (spin, cell R)
!> \param hamiltonian_response δH_μν(R) is added, same indices
!> \param w_matrix δW_μν(R) is added, same indices
! **************************************************************************************************
   SUBROUTINE plus_u_mulliken_response(qs_env, density_response, hamiltonian_response, w_matrix)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_response
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: hamiltonian_response, w_matrix

      CHARACTER(LEN=*), PARAMETER :: routineN = 'plus_u_mulliken_response'

      INTEGER                                            :: atom_a, handle, iatom, ic, ikind, iset, &
                                                            ishell, ispin, isgf, jsgf, lu, nsgf_kind
      INTEGER, DIMENSION(:), POINTER                     :: atom_list, nshell
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf, l, last_sgf
      LOGICAL                                            :: dft_plus_u_atom, found_d, found_h, &
                                                            found_p, found_s, found_w
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: is_u_function
      REAL(KIND=dp)                                      :: delta_v, fspin, u_minus_j, v
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: d_block, h_block, p_block, s_block, &
                                                            w_block
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_p, matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      NULLIFY (h_block, w_block)
      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, qs_kind_set=qs_kind_set, &
                      dft_control=dft_control, matrix_s_kp=matrix_s, rho=rho)
      CALL qs_rho_get(rho, rho_ao_kp=matrix_p)
      fspin = 0.5_dp
      IF (dft_control%nspins == 2) fspin = 1.0_dp

      DO ikind = 1, SIZE(atomic_kind_set)
         CALL get_qs_kind(qs_kind_set(ikind), dft_plus_u_atom=dft_plus_u_atom, l_of_dft_plus_u=lu, &
                          nsgf=nsgf_kind, basis_set=orb_basis_set, u_minus_j=u_minus_j)
         IF (.NOT. ASSOCIATED(orb_basis_set)) CYCLE
         IF (.NOT. dft_plus_u_atom .OR. lu < 0) CYCLE
         CALL get_gto_basis_set(gto_basis_set=orb_basis_set, first_sgf=first_sgf, l=l, &
                                last_sgf=last_sgf, nshell=nshell)
         ALLOCATE (is_u_function(nsgf_kind))
         is_u_function(:) = .FALSE.
         DO iset = 1, SIZE(nshell)
            DO ishell = 1, nshell(iset)
               IF (l(ishell, iset) == lu) THEN
                  is_u_function(first_sgf(ishell, iset):last_sgf(ishell, iset)) = .TRUE.
               END IF
            END DO
         END DO
         CALL get_atomic_kind(atomic_kind_set(ikind), atom_list=atom_list)
         DO ispin = 1, dft_control%nspins
            DO ic = 1, dft_control%nimages
               DO iatom = 1, SIZE(atom_list)
                  atom_a = atom_list(iatom)
                  CALL dbcsr_get_block_p(matrix=density_response(ispin, ic)%matrix, row=atom_a, &
                                         col=atom_a, block=d_block, found=found_d)
                  CALL dbcsr_get_block_p(matrix=matrix_s(1, ic)%matrix, row=atom_a, col=atom_a, &
                                         block=s_block, found=found_s)
                  CALL dbcsr_get_block_p(matrix=matrix_p(ispin, ic)%matrix, row=atom_a, col=atom_a, &
                                         block=p_block, found=found_p)
                  IF (.NOT. (found_d .AND. found_s .AND. found_p)) CYCLE
                  found_h = .FALSE.
                  found_w = .FALSE.
                  IF (PRESENT(hamiltonian_response)) THEN
                     CALL dbcsr_get_block_p(matrix=hamiltonian_response(ispin, ic)%matrix, row=atom_a, &
                                            col=atom_a, block=h_block, found=found_h)
                  END IF
                  IF (PRESENT(w_matrix)) THEN
                     CALL dbcsr_get_block_p(matrix=w_matrix(ispin, ic)%matrix, row=atom_a, &
                                            col=atom_a, block=w_block, found=found_w)
                  END IF
                  DO jsgf = 1, nsgf_kind
                     IF (.NOT. is_u_function(jsgf)) CYCLE
                     DO isgf = 1, nsgf_kind
                        IF (.NOT. is_u_function(isgf)) CYCLE
                        v = -u_minus_j*fspin*p_block(jsgf, isgf)*s_block(jsgf, isgf)
                        IF (isgf == jsgf) v = v + 0.5_dp*u_minus_j
                        delta_v = -u_minus_j*fspin*d_block(jsgf, isgf)*s_block(jsgf, isgf)
                        IF (found_h) h_block(isgf, jsgf) = h_block(isgf, jsgf) + delta_v*s_block(isgf, jsgf)
                        IF (found_w) w_block(isgf, jsgf) = w_block(isgf, jsgf) - v*d_block(isgf, jsgf) - &
                                                           delta_v*p_block(isgf, jsgf)
                     END DO
                  END DO
               END DO
            END DO
         END DO
         DEALLOCATE (is_u_function)
      END DO

      CALL timestop(handle)

   END SUBROUTINE plus_u_mulliken_response

! **************************************************************************************************
!> \brief         Add a DFT+U contribution to the Hamiltonian matrix\n
!>                using a method based on Mulliken charges
!>                \f[q_\mu = \sum_\nu \frac{1}{2}(P_{\mu\nu} S_{\nu\mu} +
!>                                                S_{\mu\nu} P_{\nu\mu})
!>                         = \sum_\nu P_{\mu\nu} S_{\nu\mu}\f]
!>                where \b P and \b S are the density and the
!>                overlap matrix, respectively.
!> \param[in]     qs_env Quickstep environment
!> \param orthonormal_basis ...
!> \param[in,out] matrix_h Hamiltonian matrices for each spin
!> \param[in,out] matrix_w Energy weighted density matrices for each spin
!> \param should_output ...
!> \param output_unit ...
!> \param print_level ...
!> \date          11.01.2008
!> \par
!>  \f{eqnarray*}{
!>   E^{\rm DFT+U} & = & E^{\rm DFT} +  E^{\rm U}\\\
!>                 & = & E^{\rm DFT} +  \frac{1}{2}(U - J)\sum_\mu (q_\mu - q_\mu^2)\\[1ex]
!>   V_{\mu\nu}^{\rm DFT+U} & = & V_{\mu\nu}^{\rm DFT} + V_{\mu\nu}^{\rm U}\\\
!>                          & = & \frac{\partial E^{\rm DFT}}
!>                                     {\partial P_{\mu\nu}} +
!>                                \frac{\partial E^{\rm U}}
!>                                     {\partial P_{\mu\nu}}\\\
!>                          & = & H_{\mu\nu} +
!>                                \frac{\partial E^{\rm U}}{\partial q_\mu}
!>                                \frac{\partial q_\mu}{\partial P_{\mu\nu}}\\\
!>                          & = & H_{\mu\nu} +
!>                                \frac{1}{2}(U - J)(1 - q_\mu - q_\nu) S_{\mu\nu}\\\
!>  \f}
!> \author        Matthias Krack (MK)
!> \version       1.0
!> \note          The use of any full matrices was avoided. Thus no ScaLAPACK
!>                calls are performed
! **************************************************************************************************
   SUBROUTINE mulliken_charges(qs_env, orthonormal_basis, matrix_h, matrix_w, &
                               should_output, output_unit, print_level)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: orthonormal_basis
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_h, matrix_w
      LOGICAL, INTENT(IN)                                :: should_output
      INTEGER, INTENT(IN)                                :: output_unit, print_level

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'mulliken_charges'

      CHARACTER(LEN=10)                                  :: spin_info
      CHARACTER(LEN=6), ALLOCATABLE, DIMENSION(:)        :: symbol
      CHARACTER(LEN=default_string_length)               :: atomic_kind_name
      INTEGER :: atom_a, handle, i, iatom, ic, ikind, isb, iset, isgf, ishell, ispin, jatom, jsgf, &
                 lu, m, natom, natom_of_kind, nimg, nkind, nsb, nset, nsgf, nspin, sgf
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf_atom
      INTEGER, DIMENSION(:), POINTER                     :: atom_list, nshell
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf, l, last_sgf
      LOGICAL                                            :: dft_plus_u_atom, found, just_energy
      REAL(KIND=dp)                                      :: eps_u_ramping, fspin, q, u_minus_j, &
                                                            u_minus_j_target, u_ramping, v
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: dEdq, trps
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: q_ii
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: h_block, p_block, s_block, w_block
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_p, matrix_s
      TYPE(dbcsr_type), POINTER                          :: sm_h, sm_p, sm_s, sm_w
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      NULLIFY (atom_list)
      NULLIFY (atomic_kind_set)
      NULLIFY (qs_kind_set)
      NULLIFY (dft_control)
      NULLIFY (energy)
      NULLIFY (first_sgf)
      NULLIFY (h_block)
      NULLIFY (matrix_p)
      NULLIFY (matrix_s)
      NULLIFY (l)
      NULLIFY (last_sgf)
      NULLIFY (nshell)
      NULLIFY (orb_basis_set)
      NULLIFY (p_block)
      NULLIFY (particle_set)
      NULLIFY (rho)
      NULLIFY (s_block)
      NULLIFY (sm_h)
      NULLIFY (sm_p)
      NULLIFY (sm_s)
      NULLIFY (w_block)
      NULLIFY (para_env)

      CALL get_qs_env(qs_env=qs_env, &
                      atomic_kind_set=atomic_kind_set, &
                      qs_kind_set=qs_kind_set, &
                      dft_control=dft_control, &
                      energy=energy, &
                      particle_set=particle_set, &
                      rho=rho, &
                      para_env=para_env)

      CPASSERT(ASSOCIATED(atomic_kind_set))
      CPASSERT(ASSOCIATED(dft_control))
      CPASSERT(ASSOCIATED(energy))
      CPASSERT(ASSOCIATED(particle_set))
      CPASSERT(ASSOCIATED(rho))

      IF (orthonormal_basis) THEN
         NULLIFY (sm_s)
      ELSE
         ! Get overlap matrix in sparse format
         CALL get_qs_env(qs_env=qs_env, &
                         matrix_s_kp=matrix_s)
         CPASSERT(ASSOCIATED(matrix_s))
      END IF

      ! Get density matrices in sparse format

      CALL qs_rho_get(rho, rho_ao_kp=matrix_p)

      energy%dft_plus_u = 0.0_dp

      nspin = dft_control%nspins
      nimg = dft_control%nimages

      IF (nspin == 2) THEN
         fspin = 1.0_dp
      ELSE
         fspin = 0.5_dp
      END IF

      ! Get the total number of atoms, contracted spherical Gaussian basis
      ! functions, and atomic kinds

      CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, natom=natom)
      CALL get_qs_kind_set(qs_kind_set, nsgf=nsgf)

      nkind = SIZE(atomic_kind_set)

      ALLOCATE (first_sgf_atom(natom))
      first_sgf_atom(:) = 0

      CALL get_particle_set(particle_set, qs_kind_set, &
                            first_sgf=first_sgf_atom)

      ALLOCATE (trps(nsgf))
      trps(:) = 0.0_dp

      IF (PRESENT(matrix_h) .OR. PRESENT(matrix_w)) THEN
         ALLOCATE (dEdq(nsgf))
         just_energy = .FALSE.
      ELSE
         just_energy = .TRUE.
      END IF

      ! Loop over all spins

      DO ispin = 1, nspin
         IF (.NOT. just_energy) dEdq(:) = 0.0_dp
         ! Calculate Trace(P*S) assuming symmetric matrices
         trps(:) = 0.0_dp

         DO ic = 1, nimg
            IF (orthonormal_basis) THEN
               NULLIFY (sm_s)
            ELSE
               sm_s => matrix_s(1, ic)%matrix
            END IF
            sm_p => matrix_p(ispin, ic)%matrix ! Density matrix for spin ispin in sparse format

            CALL dbcsr_iterator_start(iter, sm_p)

            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, iatom, jatom, p_block)
               IF (orthonormal_basis) THEN
                  IF (iatom /= jatom) CYCLE
                  IF (ASSOCIATED(p_block)) THEN
                     sgf = first_sgf_atom(iatom)
                     DO isgf = 1, SIZE(p_block, 1)
                        trps(sgf) = trps(sgf) + p_block(isgf, isgf)
                        sgf = sgf + 1
                     END DO
                  END IF
               ELSE
                  CALL dbcsr_get_block_p(matrix=sm_s, &
                                         row=iatom, &
                                         col=jatom, &
                                         block=s_block, &
                                         found=found)
                  CPASSERT(ASSOCIATED(s_block))

                  sgf = first_sgf_atom(jatom)
                  DO jsgf = 1, SIZE(p_block, 2)
                     DO isgf = 1, SIZE(p_block, 1)
                        trps(sgf) = trps(sgf) + p_block(isgf, jsgf)*s_block(isgf, jsgf)
                     END DO
                     sgf = sgf + 1
                  END DO

                  IF (iatom /= jatom) THEN
                     sgf = first_sgf_atom(iatom)
                     DO isgf = 1, SIZE(p_block, 1)
                        DO jsgf = 1, SIZE(p_block, 2)
                           trps(sgf) = trps(sgf) + p_block(isgf, jsgf)*s_block(isgf, jsgf)
                        END DO
                        sgf = sgf + 1
                     END DO
                  END IF
               END IF ! orthonormal basis set
            END DO ! next atom "iatom"

            CALL dbcsr_iterator_stop(iter)
         END DO ! cell images

         CALL para_env%sum(trps)

         ! q <- Trace(PS)

         ! E[DFT+U] = E[DFT] + E[U]
         !          = E[DFT] + (U - J)*(q - q**2))/2

         ! V(i,j)[DFT+U] = V(i,j)[DFT] + V(i,j)[U]
         !               = dE[DFT]/dP(i,j) + dE[U]/dP(i,j)
         !               = dE[DFT]/dP(i,j) + (dE(U)/dq)*(dq/dP(i,j))

         ! Loop over all atomic kinds

         DO ikind = 1, nkind
            ! Load the required atomic kind data
            CALL get_atomic_kind(atomic_kind_set(ikind), &
                                 atom_list=atom_list, &
                                 name=atomic_kind_name, &
                                 natom=natom_of_kind)

            CALL get_qs_kind(qs_kind_set(ikind), &
                             dft_plus_u_atom=dft_plus_u_atom, &
                             l_of_dft_plus_u=lu, &
                             basis_set=orb_basis_set, &
                             u_minus_j=u_minus_j, &
                             u_minus_j_target=u_minus_j_target, &
                             u_ramping=u_ramping, &
                             eps_u_ramping=eps_u_ramping)

            ! Check, if this atom needs a DFT+U correction
            IF (.NOT. ASSOCIATED(orb_basis_set)) CYCLE
            IF (.NOT. dft_plus_u_atom) CYCLE
            IF (lu < 0) CYCLE

            ! Apply U ramping if requested
            IF ((ispin == 1) .AND. (u_ramping > 0.0_dp)) THEN
               IF (qs_env%scf_env%iter_delta <= eps_u_ramping) THEN
                  u_minus_j = MIN(u_minus_j + u_ramping, u_minus_j_target)
                  CALL set_qs_kind(qs_kind_set(ikind), u_minus_j=u_minus_j)
               END IF
               IF (should_output .AND. (output_unit > 0)) THEN
                  WRITE (UNIT=output_unit, FMT="(T3,A,3X,A,F0.3,A)") &
                     "Kind name: "//TRIM(ADJUSTL(atomic_kind_name)), &
                     "U(eff) = ", u_minus_j*evolt, " eV"
               END IF
            END IF

            IF (u_minus_j == 0.0_dp) CYCLE

            ! Load the required Gaussian basis set data
            CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                   first_sgf=first_sgf, &
                                   l=l, &
                                   last_sgf=last_sgf, &
                                   nset=nset, &
                                   nshell=nshell)

            ! Count the relevant shell blocks of this atomic kind
            nsb = 0
            DO iset = 1, nset
               DO ishell = 1, nshell(iset)
                  IF (l(ishell, iset) == lu) nsb = nsb + 1
               END DO
            END DO

            ALLOCATE (q_ii(nsb, 2*lu + 1))

            ! Print headline if requested
            IF (should_output .AND. (print_level > low_print_level)) THEN
               IF (output_unit > 0) THEN
                  ALLOCATE (symbol(2*lu + 1))
                  DO m = -lu, lu
                     symbol(lu + m + 1) = sgf_symbol(0, lu, m)
                  END DO
                  IF (nspin > 1) THEN
                     WRITE (UNIT=spin_info, FMT="(A8,I2)") " of spin", ispin
                  ELSE
                     spin_info = ""
                  END IF
                  WRITE (UNIT=output_unit, FMT="(/,T3,A,I0,A,/,/,T5,A,10(2X,A6))") &
                     "DFT+U occupations"//TRIM(spin_info)//" for the atoms of atomic kind ", ikind, &
                     ": "//TRIM(atomic_kind_name), &
                     "Atom   Shell  ", (ADJUSTR(symbol(i)), i=1, 2*lu + 1), " Trace"
                  DEALLOCATE (symbol)
               END IF
            END IF

            ! Loop over all atoms of the current atomic kind
            DO iatom = 1, natom_of_kind
               atom_a = atom_list(iatom)
               q_ii(:, :) = 0.0_dp

               ! Get diagonal block
               CALL dbcsr_get_block_p(matrix=sm_p, &
                                      row=atom_a, &
                                      col=atom_a, &
                                      block=p_block, &
                                      found=found)

               ! Calculate E(U) and dE(U)/dq
               IF (ASSOCIATED(p_block)) THEN
                  sgf = first_sgf_atom(atom_a)
                  isb = 0
                  DO iset = 1, nset
                     DO ishell = 1, nshell(iset)
                        IF (l(ishell, iset) == lu) THEN
                           isb = isb + 1
                           i = 0
                           DO isgf = first_sgf(ishell, iset), last_sgf(ishell, iset)
                              q = fspin*trps(sgf)
                              i = i + 1
                              q_ii(isb, i) = q
                              energy%dft_plus_u = energy%dft_plus_u + &
                                                  0.5_dp*u_minus_j*(q - q**2)/fspin
                              IF (.NOT. just_energy) THEN
                                 dEdq(sgf) = dEdq(sgf) + u_minus_j*(0.5_dp - q)
                              END IF
                              sgf = sgf + 1
                           END DO ! next contracted spherical Gaussian function "isgf"
                        ELSE
                           sgf = sgf + last_sgf(ishell, iset) - first_sgf(ishell, iset) + 1
                        END IF ! angular momentum requested for DFT+U correction
                     END DO ! next shell "ishell"
                  END DO ! next shell set "iset"
               END IF ! this process is the owner of the sparse matrix block?

               ! Consider print requests
               IF (should_output .AND. (print_level > low_print_level)) THEN
                  CALL para_env%sum(q_ii)
                  IF (output_unit > 0) THEN
                     DO isb = 1, nsb
                        WRITE (UNIT=output_unit, FMT="(T3,I6,2X,I6,2X,10F8.3)") &
                           atom_a, isb, q_ii(isb, :), SUM(q_ii(isb, :))
                     END DO
                     WRITE (UNIT=output_unit, FMT="(T12,A,2X,10F8.3)") &
                        "Total", (SUM(q_ii(:, i)), i=1, 2*lu + 1), SUM(q_ii)
                     WRITE (UNIT=output_unit, FMT="(A)") ""
                  END IF
               END IF ! should output
            END DO ! next atom "iatom" of atomic kind "ikind"

            IF (ALLOCATED(q_ii)) THEN
               DEALLOCATE (q_ii)
            END IF
         END DO ! next atomic kind "ikind"

         IF (.NOT. just_energy) THEN
            CALL para_env%sum(dEdq)
         END IF

         ! Add V(i,j)[U] to V(i,j)[DFT]
         IF (PRESENT(matrix_h)) THEN
            DO ic = 1, nimg
               IF (orthonormal_basis) THEN
                  NULLIFY (sm_s)
               ELSE
                  sm_s => matrix_s(1, ic)%matrix
               END IF
               sm_h => matrix_h(ispin, ic)%matrix

               CALL dbcsr_iterator_start(iter, sm_h)

               DO WHILE (dbcsr_iterator_blocks_left(iter))
                  CALL dbcsr_iterator_next_block(iter, iatom, jatom, h_block)
                  IF (orthonormal_basis) THEN
                     IF (iatom /= jatom) CYCLE
                     IF (ASSOCIATED(h_block)) THEN
                        sgf = first_sgf_atom(iatom)
                        DO isgf = 1, SIZE(h_block, 1)
                           h_block(isgf, isgf) = h_block(isgf, isgf) + dEdq(sgf)
                           sgf = sgf + 1
                        END DO
                     END IF
                  ELSE
                     ! Request katom just to check for consistent sparse matrix pattern
                     CALL dbcsr_get_block_p(matrix=sm_s, &
                                            row=iatom, &
                                            col=jatom, &
                                            block=s_block, &
                                            found=found)
                     CPASSERT(ASSOCIATED(s_block))

                     ! Consider the symmetric form 1/2*(P*S + S*P) for the calculation
                     sgf = first_sgf_atom(iatom)
                     DO isgf = 1, SIZE(h_block, 1)
                        IF (dEdq(sgf) /= 0.0_dp) THEN
                           v = 0.5_dp*dEdq(sgf)
                           DO jsgf = 1, SIZE(h_block, 2)
                              h_block(isgf, jsgf) = h_block(isgf, jsgf) + v*s_block(isgf, jsgf)
                           END DO
                        END IF
                        sgf = sgf + 1
                     END DO

                     sgf = first_sgf_atom(jatom)
                     DO jsgf = 1, SIZE(h_block, 2)
                        IF (dEdq(sgf) /= 0.0_dp) THEN
                           v = 0.5_dp*dEdq(sgf)
                           DO isgf = 1, SIZE(h_block, 1)
                              h_block(isgf, jsgf) = h_block(isgf, jsgf) + v*s_block(isgf, jsgf)
                           END DO
                        END IF
                        sgf = sgf + 1
                     END DO
                  END IF ! orthonormal basis set
               END DO ! Next atom "iatom"

               CALL dbcsr_iterator_stop(iter)
            END DO
         END IF ! An update of the Hamiltonian matrix is requested

         ! Calculate the contribution (non-Pulay part) to the derivatives
         ! w.r.t. the nuclear positions, which requires an update of the
         ! energy weighted density W.

         IF (PRESENT(matrix_w) .AND. (.NOT. orthonormal_basis)) THEN
            DO ic = 1, nimg
               sm_s => matrix_s(1, ic)%matrix
               sm_p => matrix_p(ispin, ic)%matrix
               sm_w => matrix_w(ispin, ic)%matrix

               CALL dbcsr_iterator_start(iter, sm_p)

               DO WHILE (dbcsr_iterator_blocks_left(iter))
                  CALL dbcsr_iterator_next_block(iter, iatom, jatom, p_block)
                  ! Request katom just to check for consistent sparse matrix patterns
                  CALL dbcsr_get_block_p(matrix=sm_w, &
                                         row=iatom, &
                                         col=jatom, &
                                         block=w_block, &
                                         found=found)
                  CPASSERT(ASSOCIATED(w_block))

                  ! Consider the symmetric form 1/2*(P*S + S*P) for the calculation
                  sgf = first_sgf_atom(iatom)
                  DO isgf = 1, SIZE(w_block, 1)
                     IF (dEdq(sgf) /= 0.0_dp) THEN
                        v = -0.5_dp*dEdq(sgf)
                        DO jsgf = 1, SIZE(w_block, 2)
                           w_block(isgf, jsgf) = w_block(isgf, jsgf) + v*p_block(isgf, jsgf)
                        END DO
                     END IF
                     sgf = sgf + 1
                  END DO

                  sgf = first_sgf_atom(jatom)
                  DO jsgf = 1, SIZE(w_block, 2)
                     IF (dEdq(sgf) /= 0.0_dp) THEN
                        v = -0.5_dp*dEdq(sgf)
                        DO isgf = 1, SIZE(w_block, 1)
                           w_block(isgf, jsgf) = w_block(isgf, jsgf) + v*p_block(isgf, jsgf)
                        END DO
                     END IF
                     sgf = sgf + 1
                  END DO
               END DO ! next block node "jatom"

               CALL dbcsr_iterator_stop(iter)
            END DO

         END IF ! W matrix update requested

      END DO ! next spin "ispin"

      ! Collect the energy contributions from all processes

      CALL para_env%sum(energy%dft_plus_u)

      IF (energy%dft_plus_u < 0.0_dp) THEN
         CALL cp_warn(__LOCATION__, &
                      "DFT+U energy contribution is negative possibly due "// &
                      "to unphysical Mulliken charges!")
      END IF

      ! Release local work storage

      IF (ALLOCATED(first_sgf_atom)) THEN
         DEALLOCATE (first_sgf_atom)
      END IF

      IF (ALLOCATED(trps)) THEN
         DEALLOCATE (trps)
      END IF

      IF (ALLOCATED(dEdq)) THEN
         DEALLOCATE (dEdq)
      END IF

      CALL timestop(handle)

   END SUBROUTINE mulliken_charges

! **************************************************************************************************
!> \brief Calculate the tensorial DFT+U+J energy contribution, Hamiltonian correction,
!>        and optional contribution to forces and stress.
!> \param[in]     qs_env         Quickstep environment
!> \param[in,out] matrix_h       Hamiltonian matrices
!> \param[in,out] matrix_w       Energy weighted density matrices: get -∂E^U/∂S_μν
!> \param[in]     should_output  Whether detailed output should be printed
!> \param[in]     output_unit     ...
!> \param[in]     print_level     ...
!> \date          14.03.2026
!> \author        Ziwei Chai (ZC)
! **************************************************************************************************
   SUBROUTINE tensorial(qs_env, matrix_h, matrix_w, should_output, output_unit, print_level)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_h, matrix_w
      LOGICAL, INTENT(IN)                                :: should_output
      INTEGER, INTENT(IN)                                :: output_unit, print_level

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'tensorial'

      CHARACTER(LEN=10)                                  :: spin_info
      CHARACTER(LEN=default_string_length)               :: atomic_kind_name
      INTEGER                                            :: handle, i, iatom, ikind, iorb, irad, &
                                                            ispin, j, jatom, jrad, lu, m, max_scf, &
                                                            n, nradial, nspin, opp_spin
      INTEGER, ALLOCATABLE                               :: shell_first(:)
      INTEGER, DIMENSION(:), POINTER                     :: atom_list, orbitals
      LOGICAL                                            :: active, build_h, calculate_forces, &
                                                            found, mtlr_kind, print_occ, smear, &
                                                            target_atom
      REAL(KIND=dp) :: atom_energy, eps_scf, eps_u_ramping, error, fspin, hund_j, &
                       shift, u_minus_j, u_minus_j_target, u_ramping, weight
      REAL(KIND=dp), ALLOCATABLE :: diagonal(:), force_kernel(:, :), metric(:, :), metric_force_kernel(:, :), &
                                    metric_inv(:, :), q(:, :), q_opp(:, :), v(:, :), vhxc(:, :)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: ao_coef
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: force_block, q_block, q_opp_block, &
                                                            s_block, v_block, vhxc_block, w_block
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_p, matrix_s, matrix_vhxc
      TYPE(dbcsr_type)                                   :: force_v, sm_v, work
      TYPE(dbcsr_type), ALLOCATABLE                      :: sps(:)
      TYPE(dbcsr_type), POINTER                          :: sm_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, qs_kind_set=qs_kind_set, &
                      dft_control=dft_control, energy=energy, matrix_s=matrix_s, &
                      matrix_vhxc=matrix_vhxc, rho=rho, para_env=para_env)
      sm_s => matrix_s(1)%matrix
      CALL qs_rho_get(rho, rho_ao=matrix_p)

      energy%dft_plus_u = 0.0_dp
      nspin = dft_control%nspins
      fspin = MERGE(1.0_dp, 0.5_dp, nspin == 2)
      print_occ = should_output .AND. (print_level > low_print_level)
      calculate_forces = PRESENT(matrix_w)
      IF (dft_control%mtlr_dft_with_perturbation) THEN
         IF (.NOT. ASSOCIATED(matrix_vhxc)) THEN
            CPABORT("MTLR requires the projected Hxc matrix for every spin channel.")
         END IF
         IF (SIZE(matrix_vhxc) /= nspin) THEN
            CPABORT("The number of projected Hxc matrices does not match the spin channels.")
         END IF
      END IF

      ! Only the on-site blocks of S P S enter the Hubbard occupations.
      CALL dbcsr_create(work, template=sm_s, matrix_type="N")
      ALLOCATE (sps(nspin))
      DO ispin = 1, nspin
         CALL dbcsr_get_block_diag(sm_s, sps(ispin))
         CALL dbcsr_multiply("N", "N", 1.0_dp, sm_s, matrix_p(ispin)%matrix, 0.0_dp, work)
         CALL dbcsr_multiply("N", "N", 1.0_dp, work, sm_s, 0.0_dp, sps(ispin), retain_sparsity=.TRUE.)
      END DO
      IF (PRESENT(matrix_h)) CALL dbcsr_get_block_diag(sm_s, sm_v)
      IF (calculate_forces) CALL dbcsr_get_block_diag(sm_s, force_v)

      DO ispin = 1, nspin
         opp_spin = nspin + 1 - ispin
         build_h = .FALSE.
         IF (PRESENT(matrix_h)) build_h = ASSOCIATED(matrix_h(ispin, 1)%matrix)
         IF (build_h) CALL dbcsr_set(sm_v, 0.0_dp)
         IF (calculate_forces) CALL dbcsr_set(force_v, 0.0_dp)
         IF (dft_control%mtlr_dft_with_perturbation) THEN
            IF (.NOT. ASSOCIATED(matrix_vhxc(ispin)%matrix)) THEN
               CPABORT("MTLR projected Hxc matrix is not initialized.")
            END IF
            shift = MERGE(0.9_dp, 1.1_dp, ispin == 1)*dft_control%perturbation_strength
         END IF

         DO ikind = 1, SIZE(qs_kind_set)
            CALL get_qs_kind(qs_kind_set(ikind), dft_plus_u_atom=active, l_of_dft_plus_u=lu, &
                             basis_set=orb_basis_set, u_minus_j=u_minus_j, hund_j=hund_j, &
                             ao_coef=ao_coef, u_minus_j_target=u_minus_j_target, u_ramping=u_ramping, &
                             eps_u_ramping=eps_u_ramping, orbitals=orbitals, eps_scf=eps_scf, &
                             max_scf=max_scf, smear=smear)
            IF (.NOT. active .OR. .NOT. ASSOCIATED(orb_basis_set) .OR. lu < 0) CYCLE
            CALL get_atomic_kind(atomic_kind_set(ikind), atom_list=atom_list, name=atomic_kind_name)

            IF (ispin == 1 .AND. u_ramping > 0.0_dp) THEN
               IF (qs_env%scf_env%iter_delta <= eps_u_ramping) THEN
                  u_minus_j = MIN(u_minus_j + u_ramping, u_minus_j_target)
                  CALL set_qs_kind(qs_kind_set(ikind), u_minus_j=u_minus_j)
               END IF
               IF (should_output .AND. output_unit > 0) THEN
                  WRITE (UNIT=output_unit, FMT="(T3,A,3X,A,F0.3,A)") &
                     "Kind name: "//TRIM(ADJUSTL(atomic_kind_name)), &
                     "U(eff) = ", u_minus_j*evolt, " eV"
               END IF
            END IF
            IF (u_minus_j == 0.0_dp .AND. hund_j == 0.0_dp) CYCLE
            IF (.NOT. ASSOCIATED(ao_coef)) CPABORT("Tensorial DFT+U requires associated ao_coef")

            ! Each radial shell contributes ao_coef(irad) to the same 2*l+1 projectors.
            CALL shell_starts(orb_basis_set, lu, shell_first)
            nradial = SIZE(shell_first)
            CPASSERT(nradial <= SIZE(ao_coef))
            n = 2*lu + 1
            ALLOCATE (metric(n, n), metric_inv(n, n), q(n, n), q_opp(n, n))
            IF (build_h) ALLOCATE (v(n, n))
            IF (calculate_forces) ALLOCATE (force_kernel(n, n), metric_force_kernel(n, n))
            IF (print_occ) ALLOCATE (diagonal(n))
            IF (print_occ .AND. output_unit > 0) THEN
               spin_info = ""
               IF (nspin > 1) WRITE (UNIT=spin_info, FMT="(A8,I2)") " of spin", ispin
               WRITE (UNIT=output_unit, FMT="(/,T3,A,I0,A,/,/,T5,A,10(2X,A6))") &
                  "DFT+U occupations"//TRIM(spin_info)//" for the atoms of atomic kind ", ikind, &
                  ": "//TRIM(atomic_kind_name), "Atom   Shell  ", (ADJUSTR(sgf_symbol(0, lu, m)), m=-lu, lu), " Trace"
            END IF

            mtlr_kind = dft_control%mtlr_dft_with_perturbation .AND. dft_control%mtlr_ikind == ikind
            IF (mtlr_kind) THEN
               dft_control%vhxc(ispin) = 0.0_dp
               dft_control%trq(ispin) = 0.0_dp
               ALLOCATE (vhxc(n, n))
            END IF

            DO jatom = 1, SIZE(atom_list)
               iatom = atom_list(jatom)
               target_atom = mtlr_kind .AND. qs_kind_set(ikind)%dft_plus_u%lr_atom == iatom
               CALL dbcsr_get_block_p(sps(ispin), iatom, iatom, q_block, found)
               CALL dbcsr_get_block_p(sps(opp_spin), iatom, iatom, q_opp_block, found)
               CALL dbcsr_get_block_p(sm_s, iatom, iatom, s_block, found)
               q(:, :) = 0.0_dp
               IF (ASSOCIATED(q_block) .AND. ASSOCIATED(q_opp_block) .AND. ASSOCIATED(s_block)) THEN
                  NULLIFY (vhxc_block)
                  IF (target_atom) THEN
                     CALL dbcsr_get_block_p(matrix_vhxc(ispin)%matrix, iatom, iatom, vhxc_block, found)
                     vhxc(:, :) = 0.0_dp
                  END IF

                  ! Contract both radial indices of each on-site AO block.
                  q_opp(:, :) = 0.0_dp
                  metric(:, :) = 0.0_dp
                  DO irad = 1, nradial
                     i = shell_first(irad)
                     DO jrad = 1, nradial
                        j = shell_first(jrad)
                        weight = ao_coef(irad)*ao_coef(jrad)
                        q(:, :) = q + weight*q_block(i:i + n - 1, j:j + n - 1)
                        q_opp(:, :) = q_opp + weight*q_opp_block(i:i + n - 1, j:j + n - 1)
                        metric(:, :) = metric + weight*s_block(i:i + n - 1, j:j + n - 1)
                        IF (ASSOCIATED(vhxc_block)) vhxc(:, :) = vhxc + weight*vhxc_block(i:i + n - 1, j:j + n - 1)
                     END DO
                  END DO
                  CALL invert_matrix(metric, metric_inv, error)
                  q(:, :) = MATMUL(q, metric_inv)
                  q_opp(:, :) = MATMUL(q_opp, metric_inv)

                  IF (ASSOCIATED(vhxc_block)) THEN
                     dft_control%vhxc(ispin) = SUM(vhxc*TRANSPOSE(metric_inv))
                     dft_control%trq(ispin) = SUM([(q(i, i), i=1, n)])
                  END IF

                  ! Forces and stress use the variational occupations, before enforcement or the
                  ! MTLR potential shift. With q = D*metric_inv: dE/dD = (dE/dq)*transpose(metric_inv)
                  ! and dE/dmetric = -transpose(q)*dE/dD; both symmetrized as S is symmetric.
                  IF (calculate_forces) THEN
                     CALL tensorial_uj(q, q_opp, u_minus_j, hund_j, fspin, potential=force_kernel)
                     force_kernel(:, :) = MATMUL(force_kernel, TRANSPOSE(metric_inv))
                     metric_force_kernel(:, :) = -MATMUL(TRANSPOSE(q), force_kernel)
                     force_kernel(:, :) = force_kernel + TRANSPOSE(force_kernel)
                     metric_force_kernel(:, :) = 0.5_dp*(metric_force_kernel + TRANSPOSE(metric_force_kernel))
                  END IF

                  IF (ASSOCIATED(orbitals)) THEN
                     IF (qs_env%scf_env%iter_delta >= eps_scf .OR. &
                         (qs_env%scf_env%outer_scf%iter_count == 0 .AND. qs_env%scf_env%iter_count <= max_scf)) THEN
                        BLOCK
                           LOGICAL :: occupied(n)
                           REAL(KIND=dp) :: eigval(n), eigvec(n, n), occ, remaining

                           CALL jacobi(q, eigval, eigvec)
                           q(:, :) = 0.0_dp
                           remaining = SUM(eigval)
                           IF (smear) THEN
                              occ = remaining/REAL(SIZE(orbitals), KIND=dp)
                           ELSE
                              occ = 1.0_dp/fspin
                           END IF
                           occupied(:) = .FALSE.
                           iorb = -1
                           DO j = 1, n
                              IF (j <= SIZE(orbitals)) THEN
                                 iorb = 1 + lu + orbitals(j)
                                 occupied(iorb) = .TRUE.
                              ELSE
                                 DO i = 1, n
                                    IF (.NOT. occupied(i)) THEN
                                       iorb = i
                                       occupied(i) = .TRUE.
                                    END IF
                                 END DO
                              END IF
                              CPASSERT(iorb > 0)
                              i = MAXLOC(eigvec(iorb, :), DIM=1)
                              eigval(i) = MIN(occ, remaining)
                              q(:, i) = eigval(i)*eigvec(:, i)
                              remaining = remaining - eigval(i)
                           END DO
                           q(:, :) = MATMUL(q, TRANSPOSE(eigvec))
                        END BLOCK
                     END IF
                  END IF

                  ! An unallocated v omits the optional potential on energy- and force-only calls.
                  CALL tensorial_uj(q, q_opp, u_minus_j, hund_j, fspin, atom_energy, v)
                  energy%dft_plus_u = energy%dft_plus_u + atom_energy
                  IF (build_h) THEN
                     IF (target_atom) THEN
                        DO i = 1, n
                           v(i, i) = v(i, i) + shift
                        END DO
                     END IF
                     ! q = D * metric_inv gives dE/dD = (dE/dq) * transpose(metric_inv).
                     v(:, :) = MATMUL(v, TRANSPOSE(metric_inv))
                     CALL dbcsr_get_block_p(sm_v, iatom, iatom, v_block, found)
                     CPASSERT(found)
                  END IF
                  IF (calculate_forces) THEN
                     CALL dbcsr_get_block_p(force_v, iatom, iatom, force_block, found)
                     CPASSERT(found)
                     CALL dbcsr_get_block_p(matrix_w(ispin, 1)%matrix, iatom, iatom, w_block, found)
                     CPASSERT(found)
                  END IF
                  IF (build_h .OR. calculate_forces) THEN
                     DO irad = 1, nradial
                        i = shell_first(irad)
                        DO jrad = 1, nradial
                           j = shell_first(jrad)
                           weight = ao_coef(irad)*ao_coef(jrad)
                           IF (build_h) v_block(i:i + n - 1, j:j + n - 1) = weight*v
                           IF (calculate_forces) THEN
                              force_block(i:i + n - 1, j:j + n - 1) = weight*force_kernel
                              w_block(i:i + n - 1, j:j + n - 1) = w_block(i:i + n - 1, j:j + n - 1) - &
                                                                  weight*metric_force_kernel
                           END IF
                        END DO
                     END DO
                  END IF
               END IF

               IF (print_occ) THEN
                  diagonal(:) = [(q(i, i), i=1, n)]
                  CALL para_env%sum(diagonal)
                  IF (output_unit > 0) THEN
                     WRITE (UNIT=output_unit, FMT="(T3,I6,2X,I6,2X,10F8.3)") iatom, 1, diagonal, SUM(diagonal)
                     WRITE (UNIT=output_unit, FMT="(T12,A,2X,10F8.3)") "Total", diagonal, SUM(diagonal)
                     WRITE (UNIT=output_unit, FMT="(A)") ""
                  END IF
               END IF
            END DO

            IF (mtlr_kind) THEN
               dft_control%vhxc(ispin) = dft_control%vhxc(ispin)/REAL(n, dp)
               CALL para_env%sum(dft_control%vhxc(ispin))
               CALL para_env%sum(dft_control%trq(ispin))
               DEALLOCATE (vhxc)
            END IF
            DEALLOCATE (shell_first, metric, metric_inv, q, q_opp)
            IF (ALLOCATED(v)) DEALLOCATE (v)
            IF (ALLOCATED(force_kernel)) DEALLOCATE (force_kernel, metric_force_kernel)
            IF (ALLOCATED(diagonal)) DEALLOCATE (diagonal)
         END DO

         IF (build_h) THEN
            CALL dbcsr_multiply("N", "N", 1.0_dp, sm_s, sm_v, 0.0_dp, work)
            CALL dbcsr_multiply("N", "N", 1.0_dp, work, sm_s, 1.0_dp, matrix_h(ispin, 1)%matrix)
         END IF
         ! The occupations D are the on-site blocks of S P S, so with the symmetrized on-site
         ! kernel K: W_μν -= ∂E^U/∂S_μν = [P S K + K S P]_μν/2. The stored blocks of W include the
         ! blocks of an atom with its periodic images, whose overlap depends on the cell.
         IF (calculate_forces) THEN
            CALL dbcsr_multiply("N", "N", 1.0_dp, sm_s, force_v, 0.0_dp, work)
            CALL dbcsr_multiply("N", "N", -0.5_dp, matrix_p(ispin)%matrix, work, 1.0_dp, &
                                matrix_w(ispin, 1)%matrix, retain_sparsity=.TRUE.)
            CALL dbcsr_multiply("N", "N", 1.0_dp, force_v, sm_s, 0.0_dp, work)
            CALL dbcsr_multiply("N", "N", -0.5_dp, work, matrix_p(ispin)%matrix, 1.0_dp, &
                                matrix_w(ispin, 1)%matrix, retain_sparsity=.TRUE.)
         END IF
      END DO

      DO ispin = 1, nspin
         CALL dbcsr_release(sps(ispin))
      END DO
      CALL dbcsr_release(work)
      IF (PRESENT(matrix_h)) CALL dbcsr_release(sm_v)

      IF (calculate_forces) CALL dbcsr_release(force_v)

      CALL para_env%sum(energy%dft_plus_u)
      IF (energy%dft_plus_u < 0.0_dp) THEN
         CALL cp_warn(__LOCATION__, "Negative tensorial DFT+U energy contribution. Check the subspace occupations.")
      END IF
      CALL timestop(handle)
   END SUBROUTINE tensorial

! **************************************************************************************************
!> \brief Evaluate the shared U/J functional on the accepted, k-integrated site occupations.
!> \param qs_env Quickstep environment.
!> \param build_h Update the potential used to form each Bloch Hamiltonian.
!> \param forces Add the overlap derivative to W(k) for forces and stress.
!> \param print_occ Print diagonal occupations.
!> \param output_unit DFT+U output unit.
! **************************************************************************************************
   SUBROUTINE tensorial_kp_energy(qs_env, build_h, forces, print_occ, output_unit)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: build_h, forces, print_occ
      INTEGER, INTENT(IN)                                :: output_unit

      INTEGER                                            :: hi, i, ia, ispin, lo, n, nspin
      REAL(dp)                                           :: e, fspin, hund_j, u_minus_j
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), POINTER                        :: kinds_set(:)

      CALL get_qs_env(qs_env, kpoints=kpoints, energy=energy, qs_kind_set=kinds_set)
      IF (forces .OR. qs_env%scf_control%use_ot .OR. &
          qs_env%scf_control%diagonalization%update_method == diag_update_method_adiis) THEN
         CALL plus_u_kp_population(kpoints, alpha=1.0_dp)
      END IF
      energy%dft_plus_u = 0.0_dp
      nspin = SIZE(kpoints%hubbard_q, 2)
      fspin = 0.5_dp*REAL(nspin, dp)
      DO ia = 1, SIZE(kpoints%shells)
         ASSOCIATE (site => kpoints%shells(ia))
            CALL get_qs_kind(kinds_set(site%kind), u_minus_j=u_minus_j, hund_j=hund_j)
            n = site%n
            lo = site%offset + 1
            hi = site%offset + n*n
            BLOCK
               REAL(dp) :: q(n, n, nspin), v(n, n)

               DO ispin = 1, nspin
                  q(:, :, ispin) = MATMUL(RESHAPE(kpoints%hubbard_q(lo:hi, ispin), [n, n]), site%inverse)
               END DO
               DO ispin = 1, nspin
                  CALL tensorial_uj(q(:, :, ispin), q(:, :, nspin + 1 - ispin), u_minus_j, hund_j, fspin, e, v)
                  energy%dft_plus_u = energy%dft_plus_u + e
                  IF (build_h .OR. forces) kpoints%hubbard_v(lo:hi, ispin) = RESHAPE(MATMUL(v, TRANSPOSE(site%inverse)), [n*n])
                  IF (print_occ .AND. output_unit > 0) THEN
                     WRITE (output_unit, '(T3,A,I0,A,I0,A,*(1X,F9.5))') "DFT+U occupations for atom ", site%atom, &
                        " spin ", ispin, " (diagonal and trace):", (q(i, i, ispin), i=1, n), SUM([(q(i, i, ispin), i=1, n)])
                  END IF
               END DO
            END BLOCK
         END ASSOCIATE
      END DO
      IF (forces) CALL plus_u_kp_forces(kpoints)
   END SUBROUTINE tensorial_kp_energy

! **************************************************************************************************
!> \brief Evaluate the tensorial U/J functional for one atom and spin in its local subspace.
!> \param q Mixed-index occupation matrix, before spin normalization.
!> \param q_opp Opposite-spin occupation in the same subspace.
!> \param u_minus_j Effective Hubbard U.
!> \param hund_j Hund coupling.
!> \param fspin Converts the density matrix to a per-spin occupation.
!> \param energy Contribution to the total energy, including spin degeneracy.
!> \param potential Derivative of the spin-summed U/J energy with respect to q.
! **************************************************************************************************
   PURE SUBROUTINE tensorial_uj(q, q_opp, u_minus_j, hund_j, fspin, energy, potential)
      REAL(KIND=dp), INTENT(IN)                          :: q(:, :), q_opp(:, :), u_minus_j, hund_j, &
                                                            fspin
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: energy, potential(:, :)

      INTEGER                                            :: i

      IF (PRESENT(energy)) THEN
         energy = 0.5_dp*u_minus_j*(SUM([(q(i, i), i=1, SIZE(q, 1))]) - fspin*SUM(q*TRANSPOSE(q))) &
                  + 0.5_dp*hund_j*fspin*SUM(q*TRANSPOSE(q_opp))
      END IF
      IF (PRESENT(potential)) THEN
         potential(:, :) = fspin*(hund_j*TRANSPOSE(q_opp) - u_minus_j*TRANSPOSE(q))
         DO i = 1, SIZE(q, 1)
            potential(i, i) = potential(i, i) + 0.5_dp*u_minus_j
         END DO
      END IF
   END SUBROUTINE tensorial_uj

END MODULE dft_plus_u
