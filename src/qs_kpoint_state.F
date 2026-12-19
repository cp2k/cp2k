!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Methods for preparing and committing k-point orbital states to the QS environment.
! **************************************************************************************************
MODULE qs_kpoint_state
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_scale,&
                                              cp_cfm_vectorsnorm
   USE cp_cfm_diag,                     ONLY: cp_cfm_geeig,&
                                              cp_cfm_heevd
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_set_all,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_get_info,&
                                              cp_fm_to_fm,&
                                              cp_fm_type,&
                                              cp_fm_vectorsnorm
   USE dft_plus_u,                      ONLY: plus_u_kp_apply
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_density_matrices,&
                                              kpoint_density_transform,&
                                              kpoint_set_mo_occupation
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE qs_energy_types,                 ONLY: qs_energy_type,&
                                              sum_kTS_and_efermi_over_spins
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kpoint_density_state,         ONLY: kpoint_density_state_accept,&
                                              kpoint_density_state_capture
   USE qs_ks_types,                     ONLY: qs_ks_did_change
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho_methods,                  ONLY: qs_rho_update_rho
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE scf_control_types,               ONLY: scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_kpoint_state'

   PUBLIC :: qs_kpoint_copy_spin_mos, qs_kpoint_mos_initialized, qs_kpoint_set_fixed_occupations, &
             qs_kpoint_state_canonicalize_fixed, qs_kpoint_state_commit, &
             qs_kpoint_state_prepare_fixed_density

CONTAINS

! **************************************************************************************************
!> \brief Reconstructs fixed-rank complex k-point orbitals from a density kernel.
!>        Use the native Bloch density when available, otherwise the density in kp%ot_hmat.
!>        The overlap must first be transferred to kp%ot_smat. The most occupied natural
!>        orbitals define a fixed-rank projector in this metric, preserving the density guess
!>        instead of replacing it by the ground-state projector of the initial Hamiltonian.
!> \param kpoints K-point environment containing the transferred density and overlap matrices.
! **************************************************************************************************
   SUBROUTINE qs_kpoint_state_prepare_fixed_density(kpoints)
      TYPE(kpoint_type), POINTER                         :: kpoints

      INTEGER                                            :: ikpoint_local, ispin, nao, nmo, nocc
      LOGICAL                                            :: use_real_wfn
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: density_eigenvalues
      TYPE(cp_cfm_type)                                  :: density_metric, density_work, matrix_p, &
                                                            matrix_s, matrix_s_work, projected
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff
      TYPE(cp_fm_struct_type), POINTER                   :: active_struct, square_struct
      TYPE(kpoint_env_type), POINTER                     :: kp

      NULLIFY (active_struct, cmo_coeff, kp, square_struct)

      CPASSERT(ASSOCIATED(kpoints))
      CPASSERT(ASSOCIATED(kpoints%kp_env))
      CALL get_kpoint_info(kpoints, use_real_wfn=use_real_wfn)
      IF (use_real_wfn) THEN
         CPABORT("Fixed-density k-point OT initialization requires complex wavefunctions.")
      END IF

      DO ikpoint_local = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(ikpoint_local)
         CPASSERT(ASSOCIATED(kp%mos))
         CPASSERT(ASSOCIATED(kp%ot_hmat))
         CPASSERT(ASSOCIATED(kp%ot_smat))
         CPASSERT(SIZE(kp%ot_hmat, 1) >= 2)
         CPASSERT(SIZE(kp%ot_hmat, 2) >= SIZE(kp%mos))
         CPASSERT(SIZE(kp%ot_smat) >= 2)

         CALL cp_fm_get_info(kp%ot_hmat(1, 1), matrix_struct=square_struct, nrow_global=nao)
         CALL cp_cfm_create(matrix_p, square_struct, name="natural-orbital density P(k)")
         CALL cp_cfm_create(matrix_s, square_struct, name="natural-orbital overlap S(k)")
         CALL cp_fm_to_cfm(kp%ot_smat(1), kp%ot_smat(2), matrix_s)

         DO ispin = 1, SIZE(kp%mos)
            CALL get_mo_set(kp%mos(ispin), homo=nocc, cmo_coeff=cmo_coeff, nmo=nmo)
            CPASSERT(ASSOCIATED(cmo_coeff))
            CPASSERT(nocc >= 1 .AND. nocc <= nmo)

            CALL cp_fm_struct_create(active_struct, template_fmstruct=cmo_coeff%matrix_struct, &
                                     ncol_global=nocc)
            IF (ALLOCATED(kpoints%native_density)) THEN
               CPASSERT(kpoints%native_density_seeded)
               ! The real-space image transform need not preserve the complete Bloch density.
               CALL cp_cfm_to_cfm(kpoints%native_density(ikpoint_local, ispin), matrix_p)
            ELSE
               CALL cp_fm_to_cfm(kp%ot_hmat(1, ispin), kp%ot_hmat(2, ispin), matrix_p)
            END IF
            CALL cp_cfm_create(projected, active_struct, name="fixed-density natural orbitals")
            CALL cp_cfm_create(density_metric, square_struct, name="natural-orbital metric")
            CALL cp_cfm_create(density_work, square_struct, name="natural-orbital work")
            CALL cp_cfm_create(matrix_s_work, square_struct, name="natural-orbital overlap work")

            ! The largest eigenvectors of S*P*S*C = S*C*n are the natural orbitals of
            ! S**(1/2)*P*S**(1/2). Negating the left-hand side lets the generalized
            ! eigensolver request only its lowest nocc eigenpairs when supported.
            CALL parallel_gemm('N', 'N', nao, nao, nao, z_one, matrix_p, matrix_s, &
                               z_zero, density_work)
            CALL parallel_gemm('N', 'N', nao, nao, nao, z_one, matrix_s, density_work, &
                               z_zero, density_metric)
            CALL cp_cfm_scale(-z_one, density_metric)
            CALL cp_cfm_to_cfm(matrix_s, matrix_s_work)
            ALLOCATE (density_eigenvalues(nocc))
            CALL cp_cfm_geeig(density_metric, matrix_s_work, projected, &
                              density_eigenvalues, density_work, lowest_subset=.TRUE.)
            DEALLOCATE (density_eigenvalues)

            CALL cp_cfm_set_all(cmo_coeff, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
            CALL cp_cfm_to_cfm(projected, cmo_coeff, nocc)
            CALL cp_cfm_release(matrix_s_work)
            CALL cp_cfm_release(density_work)
            CALL cp_cfm_release(density_metric)
            CALL cp_cfm_release(projected)
            CALL cp_fm_struct_release(active_struct)
         END DO

         CALL cp_cfm_release(matrix_s)
         CALL cp_cfm_release(matrix_p)
      END DO

   END SUBROUTINE qs_kpoint_state_prepare_fixed_density

! **************************************************************************************************
!> \brief Rotates a uniformly occupied k-point subspace into Ritz states of the current
!>        Hamiltonian and stores their energy labels. The Hamiltonian must first be transferred
!>        to kp%ot_hmat. Since the rotation is internal to a uniformly occupied subspace, it does
!>        not change the density represented by the orbitals.
!> \param kpoints K-point environment containing the orbitals and transferred Hamiltonians.
!> \param virtuals Also canonicalize the optimized virtual subspace, separately from occupied states.
! **************************************************************************************************
   SUBROUTINE qs_kpoint_state_canonicalize_fixed(kpoints, virtuals)
      TYPE(kpoint_type), POINTER                         :: kpoints
      LOGICAL, INTENT(IN), OPTIONAL                      :: virtuals

      INTEGER                                            :: block, first, ikpoint_local, ispin, n, &
                                                            nao, nblocks, nmo, nocc
      LOGICAL                                            :: use_real_wfn
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ritz_values
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues_re
      TYPE(cp_cfm_type)                                  :: coeff, eigenvectors, hblock, hc, &
                                                            matrix_h, rotated
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff
      TYPE(cp_fm_struct_type), POINTER                   :: active_struct, square_struct
      TYPE(kpoint_env_type), POINTER                     :: kp
      REAL(KIND=dp), &
         DIMENSION(SIZE(kpoints%kp_env(1)%mos))          :: mu

      NULLIFY (active_struct, cmo_coeff, eigenvalues_re, kp, &
               square_struct)

      CPASSERT(ASSOCIATED(kpoints))
      CPASSERT(ASSOCIATED(kpoints%kp_env))
      CALL get_kpoint_info(kpoints, use_real_wfn=use_real_wfn)
      IF (use_real_wfn) THEN
         CPABORT("Fixed-density k-point OT canonicalization requires complex wavefunctions.")
      END IF
      nblocks = 1
      IF (PRESENT(virtuals)) THEN
         IF (virtuals) nblocks = 2
      END IF
      mu(:) = -HUGE(0.0_dp)

      DO ikpoint_local = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(ikpoint_local)
         CPASSERT(ASSOCIATED(kp%mos))
         CPASSERT(ASSOCIATED(kp%ot_hmat))
         CPASSERT(SIZE(kp%ot_hmat, 1) >= 2)
         CPASSERT(SIZE(kp%ot_hmat, 2) >= SIZE(kp%mos))

         CALL cp_fm_get_info(kp%ot_hmat(1, 1), matrix_struct=square_struct, nrow_global=nao)
         CALL cp_cfm_create(matrix_h, square_struct, name="fixed-density Ritz Hamiltonian")

         DO ispin = 1, SIZE(kp%mos)
            CALL get_mo_set(kp%mos(ispin), homo=nocc, cmo_coeff=cmo_coeff, nmo=nmo, &
                            eigenvalues=eigenvalues_re)
            CPASSERT(ASSOCIATED(cmo_coeff))
            CPASSERT(ASSOCIATED(eigenvalues_re))
            CPASSERT(nocc >= 1 .AND. nocc <= nmo)
            CPASSERT(SIZE(eigenvalues_re) >= nmo)

            CALL cp_fm_to_cfm(kp%ot_hmat(1, ispin), kp%ot_hmat(2, ispin), matrix_h)
            IF (ALLOCATED(kpoints%hubbard_v)) CALL plus_u_kp_apply(kp, kpoints%hubbard_v(:, ispin), cmat=matrix_h)
            DO block = 1, nblocks
               first = 1
               n = nocc
               IF (block == 2) THEN
                  first = nocc + 1
                  n = nmo - nocc
               END IF
               IF (n <= 0) CYCLE
               CALL cp_fm_struct_create(active_struct, template_fmstruct=cmo_coeff%matrix_struct, ncol_global=n)
               CALL cp_cfm_create(coeff, active_struct, name="fixed-density Ritz orbitals")
               CALL cp_cfm_create(hc, active_struct, name="fixed-density Ritz HC")
               CALL cp_cfm_create(rotated, active_struct, name="fixed-density Ritz rotated orbitals")
               CALL cp_cfm_create(hblock, active_struct, nrow=n, ncol=n, name="fixed-density projected Hamiltonian")
               CALL cp_cfm_create(eigenvectors, active_struct, nrow=n, ncol=n, name="fixed-density Ritz eigenvectors")
               CALL cp_cfm_to_cfm(cmo_coeff, coeff, n, source_start=first)

               CALL parallel_gemm('N', 'N', nao, n, nao, z_one, matrix_h, coeff, z_zero, hc)
               CALL parallel_gemm('C', 'N', n, n, nao, z_one, coeff, hc, z_zero, hblock)
               ALLOCATE (ritz_values(n))
               CALL cp_cfm_heevd(hblock, eigenvectors, ritz_values)
               CALL parallel_gemm('N', 'N', nao, n, n, z_one, coeff, eigenvectors, z_zero, rotated)
               CALL cp_cfm_to_cfm(rotated, cmo_coeff, n, target_start=first)
               eigenvalues_re(first:first + n - 1) = ritz_values(:)
               DEALLOCATE (ritz_values)

               CALL cp_cfm_release(eigenvectors)
               CALL cp_cfm_release(hblock)
               CALL cp_cfm_release(rotated)
               CALL cp_cfm_release(hc)
               CALL cp_cfm_release(coeff)
               CALL cp_fm_struct_release(active_struct)
            END DO
            mu(ispin) = MAX(mu(ispin), eigenvalues_re(nocc))
         END DO

         CALL cp_cfm_release(matrix_h)
      END DO
      IF (nblocks == 2) THEN
         ! Fixed occupations remain unchanged; use the global HOMO as the zero-temperature label.
         CALL kpoints%para_env_inter_kp%max(mu)
         DO ikpoint_local = 1, SIZE(kpoints%kp_env)
            kpoints%kp_env(ikpoint_local)%mos(:)%mu = mu(:)
         END DO
      END IF

   END SUBROUTINE qs_kpoint_state_canonicalize_fixed

! **************************************************************************************************
!> \brief Rebuilds the physical density from the current k-point orbitals and occupations.
!> \param qs_env QS environment containing the orbital state to commit.
!> \param update_occupations Recompute occupations from the current MO energies and SCF settings.
!> \param separate_spin_occupations Fill restricted energy channels independently.
!> \param fixed_occupations Restore the fixed occupied rank required by OT.
! **************************************************************************************************
   SUBROUTINE qs_kpoint_state_commit(qs_env, update_occupations, &
                                     separate_spin_occupations, fixed_occupations)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: update_occupations
      LOGICAL, INTENT(IN), OPTIONAL                      :: separate_spin_occupations, &
                                                            fixed_occupations

      LOGICAL                                            :: fixed, separate_spins
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp, rho_ao_kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      NULLIFY (energy, kpoints, matrix_s_kp, mos, rho_ao_kp, sab_nl, rho, scf_env, scf_control)

      fixed = .FALSE.
      separate_spins = .FALSE.
      IF (PRESENT(fixed_occupations)) fixed = fixed_occupations
      IF (PRESENT(separate_spin_occupations)) separate_spins = separate_spin_occupations
      IF (fixed .AND. .NOT. update_occupations) THEN
         CPABORT("Fixed occupations can only be requested while updating occupations.")
      END IF

      CALL get_qs_env(qs_env, kpoints=kpoints, matrix_s_kp=matrix_s_kp, &
                      energy=energy, rho=rho, scf_env=scf_env, scf_control=scf_control)
      CALL get_kpoint_info(kpoints, sab_nl=sab_nl)

      IF (update_occupations) THEN
         CALL kpoint_set_mo_occupation( &
            kpoints, scf_control%smear, separate_spin_occupations=separate_spins)
         IF (fixed) CALL qs_kpoint_set_fixed_occupations(kpoints)
      END IF
      CALL kpoint_density_matrices(kpoints)
      IF (ALLOCATED(kpoints%native_density)) THEN
         ! The finite image transform cannot recover the complete augmented density P(k).
         CALL kpoint_density_state_capture(kpoints)
         CALL kpoint_density_state_accept(kpoints, 1.0_dp)
      END IF
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      CALL kpoint_density_transform(kpoints, rho_ao_kp, .FALSE., &
                                    matrix_s_kp(1, 1)%matrix, sab_nl, scf_env%scf_work1, &
                                    overlap_rs=matrix_s_kp)
      CALL qs_rho_update_rho(rho, qs_env=qs_env)
      CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)

      mos => kpoints%kp_env(1)%mos
      CPASSERT(ASSOCIATED(mos))
      CALL sum_kTS_and_efermi_over_spins(energy, mos)

   END SUBROUTINE qs_kpoint_state_commit

! **************************************************************************************************
!> \brief Checks whether every local k-point channel contains nonzero occupied orbitals.
!> \param kpoints K-point environment.
!> \param require_full_space Require every available orbital instead of the occupied block.
!> \return True if every channel contains a nonzero real or imaginary coefficient.
! **************************************************************************************************
   FUNCTION qs_kpoint_mos_initialized(kpoints, require_full_space) RESULT(initialized)
      TYPE(kpoint_type), POINTER                         :: kpoints
      LOGICAL, INTENT(IN), OPTIONAL                      :: require_full_space
      LOGICAL                                            :: initialized

      INTEGER                                            :: ikpoint_local, ispin, nactive, nmo, nocc
      LOGICAL                                            :: full_space
      REAL(KIND=dp)                                      :: coefficient_norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: column_norm
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(mp_para_env_type), POINTER                    :: para_env

      NULLIFY (cmo_coeff, kp, mo_coeff, para_env)
      CPASSERT(ASSOCIATED(kpoints))
      CPASSERT(ASSOCIATED(kpoints%kp_env))

      full_space = .FALSE.
      IF (PRESENT(require_full_space)) full_space = require_full_space
      coefficient_norm = HUGE(1.0_dp)
      DO ikpoint_local = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(ikpoint_local)
         CPASSERT(ASSOCIATED(kp%mos))
         DO ispin = 1, SIZE(kp%mos)
            CALL get_mo_set(kp%mos(ispin), homo=nocc, cmo_coeff=cmo_coeff, &
                            mo_coeff=mo_coeff, nmo=nmo)
            nactive = MERGE(nmo, nocc, full_space)
            IF (nactive < 1 .OR. nactive > nmo) THEN
               coefficient_norm = 0.0_dp
               CYCLE
            END IF
            ALLOCATE (column_norm(nmo))
            IF (ASSOCIATED(cmo_coeff)) THEN
               CALL cp_cfm_vectorsnorm(cmo_coeff, column_norm)
            ELSE
               CPASSERT(ASSOCIATED(mo_coeff))
               CALL cp_fm_vectorsnorm(mo_coeff, column_norm)
            END IF
            coefficient_norm = MIN(coefficient_norm, MINVAL(column_norm(1:nactive)))
            DEALLOCATE (column_norm)
         END DO
      END DO

      CALL get_kpoint_info(kpoints, para_env=para_env)
      CPASSERT(ASSOCIATED(para_env))
      CALL para_env%min(coefficient_norm)
      initialized = coefficient_norm > 100.0_dp*EPSILON(1.0_dp)

   END FUNCTION qs_kpoint_mos_initialized

! **************************************************************************************************
!> \brief Copies the first k-point spin channel into the remaining channels.
!> \param kpoints K-point environment.
!> \param nspin Number of spin channels to populate.
! **************************************************************************************************
   SUBROUTINE qs_kpoint_copy_spin_mos(kpoints, nspin)
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, INTENT(IN)                                :: nspin

      INTEGER                                            :: ikpoint_local, ispin
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues_source, eigenvalues_target
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff_source, cmo_coeff_target
      TYPE(cp_fm_type), POINTER                          :: mo_coeff_source, mo_coeff_target
      TYPE(kpoint_env_type), POINTER                     :: kp

      NULLIFY (cmo_coeff_source, cmo_coeff_target, eigenvalues_source, eigenvalues_target, kp, &
               mo_coeff_source, mo_coeff_target)
      CPASSERT(ASSOCIATED(kpoints))
      CPASSERT(ASSOCIATED(kpoints%kp_env))
      CPASSERT(nspin >= 1)

      DO ikpoint_local = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(ikpoint_local)
         CPASSERT(ASSOCIATED(kp%mos))
         CPASSERT(SIZE(kp%mos) >= nspin)
         IF (ASSOCIATED(kp%mos(1)%cmo_coeff)) THEN
            cmo_coeff_source => kp%mos(1)%cmo_coeff
            CALL get_mo_set(kp%mos(1), eigenvalues=eigenvalues_source)
            CPASSERT(ASSOCIATED(eigenvalues_source))
            DO ispin = 2, nspin
               cmo_coeff_target => kp%mos(ispin)%cmo_coeff
               CALL get_mo_set(kp%mos(ispin), eigenvalues=eigenvalues_target)
               CPASSERT(ASSOCIATED(cmo_coeff_target))
               CPASSERT(ASSOCIATED(eigenvalues_target))
               CALL cp_cfm_to_cfm(cmo_coeff_source, cmo_coeff_target)
               eigenvalues_target(:) = eigenvalues_source(:)
            END DO
         ELSE
            CALL get_mo_set(kp%mos(1), mo_coeff=mo_coeff_source, eigenvalues=eigenvalues_source)
            CPASSERT(ASSOCIATED(mo_coeff_source))
            CPASSERT(ASSOCIATED(eigenvalues_source))
            DO ispin = 2, nspin
               CALL get_mo_set(kp%mos(ispin), mo_coeff=mo_coeff_target, &
                               eigenvalues=eigenvalues_target)
               CPASSERT(ASSOCIATED(mo_coeff_target))
               CPASSERT(ASSOCIATED(eigenvalues_target))
               CALL cp_fm_to_fm(mo_coeff_source, mo_coeff_target)
               eigenvalues_target(:) = eigenvalues_source(:)
            END DO
         END IF
      END DO

   END SUBROUTINE qs_kpoint_copy_spin_mos

! **************************************************************************************************
!> \brief Restores the fixed occupied rank required by k-point OT.
!> \param kpoints K-point environment.
! **************************************************************************************************
   SUBROUTINE qs_kpoint_set_fixed_occupations(kpoints)
      TYPE(kpoint_type), POINTER                         :: kpoints

      INTEGER                                            :: ikpoint_local, ispin, nelectron, nmo, &
                                                            nocc
      REAL(KIND=dp)                                      :: maxocc
      REAL(KIND=dp), DIMENSION(:), POINTER               :: occupation_numbers
      TYPE(kpoint_env_type), POINTER                     :: kp

      NULLIFY (kp, occupation_numbers)
      CPASSERT(ASSOCIATED(kpoints))
      CPASSERT(ASSOCIATED(kpoints%kp_env))

      DO ikpoint_local = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(ikpoint_local)
         CPASSERT(ASSOCIATED(kp%mos))
         DO ispin = 1, SIZE(kp%mos)
            CALL get_mo_set(kp%mos(ispin), maxocc=maxocc, nelectron=nelectron, &
                            nmo=nmo, occupation_numbers=occupation_numbers)
            CPASSERT(ASSOCIATED(occupation_numbers))
            ! The fixed rank comes from the spin electron count, not a previous k-point filling.
            nocc = NINT(REAL(nelectron, KIND=dp)/maxocc)
            IF (nocc < 1 .OR. nocc > nmo) THEN
               CPABORT("Fixed-occupation k-point OT requires a nonempty occupied subspace.")
            END IF
            IF (ABS(maxocc*REAL(nocc, KIND=dp) - REAL(nelectron, KIND=dp)) > &
                100.0_dp*EPSILON(1.0_dp)) THEN
               CPABORT("Fixed-occupation k-point OT requires uniform integer occupations.")
            END IF
            occupation_numbers(:) = 0.0_dp
            occupation_numbers(1:nocc) = maxocc
            kp%mos(ispin)%homo = nocc
            kp%mos(ispin)%kTS = 0.0_dp
         END DO
      END DO

   END SUBROUTINE qs_kpoint_set_fixed_occupations

END MODULE qs_kpoint_state
