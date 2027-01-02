!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
MODULE qs_gspace_mixing

   USE bibliography,                    ONLY: Broyden1965,&
                                              Johnson1988,&
                                              Kerker1981,&
                                              cite_reference
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: bvk_supercell_from_images,&
                                              bvk_supercell_to_images
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE mathconstants,                   ONLY: z_zero
   USE mathlib,                         ONLY: invert_matrix
   USE message_passing,                 ONLY: mp_para_env_type
   USE pw_methods,                      ONLY: pw_integrate_function,&
                                              pw_transfer
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_density_mixing_types,         ONLY: broyden_mixing_nr,&
                                              cp_1d_z_p_type,&
                                              gspace_mixing_nr,&
                                              mixing_storage_type,&
                                              modified_broyden_mixing_nr,&
                                              multisecant_mixing_nr,&
                                              new_pulay_mixing_nr,&
                                              pulay_mixing_nr
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_mixing_utils,                 ONLY: rho_g_and_density_matrix_to_vector,&
                                              vector_to_rho_g_and_density_matrix
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho_atom_types,               ONLY: rho_atom_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_upf_inverse_scf,              ONLY: qs_upf_inverse_scf_active
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_gspace_mixing'

   PUBLIC :: gspace_mixing

CONTAINS

! **************************************************************************************************
!> \brief  Driver for the g-space mixing, calls the proper routine given the
!>requested method
!>        If Hartree-Fock exchange is computed from the density matrix, the density matrix is mixed
!>        with the same coefficients. Kerker damping acts on the density on the grid only.
!> \param qs_env ...
!> \param mixing_method ...
!> \param mixing_store ...
!> \param rho ...
!> \param para_env ...
!> \param iter_count ...
!> \param auxiliary Replicated density coordinates, mixed with the same history and spin channels.
!> \par History
!>      05.2009
!>      02.2015 changed input to make g-space mixing available in linear scaling
!>              SCF [Patrick Seewald]
!> \author MI
! **************************************************************************************************
   SUBROUTINE gspace_mixing(qs_env, mixing_method, mixing_store, rho, para_env, iter_count, auxiliary)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: mixing_method
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER                                            :: iter_count
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: auxiliary(:, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'gspace_mixing'

      COMPLEX(KIND=dp)                                   :: tmp
      INTEGER                                            :: handle, iatom, ig, ispin, natom, ng, &
                                                            nspin
      LOGICAL                                            :: complete_upf_density, do_kpoints, gapw
      REAL(KIND=dp), DIMENSION(:), POINTER               :: tot_rho_r
      TYPE(cp_1d_z_p_type), ALLOCATABLE                  :: density(:)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_matrix, rho_ao_kp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control, ks_env=ks_env)
      IF (.NOT. (dft_control%qs_control%dftb .OR. dft_control%qs_control%xtb .OR. &
                 dft_control%qs_control%semi_empirical)) THEN

         CPASSERT(ASSOCIATED(mixing_store))
         NULLIFY (density_matrix, rho_atom, rho_g, rho_r, tot_rho_r)
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp, rho_g=rho_g, rho_r=rho_r, tot_rho_r=tot_rho_r)

         nspin = SIZE(rho_g, 1)
         IF (mixing_store%mix_density_matrix) THEN
            CALL get_qs_env(qs_env, do_kpoints=do_kpoints, kpoints=kpoints, sab_orb=sab_nl)
            IF (do_kpoints) CALL get_kpoint_info(kpoints, sab_nl=sab_nl)
            CALL bvk_supercell_from_images(rho_ao_kp, sab_nl, kpoints, density_matrix)
         END IF
         CALL rho_g_and_density_matrix_to_vector(mixing_store, rho_g, para_env, density, &
                                                 density_matrix, auxiliary)
         ng = SIZE(density(1)%cc)
         CPASSERT(ng == SIZE(mixing_store%rhoin(1)%cc))
         gapw = dft_control%qs_control%gapw
         natom = 0

         IF (mixing_store%gmix_p .AND. gapw) THEN
            CALL get_qs_env(qs_env=qs_env, rho_atom_set=rho_atom)
            natom = SIZE(rho_atom)
         END IF

         IF (nspin == 2) THEN
            DO ig = 1, ng
               tmp = density(1)%cc(ig)
               density(1)%cc(ig) = tmp + density(2)%cc(ig)
               density(2)%cc(ig) = tmp - density(2)%cc(ig)
            END DO
            IF (mixing_store%gmix_p .AND. gapw) THEN
               CALL gapw_cpc_spin_to_charge_mag(rho_atom, mixing_store)
            END IF
         END IF

         IF (iter_count + 1 <= mixing_store%nskip_mixing) THEN
            ! skip mixing
            DO ispin = 1, nspin
               DO ig = 1, ng
                  mixing_store%rhoin(ispin)%cc(ig) = density(ispin)%cc(ig)
               END DO
            END DO
            IF (mixing_store%gmix_p .AND. gapw) THEN
               DO ispin = 1, nspin
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        mixing_store%cpc_h_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef
                        mixing_store%cpc_s_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef
                     END IF
                  END DO
               END DO
            END IF

            mixing_store%iter_method = "NoMix"
         ELSE IF ((iter_count + 1 - mixing_store%nskip_mixing) <= mixing_store%n_simple_mix) THEN
            CALL cite_reference(Kerker1981)
            CALL gmix_potential_only(qs_env, mixing_store, density)
            mixing_store%iter_method = "Kerker"
         ELSE IF (mixing_method == gspace_mixing_nr) THEN
            CALL cite_reference(Kerker1981)
            CALL gmix_potential_only(qs_env, mixing_store, density)
            mixing_store%iter_method = "Kerker"
         ELSE IF (mixing_method == pulay_mixing_nr) THEN
            CALL pulay_mixing(qs_env, mixing_store, density, para_env, rho_g(1)%pw_grid%vol)
            mixing_store%iter_method = "Pulay"
         ELSE IF (mixing_method == new_pulay_mixing_nr) THEN
            CALL pulay_mixing(qs_env, mixing_store, density, para_env, rho_g(1)%pw_grid%vol)
            mixing_store%iter_method = "NPulay"
         ELSE IF (mixing_method == broyden_mixing_nr) THEN
            CALL cite_reference(Broyden1965)
            CALL broyden_mixing(qs_env, mixing_store, density, para_env)
            mixing_store%iter_method = "Broy."
         ELSE IF (mixing_method == modified_broyden_mixing_nr) THEN
            CALL cite_reference(Johnson1988)
            CALL modified_broyden_mixing(qs_env, mixing_store, density, para_env)
            mixing_store%iter_method = "MBroy"
         ELSE IF (mixing_method == multisecant_mixing_nr) THEN
            IF (gapw) THEN
               CPABORT("MULTISECANT_MIXING is not implemented for GAPW. Use BROYDEN_MIXING instead.")
            END IF
            CALL multisecant_mixing(qs_env, mixing_store, density, para_env, rho_g(1)%pw_grid%gsq)
            mixing_store%iter_method = "MSec."
         END IF

         IF (nspin == 2) THEN
            IF (mixing_store%gmix_p .AND. gapw) THEN
               CALL gapw_cpc_charge_mag_to_spin(rho_atom, mixing_store)
            END IF
            DO ig = 1, ng
               tmp = density(1)%cc(ig)
               density(1)%cc(ig) = 0.5_dp*(tmp + density(2)%cc(ig))
               density(2)%cc(ig) = 0.5_dp*(tmp - density(2)%cc(ig))
            END DO
         END IF

         CALL vector_to_rho_g_and_density_matrix(mixing_store, density, para_env, rho_g, &
                                                 density_matrix, auxiliary)
         IF (mixing_store%mix_density_matrix) THEN
            CALL bvk_supercell_to_images(density_matrix, sab_nl, kpoints, rho_ao_kp)
            CALL dbcsr_deallocate_matrix_set(density_matrix)
         END IF
         ! A skipped update already has a consistent real-space density.
         IF (iter_count + 1 <= mixing_store%nskip_mixing) THEN
            CALL timestop(handle)
            RETURN
         END IF
         complete_upf_density = .FALSE.
         IF (gapw .AND. ASSOCIATED(ks_env)) complete_upf_density = qs_upf_inverse_scf_active(ks_env)
         DO ispin = 1, nspin
            CALL pw_transfer(rho_g(ispin), rho_r(ispin))
            ! The complete UPF charge already includes the atomic contributions.
            IF (.NOT. complete_upf_density) tot_rho_r(ispin) = pw_integrate_function(rho_r(ispin), isign=-1)
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE gspace_mixing

! **************************************************************************************************
!> \brief Convert GAPW compensation charge coefficients from spin-up/spin-down
!>        representation to total-charge/magnetization representation.
!> \param rho_atom ...
!> \param mixing_store ...
! **************************************************************************************************
   SUBROUTINE gapw_cpc_spin_to_charge_mag(rho_atom, mixing_store)
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom
      TYPE(mixing_storage_type), POINTER                 :: mixing_store

      INTEGER                                            :: iatom, icoef1, icoef2, ncoef_h1, &
                                                            ncoef_h2, ncoef_s1, ncoef_s2
      REAL(dp)                                           :: cpc_h_tmp, cpc_s_tmp

      CPASSERT(ASSOCIATED(rho_atom))
      CPASSERT(ASSOCIATED(mixing_store%paw))

      DO iatom = 1, SIZE(rho_atom)
         IF (mixing_store%paw(iatom)) THEN
            CPASSERT(ASSOCIATED(rho_atom(iatom)%cpc_h(1)%r_coef))
            CPASSERT(ASSOCIATED(rho_atom(iatom)%cpc_h(2)%r_coef))
            CPASSERT(ASSOCIATED(rho_atom(iatom)%cpc_s(1)%r_coef))
            CPASSERT(ASSOCIATED(rho_atom(iatom)%cpc_s(2)%r_coef))
            ncoef_h1 = SIZE(rho_atom(iatom)%cpc_h(1)%r_coef, 1)
            ncoef_h2 = SIZE(rho_atom(iatom)%cpc_h(1)%r_coef, 2)
            ncoef_s1 = SIZE(rho_atom(iatom)%cpc_s(1)%r_coef, 1)
            ncoef_s2 = SIZE(rho_atom(iatom)%cpc_s(1)%r_coef, 2)
            CPASSERT(ncoef_h1 == SIZE(rho_atom(iatom)%cpc_h(2)%r_coef, 1))
            CPASSERT(ncoef_h2 == SIZE(rho_atom(iatom)%cpc_h(2)%r_coef, 2))
            CPASSERT(ncoef_s1 == SIZE(rho_atom(iatom)%cpc_s(2)%r_coef, 1))
            CPASSERT(ncoef_s2 == SIZE(rho_atom(iatom)%cpc_s(2)%r_coef, 2))

            DO icoef2 = 1, ncoef_h2
               DO icoef1 = 1, ncoef_h1
                  cpc_h_tmp = rho_atom(iatom)%cpc_h(1)%r_coef(icoef1, icoef2)
                  rho_atom(iatom)%cpc_h(1)%r_coef(icoef1, icoef2) = &
                     cpc_h_tmp + rho_atom(iatom)%cpc_h(2)%r_coef(icoef1, icoef2)
                  rho_atom(iatom)%cpc_h(2)%r_coef(icoef1, icoef2) = &
                     cpc_h_tmp - rho_atom(iatom)%cpc_h(2)%r_coef(icoef1, icoef2)
               END DO
            END DO

            DO icoef2 = 1, ncoef_s2
               DO icoef1 = 1, ncoef_s1
                  cpc_s_tmp = rho_atom(iatom)%cpc_s(1)%r_coef(icoef1, icoef2)
                  rho_atom(iatom)%cpc_s(1)%r_coef(icoef1, icoef2) = &
                     cpc_s_tmp + rho_atom(iatom)%cpc_s(2)%r_coef(icoef1, icoef2)
                  rho_atom(iatom)%cpc_s(2)%r_coef(icoef1, icoef2) = &
                     cpc_s_tmp - rho_atom(iatom)%cpc_s(2)%r_coef(icoef1, icoef2)
               END DO
            END DO
         END IF
      END DO

   END SUBROUTINE gapw_cpc_spin_to_charge_mag

! **************************************************************************************************
!> \brief Convert GAPW compensation charge coefficients from total-charge/magnetization
!>        representation back to spin-up/spin-down representation.
!> \param rho_atom ...
!> \param mixing_store ...
! **************************************************************************************************
   SUBROUTINE gapw_cpc_charge_mag_to_spin(rho_atom, mixing_store)
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom
      TYPE(mixing_storage_type), POINTER                 :: mixing_store

      INTEGER                                            :: iatom, icoef1, icoef2, ncoef_h1, &
                                                            ncoef_h2, ncoef_s1, ncoef_s2
      REAL(dp)                                           :: cpc_h_tmp, cpc_s_tmp

      CPASSERT(ASSOCIATED(rho_atom))
      CPASSERT(ASSOCIATED(mixing_store%paw))

      DO iatom = 1, SIZE(rho_atom)
         IF (mixing_store%paw(iatom)) THEN
            CPASSERT(ASSOCIATED(rho_atom(iatom)%cpc_h(1)%r_coef))
            CPASSERT(ASSOCIATED(rho_atom(iatom)%cpc_h(2)%r_coef))
            CPASSERT(ASSOCIATED(rho_atom(iatom)%cpc_s(1)%r_coef))
            CPASSERT(ASSOCIATED(rho_atom(iatom)%cpc_s(2)%r_coef))
            ncoef_h1 = SIZE(rho_atom(iatom)%cpc_h(1)%r_coef, 1)
            ncoef_h2 = SIZE(rho_atom(iatom)%cpc_h(1)%r_coef, 2)
            ncoef_s1 = SIZE(rho_atom(iatom)%cpc_s(1)%r_coef, 1)
            ncoef_s2 = SIZE(rho_atom(iatom)%cpc_s(1)%r_coef, 2)
            CPASSERT(ncoef_h1 == SIZE(rho_atom(iatom)%cpc_h(2)%r_coef, 1))
            CPASSERT(ncoef_h2 == SIZE(rho_atom(iatom)%cpc_h(2)%r_coef, 2))
            CPASSERT(ncoef_s1 == SIZE(rho_atom(iatom)%cpc_s(2)%r_coef, 1))
            CPASSERT(ncoef_s2 == SIZE(rho_atom(iatom)%cpc_s(2)%r_coef, 2))

            DO icoef2 = 1, ncoef_h2
               DO icoef1 = 1, ncoef_h1
                  cpc_h_tmp = rho_atom(iatom)%cpc_h(1)%r_coef(icoef1, icoef2)
                  rho_atom(iatom)%cpc_h(1)%r_coef(icoef1, icoef2) = &
                     0.5_dp*(cpc_h_tmp + rho_atom(iatom)%cpc_h(2)%r_coef(icoef1, icoef2))
                  rho_atom(iatom)%cpc_h(2)%r_coef(icoef1, icoef2) = &
                     0.5_dp*(cpc_h_tmp - rho_atom(iatom)%cpc_h(2)%r_coef(icoef1, icoef2))
               END DO
            END DO

            DO icoef2 = 1, ncoef_s2
               DO icoef1 = 1, ncoef_s1
                  cpc_s_tmp = rho_atom(iatom)%cpc_s(1)%r_coef(icoef1, icoef2)
                  rho_atom(iatom)%cpc_s(1)%r_coef(icoef1, icoef2) = &
                     0.5_dp*(cpc_s_tmp + rho_atom(iatom)%cpc_s(2)%r_coef(icoef1, icoef2))
                  rho_atom(iatom)%cpc_s(2)%r_coef(icoef1, icoef2) = &
                     0.5_dp*(cpc_s_tmp - rho_atom(iatom)%cpc_s(2)%r_coef(icoef1, icoef2))
               END DO
            END DO
         END IF
      END DO

   END SUBROUTINE gapw_cpc_charge_mag_to_spin

! **************************************************************************************************
!> \brief G-space mixing performed via the Kerker damping on the density on the grid
!>        If Hartree-Fock exchange is computed from the density matrix, the density matrix is mixed
!>        with the same factor, but without the Kerker damping
!> \param qs_env ...
!> \param mixing_store ...
!> \param density Local vectors with rho(G) and, if they are mixed, P and the auxiliary coordinates.
!> \par History
!>      02.2009
!> \author MI
! **************************************************************************************************

   SUBROUTINE gmix_potential_only(qs_env, mixing_store, density)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: density(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gmix_potential_only'

      COMPLEX(dp), DIMENSION(:), POINTER                 :: cc_new
      INTEGER                                            :: handle, iatom, ig, ispin, natom, ng, &
                                                            nspin
      LOGICAL                                            :: gapw
      REAL(dp)                                           :: alpha, alpha_eff, f_mix
      REAL(dp), DIMENSION(:), POINTER                    :: kerker_eff
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom

      CPASSERT(ASSOCIATED(mixing_store%rhoin))
      CPASSERT(ASSOCIATED(mixing_store%kerker_factor))

      CALL timeset(routineN, handle)
      NULLIFY (cc_new, dft_control, rho_atom, kerker_eff)

      CALL get_qs_env(qs_env, dft_control=dft_control)

      nspin = SIZE(density)
      ng = SIZE(density(1)%cc)

      gapw = dft_control%qs_control%gapw
      alpha = mixing_store%alpha

      DO ispin = 1, nspin
         ! Select spin-channel-specific mixing parameters
         IF (ispin >= 2 .AND. nspin >= 2) THEN
            alpha_eff = mixing_store%alpha_mag
            kerker_eff => mixing_store%kerker_factor_mag
         ELSE
            alpha_eff = mixing_store%alpha
            kerker_eff => mixing_store%kerker_factor
         END IF
         cc_new => density(ispin)%cc
         DO ig = 1, mixing_store%ig_max ! ng
            f_mix = alpha_eff*kerker_eff(ig)
            cc_new(ig) = (1.0_dp - f_mix)*mixing_store%rhoin(ispin)%cc(ig) + f_mix*cc_new(ig)
            mixing_store%rhoin(ispin)%cc(ig) = cc_new(ig)
         END DO
         DO ig = mixing_store%ig_max + 1, ng
            f_mix = alpha_eff
            cc_new(ig) = (1.0_dp - f_mix)*mixing_store%rhoin(ispin)%cc(ig) + f_mix*cc_new(ig)
            mixing_store%rhoin(ispin)%cc(ig) = cc_new(ig)
         END DO

      END DO

      IF (mixing_store%gmix_p .AND. gapw) THEN
         CALL get_qs_env(qs_env=qs_env, &
                         rho_atom_set=rho_atom)
         natom = SIZE(rho_atom)
         DO ispin = 1, nspin
            IF (ispin >= 2 .AND. nspin >= 2) THEN
               alpha_eff = mixing_store%alpha_mag
            ELSE
               alpha_eff = mixing_store%alpha
            END IF
            DO iatom = 1, natom
               IF (mixing_store%paw(iatom)) THEN
                  rho_atom(iatom)%cpc_h(ispin)%r_coef = alpha_eff*rho_atom(iatom)%cpc_h(ispin)%r_coef + &
                                                        mixing_store%cpc_h_in(iatom, ispin)%r_coef*(1._dp - alpha_eff)
                  rho_atom(iatom)%cpc_s(ispin)%r_coef = alpha_eff*rho_atom(iatom)%cpc_s(ispin)%r_coef + &
                                                        mixing_store%cpc_s_in(iatom, ispin)%r_coef*(1._dp - alpha_eff)
                  mixing_store%cpc_h_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef
                  mixing_store%cpc_s_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef
               END IF
            END DO
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE gmix_potential_only

! **************************************************************************************************
!> \brief Pulay Mixing using as metrics for the residual the Kerer damping factor
!>        The mixing is applied directly on the density in reciprocal space,
!>        therefore it affects the potentials
!>        on the grid. The density matrix is only mixed if Hartree-Fock exchange is computed from it
!> \param qs_env ...
!> \param mixing_store ...
!> \param density Local vectors with rho(G) and, if they are mixed, P and the auxiliary coordinates.
!> \param para_env ...
!> \param vol Cell volume for the Pulay metric.
!> \par History
!>      03.2009
!> \author MI
! **************************************************************************************************

   SUBROUTINE pulay_mixing(qs_env, mixing_store, density, para_env, vol)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: density(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: vol

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'pulay_mixing'

      COMPLEX(dp), ALLOCATABLE, DIMENSION(:)             :: cc_mix
      INTEGER                                            :: handle, i, iatom, ib, ibb, ig, ispin, &
                                                            jb, n1, n2, natom, nb, nb1, nbuffer, &
                                                            ng, nspin
      LOGICAL                                            :: gapw, pulay_singular
      REAL(dp)                                           :: alpha_eff, alpha_kerker, alpha_pulay, &
                                                            beta, f_mix, inv_err, norm, &
                                                            norm_c_inv, res_norm
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: alpha_c, ev
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: b, c, c_inv, cpc_h_mix, cpc_s_mix
      REAL(dp), DIMENSION(:), POINTER                    :: kerker_eff
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom

      CPASSERT(ASSOCIATED(mixing_store%res_buffer))
      CPASSERT(ASSOCIATED(mixing_store%rhoin_buffer))
      NULLIFY (dft_control, rho_atom, kerker_eff)
      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control)
      nspin = SIZE(density)
      ng = SIZE(mixing_store%res_buffer(1, 1)%cc)

      alpha_kerker = mixing_store%alpha  ! default, overridden per spin in loop
      beta = mixing_store%pulay_beta
      alpha_pulay = mixing_store%pulay_alpha
      nbuffer = mixing_store%nbuffer
      gapw = dft_control%qs_control%gapw
      IF (gapw) THEN
         CALL get_qs_env(qs_env=qs_env, rho_atom_set=rho_atom)
         natom = SIZE(rho_atom)
      END IF

      ALLOCATE (cc_mix(ng))

      DO ispin = 1, nspin
         ! Select spin-channel-specific mixing parameters
         IF (ispin >= 2 .AND. nspin >= 2) THEN
            alpha_eff = mixing_store%alpha_mag
            kerker_eff => mixing_store%kerker_factor_mag
         ELSE
            alpha_eff = mixing_store%alpha
            kerker_eff => mixing_store%kerker_factor
         END IF
         alpha_kerker = alpha_eff
         ib = MODULO(mixing_store%ncall_p(ispin), nbuffer) + 1

         mixing_store%ncall_p(ispin) = mixing_store%ncall_p(ispin) + 1
         nb = MIN(mixing_store%ncall_p(ispin), nbuffer)
         ibb = MODULO(mixing_store%ncall_p(ispin), nbuffer) + 1

         mixing_store%res_buffer(ib, ispin)%cc(:) = CMPLX(0._dp, 0._dp, KIND=dp)
         norm = 0.0_dp
         IF (nb == 1) mixing_store%rhoin_buffer(1, ispin)%cc = mixing_store%rhoin(ispin)%cc
         res_norm = 0.0_dp
         DO ig = 1, ng
            f_mix = kerker_eff(ig)
            mixing_store%res_buffer(ib, ispin)%cc(ig) = f_mix*(density(ispin)%cc(ig) - &
                                                               mixing_store%rhoin_buffer(ib, ispin)%cc(ig))
            res_norm = res_norm + &
                       REAL(mixing_store%res_buffer(ib, ispin)%cc(ig), dp)*REAL(mixing_store%res_buffer(ib, ispin)%cc(ig), dp) + &
                       AIMAG(mixing_store%res_buffer(ib, ispin)%cc(ig))*AIMAG(mixing_store%res_buffer(ib, ispin)%cc(ig))
         END DO

         CALL para_env%sum(res_norm)
         res_norm = SQRT(res_norm)

         IF (res_norm < 1.E-14_dp) THEN
            mixing_store%ncall_p(ispin) = mixing_store%ncall_p(ispin) - 1
         ELSE
            nb1 = nb + 1
            IF (ALLOCATED(b)) DEALLOCATE (b)
            ALLOCATE (b(nb1, nb1))
            b = 0.0_dp
            IF (ALLOCATED(c)) DEALLOCATE (c)
            ALLOCATE (c(nb, nb))
            c = 0.0_dp
            IF (ALLOCATED(c_inv)) DEALLOCATE (c_inv)
            ALLOCATE (c_inv(nb, nb))
            c_inv = 0.0_dp
            IF (ALLOCATED(alpha_c)) DEALLOCATE (alpha_c)
            ALLOCATE (alpha_c(nb))
            alpha_c = 0.0_dp
            norm_c_inv = 0.0_dp
            IF (ALLOCATED(ev)) DEALLOCATE (ev)
            ALLOCATE (ev(nb1))
            ev = 0.0_dp

         END IF

         DO jb = 1, nb
            mixing_store%pulay_matrix(jb, ib, ispin) = 0.0_dp
            DO ig = 1, ng
               f_mix = mixing_store%special_metric(ig)
               mixing_store%pulay_matrix(jb, ib, ispin) = mixing_store%pulay_matrix(jb, ib, ispin) + &
                                                          f_mix*(REAL(mixing_store%res_buffer(jb, ispin)%cc(ig), dp) &
                                                                 *REAL(mixing_store%res_buffer(ib, ispin)%cc(ig), dp) + &
                                                                 AIMAG(mixing_store%res_buffer(jb, ispin)%cc(ig))* &
                                                                 AIMAG(mixing_store%res_buffer(ib, ispin)%cc(ig)))
            END DO
            CALL para_env%sum(mixing_store%pulay_matrix(jb, ib, ispin))
            mixing_store%pulay_matrix(jb, ib, ispin) = mixing_store%pulay_matrix(jb, ib, ispin)*vol*vol
            mixing_store%pulay_matrix(ib, jb, ispin) = mixing_store%pulay_matrix(jb, ib, ispin)
         END DO

         ! The Pulay matrix is numerically singular if the residuals of the history are linearly
         ! dependent, e.g. when a converged state is perturbed (end of a GCE warm-up) and the
         ! residual grows along one direction. invert_matrix would abort: restart the history
         ! from the present step, which is then a plain Kerker mixing step
         IF (nb > 1 .AND. res_norm >= 1.E-14_dp) THEN
            c(1:nb, 1:nb) = mixing_store%pulay_matrix(1:nb, 1:nb, ispin)
            CALL invert_matrix(c, c_inv, inv_err, improve=.TRUE., singular=pulay_singular)
            IF (pulay_singular) THEN
               IF (ib /= 1) THEN
                  mixing_store%rhoin_buffer(1, ispin)%cc = mixing_store%rhoin_buffer(ib, ispin)%cc
                  mixing_store%res_buffer(1, ispin)%cc = mixing_store%res_buffer(ib, ispin)%cc
                  mixing_store%pulay_matrix(1, 1, ispin) = mixing_store%pulay_matrix(ib, ib, ispin)
               END IF
               IF (mixing_store%gmix_p .AND. gapw) THEN
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        mixing_store%cpc_h_in(iatom, ispin)%r_coef = &
                           mixing_store%cpc_h_in_buffer(ib, iatom, ispin)%r_coef
                        mixing_store%cpc_s_in(iatom, ispin)%r_coef = &
                           mixing_store%cpc_s_in_buffer(ib, iatom, ispin)%r_coef
                     END IF
                  END DO
               END IF
               mixing_store%ncall_p(ispin) = 1
               ib = 1
               nb = 1
               ibb = MODULO(1, nbuffer) + 1
            END IF
         END IF

         IF (nb == 1 .OR. res_norm < 1.E-14_dp) THEN
            DO ig = 1, ng
               f_mix = alpha_kerker*kerker_eff(ig)
               cc_mix(ig) = density(ispin)%cc(ig) - &
                            mixing_store%rhoin_buffer(ib, ispin)%cc(ig)
               density(ispin)%cc(ig) = f_mix*cc_mix(ig) + &
                                       mixing_store%rhoin_buffer(ib, ispin)%cc(ig)
               mixing_store%rhoin_buffer(ibb, ispin)%cc(ig) = density(ispin)%cc(ig)
            END DO
            IF (mixing_store%gmix_p) THEN
               IF (gapw) THEN
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        mixing_store%cpc_h_res_buffer(ib, iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef - &
                                                                                 mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        mixing_store%cpc_s_res_buffer(ib, iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef - &
                                                                                 mixing_store%cpc_s_in(iatom, ispin)%r_coef

                        rho_atom(iatom)%cpc_h(ispin)%r_coef = alpha_kerker*rho_atom(iatom)%cpc_h(ispin)%r_coef + &
                                                              (1.0_dp - alpha_kerker)*mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        rho_atom(iatom)%cpc_s(ispin)%r_coef = alpha_kerker*rho_atom(iatom)%cpc_s(ispin)%r_coef + &
                                                              (1.0_dp - alpha_kerker)*mixing_store%cpc_s_in(iatom, ispin)%r_coef

                        mixing_store%cpc_h_in_buffer(ib, iatom, ispin)%r_coef = mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        mixing_store%cpc_s_in_buffer(ib, iatom, ispin)%r_coef = mixing_store%cpc_s_in(iatom, ispin)%r_coef

                        mixing_store%cpc_h_in_buffer(ibb, iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef
                        mixing_store%cpc_s_in_buffer(ibb, iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef
                     END IF
                  END DO
               END IF
            END IF
         ELSE

            b(1:nb, 1:nb) = mixing_store%pulay_matrix(1:nb, 1:nb, ispin)
            c(1:nb, 1:nb) = b(1:nb, 1:nb)
            b(nb1, 1:nb) = -1.0_dp
            b(1:nb, nb1) = -1.0_dp
            b(nb1, nb1) = 0.0_dp

            ! c_inv: inverse of the Pulay matrix, computed above together with the singularity test
            alpha_c = 0.0_dp
            DO i = 1, nb
               DO jb = 1, nb
                  alpha_c(i) = alpha_c(i) + c_inv(jb, i)
                  norm_c_inv = norm_c_inv + c_inv(jb, i)
               END DO
            END DO
            alpha_c(1:nb) = alpha_c(1:nb)/norm_c_inv
            cc_mix = CMPLX(0._dp, 0._dp, KIND=dp)
            DO jb = 1, nb
               DO ig = 1, ng
                  cc_mix(ig) = cc_mix(ig) + &
                               alpha_c(jb)*(mixing_store%rhoin_buffer(jb, ispin)%cc(ig) + &
                                            mixing_store%pulay_beta*mixing_store%res_buffer(jb, ispin)%cc(ig))
               END DO
            END DO
            mixing_store%rhoin_buffer(ibb, ispin)%cc = CMPLX(0._dp, 0._dp, KIND=dp)
            IF (alpha_pulay > 0.0_dp) THEN
               DO ig = 1, ng
                  f_mix = alpha_pulay*kerker_eff(ig)
                  density(ispin)%cc(ig) = f_mix*density(ispin)%cc(ig) + &
                                          (1.0_dp - f_mix)*cc_mix(ig)
                  mixing_store%rhoin_buffer(ibb, ispin)%cc(ig) = density(ispin)%cc(ig)
               END DO
            ELSE
               DO ig = 1, ng
                  density(ispin)%cc(ig) = cc_mix(ig)
                  mixing_store%rhoin_buffer(ibb, ispin)%cc(ig) = density(ispin)%cc(ig)
               END DO
            END IF

            IF (mixing_store%gmix_p .AND. gapw) THEN
               CALL get_qs_env(qs_env=qs_env, rho_atom_set=rho_atom)
               DO iatom = 1, natom
                  IF (mixing_store%paw(iatom)) THEN
                     n1 = SIZE(rho_atom(iatom)%cpc_h(ispin)%r_coef, 1)
                     n2 = SIZE(rho_atom(iatom)%cpc_h(ispin)%r_coef, 2)
                     ALLOCATE (cpc_h_mix(n1, n2))
                     ALLOCATE (cpc_s_mix(n1, n2))

                     mixing_store%cpc_h_res_buffer(ib, iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef - &
                                                                              mixing_store%cpc_h_in_buffer(ib, iatom, ispin)%r_coef
                     mixing_store%cpc_s_res_buffer(ib, iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef - &
                                                                              mixing_store%cpc_s_in_buffer(ib, iatom, ispin)%r_coef
                     cpc_h_mix = 0.0_dp
                     cpc_s_mix = 0.0_dp
                     DO jb = 1, nb
                        cpc_h_mix(:, :) = cpc_h_mix(:, :) + &
                                          alpha_c(jb)*mixing_store%cpc_h_in_buffer(jb, iatom, ispin)%r_coef(:, :) + &
                                          alpha_c(jb)*beta*mixing_store%cpc_h_res_buffer(jb, iatom, ispin)%r_coef(:, :)
                        cpc_s_mix(:, :) = cpc_s_mix(:, :) + &
                                          alpha_c(jb)*mixing_store%cpc_s_in_buffer(jb, iatom, ispin)%r_coef(:, :) + &
                                          alpha_c(jb)*beta*mixing_store%cpc_s_res_buffer(jb, iatom, ispin)%r_coef(:, :)
                     END DO
                     rho_atom(iatom)%cpc_h(ispin)%r_coef = alpha_pulay*rho_atom(iatom)%cpc_h(ispin)%r_coef + &
                                                           (1.0_dp - alpha_pulay)*cpc_h_mix
                     rho_atom(iatom)%cpc_s(ispin)%r_coef = alpha_pulay*rho_atom(iatom)%cpc_s(ispin)%r_coef + &
                                                           (1.0_dp - alpha_pulay)*cpc_s_mix
                     mixing_store%cpc_h_in_buffer(ibb, iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef
                     mixing_store%cpc_s_in_buffer(ibb, iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef
                     DEALLOCATE (cpc_h_mix)
                     DEALLOCATE (cpc_s_mix)
                  END IF
               END DO
            END IF
         END IF ! nb==1

         IF (res_norm > 1.E-14_dp) THEN
            DEALLOCATE (b)
            DEALLOCATE (ev)
            DEALLOCATE (c, c_inv, alpha_c)
         END IF

      END DO ! ispin

      DEALLOCATE (cc_mix)

      CALL timestop(handle)

   END SUBROUTINE pulay_mixing

! **************************************************************************************************
!> \brief Broyden Mixing using as metrics for the residual the Kerer damping factor
!>        The mixing is applied directly on the density expansion in reciprocal space.
!>        For two spins, the mixed vectors are the total density and the magnetization; both
!>        share one Broyden history, since the response of the charge and of the magnetization
!>        are coupled in magnetic metals
!> \param qs_env ...
!> \param mixing_store ...
!> \param density Local vectors with rho(G) and, if they are mixed, P and the auxiliary coordinates.
!> \param para_env ...
!> \par History
!>      03.2009
!>      12.2026 one common history for total density and magnetization
!> \author MI
! **************************************************************************************************

   SUBROUTINE broyden_mixing(qs_env, mixing_store, density, para_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: density(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'broyden_mixing'

      COMPLEX(dp)                                        :: cc_mix, residual
      INTEGER                                            :: handle, i, iatom, ib, ig, ispin, j, jb, &
                                                            n1, n2, natom, nb, nbuffer, ng, nspin
      LOGICAL                                            :: gapw, only_kerker
      REAL(dp)                                           :: alpha_eff, dcpc_h_res, dcpc_s_res, &
                                                            delta_norm, f_mix, inv_err, res_norm, &
                                                            valh, vals, w0
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: c, g
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: a, b
      REAL(dp), DIMENSION(2)                             :: norms
      REAL(dp), DIMENSION(:), POINTER                    :: kerker_eff
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom

      CPASSERT(ASSOCIATED(mixing_store%res_buffer))
      CPASSERT(ASSOCIATED(mixing_store%rhoin))
      CPASSERT(ASSOCIATED(mixing_store%rhoin_old))
      CPASSERT(ASSOCIATED(mixing_store%drho_buffer))
      NULLIFY (dft_control, rho_atom, kerker_eff)
      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control)

      nspin = SIZE(density)
      ng = SIZE(mixing_store%res_buffer(1, 1)%cc)

      w0 = mixing_store%broy_w0
      nbuffer = mixing_store%nbuffer
      gapw = dft_control%qs_control%gapw

      mixing_store%ncall = mixing_store%ncall + 1
      IF (mixing_store%ncall == 1) THEN
         only_kerker = .TRUE.
         nb = 0
         ib = 0
      ELSE
         only_kerker = .FALSE.
         nb = MIN(mixing_store%ncall - 1, nbuffer)
         ib = MODULO(mixing_store%ncall - 2, nbuffer) + 1
      END IF

      IF (gapw) THEN
         CALL get_qs_env(qs_env=qs_env, rho_atom_set=rho_atom)
         natom = SIZE(rho_atom)
      ELSE
         natom = 0
      END IF

      IF (only_kerker) THEN
         DO ispin = 1, nspin
            alpha_eff = MERGE(mixing_store%alpha_mag, mixing_store%alpha, ispin == 2)
            kerker_eff => mixing_store%kerker_factor
            IF (ispin == 2) kerker_eff => mixing_store%kerker_factor_mag
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, f_mix, residual) &
!$OMP SHARED(ng, ispin, mixing_store, density, alpha_eff, kerker_eff)
            DO ig = 1, ng
               residual = density(ispin)%cc(ig) - mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%last_res(ispin)%cc(ig) = residual
               f_mix = alpha_eff*kerker_eff(ig)
               density(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig) + f_mix*residual
               mixing_store%rhoin_old(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%rhoin(ispin)%cc(ig) = density(ispin)%cc(ig)
            END DO
!$OMP END PARALLEL DO

            IF (mixing_store%gmix_p) THEN
               IF (gapw) THEN
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        mixing_store%cpc_h_lastres(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef - &
                                                                          mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        mixing_store%cpc_s_lastres(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef - &
                                                                          mixing_store%cpc_s_in(iatom, ispin)%r_coef

                        rho_atom(iatom)%cpc_h(ispin)%r_coef = alpha_eff*rho_atom(iatom)%cpc_h(ispin)%r_coef + &
                                                              mixing_store%cpc_h_in(iatom, ispin)%r_coef*(1._dp - alpha_eff)
                        rho_atom(iatom)%cpc_s(ispin)%r_coef = alpha_eff*rho_atom(iatom)%cpc_s(ispin)%r_coef + &
                                                              mixing_store%cpc_s_in(iatom, ispin)%r_coef*(1._dp - alpha_eff)

                        mixing_store%cpc_h_old(iatom, ispin)%r_coef = mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        mixing_store%cpc_s_old(iatom, ispin)%r_coef = mixing_store%cpc_s_in(iatom, ispin)%r_coef
                        mixing_store%cpc_h_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef
                        mixing_store%cpc_s_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef
                     END IF
                  END DO
               END IF
            END IF
         END DO
      ELSE

         ALLOCATE (a(nb, nb), b(nb, nb), c(nb), g(nb))
         a = 0.0_dp
         b = 0.0_dp
         c = 0.0_dp
         g = 0.0_dp

         ! residuals and history differences of all spin components, with one common norm
         delta_norm = 0.0_dp
         res_norm = 0.0_dp
         DO ispin = 1, nspin
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, residual) &
!$OMP SHARED(ng, ib, ispin, mixing_store, density) REDUCTION(+:delta_norm, res_norm)
            DO ig = 1, ng
               residual = density(ispin)%cc(ig) - mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%res_buffer(ib, ispin)%cc(ig) = residual - mixing_store%last_res(ispin)%cc(ig)
               mixing_store%last_res(ispin)%cc(ig) = residual
               res_norm = res_norm + &
                          REAL(residual, dp)*REAL(residual, dp) + &
                          AIMAG(residual)*AIMAG(residual)
               delta_norm = delta_norm + &
                            REAL(mixing_store%res_buffer(ib, ispin)%cc(ig), dp)* &
                            REAL(mixing_store%res_buffer(ib, ispin)%cc(ig), dp) + &
                            AIMAG(mixing_store%res_buffer(ib, ispin)%cc(ig))* &
                            AIMAG(mixing_store%res_buffer(ib, ispin)%cc(ig))
               mixing_store%drho_buffer(ib, ispin)%cc(ig) = &
                  mixing_store%rhoin(ispin)%cc(ig) - &
                  mixing_store%rhoin_old(ispin)%cc(ig)
            END DO
!$OMP END PARALLEL DO
         END DO
         norms(:) = [delta_norm, res_norm]
         CALL para_env%sum(norms)
         delta_norm = SQRT(norms(1))
         res_norm = SQRT(norms(2))

         IF (res_norm > 1.E-14_dp) THEN
            DO ispin = 1, nspin
               alpha_eff = MERGE(mixing_store%alpha_mag, mixing_store%alpha, ispin == 2)
               kerker_eff => mixing_store%kerker_factor
               IF (ispin == 2) kerker_eff => mixing_store%kerker_factor_mag
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, f_mix) &
!$OMP SHARED(ng, ib, ispin, mixing_store, delta_norm, alpha_eff, kerker_eff)
               DO ig = 1, ng
                  mixing_store%res_buffer(ib, ispin)%cc(ig) = mixing_store%res_buffer(ib, ispin)%cc(ig)/delta_norm
                  mixing_store%drho_buffer(ib, ispin)%cc(ig) = mixing_store%drho_buffer(ib, ispin)%cc(ig)/delta_norm
                  f_mix = alpha_eff*kerker_eff(ig)
                  mixing_store%drho_buffer(ib, ispin)%cc(ig) = &
                     f_mix*mixing_store%res_buffer(ib, ispin)%cc(ig) + &
                     mixing_store%drho_buffer(ib, ispin)%cc(ig)
               END DO
!$OMP END PARALLEL DO

               IF (mixing_store%gmix_p .AND. gapw) THEN
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        n1 = SIZE(mixing_store%cpc_s_in(iatom, ispin)%r_coef, 1)
                        n2 = SIZE(mixing_store%cpc_s_in(iatom, ispin)%r_coef, 2)
                        DO i = 1, n2
                           DO j = 1, n1
                              mixing_store%dcpc_h_in(ib, iatom, ispin)%r_coef(j, i) = &
                                 (mixing_store%cpc_h_in(iatom, ispin)%r_coef(j, i) - &
                                  mixing_store%cpc_h_old(iatom, ispin)%r_coef(j, i))/delta_norm
                              dcpc_h_res = ((rho_atom(iatom)%cpc_h(ispin)%r_coef(j, i) - &
                                             mixing_store%cpc_h_in(iatom, ispin)%r_coef(j, i)) - &
                                            mixing_store%cpc_h_lastres(iatom, ispin)%r_coef(j, i))/delta_norm
                              mixing_store%cpc_h_lastres(iatom, ispin)%r_coef(j, i) = rho_atom(iatom)%cpc_h(ispin)%r_coef(j, i) - &
                                                                                    mixing_store%cpc_h_in(iatom, ispin)%r_coef(j, i)

                              mixing_store%dcpc_s_in(ib, iatom, ispin)%r_coef(j, i) = &
                                 (mixing_store%cpc_s_in(iatom, ispin)%r_coef(j, i) - &
                                  mixing_store%cpc_s_old(iatom, ispin)%r_coef(j, i))/delta_norm
                              dcpc_s_res = ((rho_atom(iatom)%cpc_s(ispin)%r_coef(j, i) - &
                                             mixing_store%cpc_s_in(iatom, ispin)%r_coef(j, i)) - &
                                            mixing_store%cpc_s_lastres(iatom, ispin)%r_coef(j, i))/delta_norm
                              mixing_store%cpc_s_lastres(iatom, ispin)%r_coef(j, i) = rho_atom(iatom)%cpc_s(ispin)%r_coef(j, i) - &
                                                                                    mixing_store%cpc_s_in(iatom, ispin)%r_coef(j, i)

                              mixing_store%dcpc_h_in(ib, iatom, ispin)%r_coef(j, i) = &
                                 alpha_eff*dcpc_h_res + &
                                 mixing_store%dcpc_h_in(ib, iatom, ispin)%r_coef(j, i)
                              mixing_store%dcpc_s_in(ib, iatom, ispin)%r_coef(j, i) = &
                                 alpha_eff*dcpc_s_res + &
                                 mixing_store%dcpc_s_in(ib, iatom, ispin)%r_coef(j, i)
                           END DO
                        END DO
                     END IF
                  END DO
               END IF
            END DO
            CALL broyden_history_products(mixing_store, ib, para_env, a, c)
            DO jb = 1, nb
               a(jb, jb) = w0 + a(jb, jb)
            END DO
            CALL invert_matrix(a, b, inv_err)

            CALL dgemv('T', nb, nb, 1.0_dp, B, nb, C, 1, 0.0_dp, G, 1)
         ELSE
            IF (ALLOCATED(mixing_store%broyden_gram)) DEALLOCATE (mixing_store%broyden_gram)
         END IF

         DO ispin = 1, nspin
            alpha_eff = MERGE(mixing_store%alpha_mag, mixing_store%alpha, ispin == 2)
            kerker_eff => mixing_store%kerker_factor
            IF (ispin == 2) kerker_eff => mixing_store%kerker_factor_mag
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, jb, cc_mix, f_mix) &
!$OMP SHARED(ng, nb, ispin, mixing_store, density, res_norm, g, alpha_eff, kerker_eff)
            DO ig = 1, ng
               cc_mix = z_zero
               DO jb = 1, nb
                  cc_mix = cc_mix - G(jb)*mixing_store%drho_buffer(jb, ispin)%cc(ig)
               END DO
               f_mix = alpha_eff*kerker_eff(ig)

               IF (res_norm > 1.E-14_dp) density(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig) + &
                                                                 f_mix*mixing_store%last_res(ispin)%cc(ig) + cc_mix
               mixing_store%rhoin_old(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%rhoin(ispin)%cc(ig) = density(ispin)%cc(ig)
            END DO
!$OMP END PARALLEL DO

            IF (mixing_store%gmix_p) THEN
               IF (gapw) THEN
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        n1 = SIZE(mixing_store%cpc_s_in(iatom, ispin)%r_coef, 1)
                        n2 = SIZE(mixing_store%cpc_s_in(iatom, ispin)%r_coef, 2)
                        DO i = 1, n2
                           DO j = 1, n1
                              valh = 0.0_dp
                              vals = 0.0_dp
                              DO jb = 1, nb
                                 valh = valh - G(jb)*mixing_store%dcpc_h_in(jb, iatom, ispin)%r_coef(j, i)
                                 vals = vals - G(jb)*mixing_store%dcpc_s_in(jb, iatom, ispin)%r_coef(j, i)
                              END DO
                              IF (res_norm > 1.E-14_dp) THEN
                                 rho_atom(iatom)%cpc_h(ispin)%r_coef(j, i) = &
                                    alpha_eff*rho_atom(iatom)%cpc_h(ispin)%r_coef(j, i) + &
                                    mixing_store%cpc_h_in(iatom, ispin)%r_coef(j, i)*(1._dp - alpha_eff) + valh
                                 rho_atom(iatom)%cpc_s(ispin)%r_coef(j, i) = &
                                    alpha_eff*rho_atom(iatom)%cpc_s(ispin)%r_coef(j, i) + &
                                    mixing_store%cpc_s_in(iatom, ispin)%r_coef(j, i)*(1._dp - alpha_eff) + vals
                              END IF
                           END DO
                        END DO

                        mixing_store%cpc_h_old(iatom, ispin)%r_coef = mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        mixing_store%cpc_s_old(iatom, ispin)%r_coef = mixing_store%cpc_s_in(iatom, ispin)%r_coef
                        mixing_store%cpc_h_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef
                        mixing_store%cpc_s_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef
                     END IF
                  END DO
               END IF
            END IF
         END DO

         DEALLOCATE (a, b, c, g)
      END IF

      CALL timestop(handle)

   END SUBROUTINE broyden_mixing

! **************************************************************************************************
!> \brief Modified Broyden mixing with dynamic residual weights.
!>        The mixing is applied directly on the density expansion in reciprocal space.
!>        For two spins, total density and magnetization share one history, one weight per
!>        history entry and one set of Broyden coefficients, as in broyden_mixing
!> \param qs_env ...
!> \param mixing_store ...
!> \param density Local vectors with rho(G) and, if they are mixed, P and the auxiliary coordinates.
!> \param para_env ...
! **************************************************************************************************

   SUBROUTINE modified_broyden_mixing(qs_env, mixing_store, density, para_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: density(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'modified_broyden_mixing'

      COMPLEX(dp)                                        :: cc_mix, residual
      INTEGER                                            :: handle, i, iatom, ib, ig, ispin, j, jb, &
                                                            kb, n1, n2, natom, nb, nbuffer, ng, &
                                                            nspin
      LOGICAL                                            :: can_update, gapw, only_kerker
      REAL(dp) :: alpha_eff, broy_w0, broy_wmax, broy_wmin, broy_wref, dcpc_h_res, dcpc_s_res, &
         delta_norm, f_mix, inv_err, res_norm, valh, vals
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: c, g
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: a, b
      REAL(dp), DIMENSION(2)                             :: norms
      REAL(dp), DIMENSION(:), POINTER                    :: kerker_eff
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom

      CPASSERT(ASSOCIATED(mixing_store%res_buffer))
      CPASSERT(ASSOCIATED(mixing_store%rhoin))
      CPASSERT(ASSOCIATED(mixing_store%rhoin_old))
      CPASSERT(ASSOCIATED(mixing_store%drho_buffer))
      CPASSERT(ASSOCIATED(mixing_store%weight))
      NULLIFY (dft_control, rho_atom, kerker_eff)
      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control)

      nspin = SIZE(density)
      ng = SIZE(mixing_store%res_buffer(1, 1)%cc)

      broy_w0 = mixing_store%broy_w0
      broy_wref = mixing_store%wc
      broy_wmax = mixing_store%wmax
      broy_wmin = 1.0_dp
      nbuffer = mixing_store%nbuffer
      gapw = dft_control%qs_control%gapw

      mixing_store%ncall = mixing_store%ncall + 1
      IF (mixing_store%ncall == 1) THEN
         only_kerker = .TRUE.
         nb = 0
         ib = 0
      ELSE
         only_kerker = .FALSE.
         nb = MIN(mixing_store%ncall - 1, nbuffer)
         ib = MODULO(mixing_store%ncall - 2, nbuffer) + 1
      END IF

      IF (gapw) THEN
         CALL get_qs_env(qs_env=qs_env, rho_atom_set=rho_atom)
         natom = SIZE(rho_atom)
      ELSE
         natom = 0
      END IF

      IF (only_kerker) THEN
         DO ispin = 1, nspin
            alpha_eff = MERGE(mixing_store%alpha_mag, mixing_store%alpha, ispin == 2)
            kerker_eff => mixing_store%kerker_factor
            IF (ispin == 2) kerker_eff => mixing_store%kerker_factor_mag
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, f_mix, residual) &
!$OMP SHARED(ng, ispin, mixing_store, density, alpha_eff, kerker_eff)
            DO ig = 1, ng
               residual = density(ispin)%cc(ig) - mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%last_res(ispin)%cc(ig) = residual
               f_mix = alpha_eff*kerker_eff(ig)
               density(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig) + f_mix*residual
               mixing_store%rhoin_old(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%rhoin(ispin)%cc(ig) = density(ispin)%cc(ig)
            END DO
!$OMP END PARALLEL DO

            IF (mixing_store%gmix_p) THEN
               IF (gapw) THEN
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        mixing_store%cpc_h_lastres(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef - &
                                                                          mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        mixing_store%cpc_s_lastres(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef - &
                                                                          mixing_store%cpc_s_in(iatom, ispin)%r_coef

                        rho_atom(iatom)%cpc_h(ispin)%r_coef = alpha_eff*rho_atom(iatom)%cpc_h(ispin)%r_coef + &
                                                              mixing_store%cpc_h_in(iatom, ispin)%r_coef*(1._dp - alpha_eff)
                        rho_atom(iatom)%cpc_s(ispin)%r_coef = alpha_eff*rho_atom(iatom)%cpc_s(ispin)%r_coef + &
                                                              mixing_store%cpc_s_in(iatom, ispin)%r_coef*(1._dp - alpha_eff)

                        mixing_store%cpc_h_old(iatom, ispin)%r_coef = mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        mixing_store%cpc_s_old(iatom, ispin)%r_coef = mixing_store%cpc_s_in(iatom, ispin)%r_coef
                        mixing_store%cpc_h_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef
                        mixing_store%cpc_s_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef
                     END IF
                  END DO
               END IF
            END IF
         END DO
      ELSE

         ALLOCATE (a(nb, nb), b(nb, nb), c(nb), g(nb))
         a = 0.0_dp
         b = 0.0_dp
         c = 0.0_dp
         g = 0.0_dp

         ! residuals and history differences of all spin components, with one common norm
         delta_norm = 0.0_dp
         res_norm = 0.0_dp
         DO ispin = 1, nspin
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, residual) &
!$OMP SHARED(ng, ib, ispin, mixing_store, density) REDUCTION(+:delta_norm, res_norm)
            DO ig = 1, ng
               residual = density(ispin)%cc(ig) - mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%res_buffer(ib, ispin)%cc(ig) = residual - mixing_store%last_res(ispin)%cc(ig)
               mixing_store%last_res(ispin)%cc(ig) = residual
               res_norm = res_norm + &
                          REAL(residual, dp)*REAL(residual, dp) + &
                          AIMAG(residual)*AIMAG(residual)
               delta_norm = delta_norm + &
                            REAL(mixing_store%res_buffer(ib, ispin)%cc(ig), dp)* &
                            REAL(mixing_store%res_buffer(ib, ispin)%cc(ig), dp) + &
                            AIMAG(mixing_store%res_buffer(ib, ispin)%cc(ig))* &
                            AIMAG(mixing_store%res_buffer(ib, ispin)%cc(ig))
               mixing_store%drho_buffer(ib, ispin)%cc(ig) = &
                  mixing_store%rhoin(ispin)%cc(ig) - &
                  mixing_store%rhoin_old(ispin)%cc(ig)
            END DO
!$OMP END PARALLEL DO
         END DO
         norms(:) = [delta_norm, res_norm]
         CALL para_env%sum(norms)
         delta_norm = SQRT(norms(1))
         res_norm = SQRT(norms(2))

         ! one weight per history entry for all spin components, from the common residual norm
         IF (res_norm > (broy_wref/broy_wmax)) THEN
            mixing_store%weight(ib, 1:nspin) = broy_wref/res_norm
         ELSE
            mixing_store%weight(ib, 1:nspin) = broy_wmax
         END IF
         mixing_store%weight(ib, 1:nspin) = MAX(broy_wmin, mixing_store%weight(ib, 1:nspin))
         can_update = res_norm > 1.E-14_dp .AND. delta_norm > 1.E-14_dp

         IF (can_update) THEN
            DO ispin = 1, nspin
               alpha_eff = MERGE(mixing_store%alpha_mag, mixing_store%alpha, ispin == 2)
               kerker_eff => mixing_store%kerker_factor
               IF (ispin == 2) kerker_eff => mixing_store%kerker_factor_mag
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, f_mix) &
!$OMP SHARED(ng, ib, ispin, mixing_store, delta_norm, alpha_eff, kerker_eff)
               DO ig = 1, ng
                  mixing_store%res_buffer(ib, ispin)%cc(ig) = mixing_store%res_buffer(ib, ispin)%cc(ig)/delta_norm
                  mixing_store%drho_buffer(ib, ispin)%cc(ig) = mixing_store%drho_buffer(ib, ispin)%cc(ig)/delta_norm
                  f_mix = alpha_eff*kerker_eff(ig)
                  mixing_store%drho_buffer(ib, ispin)%cc(ig) = &
                     f_mix*mixing_store%res_buffer(ib, ispin)%cc(ig) + &
                     mixing_store%drho_buffer(ib, ispin)%cc(ig)
               END DO
!$OMP END PARALLEL DO

               IF (mixing_store%gmix_p .AND. gapw) THEN
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        n1 = SIZE(mixing_store%cpc_s_in(iatom, ispin)%r_coef, 1)
                        n2 = SIZE(mixing_store%cpc_s_in(iatom, ispin)%r_coef, 2)
                        DO i = 1, n2
                           DO j = 1, n1
                              mixing_store%dcpc_h_in(ib, iatom, ispin)%r_coef(j, i) = &
                                 (mixing_store%cpc_h_in(iatom, ispin)%r_coef(j, i) - &
                                  mixing_store%cpc_h_old(iatom, ispin)%r_coef(j, i))/delta_norm
                              dcpc_h_res = ((rho_atom(iatom)%cpc_h(ispin)%r_coef(j, i) - &
                                             mixing_store%cpc_h_in(iatom, ispin)%r_coef(j, i)) - &
                                            mixing_store%cpc_h_lastres(iatom, ispin)%r_coef(j, i))/delta_norm
                              mixing_store%cpc_h_lastres(iatom, ispin)%r_coef(j, i) = rho_atom(iatom)%cpc_h(ispin)%r_coef(j, i) - &
                                                                                    mixing_store%cpc_h_in(iatom, ispin)%r_coef(j, i)

                              mixing_store%dcpc_s_in(ib, iatom, ispin)%r_coef(j, i) = &
                                 (mixing_store%cpc_s_in(iatom, ispin)%r_coef(j, i) - &
                                  mixing_store%cpc_s_old(iatom, ispin)%r_coef(j, i))/delta_norm
                              dcpc_s_res = ((rho_atom(iatom)%cpc_s(ispin)%r_coef(j, i) - &
                                             mixing_store%cpc_s_in(iatom, ispin)%r_coef(j, i)) - &
                                            mixing_store%cpc_s_lastres(iatom, ispin)%r_coef(j, i))/delta_norm
                              mixing_store%cpc_s_lastres(iatom, ispin)%r_coef(j, i) = rho_atom(iatom)%cpc_s(ispin)%r_coef(j, i) - &
                                                                                    mixing_store%cpc_s_in(iatom, ispin)%r_coef(j, i)

                              mixing_store%dcpc_h_in(ib, iatom, ispin)%r_coef(j, i) = &
                                 alpha_eff*dcpc_h_res + &
                                 mixing_store%dcpc_h_in(ib, iatom, ispin)%r_coef(j, i)
                              mixing_store%dcpc_s_in(ib, iatom, ispin)%r_coef(j, i) = &
                                 alpha_eff*dcpc_s_res + &
                                 mixing_store%dcpc_s_in(ib, iatom, ispin)%r_coef(j, i)
                           END DO
                        END DO
                     END IF
                  END DO
               END IF
            END DO
            CALL broyden_history_products(mixing_store, ib, para_env, a, c)
            DO jb = 1, nb
               c(jb) = mixing_store%weight(jb, 1)*c(jb)
               DO kb = 1, nb
                  a(kb, jb) = mixing_store%weight(kb, 1)*mixing_store%weight(jb, 1)*a(kb, jb)
               END DO
               a(jb, jb) = broy_w0*broy_w0 + a(jb, jb)
            END DO
            CALL invert_matrix(a, b, inv_err)

            CALL dgemv('T', nb, nb, 1.0_dp, B, nb, C, 1, 0.0_dp, G, 1)
         ELSE
            IF (ALLOCATED(mixing_store%broyden_gram)) DEALLOCATE (mixing_store%broyden_gram)
            DO ispin = 1, nspin
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig) SHARED(ng, ib, ispin, mixing_store)
               DO ig = 1, ng
                  mixing_store%res_buffer(ib, ispin)%cc(ig) = z_zero
                  mixing_store%drho_buffer(ib, ispin)%cc(ig) = z_zero
               END DO
!$OMP END PARALLEL DO
            END DO
         END IF

         DO ispin = 1, nspin
            alpha_eff = MERGE(mixing_store%alpha_mag, mixing_store%alpha, ispin == 2)
            kerker_eff => mixing_store%kerker_factor
            IF (ispin == 2) kerker_eff => mixing_store%kerker_factor_mag
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, jb, cc_mix, f_mix) &
!$OMP SHARED(ng, nb, ispin, mixing_store, density, res_norm, g, alpha_eff, kerker_eff)
            DO ig = 1, ng
               cc_mix = z_zero
               DO jb = 1, nb
                  cc_mix = cc_mix - mixing_store%weight(jb, 1)*G(jb)*mixing_store%drho_buffer(jb, ispin)%cc(ig)
               END DO
               f_mix = alpha_eff*kerker_eff(ig)

               IF (res_norm > 1.E-14_dp) density(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig) + &
                                                                 f_mix*mixing_store%last_res(ispin)%cc(ig) + cc_mix
               mixing_store%rhoin_old(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%rhoin(ispin)%cc(ig) = density(ispin)%cc(ig)
            END DO
!$OMP END PARALLEL DO

            IF (mixing_store%gmix_p) THEN
               IF (gapw) THEN
                  DO iatom = 1, natom
                     IF (mixing_store%paw(iatom)) THEN
                        n1 = SIZE(mixing_store%cpc_s_in(iatom, ispin)%r_coef, 1)
                        n2 = SIZE(mixing_store%cpc_s_in(iatom, ispin)%r_coef, 2)
                        DO i = 1, n2
                           DO j = 1, n1
                              valh = 0.0_dp
                              vals = 0.0_dp
                              DO jb = 1, nb
                                 valh = valh - mixing_store%weight(jb, 1)*G(jb)* &
                                        mixing_store%dcpc_h_in(jb, iatom, ispin)%r_coef(j, i)
                                 vals = vals - mixing_store%weight(jb, 1)*G(jb)* &
                                        mixing_store%dcpc_s_in(jb, iatom, ispin)%r_coef(j, i)
                              END DO
                              IF (res_norm > 1.E-14_dp) THEN
                                 rho_atom(iatom)%cpc_h(ispin)%r_coef(j, i) = &
                                    alpha_eff*rho_atom(iatom)%cpc_h(ispin)%r_coef(j, i) + &
                                    mixing_store%cpc_h_in(iatom, ispin)%r_coef(j, i)*(1._dp - alpha_eff) + valh
                                 rho_atom(iatom)%cpc_s(ispin)%r_coef(j, i) = &
                                    alpha_eff*rho_atom(iatom)%cpc_s(ispin)%r_coef(j, i) + &
                                    mixing_store%cpc_s_in(iatom, ispin)%r_coef(j, i)*(1._dp - alpha_eff) + vals
                              END IF
                           END DO
                        END DO

                        mixing_store%cpc_h_old(iatom, ispin)%r_coef = mixing_store%cpc_h_in(iatom, ispin)%r_coef
                        mixing_store%cpc_s_old(iatom, ispin)%r_coef = mixing_store%cpc_s_in(iatom, ispin)%r_coef
                        mixing_store%cpc_h_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_h(ispin)%r_coef
                        mixing_store%cpc_s_in(iatom, ispin)%r_coef = rho_atom(iatom)%cpc_s(ispin)%r_coef
                     END IF
                  END DO
               END IF
            END IF
         END DO

         DEALLOCATE (a, b, c, g)
      END IF

      CALL timestop(handle)

   END SUBROUTINE modified_broyden_mixing

! **************************************************************************************************
!> \brief Update the metric products for the replaced Broyden history entry.
!> \param mixing_store Mixing history and unweighted overlap matrix.
!> \param ib Ring buffer entry replaced in this iteration.
!> \param para_env Parallel environment.
!> \param a Symmetric history overlap matrix, before weights and regularization.
!> \param c History projections of the current residual.
! **************************************************************************************************
   SUBROUTINE broyden_history_products(mixing_store, ib, para_env, a, c)
      TYPE(mixing_storage_type), INTENT(INOUT)           :: mixing_store
      INTEGER, INTENT(IN)                                :: ib
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(dp), INTENT(OUT)                              :: a(:, :), c(:)

      COMPLEX(dp)                                        :: history_j, history_k, residual
      INTEGER                                            :: first, ig, ispin, jb, kb, last, nb, ng
      REAL(dp)                                           :: overlap, projection, products(SIZE(c), 2)

      nb = SIZE(c)
      ng = mixing_store%ig_max
      first = ib
      last = ib
      IF (.NOT. ALLOCATED(mixing_store%broyden_gram)) THEN
         ALLOCATE (mixing_store%broyden_gram(mixing_store%nbuffer, mixing_store%nbuffer))
         ! Reconstruct any retained history after a metric change or a skipped step.
         first = 1
         last = nb
      END IF

      DO kb = first, last
         products = 0.0_dp
         DO ispin = 1, SIZE(mixing_store%last_res)
!$OMP PARALLEL DEFAULT(NONE) SHARED(mixing_store, ispin, ng, nb, kb) &
!$OMP PRIVATE(ig, jb, history_j, history_k, residual, overlap, projection) REDUCTION(+:products)
            DO jb = 1, nb
               overlap = 0.0_dp
               projection = 0.0_dp
!$OMP DO SCHEDULE(STATIC)
               DO ig = 1, ng
                  history_j = mixing_store%res_buffer(jb, ispin)%cc(ig)
                  history_k = mixing_store%res_buffer(kb, ispin)%cc(ig)
                  residual = mixing_store%last_res(ispin)%cc(ig)
                  overlap = overlap + mixing_store%p_metric(ig)*( &
                            REAL(history_j, dp)*REAL(history_k, dp) + AIMAG(history_j)*AIMAG(history_k))
                  projection = projection + mixing_store%p_metric(ig)*( &
                               REAL(history_j, dp)*REAL(residual, dp) + AIMAG(history_j)*AIMAG(residual))
               END DO
!$OMP END DO NOWAIT
               products(jb, 1) = overlap
               products(jb, 2) = projection
            END DO
!$OMP END PARALLEL
         END DO
         CALL para_env%sum(products)
         mixing_store%broyden_gram(:nb, kb) = products(:, 1)
         mixing_store%broyden_gram(kb, :nb) = products(:, 1)
      END DO
      a = mixing_store%broyden_gram(:nb, :nb)
      c = products(:, 2)
   END SUBROUTINE broyden_history_products

! **************************************************************************************************
!> \brief Multisecant scheme to perform charge density Mixing
!>        The mixing is applied directly on the density in reciprocal space,
!>        therefore it affects the potentials
!>        on the grid. The density matrix is only mixed if Hartree-Fock exchange is computed from it
!>
!>        Multisecant form of Broyden's second method, L. D. Marks and D. R. Luke,
!>        Phys. Rev. B 78, 075114 (2008). ρ_n(G) is the density used in step n and
!>        g_n(G) = ρ_out(G) - ρ_n(G) its residual. The next density is
!>
!>           ρ_n+1(G) = ρ_n(G) + p(G) + σ K(G) u(G)
!>
!>           p(G) = - Σ_j [ρ_j(G) - ρ_n(G)] z_j     (step predicted by the stored steps j)
!>           u(G) = g_n(G) - Σ_j y_j(G) z_j         (part of g_n not described by the stored steps)
!>           y_j(G) = g_j(G) - g_n(G)
!>
!>        σ: step size, K(G): Kerker factor. The coefficients z_j are a fit of g_n(G) by the y_j(G),
!>        stabilized by λ (REGULARIZATION):
!>
!>           Σ_j [(y_i|y_j) + λ δ_ij] z_j = (y_i|g_n)     (a|b) = Re Σ_G w(G) a*(G) b(G)
!>
!>        For this fit ρ_j - ρ_n and y_j are both divided by the norm of y_j. The weight w(G) is 1
!>        for low G vectors and one common number for high G vectors, so that both contribute.
!>        All sums over G contain the total density and the magnetization density.
!> \param qs_env ...
!> \param mixing_store ...
!> \param density Local vectors with rho(G) and, if they are mixed, P and the auxiliary coordinates.
!> \param para_env ...
!> \param g2 Squared physical G vectors; auxiliary coordinates are not Fourier modes.
!> \par History
!>      05.2009
!> \author MI
! **************************************************************************************************
   SUBROUTINE multisecant_mixing(qs_env, mixing_store, density, para_env, g2)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: density(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: g2(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'multisecant_mixing'
      REAL(KIND=dp), PARAMETER                           :: g2_low_high = 4.0_dp, &
                                                            min_step_fraction = 0.1_dp

      COMPLEX(dp), ALLOCATABLE, DIMENSION(:, :)          :: pgn, ugn
      COMPLEX(dp), ALLOCATABLE, DIMENSION(:, :, :)       :: res_matrix, step_matrix
      INTEGER                                            :: handle, ib, ib_next, ispin, jb, kb, nb, &
                                                            nbuffer, ng, ng_pw, nspin
      REAL(dp)                                           :: gn_norm, inv_err, pgn_norm, step_size, &
                                                            w_high
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: norm_low, norm_res, norm_up, res_gn, &
                                                            weight, z
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: b_matrix, binv_matrix
      REAL(dp), DIMENSION(:), POINTER                    :: kerker_eff

      CPASSERT(ASSOCIATED(mixing_store))

      CALL timeset(routineN, handle)

      nspin = SIZE(density)
      ng = SIZE(density(1)%cc)
      ng_pw = SIZE(g2)
      nbuffer = mixing_store%nbuffer

      ! determine the step number, and multisecant iteration
      nb = MIN(mixing_store%ncall, nbuffer - 1)
      ib = MODULO(mixing_store%ncall, nbuffer) + 1
      mixing_store%ncall = mixing_store%ncall + 1
      ib_next = MODULO(mixing_store%ncall, nbuffer) + 1

      ! residual of the density that entered this step
      DO ispin = 1, nspin
         ! Start from the last accepted state, including skipped/simple mixing steps.
         IF (nb == 0) mixing_store%rhoin_buffer(ib, ispin)%cc = mixing_store%rhoin(ispin)%cc
         mixing_store%res_buffer(ib, ispin)%cc = density(ispin)%cc - &
                                                 mixing_store%rhoin_buffer(ib, ispin)%cc
      END DO

      IF (nb == 0) THEN
         CALL gmix_potential_only(qs_env, mixing_store, density)
      ELSE
         ALLOCATE (step_matrix(ng, nb, nspin), res_matrix(ng, nb, nspin))
         ALLOCATE (pgn(ng, nspin), ugn(ng, nspin))
         ALLOCATE (norm_res(nb), norm_low(nb), norm_up(nb), res_gn(nb), z(nb), weight(ng))
         ALLOCATE (b_matrix(nb, nb), binv_matrix(nb, nb))

         ! steps ρ_j - ρ_n and residual differences y_j with respect to the present step
         norm_res = 0.0_dp
         norm_low = 0.0_dp
         norm_up = 0.0_dp
         DO jb = 1, nb
            kb = MERGE(jb, jb + 1, jb < ib)
            DO ispin = 1, nspin
               step_matrix(:, jb, ispin) = mixing_store%rhoin_buffer(kb, ispin)%cc - &
                                           mixing_store%rhoin_buffer(ib, ispin)%cc
               res_matrix(:, jb, ispin) = mixing_store%res_buffer(kb, ispin)%cc - &
                                          mixing_store%res_buffer(ib, ispin)%cc
               norm_res(jb) = norm_res(jb) + SUM(ABS(res_matrix(:, jb, ispin))**2)
               norm_low(jb) = norm_low(jb) + &
                              SUM(ABS(res_matrix(:ng_pw, jb, ispin))**2, MASK=g2 < g2_low_high)
               norm_up(jb) = norm_up(jb) + &
                             SUM(ABS(res_matrix(:ng_pw, jb, ispin))**2, MASK=g2 >= g2_low_high)
            END DO
         END DO
         CALL para_env%sum(norm_res)
         CALL para_env%sum(norm_low)
         CALL para_env%sum(norm_up)
         norm_res = SQRT(norm_res)
         ! the column of a step that did not change the residual is zero and stays zero
         WHERE (norm_res <= 0.0_dp) norm_res = 1.0_dp

         ! weight w(G) of the fit, g2_low_high [bohr^-2] separates the low from the high G vectors
         weight = 1.0_dp
         ! Auxiliary-only changes have no Fourier low/high norm to rebalance.
         IF (ANY(norm_low > 0.0_dp) .AND. ANY(norm_up > 0.0_dp)) THEN
            w_high = SUM(SQRT(norm_low)/norm_res)/SUM(SQRT(norm_up)/norm_res)
            WHERE (g2 >= g2_low_high) weight(:ng_pw) = w_high
         END IF

         DO jb = 1, nb
            step_matrix(:, jb, :) = step_matrix(:, jb, :)/norm_res(jb)
            res_matrix(:, jb, :) = res_matrix(:, jb, :)/norm_res(jb)
         END DO

         ! coefficients z_j of the stored steps
         b_matrix = 0.0_dp
         res_gn = 0.0_dp
         DO ispin = 1, nspin
            DO jb = 1, nb
               DO kb = 1, nb
                  b_matrix(kb, jb) = b_matrix(kb, jb) + &
                                     SUM(weight*REAL(CONJG(res_matrix(:, kb, ispin))* &
                                                     res_matrix(:, jb, ispin), dp))
               END DO
               res_gn(jb) = res_gn(jb) + &
                            SUM(weight*REAL(CONJG(res_matrix(:, jb, ispin))* &
                                            mixing_store%res_buffer(ib, ispin)%cc, dp))
            END DO
         END DO
         CALL para_env%sum(b_matrix)
         CALL para_env%sum(res_gn)
         DO jb = 1, nb
            b_matrix(jb, jb) = b_matrix(jb, jb) + mixing_store%reg_par
         END DO
         CALL invert_matrix(b_matrix, binv_matrix, inv_err)
         z(:) = MATMUL(binv_matrix, res_gn)

         ! step p predicted by the stored steps and part u of the residual not described by them
         DO ispin = 1, nspin
            pgn(:, ispin) = 0.0_dp
            ugn(:, ispin) = 0.0_dp
            DO jb = 1, nb
               pgn(:, ispin) = pgn(:, ispin) - step_matrix(:, jb, ispin)*z(jb)
               ugn(:, ispin) = ugn(:, ispin) - res_matrix(:, jb, ispin)*z(jb)
            END DO
            ugn(:, ispin) = mixing_store%res_buffer(ib, ispin)%cc + ugn(:, ispin)
         END DO

         ! step size for u: σ = MAX_STEP or, with R_FACTOR > 0, σ = R_FACTOR*|p|/|g_n|, restricted to
         ! min_step_fraction*MAX_STEP ... MAX_STEP. With σ = 0 the density would never change again
         ! once g_n is orthogonal to all y_j (p = 0).
         step_size = mixing_store%sigma_max
         IF (mixing_store%r_step > 0.0_dp) THEN
            pgn_norm = SUM(ABS(pgn)**2)
            gn_norm = 0.0_dp
            DO ispin = 1, nspin
               gn_norm = gn_norm + SUM(ABS(mixing_store%res_buffer(ib, ispin)%cc)**2)
            END DO
            CALL para_env%sum(pgn_norm)
            CALL para_env%sum(gn_norm)
            IF (gn_norm > 0.0_dp) THEN
               step_size = MAX(min_step_fraction*step_size, &
                               MIN(step_size, mixing_store%r_step*SQRT(pgn_norm/gn_norm)))
            END IF
         END IF

         ! the Kerker factor damps only u, p already contains the response of the density
         DO ispin = 1, nspin
            kerker_eff => mixing_store%kerker_factor
            IF (ispin == 2) kerker_eff => mixing_store%kerker_factor_mag
            density(ispin)%cc = mixing_store%rhoin_buffer(ib, ispin)%cc + pgn(:, ispin) + &
                                step_size*kerker_eff*ugn(:, ispin)
         END DO
      END IF

      DO ispin = 1, nspin
         mixing_store%rhoin_buffer(ib_next, ispin)%cc = density(ispin)%cc
         mixing_store%rhoin(ispin)%cc = density(ispin)%cc
      END DO

      CALL timestop(handle)

   END SUBROUTINE multisecant_mixing

END MODULE qs_gspace_mixing
