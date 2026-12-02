!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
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
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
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
   USE qs_mixing_utils,                 ONLY: mixing_density
   USE qs_rho_atom_types,               ONLY: rho_atom_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_gspace_mixing'

   PUBLIC :: gspace_mixing

CONTAINS

! **************************************************************************************************
!> \brief  Driver for the g-space mixing, calls the proper routine given the
!>requested method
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
      LOGICAL                                            :: gapw
      REAL(KIND=dp), DIMENSION(:), POINTER               :: tot_rho_r
      TYPE(cp_1d_z_p_type), ALLOCATABLE                  :: density(:)
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control)
      IF (.NOT. (dft_control%qs_control%dftb .OR. dft_control%qs_control%xtb .OR. &
                 dft_control%qs_control%semi_empirical)) THEN

         CPASSERT(ASSOCIATED(mixing_store))
         NULLIFY (rho_atom, rho_g, rho_r, tot_rho_r)
         CALL qs_rho_get(rho, rho_g=rho_g, rho_r=rho_r, tot_rho_r=tot_rho_r)

         nspin = SIZE(rho_g, 1)
         CALL mixing_density(mixing_store, rho_g, density, auxiliary)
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
            CPASSERT(.NOT. gapw)
            CPASSERT(rho_g(1)%pw_grid%ngpts < HUGE(ng) - mixing_store%naux)
            CALL multisecant_mixing(mixing_store, density, para_env, rho_g(1)%pw_grid%gsq, &
                                    INT(rho_g(1)%pw_grid%ngpts) + mixing_store%naux)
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

         IF (mixing_store%naux > 0) THEN
            IF (ALLOCATED(mixing_store%aux_buffer)) THEN
               ng = SIZE(rho_g(1)%array)
               DO ispin = 1, nspin
                  rho_g(ispin)%array = density(ispin)%cc(:ng)
                  auxiliary(:, ispin) = REAL(density(ispin)%cc(ng + 1:), dp)*rho_g(ispin)%pw_grid%vol
               END DO
            END IF
            CALL para_env%bcast(auxiliary, 0)
         END IF
         ! A skipped update already has a consistent real-space density.
         IF (iter_count + 1 <= mixing_store%nskip_mixing) THEN
            CALL timestop(handle)
            RETURN
         END IF
         DO ispin = 1, nspin
            CALL pw_transfer(rho_g(ispin), rho_r(ispin))
            tot_rho_r(ispin) = pw_integrate_function(rho_r(ispin), isign=-1)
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
!>        thus affecting only the caluclation of the potential, but not the denisity matrix
!> \param qs_env ...
!> \param mixing_store ...
!> \param density Local mixing vectors, including any auxiliary coordinates.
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
!>        on the grid but not the density matrix
!> \param qs_env ...
!> \param mixing_store ...
!> \param density Local mixing vectors, including any auxiliary coordinates.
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
      LOGICAL                                            :: gapw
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

            CALL invert_matrix(c, c_inv, inv_err, improve=.TRUE.)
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
!> \param density Local mixing vectors, including any auxiliary coordinates.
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

      COMPLEX(dp)                                        :: cc_mix
      COMPLEX(dp), ALLOCATABLE, DIMENSION(:, :)          :: res_rho
      INTEGER                                            :: handle, i, iatom, ib, ig, ispin, j, jb, &
                                                            n1, n2, natom, nb, nbuffer, ng, nspin
      LOGICAL                                            :: gapw, only_kerker
      REAL(dp)                                           :: alpha_eff, dcpc_h_res, dcpc_s_res, &
                                                            delta_norm, f_mix, inv_err, res_norm, &
                                                            valh, vals, w0
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: c, c_spin, g
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: a, a_spin, b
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

      ALLOCATE (res_rho(ng, nspin))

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
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, f_mix) &
!$OMP SHARED(ng, ispin, mixing_store, density, res_rho, alpha_eff, kerker_eff)
            DO ig = 1, ng
               res_rho(ig, ispin) = density(ispin)%cc(ig) - mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%last_res(ispin)%cc(ig) = res_rho(ig, ispin)
               f_mix = alpha_eff*kerker_eff(ig)
               density(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig) + f_mix*res_rho(ig, ispin)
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

         ALLOCATE (a(nb, nb), a_spin(nb, nb), b(nb, nb), c(nb), c_spin(nb), g(nb))
         a = 0.0_dp
         b = 0.0_dp
         c = 0.0_dp
         g = 0.0_dp

         ! residuals and history differences of all spin components, with one common norm
         delta_norm = 0.0_dp
         res_norm = 0.0_dp
         DO ispin = 1, nspin
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig) &
!$OMP SHARED(ng, ib, ispin, mixing_store, density, res_rho) REDUCTION(+:delta_norm, res_norm)
            DO ig = 1, ng
               res_rho(ig, ispin) = density(ispin)%cc(ig) - mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%res_buffer(ib, ispin)%cc(ig) = res_rho(ig, ispin) - mixing_store%last_res(ispin)%cc(ig)
               mixing_store%last_res(ispin)%cc(ig) = res_rho(ig, ispin)
               res_norm = res_norm + &
                          REAL(res_rho(ig, ispin), dp)*REAL(res_rho(ig, ispin), dp) + &
                          AIMAG(res_rho(ig, ispin))*AIMAG(res_rho(ig, ispin))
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

               CALL broyden_history_products(mixing_store%res_buffer(1:nb, ispin), res_rho(:, ispin), &
                                             mixing_store%p_metric, mixing_store%ig_max, a_spin, c_spin)
               a(:, :) = a(:, :) + a_spin(:, :)
               c(:) = c(:) + c_spin(:)
            END DO
            CALL para_env%sum(a)
            CALL para_env%sum(c)
            DO jb = 1, nb
               a(jb, jb) = w0 + a(jb, jb)
            END DO
            CALL invert_matrix(a, b, inv_err)

            CALL dgemv('T', nb, nb, 1.0_dp, B, nb, C, 1, 0.0_dp, G, 1)
         END IF

         DO ispin = 1, nspin
            alpha_eff = MERGE(mixing_store%alpha_mag, mixing_store%alpha, ispin == 2)
            kerker_eff => mixing_store%kerker_factor
            IF (ispin == 2) kerker_eff => mixing_store%kerker_factor_mag
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, jb, cc_mix, f_mix) &
!$OMP SHARED(ng, nb, ispin, mixing_store, density, res_rho, res_norm, g, alpha_eff, kerker_eff)
            DO ig = 1, ng
               cc_mix = z_zero
               DO jb = 1, nb
                  cc_mix = cc_mix - G(jb)*mixing_store%drho_buffer(jb, ispin)%cc(ig)
               END DO
               f_mix = alpha_eff*kerker_eff(ig)

               IF (res_norm > 1.E-14_dp) density(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig) + &
                                                                 f_mix*res_rho(ig, ispin) + cc_mix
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

         DEALLOCATE (a, a_spin, b, c, c_spin, g)
      END IF

      DEALLOCATE (res_rho)

      CALL timestop(handle)

   END SUBROUTINE broyden_mixing

! **************************************************************************************************
!> \brief Modified Broyden mixing with dynamic residual weights.
!>        The mixing is applied directly on the density expansion in reciprocal space.
!>        For two spins, total density and magnetization share one history, one weight per
!>        history entry and one set of Broyden coefficients, as in broyden_mixing
!> \param qs_env ...
!> \param mixing_store ...
!> \param density Local mixing vectors, including any auxiliary coordinates.
!> \param para_env ...
! **************************************************************************************************

   SUBROUTINE modified_broyden_mixing(qs_env, mixing_store, density, para_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: density(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'modified_broyden_mixing'

      COMPLEX(dp)                                        :: cc_mix
      COMPLEX(dp), ALLOCATABLE, DIMENSION(:, :)          :: res_rho
      INTEGER                                            :: handle, i, iatom, ib, ig, ispin, j, jb, &
                                                            kb, n1, n2, natom, nb, nbuffer, ng, &
                                                            nspin
      LOGICAL                                            :: can_update, gapw, only_kerker
      REAL(dp) :: alpha_eff, broy_w0, broy_wmax, broy_wmin, broy_wref, dcpc_h_res, dcpc_s_res, &
         delta_norm, f_mix, inv_err, res_norm, valh, vals
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: c, c_spin, g
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: a, a_spin, b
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

      ALLOCATE (res_rho(ng, nspin))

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
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig, f_mix) &
!$OMP SHARED(ng, ispin, mixing_store, density, res_rho, alpha_eff, kerker_eff)
            DO ig = 1, ng
               res_rho(ig, ispin) = density(ispin)%cc(ig) - mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%last_res(ispin)%cc(ig) = res_rho(ig, ispin)
               f_mix = alpha_eff*kerker_eff(ig)
               density(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig) + f_mix*res_rho(ig, ispin)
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

         ALLOCATE (a(nb, nb), a_spin(nb, nb), b(nb, nb), c(nb), c_spin(nb), g(nb))
         a = 0.0_dp
         b = 0.0_dp
         c = 0.0_dp
         g = 0.0_dp

         ! residuals and history differences of all spin components, with one common norm
         delta_norm = 0.0_dp
         res_norm = 0.0_dp
         DO ispin = 1, nspin
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(ig) &
!$OMP SHARED(ng, ib, ispin, mixing_store, density, res_rho) REDUCTION(+:delta_norm, res_norm)
            DO ig = 1, ng
               res_rho(ig, ispin) = density(ispin)%cc(ig) - mixing_store%rhoin(ispin)%cc(ig)
               mixing_store%res_buffer(ib, ispin)%cc(ig) = res_rho(ig, ispin) - mixing_store%last_res(ispin)%cc(ig)
               mixing_store%last_res(ispin)%cc(ig) = res_rho(ig, ispin)
               res_norm = res_norm + &
                          REAL(res_rho(ig, ispin), dp)*REAL(res_rho(ig, ispin), dp) + &
                          AIMAG(res_rho(ig, ispin))*AIMAG(res_rho(ig, ispin))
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

               CALL broyden_history_products(mixing_store%res_buffer(1:nb, ispin), res_rho(:, ispin), &
                                             mixing_store%p_metric, mixing_store%ig_max, a_spin, c_spin)
               a(:, :) = a(:, :) + a_spin(:, :)
               c(:) = c(:) + c_spin(:)
            END DO
            CALL para_env%sum(a)
            CALL para_env%sum(c)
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
!$OMP SHARED(ng, nb, ispin, mixing_store, density, res_rho, res_norm, g, alpha_eff, kerker_eff)
            DO ig = 1, ng
               cc_mix = z_zero
               DO jb = 1, nb
                  cc_mix = cc_mix - mixing_store%weight(jb, 1)*G(jb)*mixing_store%drho_buffer(jb, ispin)%cc(ig)
               END DO
               f_mix = alpha_eff*kerker_eff(ig)

               IF (res_norm > 1.E-14_dp) density(ispin)%cc(ig) = mixing_store%rhoin(ispin)%cc(ig) + &
                                                                 f_mix*res_rho(ig, ispin) + cc_mix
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

         DEALLOCATE (a, a_spin, b, c, c_spin, g)
      END IF

      DEALLOCATE (res_rho)

      CALL timestop(handle)

   END SUBROUTINE modified_broyden_mixing

! **************************************************************************************************
!> \brief Local metric products for Broyden history vectors and the current residual.
!> \param history Normalized residual differences.
!> \param residual Current residual.
!> \param metric Mixing metric.
!> \param ng Number of local entries included in the metric.
!> \param a Symmetric history overlap matrix.
!> \param c History projections of the current residual.
! **************************************************************************************************
   SUBROUTINE broyden_history_products(history, residual, metric, ng, a, c)
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: history(:)
      COMPLEX(dp), INTENT(IN)                            :: residual(:)
      REAL(dp), INTENT(IN)                               :: metric(:)
      INTEGER, INTENT(IN)                                :: ng
      REAL(dp), INTENT(OUT)                              :: a(:, :), c(:)

      INTEGER                                            :: ig, jb, kb, nb
      REAL(dp)                                           :: prod

      nb = SIZE(history)
      a(:, :) = 0.0_dp
      c(:) = 0.0_dp
      ! Partition the long vectors; each thread accumulates private small arrays.
!$OMP PARALLEL DEFAULT(NONE) SHARED(history, residual, metric, ng, nb) &
!$OMP PRIVATE(ig, jb, kb, prod) REDUCTION(+:A, c)
      DO jb = 1, nb
         DO kb = jb, nb
            prod = 0.0_dp
!$OMP DO SCHEDULE(STATIC)
            DO ig = 1, ng
               prod = prod + metric(ig)*( &
                      REAL(history(jb)%cc(ig), dp)*REAL(history(kb)%cc(ig), dp) + &
                      AIMAG(history(jb)%cc(ig))*AIMAG(history(kb)%cc(ig)))
            END DO
!$OMP END DO NOWAIT
            a(kb, jb) = prod
         END DO
         prod = 0.0_dp
!$OMP DO SCHEDULE(STATIC)
         DO ig = 1, ng
            prod = prod + metric(ig)*( &
                   REAL(history(jb)%cc(ig), dp)*REAL(residual(ig), dp) + &
                   AIMAG(history(jb)%cc(ig))*AIMAG(residual(ig)))
         END DO
!$OMP END DO NOWAIT
         c(jb) = prod
      END DO
!$OMP END PARALLEL
      DO jb = 1, nb
         DO kb = jb + 1, nb
            a(jb, kb) = a(kb, jb)
         END DO
      END DO
   END SUBROUTINE broyden_history_products

! **************************************************************************************************
!> \brief Multisecant scheme to perform charge density Mixing
!>        as preconditioner we use the Kerker damping factor
!>        The mixing is applied directly on the density in reciprocal space,
!>        therefore it affects the potentials
!>        on the grid but not the density matrix
!> \param mixing_store ...
!> \param density Local mixing vectors, including any auxiliary coordinates.
!> \param para_env ...
!> \param g2 Squared physical G vectors; auxiliary coordinates are not Fourier modes.
!> \param ng_global Total distributed vector length including auxiliary coordinates.
!> \par History
!>      05.2009
!> \author MI
! **************************************************************************************************
   SUBROUTINE multisecant_mixing(mixing_store, density, para_env, g2, ng_global)

      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: density(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: g2(:)
      INTEGER, INTENT(IN)                                :: ng_global

      CHARACTER(LEN=*), PARAMETER :: routineN = 'multisecant_mixing'
      COMPLEX(KIND=dp), PARAMETER                        :: cmone = (-1.0_dp, 0.0_dp), &
                                                            cone = (1.0_dp, 0.0_dp), &
                                                            czero = (0.0_dp, 0.0_dp)

      COMPLEX(dp)                                        :: saa, yaa
      COMPLEX(dp), ALLOCATABLE, DIMENSION(:)             :: gn_global, pgn, res_matrix_global, &
                                                            tmp_vec, ugn
      COMPLEX(dp), ALLOCATABLE, DIMENSION(:, :)          :: a_matrix, res_matrix, sa, step_matrix, ya
      COMPLEX(dp), DIMENSION(:), POINTER                 :: gn
      INTEGER                                            :: handle, ib, ib_next, ib_prev, ig, &
                                                            ig_global, iig, ispin, jb, kb, nb, &
                                                            nbuffer, ng, nspin
      LOGICAL                                            :: use_zgemm, use_zgemm_rev
      REAL(dp) :: alpha, alpha_eff, f_mix, gn_norm, gn_norm_old, inv_err, n_low, n_up, pgn_norm, &
         prec, r_step, reg_par, sigma_max, sigma_tilde, step_size
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: norm_res, norm_res_low, norm_res_up
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: b_matrix, binv_matrix
      REAL(dp), DIMENSION(:), POINTER                    :: kerker_eff
      REAL(dp), SAVE                                     :: sigma_old = 1.0_dp

      CPASSERT(ASSOCIATED(mixing_store))

      CALL timeset(routineN, handle)

      NULLIFY (gn)

      use_zgemm = .FALSE.
      use_zgemm_rev = .TRUE.

      ! prepare the parameters

      nspin = SIZE(density)
      ng = SIZE(mixing_store%rhoin_buffer(1, 1)%cc)
      alpha = mixing_store%alpha

      sigma_max = mixing_store%sigma_max
      reg_par = mixing_store%reg_par
      r_step = mixing_store%r_step
      nbuffer = mixing_store%nbuffer

      ! determine the step number, and multisecant iteration
      nb = MIN(mixing_store%ncall, nbuffer - 1)
      ib = MODULO(mixing_store%ncall, nbuffer) + 1
      IF (mixing_store%ncall > 0) THEN
         ib_prev = MODULO(mixing_store%ncall - 1, nbuffer) + 1
      ELSE
         ib_prev = 0
      END IF
      mixing_store%ncall = mixing_store%ncall + 1
      ib_next = MODULO(mixing_store%ncall, nbuffer) + 1

      ! compute the residual gn and its norm gn_norm
      DO ispin = 1, nspin
         ! Start from the last accepted state, including skipped/simple mixing steps.
         IF (nb == 0) mixing_store%rhoin_buffer(ib, ispin)%cc = mixing_store%rhoin(ispin)%cc
         gn => mixing_store%res_buffer(ib, ispin)%cc
         gn_norm = 0.0_dp
         DO ig = 1, ng
            gn(ig) = (density(ispin)%cc(ig) - mixing_store%rhoin_buffer(ib, ispin)%cc(ig))
            gn_norm = gn_norm + &
                      REAL(gn(ig), dp)*REAL(gn(ig), dp) + AIMAG(gn(ig))*AIMAG(gn(ig))
         END DO
         CALL para_env%sum(gn_norm)
         gn_norm = SQRT(gn_norm)
         mixing_store%norm_res_buffer(ib, ispin) = gn_norm
      END DO

      IF (nb == 0) THEN
         !simple mixing
         DO ispin = 1, nspin
            IF (ispin >= 2 .AND. nspin >= 2) THEN
               alpha_eff = mixing_store%alpha_mag
               kerker_eff => mixing_store%kerker_factor_mag
            ELSE
               alpha_eff = mixing_store%alpha
               kerker_eff => mixing_store%kerker_factor
            END IF
            DO ig = 1, ng
               f_mix = alpha_eff*kerker_eff(ig)
               density(ispin)%cc(ig) = mixing_store%rhoin_buffer(1, ispin)%cc(ig) + &
                                       f_mix*mixing_store%res_buffer(1, ispin)%cc(ig)
               mixing_store%rhoin_buffer(ib_next, ispin)%cc(ig) = density(ispin)%cc(ig)
            END DO
         END DO
         CALL timestop(handle)
         RETURN
      END IF

      ! allocate temporary arrays
      ! step_matrix  S ngxnb
      ALLOCATE (step_matrix(ng, nb))
      ! res_matrix Y  ngxnb
      ALLOCATE (res_matrix(ng, nb))
      ! matrix A  nbxnb
      ALLOCATE (a_matrix(nb, ng_global))
      ! PSI nb vector of norms
      ALLOCATE (norm_res(nb))
      ALLOCATE (norm_res_low(nb))
      ALLOCATE (norm_res_up(nb))

      ! matrix B   nbxnb
      ALLOCATE (b_matrix(nb, nb))
      ! matrix B_inv   nbxnb
      ALLOCATE (binv_matrix(nb, nb))

      ALLOCATE (gn_global(ng_global))
      ALLOCATE (res_matrix_global(ng_global))
      IF (use_zgemm) THEN
         ALLOCATE (sa(ng, ng_global))
         ALLOCATE (ya(ng, ng_global))
      END IF
      IF (use_zgemm_rev) THEN
         ALLOCATE (tmp_vec(nb))
      END IF
      ALLOCATE (pgn(ng))
      ALLOCATE (ugn(ng))

      DO ispin = 1, nspin
         ! Select spin-channel-specific mixing parameters
         IF (ispin >= 2 .AND. nspin >= 2) THEN
            alpha_eff = mixing_store%alpha_mag
            kerker_eff => mixing_store%kerker_factor_mag
         ELSE
            alpha_eff = mixing_store%alpha
            kerker_eff => mixing_store%kerker_factor
         END IF
         ! generate the global vector with the present residual
         gn => mixing_store%res_buffer(ib, ispin)%cc
         gn_global = z_zero
         DO ig = 1, ng
            ig_global = mixing_store%ig_global_index(ig)
            gn_global(ig_global) = gn(ig)
         END DO
         CALL para_env%sum(gn_global)

         ! compute steps (matrix S) and residual differences (matrix Y)
         ! with respect to the present
         ! step and the present residual (use stored rho_in and res_buffer)

         ! These quantities are pre-conditioned by means of Kerker factor multipliccation

         DO jb = 1, nb + 1
            IF (jb < ib) THEN
               kb = jb
            ELSE IF (jb > ib) THEN
               kb = jb - 1
            ELSE
               CYCLE
            END IF
            norm_res(kb) = 0.0_dp
            norm_res_low(kb) = 0.0_dp
            norm_res_up(kb) = 0.0_dp
            DO ig = 1, ng

               prec = 1.0_dp

               step_matrix(ig, kb) = prec*(mixing_store%rhoin_buffer(jb, ispin)%cc(ig) - &
                                           mixing_store%rhoin_buffer(ib, ispin)%cc(ig))
               res_matrix(ig, kb) = (mixing_store%res_buffer(jb, ispin)%cc(ig) - &
                                     mixing_store%res_buffer(ib, ispin)%cc(ig))
               norm_res(kb) = norm_res(kb) + REAL(res_matrix(ig, kb), dp)*REAL(res_matrix(ig, kb), dp) + &
                              AIMAG(res_matrix(ig, kb))*AIMAG(res_matrix(ig, kb))
               IF (ig <= SIZE(g2)) THEN
                  IF (g2(ig) < 4.0_dp) THEN
                     norm_res_low(kb) = norm_res_low(kb) + &
                                        REAL(res_matrix(ig, kb), dp)*REAL(res_matrix(ig, kb), dp) + &
                                        AIMAG(res_matrix(ig, kb))*AIMAG(res_matrix(ig, kb))
                  ELSE
                     norm_res_up(kb) = norm_res_up(kb) + &
                                       REAL(res_matrix(ig, kb), dp)*REAL(res_matrix(ig, kb), dp) + &
                                       AIMAG(res_matrix(ig, kb))*AIMAG(res_matrix(ig, kb))
                  END IF
               END IF
               res_matrix(ig, kb) = prec*res_matrix(ig, kb)
            END DO
         END DO !jb

         ! normalize each column of S and Y => Snorm Ynorm
         CALL para_env%sum(norm_res)
         CALL para_env%sum(norm_res_up)
         CALL para_env%sum(norm_res_low)
         norm_res(1:nb) = 1.0_dp/SQRT(norm_res(1:nb))
         n_low = 0.0_dp
         n_up = 0.0_dp
         DO jb = 1, nb
            n_low = n_low + norm_res_low(jb)/norm_res(jb)
            n_up = n_up + norm_res_up(jb)/norm_res(jb)
         END DO
         ! Auxiliary-only changes have no Fourier low/high norm to rebalance.
         IF (n_low > 0.0_dp .AND. n_up > 0.0_dp) THEN
            DO ig = 1, SIZE(g2)
               IF (g2(ig) > 4.0_dp) THEN
                  step_matrix(ig, 1:nb) = step_matrix(ig, 1:nb)*SQRT(n_low/n_up)
                  res_matrix(ig, 1:nb) = res_matrix(ig, 1:nb)*SQRT(n_low/n_up)
               END IF
            END DO
         END IF
         DO kb = 1, nb
            step_matrix(1:ng, kb) = step_matrix(1:ng, kb)*norm_res(kb)
            res_matrix(1:ng, kb) = res_matrix(1:ng, kb)*norm_res(kb)
         END DO

         ! compute A as [(Ynorm^t Ynorm) + (alpha I)]^(-1) Ynorm^t
         ! compute B
         DO jb = 1, nb
            DO kb = 1, nb
               b_matrix(kb, jb) = 0.0_dp
               DO ig = 1, ng
                  ! it is assumed that summing over all G vector gives a real, because
                  !  y(-G,kb) = (y(G,kb))*
                  b_matrix(kb, jb) = b_matrix(kb, jb) + REAL(res_matrix(ig, kb)*res_matrix(ig, jb), dp)
               END DO
            END DO
         END DO

         CALL para_env%sum(b_matrix)
         DO jb = 1, nb
            b_matrix(jb, jb) = b_matrix(jb, jb) + reg_par
         END DO
         ! invert B
         CALL invert_matrix(b_matrix, binv_matrix, inv_err)

         ! A = Binv Ynorm^t
         a_matrix = z_zero
         DO kb = 1, nb
            res_matrix_global = z_zero
            DO ig = 1, ng
               ig_global = mixing_store%ig_global_index(ig)
               res_matrix_global(ig_global) = res_matrix(ig, kb)
            END DO
            CALL para_env%sum(res_matrix_global)

            DO jb = 1, nb
               DO ig = 1, ng
                  ig_global = mixing_store%ig_global_index(ig)
                  a_matrix(jb, ig_global) = a_matrix(jb, ig_global) + &
                                            binv_matrix(jb, kb)*res_matrix_global(ig_global)
               END DO
            END DO
         END DO
         CALL para_env%sum(a_matrix)

         ! compute the two components of gn that will be used to update rho
         gn => mixing_store%res_buffer(ib, ispin)%cc
         pgn_norm = 0.0_dp

         IF (use_zgemm) THEN

            CALL zgemm("N", "N", ng, ng_global, nb, cmone, step_matrix(1, 1), ng, &
                       a_matrix(1, 1), nb, czero, sa(1, 1), ng)
            CALL zgemm("N", "N", ng, ng_global, nb, cmone, res_matrix(1, 1), ng, &
                       a_matrix(1, 1), nb, czero, ya(1, 1), ng)
            DO ig = 1, ng
               ig_global = mixing_store%ig_global_index(ig)
               ya(ig, ig_global) = ya(ig, ig_global) + z_one
            END DO

            CALL zgemv("N", ng, ng_global, cone, sa(1, 1), &
                       ng, gn_global(1), 1, czero, pgn(1), 1)
            CALL zgemv("N", ng, ng_global, cone, ya(1, 1), &
                       ng, gn_global(1), 1, czero, ugn(1), 1)

            DO ig = 1, ng
               pgn_norm = pgn_norm + REAL(pgn(ig), dp)*REAL(pgn(ig), dp) + &
                          AIMAG(pgn(ig))*AIMAG(pgn(ig))
            END DO
            CALL para_env%sum(pgn_norm)
         ELSE IF (use_zgemm_rev) THEN

            CALL zgemv("N", nb, ng_global, cone, a_matrix(1, 1), &
                       nb, gn_global(1), 1, czero, tmp_vec(1), 1)

            CALL zgemv("N", ng, nb, cmone, step_matrix(1, 1), ng, &
                       tmp_vec(1), 1, czero, pgn(1), 1)

            CALL zgemv("N", ng, nb, cmone, res_matrix(1, 1), ng, &
                       tmp_vec(1), 1, czero, ugn(1), 1)

            DO ig = 1, ng
               pgn_norm = pgn_norm + REAL(pgn(ig), dp)*REAL(pgn(ig), dp) + &
                          AIMAG(pgn(ig))*AIMAG(pgn(ig))
               ugn(ig) = ugn(ig) + gn(ig)
            END DO
            CALL para_env%sum(pgn_norm)

         ELSE
            DO ig = 1, ng
               pgn(ig) = z_zero
               ugn(ig) = z_zero
               ig_global = mixing_store%ig_global_index(ig)
               DO iig = 1, ng_global
                  saa = z_zero
                  yaa = z_zero

                  IF (ig_global == iig) yaa = z_one

                  DO jb = 1, nb
                     saa = saa - step_matrix(ig, jb)*a_matrix(jb, iig)
                     yaa = yaa - res_matrix(ig, jb)*a_matrix(jb, iig)
                  END DO
                  pgn(ig) = pgn(ig) + saa*gn_global(iig)
                  ugn(ig) = ugn(ig) + yaa*gn_global(iig)
               END DO
            END DO
            DO ig = 1, ng
               pgn_norm = pgn_norm + REAL(pgn(ig), dp)*REAL(pgn(ig), dp) + &
                          AIMAG(pgn(ig))*AIMAG(pgn(ig))
            END DO
            CALL para_env%sum(pgn_norm)
         END IF

         gn_norm = mixing_store%norm_res_buffer(ib, ispin)
         gn_norm_old = mixing_store%norm_res_buffer(ib_prev, ispin)
         IF (ib_prev /= 0) THEN
            sigma_tilde = sigma_old*MAX(0.5_dp, MIN(2.0_dp, gn_norm_old/gn_norm))
         ELSE
            sigma_tilde = 0.5_dp
         END IF
         sigma_tilde = 0.1_dp
         ! Step size for the unpredicted component
         step_size = MIN(sigma_tilde, r_step*pgn_norm/gn_norm, sigma_max)
         sigma_old = step_size

         ! update the density
         DO ig = 1, ng
            prec = kerker_eff(ig)
            density(ispin)%cc(ig) = mixing_store%rhoin_buffer(ib, ispin)%cc(ig) &
                                    - prec*step_size*ugn(ig) + prec*pgn(ig) ! - 0.1_dp * prec* gn(ig)
            mixing_store%rhoin_buffer(ib_next, ispin)%cc(ig) = density(ispin)%cc(ig)
         END DO

      END DO ! ispin

      ! Deallocate  temporary arrays
      DEALLOCATE (step_matrix, res_matrix)
      DEALLOCATE (norm_res)
      DEALLOCATE (norm_res_up)
      DEALLOCATE (norm_res_low)
      DEALLOCATE (a_matrix, b_matrix, binv_matrix)
      DEALLOCATE (ugn, pgn)
      IF (use_zgemm) THEN
         DEALLOCATE (sa, ya)
      END IF
      IF (use_zgemm_rev) THEN
         DEALLOCATE (tmp_vec)
      END IF
      DEALLOCATE (gn_global, res_matrix_global)

      CALL timestop(handle)

   END SUBROUTINE multisecant_mixing

END MODULE qs_gspace_mixing
