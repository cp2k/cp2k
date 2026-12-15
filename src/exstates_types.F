!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Types for excited states potential energies
!> \par History
!>       2020.01 created
!> \author JGH
! **************************************************************************************************
MODULE exstates_types
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_local_rho_types,              ONLY: local_rho_set_release,&
                                              local_rho_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'exstates_types'

   PUBLIC :: excited_energy_type, exstate_release, exstate_create
   PUBLIC :: exstate_matrix_release, exstate_potential_release
   PUBLIC :: wfn_history_type

! *****************************************************************************

   TYPE wfn_history_type
      INTEGER                                            :: state = -1
      REAL(KIND=dp)                                      :: evalue = 0.0_dp
      TYPE(cp_fm_type), POINTER, DIMENSION(:)            :: evect => NULL()
      TYPE(cp_fm_type), POINTER, DIMENSION(:)            :: cpmos => NULL()
      REAL(KIND=dp)                                      :: xsval = 0.0_dp, gsval = 0.0_dp, gsmin = 0.0_dp
   END TYPE wfn_history_type

! *****************************************************************************
!> \brief Contains information on the excited states energy
!> \par History
!>       01.2020 created
!> \author JGH
! *****************************************************************************
   TYPE excited_energy_type
      INTEGER                                            :: state = -1
      REAL(KIND=dp)                                      :: evalue = 0.0_dp
      LOGICAL                                            :: debug_forces = .FALSE.
      TYPE(cp_fm_type), POINTER, DIMENSION(:)            :: evect => NULL()
      TYPE(cp_fm_type), POINTER, DIMENSION(:)            :: cpmos => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_pe => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_hz => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_pe_admm => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_px1 => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_px1_admm => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_px1_asymm => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_px1_admm_asymm => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_wx1 => NULL()
      TYPE(pw_r3d_rs_type)                               :: vh_rspace = pw_r3d_rs_type()
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vxc_rspace => NULL()
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vtau_rspace => NULL()
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vadmm_rspace => NULL()
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vadmm_tau_rspace => NULL()
      TYPE(local_rho_type), POINTER                      :: local_rho_set => NULL()
      TYPE(local_rho_type), POINTER                      :: local_rho_set_admm => NULL()
      TYPE(wfn_history_type)                             :: wfn_history = wfn_history_type()
      TYPE(cp_fm_type), POINTER, DIMENSION(:, :)         :: bse_w_matrix_MO => NULL()
      TYPE(cp_fm_type), POINTER, DIMENSION(:, :)         :: bse_v_matrix_MO => NULL()
      TYPE(cp_fm_type), POINTER, DIMENSION(:, :)         :: bse_vijia_matrix_MO => NULL()
      TYPE(cp_fm_type), POINTER, DIMENSION(:, :)         :: bse_viabc_matrix_MO => NULL()
      TYPE(cp_fm_type), POINTER, DIMENSION(:, :)         :: bse_a_matrix_MO => NULL()
      TYPE(cp_fm_type), POINTER, DIMENSION(:, :)         :: bse_mocoeffs => NULL()
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: gw_eigen
      ! screened potentials W^ij of the AO version of BSE (nao x nao x occupied pairs)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: bse_w_ao
      ! from the GW step: (1) (1+Q)^-1 B_ij, (2) the MO coefficients they refer to
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: bse_ri_fm
      ! AO three-center factors B^P_mn of the RI functions bse_ri_first, bse_ri_first+1, ... of this rank
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: bse_ri_ao
      INTEGER                                            :: bse_ri_first = 1
      ! AO_METHOD RI_CHOLESKY: (1+Q(0))^-1 B_ij in the orbitals of TDDFPT, replicated
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: bse_ri_wbar
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks => NULL()
   END TYPE excited_energy_type

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param ex_env ...
! **************************************************************************************************
   SUBROUTINE exstate_release(ex_env)
      TYPE(excited_energy_type), POINTER                 :: ex_env

      IF (ASSOCIATED(ex_env)) THEN

         CALL cp_fm_release(ex_env%evect)
         CALL cp_fm_release(ex_env%cpmos)
         !
         IF (ASSOCIATED(ex_env%bse_w_matrix_MO)) THEN
            CALL cp_fm_release(ex_env%bse_w_matrix_MO)
         END IF
         IF (ASSOCIATED(ex_env%bse_v_matrix_MO)) THEN
            CALL cp_fm_release(ex_env%bse_v_matrix_MO)
         END IF
         IF (ASSOCIATED(ex_env%bse_vijia_matrix_MO)) THEN
            CALL cp_fm_release(ex_env%bse_vijia_matrix_MO)
         END IF
         IF (ASSOCIATED(ex_env%bse_viabc_matrix_MO)) THEN
            CALL cp_fm_release(ex_env%bse_viabc_matrix_MO)
         END IF
         IF (ASSOCIATED(ex_env%bse_mocoeffs)) THEN
            CALL cp_fm_release(ex_env%bse_mocoeffs)
         END IF
         IF (ASSOCIATED(ex_env%bse_a_matrix_MO)) THEN
            CALL cp_fm_release(ex_env%bse_a_matrix_MO)
         END IF
         !
         CALL exstate_matrix_release(ex_env)
         !
         CALL exstate_potential_release(ex_env)
         !
         CALL cp_fm_release(ex_env%wfn_history%evect)
         CALL cp_fm_release(ex_env%wfn_history%cpmos)

         IF (ALLOCATED(ex_env%gw_eigen)) THEN
            DEALLOCATE (ex_env%gw_eigen)
         END IF

         IF (ALLOCATED(ex_env%bse_ri_fm)) THEN
            CALL cp_fm_release(ex_env%bse_ri_fm(1))
            CALL cp_fm_release(ex_env%bse_ri_fm(2))
            DEALLOCATE (ex_env%bse_ri_fm)
         END IF
         IF (ALLOCATED(ex_env%bse_ri_ao)) DEALLOCATE (ex_env%bse_ri_ao)
         IF (ALLOCATED(ex_env%bse_ri_wbar)) DEALLOCATE (ex_env%bse_ri_wbar)

         DEALLOCATE (ex_env)

      END IF

   END SUBROUTINE exstate_release

! **************************************************************************************************
!> \brief ...
!> \param ex_env ...
! **************************************************************************************************
   SUBROUTINE exstate_matrix_release(ex_env)
      TYPE(excited_energy_type), POINTER                 :: ex_env

      IF (ASSOCIATED(ex_env)) THEN
         IF (ASSOCIATED(ex_env%matrix_ks)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_ks)
         NULLIFY (ex_env%matrix_ks)
         IF (ASSOCIATED(ex_env%matrix_pe)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_pe)
         NULLIFY (ex_env%matrix_pe)
         IF (ASSOCIATED(ex_env%matrix_hz)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_hz)
         NULLIFY (ex_env%matrix_hz)
         IF (ASSOCIATED(ex_env%matrix_pe_admm)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_pe_admm)
         NULLIFY (ex_env%matrix_pe_admm)
         IF (ASSOCIATED(ex_env%matrix_px1)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_px1)
         NULLIFY (ex_env%matrix_px1)
         IF (ASSOCIATED(ex_env%matrix_px1_admm)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_px1_admm)
         NULLIFY (ex_env%matrix_px1_admm)
         IF (ASSOCIATED(ex_env%matrix_px1_asymm)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_px1_asymm)
         NULLIFY (ex_env%matrix_px1_asymm)
         IF (ASSOCIATED(ex_env%matrix_px1_admm_asymm)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_px1_admm_asymm)
         NULLIFY (ex_env%matrix_px1_admm_asymm)
         IF (ASSOCIATED(ex_env%matrix_wx1)) CALL dbcsr_deallocate_matrix_set(ex_env%matrix_wx1)
         NULLIFY (ex_env%matrix_wx1)
      END IF

   END SUBROUTINE exstate_matrix_release

! **************************************************************************************************
!> \brief ...
!> \param ex_env ...
! **************************************************************************************************
   SUBROUTINE exstate_potential_release(ex_env)
      TYPE(excited_energy_type), POINTER                 :: ex_env

      INTEGER                                            :: iab

      IF (ASSOCIATED(ex_env)) THEN
         IF (ASSOCIATED(ex_env%vh_rspace%pw_grid)) THEN
            CALL ex_env%vh_rspace%release()
         END IF
         IF (ASSOCIATED(ex_env%vxc_rspace)) THEN
            DO iab = 1, SIZE(ex_env%vxc_rspace)
               CALL ex_env%vxc_rspace(iab)%release()
            END DO
            DEALLOCATE (ex_env%vxc_rspace)
            NULLIFY (ex_env%vxc_rspace)
         END IF
         IF (ASSOCIATED(ex_env%vtau_rspace)) THEN
            DO iab = 1, SIZE(ex_env%vtau_rspace)
               CALL ex_env%vtau_rspace(iab)%release()
            END DO
            DEALLOCATE (ex_env%vtau_rspace)
            NULLIFY (ex_env%vtau_rspace)
         END IF
         IF (ASSOCIATED(ex_env%vadmm_rspace)) THEN
            DO iab = 1, SIZE(ex_env%vadmm_rspace)
               CALL ex_env%vadmm_rspace(iab)%release()
            END DO
            DEALLOCATE (ex_env%vadmm_rspace)
            NULLIFY (ex_env%vadmm_rspace)
         END IF
         IF (ASSOCIATED(ex_env%vadmm_tau_rspace)) THEN
            DO iab = 1, SIZE(ex_env%vadmm_tau_rspace)
               CALL ex_env%vadmm_tau_rspace(iab)%release()
            END DO
            DEALLOCATE (ex_env%vadmm_tau_rspace)
            NULLIFY (ex_env%vadmm_tau_rspace)
         END IF
         IF (ASSOCIATED(ex_env%local_rho_set)) THEN
            CALL local_rho_set_release(ex_env%local_rho_set)
            NULLIFY (ex_env%local_rho_set)
         END IF
         IF (ASSOCIATED(ex_env%local_rho_set_admm)) THEN
            CALL local_rho_set_release(ex_env%local_rho_set_admm)
            NULLIFY (ex_env%local_rho_set_admm)
         END IF
      END IF

   END SUBROUTINE exstate_potential_release

! **************************************************************************************************
!> \brief Allocates and initializes exstate_env
!> \param ex_env the object to create
!> \param excited_state ...
!> \param dft_section ...
!> \par History
!>       2020.01 created
!> \author JGH
! **************************************************************************************************
   SUBROUTINE exstate_create(ex_env, excited_state, dft_section)
      TYPE(excited_energy_type), POINTER                 :: ex_env
      LOGICAL, INTENT(IN)                                :: excited_state
      TYPE(section_vals_type), POINTER                   :: dft_section

      CPASSERT(.NOT. ASSOCIATED(ex_env))
      ALLOCATE (ex_env)
      ex_env%evalue = 0.0_dp
      NULLIFY (ex_env%evect)
      NULLIFY (ex_env%cpmos)
      NULLIFY (ex_env%bse_w_matrix_MO)
      NULLIFY (ex_env%bse_a_matrix_MO)
      IF (excited_state) THEN
         CALL section_vals_val_get(dft_section, "EXCITED_STATES%STATE", i_val=ex_env%state)
         CALL section_vals_val_get(dft_section, "EXCITED_STATES%DEBUG_FORCES", &
                                   l_val=ex_env%debug_forces)
      ELSE
         ex_env%state = 0
      END IF
      ex_env%wfn_history%evalue = 0.0_dp
      ex_env%wfn_history%state = ex_env%state
      ex_env%wfn_history%xsval = 1.0_dp
      ex_env%wfn_history%gsval = 1.0_dp
      ex_env%wfn_history%gsmin = 1.0_dp
      NULLIFY (ex_env%wfn_history%cpmos)
      NULLIFY (ex_env%wfn_history%evect)

   END SUBROUTINE exstate_create

END MODULE exstates_types
