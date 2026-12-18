!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Data of the RI-RS Hartree-Fock exchange without k-points (Γ-point and molecules) that
!>        are kept between the SCF steps of one geometry (hfx_ri_rs_gamma)
! **************************************************************************************************
MODULE hfx_ri_rs_gamma_types
   USE auto_ri_types,                   ONLY: auto_ri_release,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_release,&
                                              dbcsr_type
   USE kinds,                           ONLY: dp
   USE ri_rs_types,                     ONLY: grid_panel_cache_release,&
                                              grid_panel_cache_type,&
                                              ri_rs_env,&
                                              ri_rs_release
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_gamma_types'

   PUBLIC :: hfx_ri_rs_gamma_type, hfx_ri_rs_gamma_release

! **************************************************************************************************
!> \brief RI-RS exchange data of one geometry: grid r_l, ϕ_µ(r_l) and Z_lP (ri_rs), the
!>        interaction Ṽ = M⁺ V M⁺ in the column layout of Z_lP, the factor of the Madelung term and
!>        the grid panels Z_p Ṽ Zᵀ kept between the exchange builds
! **************************************************************************************************
   TYPE hfx_ri_rs_gamma_type
      TYPE(ri_rs_env)                                    :: ri_rs = ri_rs_env()
      ! AUTO_RI basis φ_P (contraction of the RI_AUX reference basis), its REBUILD_INTERVAL and
      ! REBUILD_EPS_SCF_FACTOR
      TYPE(auto_ri_type)                                 :: auto_ri = auto_ri_type()
      INTEGER                                            :: auto_ri_rebuild_interval = 0
      REAL(KIND=dp)                                      :: auto_ri_rebuild_eps_scf_factor = 0.0_dp
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO => NULL(), &
                                                            basis_set_RI => NULL()
      ! Ṽ = M⁺ V M⁺ (exchange_interaction_in_ri_basis)
      TYPE(dbcsr_type)                                   :: matrix_V_aux = dbcsr_type()
      LOGICAL                                            :: V_aux_built = .FALSE.
      ! panels Z_p Ṽ Zᵀ of the exchange builds that fit the memory (contract_grid_block_batches)
      TYPE(grid_panel_cache_type)                        :: panel_cache = grid_panel_cache_type()
      INTEGER                                            :: nspins = 0, n_RI = 0
      ! filter threshold, ε of the regularized inverse of the RI metric
      REAL(KIND=dp)                                      :: eps_filter = 0.0_dp, &
                                                            regularization_RI = 0.0_dp
      ! s = 1/2 (RKS, total density matrix) or 1 (UKS)
      REAL(KIND=dp)                                      :: spin_factor = 0.0_dp
      ! m = (a + b) ξ − κ of the G = 0 term m S P S: minus the G = 0 matrix element of the
      ! interaction that is not in V (3D: whole G = 0 term; 2D: constant κ = v₀(0)/A of the
      ! G_∥ = 0 term v₀(Δz)/A), zero for 1D cells and molecules
      REAL(KIND=dp)                                      :: madelung_scale = 0.0_dp
      ! AO basis is the AUX_FIT basis of ADMM
      LOGICAL                                            :: admm = .FALSE.
      ! wall times: set-up of the geometry, sum of the exchange builds, number of builds
      REAL(KIND=dp)                                      :: time_setup = 0.0_dp, &
                                                            time_builds = 0.0_dp
      INTEGER                                            :: n_ks_builds = 0
   END TYPE hfx_ri_rs_gamma_type

CONTAINS

! **************************************************************************************************
!> \brief Releases the RI-RS exchange data without k-points
!> \param ri_rs_hfx the data, deallocated and nullified
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_release(ri_rs_hfx)
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx

      IF (.NOT. ASSOCIATED(ri_rs_hfx)) RETURN
      CALL ri_rs_release(ri_rs_hfx%ri_rs)
      CALL auto_ri_release(ri_rs_hfx%auto_ri)
      IF (ri_rs_hfx%V_aux_built) CALL dbcsr_release(ri_rs_hfx%matrix_V_aux)
      CALL grid_panel_cache_release(ri_rs_hfx%panel_cache)
      IF (ASSOCIATED(ri_rs_hfx%basis_set_AO)) DEALLOCATE (ri_rs_hfx%basis_set_AO)
      IF (ASSOCIATED(ri_rs_hfx%basis_set_RI)) DEALLOCATE (ri_rs_hfx%basis_set_RI)
      DEALLOCATE (ri_rs_hfx)

   END SUBROUTINE hfx_ri_rs_gamma_release

END MODULE hfx_ri_rs_gamma_types
