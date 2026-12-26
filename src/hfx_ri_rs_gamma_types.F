!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Data of the RI-RS Hartree-Fock exchange without k-points (Γ-point and molecules) kept
!>        between the SCF steps of one geometry
! **************************************************************************************************
MODULE hfx_ri_rs_gamma_types
   USE auto_ri_types,                   ONLY: auto_ri_release,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_release,&
                                              dbcsr_type
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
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
!> \brief RI-RS exchange data of one geometry: grid r_l, ϕ_µ(r_l) and Z_lP (ri_rs), M⁺ and V M⁺,
!>        the G = 0 factor m and the kept grid panels Z_p M⁺ V M⁺ Zᵀ
! **************************************************************************************************
   TYPE hfx_ri_rs_gamma_type
      TYPE(ri_rs_env)                                    :: ri_rs = ri_rs_env()
      ! AUTO_RI basis φ_P, its REBUILD_INTERVAL and REBUILD_EPS_SCF_FACTOR
      TYPE(auto_ri_type)                                 :: auto_ri = auto_ri_type()
      INTEGER                                            :: auto_ri_rebuild_interval = 0
      REAL(KIND=dp)                                      :: auto_ri_rebuild_eps_scf_factor = 0.0_dp
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO => NULL(), &
                                                            basis_set_RI => NULL()
      ! M⁺ and V M⁺ (exchange_interaction_in_ri_basis)
      TYPE(dbcsr_type)                                   :: matrix_M_inverse = dbcsr_type(), &
                                                            matrix_VM = dbcsr_type()
      ! panels Z_p M⁺ V M⁺ Zᵀ kept between the exchange builds
      TYPE(grid_panel_cache_type)                        :: panel_cache = grid_panel_cache_type()
      ! m = (a + b) ξ − κ of the G = 0 term m S P S (zero for 1D cells and molecules)
      REAL(KIND=dp)                                      :: madelung_scale = 0.0_dp
      ! V_PQ, kept if the run computes forces, and ε of the regularized inverse M⁺
      TYPE(cp_fm_type)                                   :: interaction = cp_fm_type()
      REAL(KIND=dp)                                      :: regularization_RI = 0.0_dp
      ! eigenvectors X_Pi and eigenvalues λ_i of M_PQ, kept if the run computes forces (not for a
      ! molecule with AUTO_RI)
      TYPE(cp_fm_type)                                   :: metric_eigenvectors = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: metric_eigenvalues
      ! number of exchange builds of the geometry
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
      CALL dbcsr_release(ri_rs_hfx%matrix_M_inverse)
      CALL dbcsr_release(ri_rs_hfx%matrix_VM)
      CALL cp_fm_release(ri_rs_hfx%interaction)
      CALL cp_fm_release(ri_rs_hfx%metric_eigenvectors)
      CALL grid_panel_cache_release(ri_rs_hfx%panel_cache)
      IF (ASSOCIATED(ri_rs_hfx%basis_set_AO)) DEALLOCATE (ri_rs_hfx%basis_set_AO)
      IF (ASSOCIATED(ri_rs_hfx%basis_set_RI)) DEALLOCATE (ri_rs_hfx%basis_set_RI)
      DEALLOCATE (ri_rs_hfx)

   END SUBROUTINE hfx_ri_rs_gamma_release

END MODULE hfx_ri_rs_gamma_types
