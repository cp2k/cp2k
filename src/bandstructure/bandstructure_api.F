!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Interface of the post-SCF band-structure code (GW, static COHSEX, SOC band structure,
!>        Floquet) and of the RI-RS k-point MP2 and RPA in src/bandstructure.
! **************************************************************************************************
MODULE bandstructure_api
   USE gw_tensor_gamma_3c,              ONLY: compute_3c_integrals
   USE post_scf_bandstructure_methods,  ONLY: post_scf_bandstructure
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE rpa_ri_rs_kp,                    ONLY: run_ri_rs_correlation

   IMPLICIT NONE

   PRIVATE

   ! driver of the post-SCF band-structure calculation
   PUBLIC :: post_scf_bandstructure

   ! band-structure environment
   PUBLIC :: post_scf_bandstructure_type

   ! three-centre integrals (μν|P) of the tensor GW code
   PUBLIC :: compute_3c_integrals

   ! RI-RS k-point MP2 and RPA energies and RPA derivatives
   PUBLIC :: run_ri_rs_correlation

END MODULE bandstructure_api
