!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Prepare the atomic Hartree and exchange-correlation data of a PAW kind.
! **************************************************************************************************
MODULE paw_dataset
   USE kinds,                           ONLY: dp
   USE paw_onecenter,                   ONLY: paw_onecenter_init
   USE paw_types,                       ONLY: paw_kind_type
   USE paw_xc,                          ONLY: paw_xc_init
   USE upf_projector_integrals,         ONLY: upf_projector_type
   USE upf_types,                       ONLY: atom_upfpot_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: paw_kind_init

CONTAINS

! **************************************************************************************************
!> \brief Prepare original PAW radial kernels without changing the supplied operators or waves.
!> \param pot Original scalar PAW dataset.
!> \param projectors Matching radial and magnetic projector mapping.
!> \param nang Requested atomic angular quadrature.
!> \param cache Owned per-kind PAW data.
!> \param rotations Cartesian point group of the fixed angular reference cell.
! **************************************************************************************************
   SUBROUTINE paw_kind_init(pot, projectors, nang, cache, rotations)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      TYPE(upf_projector_type), INTENT(IN)               :: projectors
      INTEGER, INTENT(IN)                                :: nang
      TYPE(paw_kind_type), INTENT(OUT)                   :: cache
      REAL(dp), INTENT(IN), OPTIONAL                     :: rotations(:, :, :)

      CPASSERT(pot%is_paw .AND. .NOT. pot%has_so)
      CPASSERT(ALLOCATED(pot%paw))
      CALL paw_onecenter_init(pot, projectors, cache%onecenter)
      CALL paw_xc_init(pot, nang, cache%xcgrid, rotations)
      cache%core_energy = pot%paw%core_energy
      cache%active = .TRUE.
   END SUBROUTINE paw_kind_init

END MODULE paw_dataset
