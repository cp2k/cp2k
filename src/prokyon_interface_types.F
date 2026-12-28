!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Data type for the interface to Prokyon, a library for on-the-fly machine learning of
!>        interatomic potentials
!> \author Hossam Elgabarty, Omid Shayestehpour
! **************************************************************************************************

MODULE prokyon_interface_types
   USE ISO_C_BINDING,                   ONLY: C_DOUBLE,&
                                              C_INT
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: prokyon_env_type

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'prokyon_interface_types'

   ! The defaults of the keywords are set in the input section
   TYPE prokyon_env_type
      LOGICAL                                            :: do_training = .TRUE., &
                                                            do_energy = .TRUE., &
                                                            do_stress = .FALSE., &
                                                            use_prokyon_forces = .FALSE., & ! in the last force evaluation
                                                            is_trained = .FALSE. ! model has training data
      REAL(KIND=dp)                                      :: rscale = 1.0_dp, fscale = 1.0_dp, &
                                                            sscale = 1.0_dp
      INTEGER(C_INT)                                     :: n_atoms = 0, n_species = 0, &
                                                            n_kernels = 0, &
                                                            md_step = -1, &
                                                            n_ml_steps = 0, & ! since last QS calculation
                                                            pk_instance = -1
      INTEGER                                            :: wf_memory = 10
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:)          :: forces, coords
      REAL(C_DOUBLE), DIMENSION(3, 3)                    :: stress_tensor = 0.0_dp
      CHARACTER(LEN=2), ALLOCATABLE, DIMENSION(:)        :: species_labels
      TYPE(mp_para_env_type), POINTER                    :: para_env => NULL()
   END TYPE prokyon_env_type

END MODULE prokyon_interface_types
