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
                                              C_INT,&
                                              C_PTR
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_4
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_list_types,             ONLY: particle_list_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: prokyon_env_type!, prokyon_kernel_status_type

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'prokyon_interface_types'

   ! We don't need the default values as these are handled in the input section,
   ! these are written for now just a reminder of typical starting values during testing
   TYPE prokyon_env_type
      LOGICAL                                            :: restart = .FALSE., &
                                                            do_training = .TRUE., &
                                                            do_energy = .TRUE., &
                                                            do_stress = .FALSE., &
                                                            use_prokyon_forces = .FALSE., &
                                                            is_trained = .FALSE., & ! model has training data
                                                            use_qs_kind = .FALSE., &
                                                            zbl = .TRUE.
      REAL(KIND=DP)                                      :: uncert = 0.0_dp, &
                                                            unc_env_thresh = 0.0_dp, &
                                                            dft_thresh = 0.0_dp, &
                                                            e_noise = 0.0_dp, & !kj/mol per atom
                                                            f_noise = 0.0_dp, &
                                                            s_noise = 0.0_dp !GPa
      REAL(KIND=DP)                                      :: rscale = 1.0_dp, fscale = 1.0_dp, &
                                                            sscale = 1.0_dp
      !opthyp_thresh=0.0_dp, &
      !opthyp_rtrust=0.0_dp
      INTEGER(C_INT)                                     :: ref_initial = 0, &
                                                            n_atoms = 0, n_species = 0, &
                                                            n_kernels = 0, &
                                                            md_step = -1_int_4, &
                                                            !opthyp_maxsteps=0_int_4, &
                                                            max_threads = 1_int_4, &
                                                            n_ml_steps = 0, & ! since last QS calculation
                                                            pk_instance = -1
      INTEGER                                            :: wf_memory = 10_int_4
      REAL(C_DOUBLE), DIMENSION(:), POINTER              :: forces => null(), coords => null(), uncertainty => null()
      REAL(C_DOUBLE), DIMENSION(3, 3)                    :: stress_tensor = 0.0_dp, cell = 0.0_dp
      CHARACTER(LEN=default_path_length)                 :: restart_file = "" !, input_file
      CHARACTER(LEN=2), ALLOCATABLE                      :: species_labels(:)
      TYPE(particle_list_type), POINTER                  :: particles => NULL()
      !TYPE(C_PTR)                                        :: mlsystem, mlmodel

      TYPE(mp_para_env_type), POINTER                    :: para_env => null()
   END TYPE prokyon_env_type

CONTAINS

END MODULE prokyon_interface_types
