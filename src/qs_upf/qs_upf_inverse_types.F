!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Owned inverse USPP data, independent of the KS methods that consume it.
!>        Bases remain borrowed. Explicit SCF activation requires a prepared common frame.
! **************************************************************************************************
MODULE qs_upf_inverse_types
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_release
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE kinds,                           ONLY: dp
   USE kpoint_transform,                ONLY: kp_transform_plan_type
   USE kpoint_transitional,             ONLY: kpoint_transitional_release,&
                                              kpoint_transitional_type
   USE kpoint_types,                    ONLY: kpoint_clear_scf_smat,&
                                              kpoint_native_density_clear,&
                                              kpoint_native_operator_clear,&
                                              kpoint_star_type,&
                                              kpoint_type
   USE message_passing,                 ONLY: mp_comm_type
   USE paw_types,                       ONLY: paw_core_projector_type,&
                                              paw_kind_type,&
                                              paw_potential_type
   USE pw_grid_types,                   ONLY: PW_MODE_LOCAL,&
                                              pw_grid_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE qs_upf_inverse_atom_grid,        ONLY: qs_upf_inverse_atom_grid_type
   USE qs_upf_inverse_gaussian_pairs,   ONLY: qs_upf_inverse_gaussian_pairs_type
   USE upf_inverse,                     ONLY: upf_inverse_atomic_type,&
                                              upf_inverse_kinetic_type,&
                                              upf_inverse_type
   USE upf_inverse_coulomb,             ONLY: upf_inverse_coulomb_center_type,&
                                              upf_inverse_coulomb_map_type
   USE upf_inverse_lattice,             ONLY: upf_inverse_lattice_type
   USE upf_projector_integrals,         ONLY: upf_projector_type
   USE upf_radial_fields,               ONLY: upf_radial_fields_type
   USE uspp_augmentation,               ONLY: uspp_augmentation_type

   IMPLICIT NONE
   PRIVATE

   TYPE qs_upf_inverse_atom_grid_ref_type
      TYPE(grid_atom_type), POINTER :: grid => NULL()
      TYPE(upf_projector_type) :: projectors
      REAL(dp), ALLOCATABLE :: directions(:, :), angular_weights(:), home_coupling(:, :)
   END TYPE qs_upf_inverse_atom_grid_ref_type
   PUBLIC :: qs_upf_inverse_atom_grid_ref_type

   TYPE qs_upf_inverse_type
      TYPE(qs_upf_inverse_atom_grid_ref_type), ALLOCATABLE :: defining_atom_grids(:)
      ! NC projector rows follow all augmented centers and have zero reconstruction.
      INTEGER :: nc_centers = 0
      TYPE(upf_inverse_type) :: inverse
      LOGICAL :: atom_local = .FALSE., direct = .FALSE.
      TYPE(upf_inverse_atomic_type), ALLOCATABLE :: atomic_cache(:)
      INTEGER :: coarse_points = -1, patch_points = 0
      LOGICAL :: compact_gaussians = .FALSE.
      INTEGER, ALLOCATABLE :: patch_center(:)
      REAL(dp), ALLOCATABLE :: metric_weights(:)
      TYPE(mp_comm_type) :: point_comm
      ! Bases are borrowed from the live Quickstep environment; radial caches and fields are owned.
      TYPE(gto_basis_set_p_type), ALLOCATABLE :: bases(:)
      TYPE(upf_radial_fields_type), ALLOCATABLE :: beta_cache(:), delta_cache(:)
      INTEGER, ALLOCATABLE :: ao_first(:), ao_last(:), projector_first(:), projector_last(:), center_atoms(:), center_kinds(:)
      INTEGER, ALLOCATABLE :: images(:, :)
      INTEGER :: periodicity(3) = 0
      REAL(dp) :: cell(3, 3) = 0.0_dp, reduced_k(3) = 0.0_dp
      REAL(dp), ALLOCATABLE :: positions(:, :), points(:, :), weights(:)
      ! Supplied PP_Q and the reference metric's radial Q integral are separate data.
      COMPLEX(dp), ALLOCATABLE :: coefficients(:, :), q(:, :), radial_q(:, :), dion(:, :), beta(:, :), delta(:, :), &
                                  delta_gradient(:, :, :), gaussian(:, :), gaussian_gradient(:, :, :), &
                                  soft(:, :), soft_gradient(:, :, :)
   END TYPE qs_upf_inverse_type

   TYPE qs_upf_inverse_lattice_type
      LOGICAL :: ready = .FALSE.
      TYPE(upf_inverse_lattice_type) :: inverse
      ! B keeps its complete defining support, independently of the retained W domain.
      INTEGER, ALLOCATABLE :: overlap_images(:, :)
      COMPLEX(dp), ALLOCATABLE :: overlaps(:, :, :), coefficients(:, :, :)
      REAL(dp) :: tolerance = 0.0_dp, solve_tolerance = 0.0_dp, lower_bound = 0.0_dp
      REAL(dp) :: coefficient_error = HUGE(0.0_dp), bloch_error = HUGE(0.0_dp)
   END TYPE qs_upf_inverse_lattice_type

   TYPE qs_upf_inverse_grid_type
      LOGICAL :: native_gaussian = .FALSE.
      TYPE(qs_upf_inverse_type) :: ao
      INTEGER, ALLOCATABLE :: patch_index(:, :, :), patch_offset(:, :)
      REAL(dp), ALLOCATABLE :: stencil(:, :, :, :), dstencil(:, :, :, :)
      INTEGER :: bounds(2, 3) = 0, bounds_local(2, 3) = 0, npts(3) = 0, mode = PW_MODE_LOCAL
      REAL(dp) :: dh(3, 3) = 0.0_dp, dvol = 0.0_dp
   END TYPE qs_upf_inverse_grid_type

   TYPE qs_upf_inverse_augmentation_type
      TYPE(uspp_augmentation_type), ALLOCATABLE :: kinds(:)
   END TYPE qs_upf_inverse_augmentation_type

   TYPE qs_upf_inverse_gaussian_type
      TYPE(kp_transform_plan_type) :: plan
      TYPE(mp_comm_type) :: comm
      TYPE(dbcsr_p_type), POINTER :: density(:) => NULL(), potential(:) => NULL()
      LOGICAL :: bloch = .FALSE.
      REAL(dp), ALLOCATABLE :: reduced_k(:, :), weights(:)
      INTEGER :: nao = 0
   END TYPE qs_upf_inverse_gaussian_type

   TYPE qs_upf_admm_kpoint_type
      TYPE(qs_upf_inverse_grid_type) :: auxiliary
      COMPLEX(dp), ALLOCATABLE :: factor(:, :), projection(:, :), metric(:, :)
   END TYPE qs_upf_admm_kpoint_type

   TYPE qs_upf_inverse_kpoints_type
      TYPE(qs_upf_admm_kpoint_type), ALLOCATABLE :: admm(:)
      REAL(dp), ALLOCATABLE :: charge_ratio(:)
      COMPLEX(dp), ALLOCATABLE :: projected_density(:, :, :, :)
      ! The live initialized group environment is borrowed; all fields below are owned.
      TYPE(kpoint_type), POINTER :: kpoints => NULL()
      TYPE(kpoint_star_type) :: star
      TYPE(qs_upf_inverse_grid_type), ALLOCATABLE :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type) :: augmentation
      TYPE(qs_upf_inverse_gaussian_type) :: gaussian
      REAL(dp), ALLOCATABLE :: reduced_k(:, :), weights(:)
      INTEGER, ALLOCATABLE :: native_cell_shifts(:, :)
      INTEGER :: nao = 0, kp_range(2) = 0
   END TYPE qs_upf_inverse_kpoints_type

   TYPE qs_upf_inverse_xc_type
      COMPLEX(dp), ALLOCATABLE :: soft(:, :, :), gradient(:, :, :, :), operators(:, :, :, :)
      REAL(dp), ALLOCATABLE :: density(:, :), density_gradient(:, :, :), energy_density(:), &
                               vdensity(:, :), vgradient(:, :, :), background_vdensity(:, :), &
                               background_vgradient(:, :, :), vtau(:, :), background_vtau(:, :)
      ! For nonlocal XC, the field derivatives already include the quadrature weights.
      REAL(dp), ALLOCATABLE :: field_weights(:), point_derivative(:, :), atom_derivative(:, :)
      REAL(dp), ALLOCATABLE :: partition_atoms(:, :)
      REAL(dp) :: partition_strain(3, 3) = 0.0_dp
   END TYPE qs_upf_inverse_xc_type

   TYPE qs_upf_inverse_coulomb_type
      LOGICAL :: ready = .FALSE.
      TYPE(qs_upf_inverse_gaussian_type) :: background
      TYPE(qs_upf_inverse_gaussian_pairs_type), ALLOCATABLE :: pairs(:)
      TYPE(upf_inverse_coulomb_center_type), ALLOCATABLE :: centers(:)
      INTEGER, ALLOCATABLE :: center_atoms(:), center_kinds(:), inverse_centers(:)
      TYPE(upf_inverse_coulomb_map_type) :: maps
      TYPE(pw_grid_type), POINTER :: grid => NULL()
      TYPE(pw_r3d_rs_type) :: source, potential
      TYPE(pw_c1d_gs_type) :: source_g, potential_g, ionic
      REAL(dp), ALLOCATABLE :: weights(:), multiplicity(:), poisson_weights(:), positions(:, :)
      REAL(dp) :: cell(3, 3) = 0.0_dp
      COMPLEX(dp), ALLOCATABLE :: metric(:, :, :)
   END TYPE qs_upf_inverse_coulomb_type

   TYPE qs_upf_inverse_scf_type
      LOGICAL :: native_gaussian = .FALSE.
      TYPE(dbcsr_p_type), POINTER :: direct_density(:) => NULL(), direct_potential(:) => NULL()
      LOGICAL :: enabled = .FALSE.
      INTEGER :: density_evaluations = 0, operator_evaluations = 0
      TYPE(qs_upf_inverse_grid_type) :: frame
      TYPE(qs_upf_inverse_grid_type), ALLOCATABLE :: auxiliary
      TYPE(qs_upf_inverse_augmentation_type) :: augmentation
      TYPE(kpoint_transitional_type) :: metric
      COMPLEX(dp), ALLOCATABLE :: gaussian_kinetic(:, :)
      TYPE(qs_upf_inverse_kpoints_type) :: bloch
      TYPE(qs_upf_inverse_lattice_type) :: lattice
      COMPLEX(dp), ALLOCATABLE :: exchange_k(:, :, :, :)
      LOGICAL :: charge_admm = .FALSE.
      REAL(dp) :: admm_ace_offset = 0.0_dp
      REAL(dp), ALLOCATABLE :: admm_lambda(:)
      COMPLEX(dp), ALLOCATABLE :: admm_operator(:, :, :, :)
      COMPLEX(dp), ALLOCATABLE :: metric_k(:, :, :), core_k(:, :, :), kinetic_k(:, :, :), ks_k(:, :, :, :)
      COMPLEX(dp), ALLOCATABLE :: gaussian_kinetic_k(:, :, :)
      TYPE(paw_kind_type), ALLOCATABLE :: paw(:)
      TYPE(paw_core_projector_type), ALLOCATABLE :: gth_paw_core(:)
      LOGICAL :: has_gth = .FALSE.
      REAL(dp) :: gth_paw_energy = 0.0_dp
      TYPE(paw_potential_type), ALLOCATABLE :: paw_potential(:)
      COMPLEX(dp), ALLOCATABLE :: paw_density(:, :, :, :), paw_operator(:, :, :, :)
      INTEGER :: paw_density_evaluation = -1
      TYPE(qs_upf_inverse_atom_grid_type) :: atom_grid
      TYPE(qs_upf_inverse_xc_type) :: xc
      TYPE(pw_grid_type), POINTER :: xc_grid => NULL()
      TYPE(pw_c1d_gs_type) :: core_tau_g
      TYPE(upf_inverse_kinetic_type), ALLOCATABLE :: kinetic_cache(:), xc_kinetic(:)
      TYPE(qs_upf_inverse_augmentation_type) :: xc_augmentation
      TYPE(upf_radial_fields_type), ALLOCATABLE :: core_cache(:), core_tau_cache(:)
      INTEGER, ALLOCATABLE :: core_images(:, :)
      REAL(dp), ALLOCATABLE :: xc_fields(:, :, :, :)
      COMPLEX(dp), ALLOCATABLE :: xc_matrices(:, :, :, :)
      TYPE(qs_upf_inverse_coulomb_type), POINTER :: coulomb => NULL()
      COMPLEX(dp), ALLOCATABLE :: hartree_k(:, :, :)
      INTEGER :: coulomb_density_evaluation = -1, coulomb_operator_evaluation = -1
   END TYPE qs_upf_inverse_scf_type
   PUBLIC :: qs_upf_inverse_xc_type

   PUBLIC :: qs_upf_inverse_type, qs_upf_inverse_grid_type, qs_upf_inverse_augmentation_type
   PUBLIC :: qs_upf_inverse_lattice_type
   PUBLIC :: qs_upf_exchange_ao, qs_upf_admm_kpoint_type
   PUBLIC :: qs_upf_inverse_kpoints_type, qs_upf_inverse_scf_type, qs_upf_inverse_scf_release
   PUBLIC :: qs_upf_inverse_gaussian_type, qs_upf_inverse_gaussian_release
   PUBLIC :: qs_upf_inverse_coulomb_type, qs_upf_inverse_coulomb_release

CONTAINS

! **************************************************************************************************
!> \brief First Bloch frame supplies the geometry and Gaussian basis for lattice exchange.
!> \param bloch Full orbital mesh with optional auxiliary projections.
!> \return Columns for the exchange integrals and their derivatives.
! **************************************************************************************************
   FUNCTION qs_upf_exchange_ao(bloch) RESULT(ao)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         TARGET                                          :: bloch
      TYPE(qs_upf_inverse_type), POINTER                 :: ao

      ao => bloch%frames(1)%ao
      IF (ALLOCATED(bloch%admm)) ao => bloch%admm(1)%auxiliary%ao
   END FUNCTION qs_upf_exchange_ao

! **************************************************************************************************
!> \brief Release the owned metric and fields before their borrowed KS basis owner is destroyed.
!> \param state Owned SCF state; pointer is nullified.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_release(state)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      INTEGER                                            :: slot

      IF (.NOT. ASSOCIATED(state)) RETURN
      IF (ASSOCIATED(state%coulomb)) THEN
         CALL qs_upf_inverse_coulomb_release(state%coulomb)
         DEALLOCATE (state%coulomb)
      END IF
      IF (state%enabled .AND. ASSOCIATED(state%bloch%kpoints)) THEN
         DO slot = 1, SIZE(state%bloch%kpoints%native_operators)
            CALL kpoint_native_operator_clear(state%bloch%kpoints%native_operators(slot))
         END DO
         CALL kpoint_native_density_clear(state%bloch%kpoints)
         CALL kpoint_clear_scf_smat(state%bloch%kpoints)
      END IF
      IF (ASSOCIATED(state%core_tau_g%pw_grid)) CALL state%core_tau_g%release()
      CALL kpoint_transitional_release(state%metric)
      CALL qs_upf_inverse_gaussian_release(state%bloch%gaussian)
      IF (ASSOCIATED(state%direct_density)) CALL dbcsr_deallocate_matrix_set(state%direct_density)
      IF (ASSOCIATED(state%direct_potential)) CALL dbcsr_deallocate_matrix_set(state%direct_potential)
      DEALLOCATE (state)
      NULLIFY (state)
   END SUBROUTINE qs_upf_inverse_scf_release

! **************************************************************************************************
!> \brief Release the owned native image matrices and phase map.
!> \param map ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_gaussian_release(map)
      TYPE(qs_upf_inverse_gaussian_type), INTENT(INOUT)  :: map

      INTEGER                                            :: image
      TYPE(qs_upf_inverse_gaussian_type)                 :: empty

      IF (ASSOCIATED(map%density)) THEN
         DO image = 1, SIZE(map%density)
            CALL dbcsr_release(map%density(image)%matrix)
            DEALLOCATE (map%density(image)%matrix)
         END DO
         DEALLOCATE (map%density)
      END IF
      IF (ASSOCIATED(map%potential)) THEN
         DO image = 1, SIZE(map%potential)
            CALL dbcsr_release(map%potential(image)%matrix)
            DEALLOCATE (map%potential(image)%matrix)
         END DO
         DEALLOCATE (map%potential)
      END IF
      map = empty
   END SUBROUTINE qs_upf_inverse_gaussian_release

! **************************************************************************************************
!> \brief Release owned native PW workspaces and image matrices before the environment is destroyed.
!> \param map ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_coulomb_release(map)
      TYPE(qs_upf_inverse_coulomb_type), INTENT(INOUT)   :: map

      TYPE(qs_upf_inverse_coulomb_type)                  :: empty

      IF (map%ready) THEN
         CALL qs_upf_inverse_gaussian_release(map%background)
         CALL map%source%release()
         CALL map%potential%release()
         CALL map%source_g%release()
         CALL map%potential_g%release()
         CALL map%ionic%release()
      END IF
      map = empty
   END SUBROUTINE qs_upf_inverse_coulomb_release

END MODULE qs_upf_inverse_types
