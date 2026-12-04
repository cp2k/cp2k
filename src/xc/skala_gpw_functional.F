!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Experimental CP2K-native GPW real-space-grid path for SKALA TorchScript models.
! **************************************************************************************************
MODULE skala_gpw_functional
   USE OMP_LIB,                         ONLY: omp_get_max_threads,&
                                              omp_set_num_threads
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_array_utils,                  ONLY: cp_3d_r_cp_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: do_gpu_auto,&
                                              do_gpu_device,&
                                              do_gpu_host
   USE input_section_types,             ONLY: section_get_ival,&
                                              section_get_rval,&
                                              section_vals_get_subs_vals,&
                                              section_vals_get_subs_vals2,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              lebedev_grid
   USE message_passing,                 ONLY: mp_comm_type
   USE offload_api,                     ONLY: offload_get_chosen_device,&
                                              offload_get_device_count
   USE particle_types,                  ONLY: particle_type
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE pw_methods,                      ONLY: pw_scale,&
                                              pw_zero
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE skala_gpw_features,              ONLY: &
        skala_gpw_atom_partition_hard, skala_gpw_atom_partition_smooth, &
        skala_gpw_atom_subchunk_count, skala_gpw_atom_subchunk_layout, skala_gpw_feature_build, &
        skala_gpw_feature_build_atom_subchunk_bounds, skala_gpw_feature_release, &
        skala_gpw_feature_type, skala_gpw_features_release_cache, &
        skala_gpw_smooth_partition_derivatives, skala_grid_feature_build, skala_grid_layout_type, &
        skala_point_feature_build, smooth_partition_atomic_weight_scale_derivative
   USE skala_torch_api,                 ONLY: skala_torch_model_get_exc,&
                                              skala_torch_model_load,&
                                              skala_torch_model_release,&
                                              skala_torch_model_spin_projected_eval,&
                                              skala_torch_model_type
   USE string_utilities,                ONLY: uppercase
   USE torch_api,                       ONLY: &
        torch_cuda_device_count, torch_cuda_is_available, torch_dict_create, torch_dict_insert, &
        torch_dict_release, torch_dict_type, torch_get_use_cuda, torch_tensor_backward_scalar, &
        torch_tensor_data_ptr, torch_tensor_from_array, torch_tensor_grad, &
        torch_tensor_grad_batch3, torch_tensor_hessian_vector, torch_tensor_narrow, &
        torch_tensor_release, torch_tensor_reset_from_array, torch_tensor_to_device_leaf, &
        torch_tensor_type, torch_use_cuda
   USE xc_input_constants,              ONLY: skala_gapw_atom_composite_grid,&
                                              skala_gapw_common_grid,&
                                              skala_gapw_cp2k_default,&
                                              skala_gapw_direct_valence,&
                                              skala_gapw_paw_one_center,&
                                              skala_gapw_paw_one_center_split
   USE xc_rho_cflags_types,             ONLY: xc_rho_cflags_type
   USE xc_rho_set_types,                ONLY: xc_rho_set_create,&
                                              xc_rho_set_get,&
                                              xc_rho_set_release,&
                                              xc_rho_set_type,&
                                              xc_rho_set_update
   USE xc_util,                         ONLY: xc_pw_divergence,&
                                              xc_requires_tmp_g
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'skala_gpw_functional'
   INTEGER, PARAMETER, PRIVATE          :: atom_chunk_auto_max_rows = 400000, &
                                           atom_chunk_auto_min_rows = 100000, &
                                           atom_chunk_auto_row_quantum = 100000, &
                                           ncollapsed_grad_per_point = 5, ngrad_per_point = 10
   INTEGER, PARAMETER, PUBLIC           :: skala_gapw_density_partition_hard_minus_soft = 1, &
                                           skala_gapw_density_partition_hard_only = 2, &
                                           skala_gapw_density_partition_soft_only = 3, &
                                           skala_gapw_density_partition_none = 4

   TYPE skala_gapw_atom_cuda_tensor_cache_type
      TYPE(torch_tensor_type)                            :: atomic_coords_t, atomic_grid_weights_t, &
                                                            density_t, grad_t, grid_coords_t, &
                                                            grid_weights_t, kin_t
   END TYPE skala_gapw_atom_cuda_tensor_cache_type

   PUBLIC :: build_vxc_from_feature_grads, ensure_native_skala_grid_scope, get_gauxc_section, &
             get_skala_native_section, &
             skala_gapw_atom_composite_energy, skala_gapw_atom_vxc_of_r, &
             native_skala_gapw_atom_composite_requested, &
             native_skala_uses_atom_composite_grid, &
             native_skala_gapw_composite_direct_ao, native_skala_gapw_composite_reference, &
             native_skala_gapw_density_partition, skala_gpw_eval, skala_gpw_weight_derivative, &
             skala_execution_use_cuda, skala_gpw_release_caches, skala_gapw_representation, &
             skala_gpw_fxc, skala_gpw_fxc_prep, &
             xc_section_uses_native_skala_evaluator, &
             skala_grid_eval, skala_point_eval, &
             xc_section_uses_native_skala_grid, xc_section_uses_gauxc_model, &
             xc_section_uses_skala_model

   TYPE(skala_torch_model_type), SAVE                  :: cached_model
   TYPE(skala_gapw_atom_cuda_tensor_cache_type), SAVE, TARGET :: cached_atom_cuda_tensors
   LOGICAL, SAVE                                       :: cached_atom_cuda_tensors_active = .FALSE.
   CHARACTER(LEN=default_path_length), SAVE            :: cached_model_path = ""
   LOGICAL, SAVE                                       :: cached_model_loaded = .FALSE.
   LOGICAL, SAVE                                       :: cached_model_fp64 = .FALSE.
   INTEGER, SAVE                                       :: cached_model_cuda_device = -3
   LOGICAL, SAVE                                       :: cached_model_higher_derivatives = .FALSE.
   INTEGER, SAVE                                       :: logged_cuda_device = -3, &
                                                          logged_cuda_device_count = -1, &
                                                          logged_cuda_nproc = -1
   LOGICAL, SAVE                                       :: entry_torch_use_cuda = .TRUE.

CONTAINS

! **************************************************************************************************
!> \brief Evaluate Skala on distributed complete atom blocks with arbitrary quadrature.
!> \param group Communicator owning each complete atom block exactly once.
!> \param points Cartesian point coordinates, shaped (3,local rows), in bohr.
!> \param energy_weights Integration and energy-partition weights, one per row.
!> \param descriptor_weights Independent descriptor-domain quadrature weights.
!> \param atom_sizes Consecutive row counts for complete, rank-local atom blocks.
!> \param atom_coords Cartesian centres of those blocks, shaped (3,local atoms).
!> \param density Reconstructed density, total or spin-up/down, in atomic units.
!> \param gradient Reconstructed Cartesian gradients, shaped (local rows,3,spin).
!> \param kinetic Reconstructed positive kinetic-energy density.
!> \param xc_section XC input specifying the Skala model.
!> \param exc Globally summed XC energy, identical on all group ranks.
!> \param drho Raw derivative of the complete discrete energy with respect to density.
!> \param dgradient Raw gradient covectors, with all model weights already included.
!> \param dtau Raw kinetic-density covectors, without division by quadrature weights.
!> \param dpoints Optional coordinate covectors at fixed physical fields and weights.
!> \param datom_coords Optional block-centre covectors at fixed point coordinates.
!> \param denergy_weights Optional energy-weight covectors at fixed descriptor weights.
!> \param ddescriptor_weights Optional descriptor-weight covectors at fixed energy weights.
!> \param response_density Optional density direction for a Hessian-vector product.
!> \param response_gradient Gradient direction, supplied with both other response fields.
!> \param response_kinetic Kinetic-density direction. In response mode the output covectors
!>        are their directional derivatives and exc remains the base-state energy.
!> \param response_points Point-coordinate direction, supplied with the other three geometry directions.
!> \param response_atom_coords Atom-block-centre direction.
!> \param response_energy_weights Energy-weight direction.
!> \param response_descriptor_weights Descriptor-weight direction.
!> \param spin_angular_points Optional Lebedev size for four scalar/z/x/y components, default 194.
!> \param model_fp64 Evaluate the unchanged model parameters with FP64 arithmetic.
!> \note Fields must be reconstructed before this call. No AE-minus-pseudo energy
!>       decomposition, density clipping, weight multiplication of physical fields,
!>       or removal of zero-energy-weight descriptor rows is performed here.
!>       The host sums covectors when point rows represent the same physical source.
!>       Geometry covectors are partial derivatives, not atomic forces. The host must
!>       also differentiate field reconstruction, point placement and quadrature.
!>       One/two channels are total/up-down fields. Four components are total,z,x,y;
!>       the full nonlocal energy uses a common global spin projection for rho, grad and tau.
! **************************************************************************************************
   SUBROUTINE skala_point_eval(group, points, energy_weights, descriptor_weights, atom_sizes, &
                               atom_coords, density, gradient, kinetic, xc_section, exc, drho, &
                               dgradient, dtau, dpoints, datom_coords, denergy_weights, ddescriptor_weights, &
                               response_density, response_gradient, response_kinetic, response_points, &
                               response_atom_coords, response_energy_weights, response_descriptor_weights, &
                               spin_angular_points, model_fp64)
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      REAL(KIND=dp), INTENT(IN)                          :: points(:, :), energy_weights(:), &
                                                            descriptor_weights(:)
      INTEGER, INTENT(IN)                                :: atom_sizes(:)
      REAL(KIND=dp), INTENT(IN)                          :: atom_coords(:, :), density(:, :), &
                                                            gradient(:, :, :), kinetic(:, :)
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(KIND=dp), INTENT(OUT)                         :: exc, drho(:, :), dgradient(:, :, :), &
                                                            dtau(:, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: dpoints(:, :), datom_coords(:, :), &
                                                            denergy_weights(:), &
                                                            ddescriptor_weights(:)
      REAL(KIND=dp), INTENT(IN), OPTIONAL :: response_density(:, :), response_gradient(:, :, :), &
         response_kinetic(:, :), response_points(:, :), response_atom_coords(:, :), &
         response_energy_weights(:), response_descriptor_weights(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: spin_angular_points
      LOGICAL, INTENT(IN), OPTIONAL                      :: model_fp64

      CHARACTER(LEN=default_path_length)                 :: model_path
      INTEGER :: angular_grid, angular_size, handle, i_response, invalid, kernel_status, &
         max_angular, max_precision, max_spin, min_angular, min_precision, min_spin, n_response, &
         npoint, nspin, omp_max_threads_restore, selected_device
      LOGICAL                                            :: fp64_model, geometry_grad, &
                                                            geometry_response, response, use_cuda
      REAL(KIND=dp), ALLOCATABLE :: direction_centres(:, :), direction_descriptor(:), &
         direction_energy(:), direction_grad(:, :, :), direction_points(:, :), &
         direction_rho(:, :), direction_tau(:, :), spin_axes(:, :), spin_weights(:)
      REAL(KIND=dp), POINTER                             :: coord_grad(:, :), density_grad(:, :), &
                                                            grad_grad(:, :, :), kin_grad(:, :), &
                                                            weight_grad(:)
      TYPE(skala_gpw_feature_type)                       :: features
      TYPE(torch_tensor_type) :: density_grad_t, directions(7), exc_tensor, geometry_grad_t, &
         grad_grad_t, hessian_inputs(7), kin_grad_t, responses(7)

      CALL timeset("skala_point_eval", handle)
      omp_max_threads_restore = omp_get_max_threads()
      npoint = SIZE(density, 1)
      nspin = SIZE(density, 2)
      fp64_model = nspin == 4
      IF (PRESENT(model_fp64)) fp64_model = fp64_model .OR. model_fp64
      min_precision = MERGE(1, 0, fp64_model)
      max_precision = min_precision
      CALL group%min(min_precision)
      CALL group%max(max_precision)
      invalid = 0
      IF (min_precision /= max_precision) invalid = 1
      geometry_response = PRESENT(response_points) .OR. PRESENT(response_atom_coords) .OR. &
                          PRESENT(response_energy_weights) .OR. PRESENT(response_descriptor_weights)
      response = geometry_response .OR. PRESENT(response_density) .OR. PRESENT(response_gradient) .OR. &
                 PRESENT(response_kinetic)
      IF (response) THEN
         IF (.NOT. (PRESENT(response_density) .AND. PRESENT(response_gradient) .AND. &
                    PRESENT(response_kinetic))) THEN
            invalid = 1
         ELSE
            IF (ANY(SHAPE(response_density) /= SHAPE(density))) invalid = 1
            IF (ANY(SHAPE(response_gradient) /= SHAPE(gradient))) invalid = 1
            IF (ANY(SHAPE(response_kinetic) /= SHAPE(kinetic))) invalid = 1
            IF (.NOT. ALL(ieee_is_finite(response_density)) .OR. &
                .NOT. ALL(ieee_is_finite(response_gradient)) .OR. &
                .NOT. ALL(ieee_is_finite(response_kinetic))) invalid = 1
         END IF
      END IF
      IF (geometry_response) THEN
         IF (.NOT. (PRESENT(response_points) .AND. PRESENT(response_atom_coords) .AND. &
                    PRESENT(response_energy_weights) .AND. PRESENT(response_descriptor_weights))) THEN
            invalid = 1
         ELSE
            IF (ANY(SHAPE(response_points) /= SHAPE(points))) invalid = 1
            IF (ANY(SHAPE(response_atom_coords) /= SHAPE(atom_coords))) invalid = 1
            IF (SIZE(response_energy_weights) /= SIZE(energy_weights)) invalid = 1
            IF (SIZE(response_descriptor_weights) /= SIZE(descriptor_weights)) invalid = 1
            IF (.NOT. ALL(ieee_is_finite(response_points)) .OR. &
                .NOT. ALL(ieee_is_finite(response_atom_coords)) .OR. &
                .NOT. ALL(ieee_is_finite(response_energy_weights)) .OR. &
                .NOT. ALL(ieee_is_finite(response_descriptor_weights))) invalid = 1
         END IF
      END IF
      IF (ALL(nspin /= [1, 2, 4])) invalid = 1
      angular_size = 194
      IF (PRESENT(spin_angular_points)) angular_size = spin_angular_points
      IF (nspin == 4) THEN
         IF (angular_size < 6 .OR. angular_size > 974) THEN
            invalid = 1
         ELSE
            angular_grid = get_number_of_lebedev_grid(n=angular_size)
            IF (lebedev_grid(angular_grid)%n /= angular_size) invalid = 1
            IF (ANY(lebedev_grid(angular_grid)%w < 0.0_dp)) invalid = 1
         END IF
      END IF
      min_angular = angular_size
      max_angular = angular_size
      CALL group%min(min_angular)
      CALL group%max(max_angular)
      IF (nspin == 4 .AND. min_angular /= max_angular) invalid = 1
      IF (ANY(SHAPE(points) /= [3, npoint])) invalid = 1
      IF (SIZE(energy_weights) /= npoint .OR. SIZE(descriptor_weights) /= npoint) invalid = 1
      IF (ANY(SHAPE(atom_coords) /= [3, SIZE(atom_sizes)])) invalid = 1
      IF (ANY(SHAPE(kinetic) /= SHAPE(density))) invalid = 1
      IF (ANY(SHAPE(gradient) /= [npoint, 3, nspin])) invalid = 1
      IF (ANY(SHAPE(drho) /= SHAPE(density)) .OR. ANY(SHAPE(dtau) /= SHAPE(kinetic))) invalid = 1
      IF (ANY(SHAPE(dgradient) /= SHAPE(gradient))) invalid = 1
      IF (PRESENT(dpoints)) THEN
         IF (ANY(SHAPE(dpoints) /= SHAPE(points))) invalid = 1
      END IF
      IF (PRESENT(datom_coords)) THEN
         IF (ANY(SHAPE(datom_coords) /= SHAPE(atom_coords))) invalid = 1
      END IF
      IF (PRESENT(denergy_weights)) THEN
         IF (SIZE(denergy_weights) /= npoint) invalid = 1
      END IF
      IF (PRESENT(ddescriptor_weights)) THEN
         IF (SIZE(ddescriptor_weights) /= npoint) invalid = 1
      END IF
      IF (ANY(atom_sizes <= 0)) invalid = 1
      IF (SUM(INT(atom_sizes, int_8)) /= INT(npoint, int_8)) invalid = 1
      IF (.NOT. ALL(ieee_is_finite(points)) .OR. .NOT. ALL(ieee_is_finite(atom_coords))) invalid = 1
      IF (.NOT. ALL(ieee_is_finite(energy_weights)) .OR. &
          .NOT. ALL(ieee_is_finite(descriptor_weights))) invalid = 1
      IF (.NOT. ALL(ieee_is_finite(density)) .OR. .NOT. ALL(ieee_is_finite(gradient)) .OR. &
          .NOT. ALL(ieee_is_finite(kinetic))) invalid = 1
      min_spin = nspin
      max_spin = nspin
      CALL group%min(min_spin)
      CALL group%max(max_spin)
      IF (min_spin /= max_spin) invalid = 1
      CALL group%max(invalid)
      IF (invalid /= 0) CPABORT("Invalid or nonfinite distributed Skala atom-block fields")

      CALL ensure_native_skala_grid_scope(xc_section)
      CALL get_skala_model_path(xc_section, model_path)
      use_cuda = skala_execution_use_cuda(xc_section)
      CALL torch_use_cuda(use_cuda)
      selected_device = configure_native_grid_cuda(use_cuda, group)
      exc = 0.0_dp
      kernel_status = 0
      drho = 0.0_dp
      dgradient = 0.0_dp
      dtau = 0.0_dp
      IF (PRESENT(dpoints)) dpoints = 0.0_dp
      IF (PRESENT(datom_coords)) datom_coords = 0.0_dp
      IF (PRESENT(denergy_weights)) denergy_weights = 0.0_dp
      IF (PRESENT(ddescriptor_weights)) ddescriptor_weights = 0.0_dp
      geometry_grad = geometry_response .OR. PRESENT(dpoints) .OR. PRESENT(datom_coords) .OR. &
                      PRESENT(denergy_weights) .OR. PRESENT(ddescriptor_weights)
      IF (npoint > 0) THEN
         CALL ensure_model_loaded(model_path, selected_device, higher_derivatives=fp64_model)
         CALL skala_point_feature_build(features, points, energy_weights, descriptor_weights, &
                                        atom_sizes, atom_coords, density, gradient, kinetic, geometry_grad)
         hessian_inputs(1:3) = [features%density_t, features%grad_t, features%kin_t]
         n_response = 3
         IF (geometry_grad) THEN
            n_response = 7
            hessian_inputs(4:7) = [features%grid_coords_t, features%coarse_0_atomic_coords_t, &
                                   features%grid_weights_t, features%atomic_grid_weights_t]
         END IF
         IF (nspin == 4) THEN
            ALLOCATE (spin_axes(3, lebedev_grid(angular_grid)%n), spin_weights(lebedev_grid(angular_grid)%n))
            spin_axes(:, :) = lebedev_grid(angular_grid)%r([3, 1, 2], :)
            spin_weights(:) = lebedev_grid(angular_grid)%w
         ELSE
            CALL skala_torch_model_get_exc(cached_model, features%inputs, features%grid_weights_t, exc_tensor, exc)
         END IF
         point_evaluation: BLOCK
         IF (response) THEN
            ALLOCATE (direction_rho(npoint, MAX(2, nspin)), direction_grad(npoint, 3, MAX(2, nspin)), &
                      direction_tau(npoint, MAX(2, nspin)))
            IF (nspin == 1) THEN
               direction_rho(:, 1) = 0.5_dp*response_density(:, 1)
               direction_grad(:, :, 1) = 0.5_dp*response_gradient(:, :, 1)
               direction_tau(:, 1) = 0.5_dp*response_kinetic(:, 1)
               direction_rho(:, 2) = direction_rho(:, 1)
               direction_grad(:, :, 2) = direction_grad(:, :, 1)
               direction_tau(:, 2) = direction_tau(:, 1)
            ELSE
               direction_rho(:, :) = response_density
               direction_grad(:, :, :) = response_gradient
               direction_tau(:, :) = response_kinetic
            END IF
            CALL torch_tensor_from_array(directions(1), direction_rho)
            CALL torch_tensor_from_array(directions(2), direction_grad)
            CALL torch_tensor_from_array(directions(3), direction_tau)
            IF (geometry_grad) THEN
               ALLOCATE (direction_points(3, npoint), direction_centres(3, SIZE(atom_sizes)), &
                         direction_energy(npoint), direction_descriptor(npoint))
               direction_points = 0.0_dp
               direction_centres = 0.0_dp
               direction_energy = 0.0_dp
               direction_descriptor = 0.0_dp
               IF (geometry_response) THEN
                  direction_points(:, :) = response_points
                  direction_centres(:, :) = response_atom_coords
                  direction_energy(:) = response_energy_weights
                  direction_descriptor(:) = response_descriptor_weights
               END IF
               CALL torch_tensor_from_array(directions(4), direction_points)
               CALL torch_tensor_from_array(directions(5), direction_centres)
               CALL torch_tensor_from_array(directions(6), direction_energy)
               CALL torch_tensor_from_array(directions(7), direction_descriptor)
            END IF
            DO i_response = 1, n_response
               CALL torch_tensor_to_device_leaf(directions(i_response), .FALSE.)
            END DO
            IF (nspin == 4) THEN
               CALL skala_torch_model_spin_projected_eval(cached_model, features%inputs, spin_axes, spin_weights, &
                                                          hessian_inputs(:n_response), responses(:n_response), exc, &
                                                          kernel_status, directions(:n_response))
            ELSE
               CALL torch_tensor_hessian_vector(exc_tensor, hessian_inputs(:n_response), &
                                                directions(:n_response), responses(:n_response))
            END IF
            DO i_response = 1, n_response
               CALL torch_tensor_release(directions(i_response))
            END DO
            IF (kernel_status /= 0) EXIT point_evaluation
            density_grad_t = responses(1)
            grad_grad_t = responses(2)
            kin_grad_t = responses(3)
            NULLIFY (density_grad, grad_grad, kin_grad)
            CALL torch_tensor_data_ptr(density_grad_t, density_grad)
            CALL torch_tensor_data_ptr(grad_grad_t, grad_grad)
            CALL torch_tensor_data_ptr(kin_grad_t, kin_grad)
         ELSE IF (nspin == 4) THEN
            CALL skala_torch_model_spin_projected_eval(cached_model, features%inputs, spin_axes, spin_weights, &
                                                       hessian_inputs(:n_response), responses(:n_response), exc, kernel_status)
            IF (kernel_status /= 0) EXIT point_evaluation
            density_grad_t = responses(1)
            grad_grad_t = responses(2)
            kin_grad_t = responses(3)
            NULLIFY (density_grad, grad_grad, kin_grad)
            CALL torch_tensor_data_ptr(density_grad_t, density_grad)
            CALL torch_tensor_data_ptr(grad_grad_t, grad_grad)
            CALL torch_tensor_data_ptr(kin_grad_t, kin_grad)
         ELSE
            CALL torch_tensor_backward_scalar(exc_tensor)
            CALL get_feature_grad_views(features, density_grad_t, grad_grad_t, kin_grad_t, &
                                        density_grad, grad_grad, kin_grad)
         END IF
         IF (nspin == 1) THEN
            drho(:, 1) = 0.5_dp*SUM(density_grad, DIM=2)
            dgradient(:, :, 1) = 0.5_dp*SUM(grad_grad, DIM=3)
            dtau(:, 1) = 0.5_dp*SUM(kin_grad, DIM=2)
         ELSE
            drho = density_grad
            dgradient = grad_grad
            dtau = kin_grad
         END IF
         CALL torch_tensor_release(density_grad_t)
         CALL torch_tensor_release(grad_grad_t)
         CALL torch_tensor_release(kin_grad_t)
         IF (PRESENT(dpoints)) THEN
            IF (response .OR. nspin == 4) THEN
               geometry_grad_t = responses(4)
            ELSE
               CALL torch_tensor_grad(features%grid_coords_t, geometry_grad_t, allow_unused=.TRUE.)
            END IF
            NULLIFY (coord_grad)
            CALL torch_tensor_data_ptr(geometry_grad_t, coord_grad)
            dpoints = coord_grad
            IF (.NOT. response .AND. nspin /= 4) CALL torch_tensor_release(geometry_grad_t)
         END IF
         IF (PRESENT(datom_coords)) THEN
            IF (response .OR. nspin == 4) THEN
               geometry_grad_t = responses(5)
            ELSE
               CALL torch_tensor_grad(features%coarse_0_atomic_coords_t, geometry_grad_t, allow_unused=.TRUE.)
            END IF
            NULLIFY (coord_grad)
            CALL torch_tensor_data_ptr(geometry_grad_t, coord_grad)
            datom_coords = coord_grad
            IF (.NOT. response .AND. nspin /= 4) CALL torch_tensor_release(geometry_grad_t)
         END IF
         IF (PRESENT(denergy_weights)) THEN
            IF (response .OR. nspin == 4) THEN
               geometry_grad_t = responses(6)
            ELSE
               CALL torch_tensor_grad(features%grid_weights_t, geometry_grad_t, allow_unused=.TRUE.)
            END IF
            NULLIFY (weight_grad)
            CALL torch_tensor_data_ptr(geometry_grad_t, weight_grad)
            denergy_weights = weight_grad
            IF (.NOT. response .AND. nspin /= 4) CALL torch_tensor_release(geometry_grad_t)
         END IF
         IF (PRESENT(ddescriptor_weights)) THEN
            IF (response .OR. nspin == 4) THEN
               geometry_grad_t = responses(7)
            ELSE
               CALL torch_tensor_grad(features%atomic_grid_weights_t, geometry_grad_t, allow_unused=.TRUE.)
            END IF
            NULLIFY (weight_grad)
            CALL torch_tensor_data_ptr(geometry_grad_t, weight_grad)
            ddescriptor_weights = weight_grad
            IF (.NOT. response .AND. nspin /= 4) CALL torch_tensor_release(geometry_grad_t)
         END IF
         IF ((response .OR. nspin == 4) .AND. geometry_grad) THEN
            DO i_response = 4, 7
               CALL torch_tensor_release(responses(i_response))
            END DO
         END IF
         END BLOCK point_evaluation
         IF (nspin /= 4) THEN
            CALL torch_tensor_release(exc_tensor)
         END IF
         CALL skala_gpw_feature_release(features)
      END IF
      IF (nspin == 4) THEN
         CALL group%max(kernel_status)
         IF (kernel_status /= 0) CPABORT("Spin-projected Skala evaluation failed")
      END IF
      CALL group%sum(exc)
      invalid = 0
      IF (.NOT. ieee_is_finite(exc) .OR. .NOT. ALL(ieee_is_finite(drho)) .OR. &
          .NOT. ALL(ieee_is_finite(dgradient)) .OR. .NOT. ALL(ieee_is_finite(dtau))) invalid = 1
      IF (PRESENT(dpoints)) THEN
         IF (.NOT. ALL(ieee_is_finite(dpoints))) invalid = 1
      END IF
      IF (PRESENT(datom_coords)) THEN
         IF (.NOT. ALL(ieee_is_finite(datom_coords))) invalid = 1
      END IF
      IF (PRESENT(denergy_weights)) THEN
         IF (.NOT. ALL(ieee_is_finite(denergy_weights))) invalid = 1
      END IF
      IF (PRESENT(ddescriptor_weights)) THEN
         IF (.NOT. ALL(ieee_is_finite(ddescriptor_weights))) invalid = 1
      END IF
      CALL group%max(invalid)
      IF (invalid /= 0) THEN
         CPABORT("Nonfinite Skala atom-block energy or derivatives")
      END IF
      CALL torch_use_cuda(.TRUE.)
      CALL omp_set_num_threads(omp_max_threads_restore)
      CALL timestop(handle)
   END SUBROUTINE skala_point_eval

! **************************************************************************************************
!> \brief Evaluate Skala and its primitive-field derivatives on a distributed regular grid.
!> \param grid Geometry and communicator partitioning one complete grid.
!> \param density Total density for one channel, or spin-up/down densities for two.
!> \param gradient Cartesian density gradients, shaped (local points,3,spin channels).
!> \param kinetic Positive kinetic-energy density, shaped (local points,spin channels).
!> \param xc_section XC input including XC_FUNCTIONAL%GAUXC.
!> \param particle_set Atomic coordinates.
!> \param cell Periodic cell.
!> \param exc Total XC energy, replicated on the grid communicator.
!> \param vrho Derivative with respect to density, divided by the point weight.
!> \param vgradient Derivative with respect to gradients, divided by the point weight.
!> \param vtau Derivative with respect to kinetic density, divided by the point weight.
! **************************************************************************************************
   SUBROUTINE skala_grid_eval(grid, density, gradient, kinetic, xc_section, particle_set, cell, &
                              exc, vrho, vgradient, vtau)
      TYPE(skala_grid_layout_type), INTENT(IN)           :: grid
      REAL(KIND=dp), INTENT(IN)                          :: density(:, :), gradient(:, :, :), &
                                                            kinetic(:, :)
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(particle_type), POINTER                       :: particle_set(:)
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), INTENT(OUT)                         :: exc, vrho(:, :), vgradient(:, :, :), &
                                                            vtau(:, :)

      CHARACTER(LEN=default_path_length)                 :: model_path
      INTEGER                                            :: handle, max_rows, nchunks, nspins, &
                                                            omp_max_threads_restore, partition, &
                                                            selected_device
      LOGICAL                                            :: atom_chunks, has_work, routing, &
                                                            subchunks, use_cuda
      REAL(KIND=dp), ALLOCATABLE                         :: density_grad(:, :), grad_grad(:, :, :), &
                                                            kin_grad(:, :)
      TYPE(section_vals_type), POINTER                   :: gauxc_section
      TYPE(skala_gpw_feature_type)                       :: features
      TYPE(torch_tensor_type)                            :: exc_tensor

      CALL timeset("skala_grid_eval", handle)
      omp_max_threads_restore = omp_get_max_threads()
      CPASSERT(ALL(SHAPE(vrho) == SHAPE(density)))
      CPASSERT(ALL(SHAPE(vgradient) == SHAPE(gradient)))
      CPASSERT(ALL(SHAPE(vtau) == SHAPE(kinetic)))
      nspins = SIZE(density, 2)
      CALL ensure_native_skala_grid_scope(xc_section)
      CALL get_skala_model_path(xc_section, model_path)
      use_cuda = skala_execution_use_cuda(xc_section)
      gauxc_section => get_skala_native_section(xc_section)
      CALL section_vals_val_get(gauxc_section, "ATOM_CHUNKS", l_val=atom_chunks)
      routing = atom_chunks
      CALL section_vals_val_get(gauxc_section, "ATOM_CHUNK_MAX_ROWS", i_val=max_rows)
      CALL section_vals_val_get(gauxc_section, "ATOM_PARTITION", i_val=partition)
      IF (max_rows < -1) THEN
         CPABORT("NATIVE_GRID_ATOM_CHUNK_MAX_ROWS must be -1, zero, or positive")
      END IF
      atom_chunks = atom_chunks .OR. routing
      routing = atom_chunks
      CALL torch_use_cuda(use_cuda)
      selected_device = configure_native_grid_cuda(use_cuda, grid%group)
      CALL ensure_model_loaded(model_path, selected_device, xc_section)
      CALL skala_grid_feature_build(features, grid, density, gradient, kinetic, particle_set, cell, &
                                    requires_grad=.TRUE., use_atom_chunks=atom_chunks, &
                                    route_atom_chunks=routing, atom_partition=partition, cuda_device=selected_device)
      IF (features%uses_atom_chunks .AND. max_rows == -1) THEN
         max_rows = auto_atom_chunk_max_rows(features, grid%group)
      END IF
      nchunks = 1
      IF (features%uses_atom_chunks .AND. max_rows > 0) THEN
         nchunks = skala_gpw_atom_subchunk_count(max_rows)
         CALL grid%group%max(nchunks)
      END IF
      subchunks = features%uses_atom_chunks .AND. nchunks > 1
      has_work = .NOT. features%uses_atom_chunks .OR. features%chunk_feature_count > 0
      exc = 0.0_dp
      IF (subchunks) THEN
         CALL evaluate_atom_subchunks(features, grid%group, max_rows, compute_grads=.TRUE., &
                                      exc=exc, density_grad=density_grad, grad_grad=grad_grad, &
                                      kin_grad=kin_grad, collapse_spin_grads=(nspins == 1))
      ELSE
         IF (has_work) THEN
            CALL skala_torch_model_get_exc(cached_model, features%inputs, features%grid_weights_t, exc_tensor, exc)
            CALL torch_tensor_backward_scalar(exc_tensor)
         END IF
         IF (features%uses_atom_chunks) THEN
            CALL fetch_and_gather_atom_chunk_grads(features, grid%group, density_grad, grad_grad, kin_grad)
         ELSE
            CALL fetch_local_feature_grads(features, density_grad, grad_grad, kin_grad)
         END IF
      END IF
      IF (features%uses_atom_chunks) CALL grid%group%sum(exc)

      ! The host applies the gradient and tau adjoints. Return primitive derivatives only.
      IF (nspins == 1) THEN
         vrho(:, 1) = 0.5_dp*(density_grad(:, 1) + density_grad(:, 2))/grid%dvol
         vgradient(:, :, 1) = 0.5_dp*(grad_grad(:, :, 1) + grad_grad(:, :, 2))/grid%dvol
         vtau(:, 1) = 0.5_dp*(kin_grad(:, 1) + kin_grad(:, 2))/grid%dvol
      ELSE
         vrho = density_grad/grid%dvol
         vgradient = grad_grad/grid%dvol
         vtau = kin_grad/grid%dvol
      END IF
      IF (.NOT. subchunks .AND. has_work) CALL torch_tensor_release(exc_tensor)
      CALL skala_gpw_feature_release(features)
      CALL torch_use_cuda(.TRUE.)
      CALL omp_set_num_threads(omp_max_threads_restore)
      CALL timestop(handle)
   END SUBROUTINE skala_grid_eval

! **************************************************************************************************
!> \brief Return true if the GAUXC subsection requests the CP2K-native GPW grid path.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION xc_section_uses_native_skala_grid(xc_section) RESULT(uses_native_grid)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: uses_native_grid

      TYPE(section_vals_type), POINTER                   :: native_section

      native_section => get_skala_native_section(xc_section)
      uses_native_grid = ASSOCIATED(native_section)

   END FUNCTION xc_section_uses_native_skala_grid

! **************************************************************************************************
!> \brief Return the pseudopotential GAPW representation selected for an active model.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION skala_gapw_representation(xc_section) RESULT(representation)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      INTEGER                                            :: representation

      TYPE(section_vals_type), POINTER                   :: gauxc_section, native_section

      representation = skala_gapw_cp2k_default
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, "PSEUDOPOTENTIAL_GAPW_REPRESENTATION", &
                                   i_val=representation)
      ELSE
         IF (.NOT. xc_section_uses_gauxc_model(xc_section)) RETURN
         gauxc_section => get_gauxc_section(xc_section)
         IF (.NOT. ASSOCIATED(gauxc_section)) RETURN
         CALL section_vals_val_get(gauxc_section, "PSEUDOPOTENTIAL_GAPW_REPRESENTATION", &
                                   i_val=representation)
      END IF

      SELECT CASE (representation)
      CASE (skala_gapw_direct_valence, skala_gapw_paw_one_center, &
            skala_gapw_cp2k_default, skala_gapw_paw_one_center_split)
         CONTINUE
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "Unknown pseudopotential GAPW representation.")
      END SELECT

   END FUNCTION skala_gapw_representation

! **************************************************************************************************
!> \brief Return true when SKALA must be evaluated by the CP2K-native grid machinery.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION xc_section_uses_native_skala_evaluator(xc_section) RESULT(uses_native_evaluator)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: uses_native_evaluator

      uses_native_evaluator = xc_section_uses_native_skala_grid(xc_section)

   END FUNCTION xc_section_uses_native_skala_evaluator

! **************************************************************************************************
!> \brief Return true if native SKALA should use the full GAPW ORB density on one common grid.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION native_skala_gapw_composite_reference(xc_section) RESULT(use_composite_reference)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: use_composite_reference

      TYPE(section_vals_type), POINTER                   :: native_section

      use_composite_reference = .FALSE.
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, "GAPW_COMPOSITE_REFERENCE", &
                                   l_val=use_composite_reference)
      END IF

   END FUNCTION native_skala_gapw_composite_reference

! **************************************************************************************************
!> \brief Return true when the explicit atom-centered composite reference is requested.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION native_skala_gapw_atom_composite_requested(xc_section) RESULT(use_atom_composite)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: use_atom_composite

      TYPE(section_vals_type), POINTER                   :: native_section

      use_atom_composite = .FALSE.
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, &
                                   "GAPW_ATOM_COMPOSITE_REFERENCE", &
                                   l_val=use_atom_composite)
      END IF

   END FUNCTION native_skala_gapw_atom_composite_requested

! **************************************************************************************************
!> \brief Return true when native Skala uses atom-centered grids.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION native_skala_uses_atom_composite_grid(xc_section) RESULT(use_atom_composite)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: use_atom_composite

      INTEGER                                            :: composite_grid
      TYPE(section_vals_type), POINTER                   :: native_section

      use_atom_composite = .FALSE.
      composite_grid = skala_gapw_atom_composite_grid
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, "LAYOUT", &
                                   i_val=composite_grid)
      END IF
      SELECT CASE (composite_grid)
      CASE (skala_gapw_common_grid)
         CONTINUE
      CASE (skala_gapw_atom_composite_grid)
         use_atom_composite = .TRUE.
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "Unknown native-grid layout.")
      END SELECT

   END FUNCTION native_skala_uses_atom_composite_grid

! **************************************************************************************************
!> \brief Return true if the GAPW composite reference uses direct full-ORB collocation.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION native_skala_gapw_composite_direct_ao(xc_section) RESULT(use_direct_ao)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: use_direct_ao

      TYPE(section_vals_type), POINTER                   :: native_section

      use_direct_ao = .FALSE.
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, "GAPW_COMPOSITE_DIRECT_AO", &
                                   l_val=use_direct_ao)
      END IF
      use_direct_ao = native_skala_gapw_composite_reference(xc_section) .AND. use_direct_ao

   END FUNCTION native_skala_gapw_composite_direct_ao

! **************************************************************************************************
!> \brief Return true if the GAUXC subsection requests a model evaluation.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION xc_section_uses_gauxc_model(xc_section) RESULT(uses_gauxc_model)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: uses_gauxc_model

      CHARACTER(LEN=default_path_length)                 :: model_key, model_name, xc_key, xc_name
      TYPE(section_vals_type), POINTER                   :: gauxc_section, native_section

      uses_gauxc_model = .FALSE.
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         uses_gauxc_model = .TRUE.
         RETURN
      END IF
      gauxc_section => get_gauxc_section(xc_section)
      IF (ASSOCIATED(gauxc_section)) THEN
         CALL section_vals_val_get(gauxc_section, "MODEL", c_val=model_name)
         CALL section_vals_val_get(gauxc_section, "FUNCTIONAL", c_val=xc_name)
         model_key = ADJUSTL(model_name)
         xc_key = ADJUSTL(xc_name)
         CALL uppercase(model_key)
         CALL uppercase(xc_key)
         uses_gauxc_model = (TRIM(model_key) /= "" .AND. TRIM(model_key) /= "NONE" .AND. &
                             TRIM(model_key) /= TRIM(xc_key))
      END IF

   END FUNCTION xc_section_uses_gauxc_model

! **************************************************************************************************
!> \brief Return true if the XC section requests a SKALA model (GauXC or native/FTorch).
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION xc_section_uses_skala_model(xc_section) RESULT(uses_skala_model)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: uses_skala_model

      CHARACTER(LEN=default_path_length)                 :: model_key, model_name
      TYPE(section_vals_type), POINTER                   :: gauxc_section

      uses_skala_model = .FALSE.
      gauxc_section => get_gauxc_section(xc_section)
      IF (.NOT. ASSOCIATED(gauxc_section)) RETURN

      CALL section_vals_val_get(gauxc_section, "MODEL", c_val=model_name)
      model_key = ADJUSTL(model_name)
      CALL uppercase(model_key)
      uses_skala_model = INDEX(TRIM(model_key), "SKALA") > 0

   END FUNCTION xc_section_uses_skala_model

! **************************************************************************************************
!> \brief Return the hard/soft GAPW one-center density partition for native SKALA.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION native_skala_gapw_density_partition(xc_section) RESULT(partition)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      INTEGER                                            :: partition

      TYPE(section_vals_type), POINTER                   :: native_section

      partition = skala_gapw_density_partition_hard_minus_soft
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, "GAPW_DENSITY_PARTITION", &
                                   i_val=partition)
      END IF

      SELECT CASE (partition)
      CASE (skala_gapw_density_partition_hard_minus_soft, &
            skala_gapw_density_partition_hard_only, &
            skala_gapw_density_partition_soft_only, &
            skala_gapw_density_partition_none)
         CONTINUE
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, &
                       "Unknown SKALA_NATIVE%GAPW_DENSITY_PARTITION value.")
      END SELECT

   END FUNCTION native_skala_gapw_density_partition

! **************************************************************************************************
!> \brief Enforce the currently implemented native SKALA GPW input scope.
!> \param xc_section ...
! **************************************************************************************************
   SUBROUTINE ensure_native_skala_grid_scope(xc_section)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section

      CHARACTER(LEN=default_path_length)                 :: model_key, model_name
      INTEGER                                            :: ifun, nfun
      TYPE(section_vals_type), POINTER                   :: functionals, native_section, xc_fun

      NULLIFY (native_section)
      IF (.NOT. ASSOCIATED(xc_section)) THEN
         CPABORT("Native SKALA GPW requires an XC section")
      END IF

      functionals => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
      IF (.NOT. ASSOCIATED(functionals)) THEN
         CPABORT("Native SKALA GPW requires an XC_FUNCTIONAL section")
      END IF

      nfun = 0
      ifun = 0
      DO
         ifun = ifun + 1
         xc_fun => section_vals_get_subs_vals2(functionals, i_section=ifun)
         IF (.NOT. ASSOCIATED(xc_fun)) EXIT
         nfun = nfun + 1
         IF (xc_fun%section%name == "SKALA_NATIVE") native_section => xc_fun
      END DO

      IF (.NOT. ASSOCIATED(native_section)) THEN
         CPABORT("Native SKALA GPW requires an XC_FUNCTIONAL%SKALA_NATIVE section")
      END IF
      IF (nfun /= 1) THEN
         CPABORT("SKALA_NATIVE must be the only XC functional")
      END IF

      CALL section_vals_val_get(native_section, "MODEL", c_val=model_name)
      model_key = ADJUSTL(model_name)
      CALL uppercase(model_key)
      IF (TRIM(model_key) == "NONE" .OR. TRIM(model_key) == "") THEN
         CPABORT("SKALA_NATIVE requires MODEL SKALA or a TorchScript model path")
      END IF

   END SUBROUTINE ensure_native_skala_grid_scope

! **************************************************************************************************
!> \brief Evaluate SKALA energy and first derivatives on a CP2K GPW grid.
!> \param vxc_rho ...
!> \param vxc_tau ...
!> \param exc ...
!> \param rho_r ...
!> \param rho_g ...
!> \param tau ...
!> \param xc_section ...
!> \param weights ...
!> \param pw_pool ...
!> \param particle_set ...
!> \param cell ...
!> \param compute_virial ...
!> \param virial_xc ...
!> \param just_energy ...
!> \param atom_force ...
! **************************************************************************************************
   SUBROUTINE skala_gpw_eval(vxc_rho, vxc_tau, exc, rho_r, rho_g, tau, xc_section, &
                             weights, pw_pool, particle_set, cell, compute_virial, virial_xc, &
                             just_energy, atom_force)
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vxc_rho, vxc_tau
      REAL(KIND=dp), INTENT(OUT)                         :: exc
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: tau
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(pw_r3d_rs_type), POINTER                      :: weights
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      LOGICAL, INTENT(IN)                                :: compute_virial
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT)        :: virial_xc
      LOGICAL, INTENT(IN), OPTIONAL                      :: just_energy
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT), &
         OPTIONAL                                        :: atom_force

      CHARACTER(LEN=default_path_length)                 :: model_path
      INTEGER :: i, ipt, ispin, iw, j, k, native_grid_atom_chunk_max_rows, &
         native_grid_atom_partition, native_grid_atom_subchunks, nspins, omp_max_threads_restore, &
         phase_handle, selected_cuda_device, xc_deriv_method_id, xc_rho_smooth_id
      INTEGER, DIMENSION(2, 3)                           :: bo
      LOGICAL :: has_atom_chunk_work, have_atom_coord_grad, lsd, my_just_energy, &
         native_grid_atom_chunk_routing, native_grid_atom_chunks, native_grid_diagnostics, &
         native_grid_use_cuda, needs_atom_force, use_atom_subchunks
      REAL(KIND=dp)                                      :: density_contraction, tau_contraction
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: density_grad, kin_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: grad_grad
      REAL(KIND=dp), DIMENSION(3, 3)                     :: virial_before
      TYPE(section_vals_type), POINTER                   :: gauxc_section
      TYPE(skala_gpw_feature_type)                       :: features
      TYPE(torch_tensor_type)                            :: atom_coord_grad_t, &
                                                            atomic_grid_weight_grad_t, exc_tensor, &
                                                            grid_coord_grad_t, grid_weight_grad_t
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: rho_set

      virial_xc = 0.0_dp
      exc = 0.0_dp
      my_just_energy = .FALSE.
      IF (PRESENT(just_energy)) my_just_energy = just_energy
      needs_atom_force = PRESENT(atom_force)
      IF (needs_atom_force) atom_force = 0.0_dp
      have_atom_coord_grad = .FALSE.
      omp_max_threads_restore = omp_get_max_threads()

      IF (compute_virial .AND. my_just_energy) THEN
         CALL cp_abort(__LOCATION__, &
                       "Native SKALA GPW stress/virial requires feature gradients.")
      END IF
      IF (.NOT. ASSOCIATED(rho_g)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Native SKALA GPW requires the reciprocal-space density to form density gradients.")
      END IF
      IF (.NOT. ASSOCIATED(tau)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Native SKALA GPW requires the kinetic-energy density.")
      END IF

      nspins = SIZE(rho_r)
      lsd = (nspins /= 1)
      CALL get_skala_model_path(xc_section, model_path)
      native_grid_use_cuda = skala_execution_use_cuda(xc_section)
      native_grid_atom_chunks = .TRUE.
      native_grid_atom_chunk_max_rows = -1
      native_grid_atom_partition = skala_gpw_atom_partition_smooth
      gauxc_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(gauxc_section)) THEN
         CALL section_vals_val_get(gauxc_section, "ATOM_CHUNKS", &
                                   l_val=native_grid_atom_chunks)
         CALL section_vals_val_get(gauxc_section, "ATOM_CHUNK_MAX_ROWS", &
                                   i_val=native_grid_atom_chunk_max_rows)
         CALL section_vals_val_get(gauxc_section, "ATOM_PARTITION", &
                                   i_val=native_grid_atom_partition)
      END IF
      native_grid_atom_chunk_routing = native_grid_atom_chunks
      SELECT CASE (native_grid_atom_partition)
      CASE (1)
         native_grid_atom_partition = skala_gpw_atom_partition_hard
      CASE (2)
         native_grid_atom_partition = skala_gpw_atom_partition_smooth
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, &
                       "Unknown SKALA_NATIVE%ATOM_PARTITION value.")
      END SELECT
      native_grid_atom_chunks = native_grid_atom_chunks .OR. native_grid_atom_chunk_routing
      IF (native_grid_atom_chunk_max_rows < -1) THEN
         CALL cp_abort(__LOCATION__, &
                       "SKALA_NATIVE%ATOM_CHUNK_MAX_ROWS must be -1, zero, or positive.")
      END IF
      IF (needs_atom_force .OR. compute_virial) THEN
         IF (native_grid_atom_partition == skala_gpw_atom_partition_hard) THEN
            native_grid_atom_partition = skala_gpw_atom_partition_smooth
         END IF
         native_grid_atom_chunk_routing = .FALSE.
         native_grid_atom_chunks = .FALSE.
      END IF
      ! The portable SKALA export used by the regtests builds ragged-index tensors on CPU.
      entry_torch_use_cuda = torch_get_use_cuda()
      CALL torch_use_cuda(native_grid_use_cuda)
      selected_cuda_device = configure_native_grid_cuda( &
                             native_grid_use_cuda, rho_r(1)%pw_grid%para%group)
      CALL ensure_model_loaded(model_path, selected_cuda_device, xc_section)

      IF (lsd) THEN
         needs%rho_spin = .TRUE.
         needs%drho_spin = .TRUE.
         needs%tau_spin = .TRUE.
      ELSE
         needs%rho = .TRUE.
         needs%drho = .TRUE.
         needs%tau = .TRUE.
      END IF

      CALL section_vals_val_get(xc_section, "XC_GRID%XC_DERIV", i_val=xc_deriv_method_id)
      CALL section_vals_val_get(xc_section, "XC_GRID%XC_SMOOTH_RHO", i_val=xc_rho_smooth_id)

      CALL xc_rho_set_create(rho_set, &
                             rho_r(1)%pw_grid%bounds_local, &
                             rho_cutoff=section_get_rval(xc_section, "density_cutoff"), &
                             drho_cutoff=section_get_rval(xc_section, "gradient_cutoff"), &
                             tau_cutoff=section_get_rval(xc_section, "tau_cutoff"))
      CALL xc_rho_set_update(rho_set, rho_r, rho_g, tau, needs, &
                             xc_deriv_method_id, xc_rho_smooth_id, pw_pool)

      CALL skala_gpw_feature_build(features, rho_set, rho_r, particle_set, cell, &
                                   requires_grad=(.NOT. my_just_energy), weights=weights, &
                                   requires_coordinate_grad=(needs_atom_force .OR. compute_virial), &
                                   requires_stress_grad=compute_virial, &
                                   use_atom_chunks=native_grid_atom_chunks, &
                                   route_atom_chunks=native_grid_atom_chunk_routing, &
                                   atom_partition=native_grid_atom_partition, &
                                   cuda_device=selected_cuda_device)
      CALL section_vals_val_get(gauxc_section, "DIAGNOSTICS", l_val=native_grid_diagnostics)
      IF (native_grid_diagnostics) THEN
         CALL print_native_grid_diagnostics(features, rho_r(1)%pw_grid%para%group%mepos == 0)
      END IF

      IF (features%uses_atom_chunks .AND. native_grid_atom_chunk_max_rows == -1) THEN
         native_grid_atom_chunk_max_rows = auto_atom_chunk_max_rows(features, &
                                                                    rho_r(1)%pw_grid%para%group)
      END IF
      IF (native_grid_diagnostics .AND. features%uses_atom_chunks .AND. &
          rho_r(1)%pw_grid%para%group%mepos == 0) THEN
         iw = cp_logger_get_default_io_unit()
         IF (iw > 0) THEN
            WRITE (UNIT=iw, FMT="(T2,A,1X,I0)") &
               "SKALA_GPW| Native grid atom chunk max rows", native_grid_atom_chunk_max_rows
         END IF
      END IF
      native_grid_atom_subchunks = 1
      IF (features%uses_atom_chunks .AND. native_grid_atom_chunk_max_rows > 0) THEN
         native_grid_atom_subchunks = skala_gpw_atom_subchunk_count(native_grid_atom_chunk_max_rows)
         CALL rho_r(1)%pw_grid%para%group%max(native_grid_atom_subchunks)
      END IF
      use_atom_subchunks = features%uses_atom_chunks .AND. native_grid_atom_subchunks > 1
      has_atom_chunk_work = .NOT. features%uses_atom_chunks .OR. features%chunk_feature_count > 0
      exc = 0.0_dp
      IF (use_atom_subchunks) THEN
         CALL evaluate_atom_subchunks(features, rho_r(1)%pw_grid%para%group, &
                                      native_grid_atom_chunk_max_rows, &
                                      compute_grads=(.NOT. my_just_energy), exc=exc, &
                                      density_grad=density_grad, grad_grad=grad_grad, &
                                      kin_grad=kin_grad, collapse_spin_grads=(nspins == 1))
      ELSE IF (has_atom_chunk_work) THEN
         CALL skala_torch_model_get_exc(cached_model, features%inputs, &
                                        features%grid_weights_t, exc_tensor, exc)
      END IF
      IF (features%uses_atom_chunks) CALL rho_r(1)%pw_grid%para%group%sum(exc)

      IF (.NOT. my_just_energy) THEN
         IF (.NOT. use_atom_subchunks) THEN
            IF (has_atom_chunk_work) THEN
               CALL timeset("skala_gpw_backward", phase_handle)
               CALL torch_tensor_backward_scalar(exc_tensor)
               CALL timestop(phase_handle)

               IF (compute_virial) THEN
                  IF (native_grid_diagnostics) virial_before = virial_xc
                  CALL build_weight_virial(virial_xc, features, exc, grid_weight_grad_t, &
                                           atomic_grid_weight_grad_t, &
                                           rho_r(1)%pw_grid%para%group%mepos == 0, &
                                           native_grid_diagnostics)
                  IF (native_grid_diagnostics) THEN
                     CALL print_virial_delta("weight-residual", virial_xc - virial_before, &
                                             rho_r(1)%pw_grid%para%group%mepos == 0)
                  END IF
               END IF
            END IF

            CALL timeset("skala_gpw_grad_fetch", phase_handle)
            IF (features%uses_atom_chunks) THEN
               CALL fetch_and_gather_atom_chunk_grads(features, rho_r(1)%pw_grid%para%group, &
                                                      density_grad, grad_grad, kin_grad)
            ELSE
               CALL fetch_local_feature_grads(features, density_grad, grad_grad, kin_grad)
            END IF
            CALL timestop(phase_handle)
         END IF
         IF (needs_atom_force) THEN
            CALL add_explicit_coordinate_force(atom_force, features, atom_coord_grad_t, &
                                               rho_r(1)%pw_grid%para%group%mepos == 0)
            IF (features%atom_partition == skala_gpw_atom_partition_smooth) THEN
               CALL add_smooth_partition_force(atom_force, features, particle_set, cell, rho_r, &
                                               grid_weight_grad_t, atomic_grid_weight_grad_t)
            END IF
            have_atom_coord_grad = .TRUE.
         END IF

         CALL timeset("skala_gpw_vxc_unpack", phase_handle)
         IF (native_grid_diagnostics) THEN
            bo = rho_r(1)%pw_grid%bounds_local
            density_contraction = 0.0_dp
            tau_contraction = 0.0_dp
            ipt = 0
            DO k = bo(1, 3), bo(2, 3)
               DO j = bo(1, 2), bo(2, 2)
                  DO i = bo(1, 1), bo(2, 1)
                     ipt = ipt + 1
                     IF (nspins == 1) THEN
                        density_contraction = density_contraction + rho_r(1)%array(i, j, k)* &
                                              0.5_dp*(density_grad(ipt, 1) + density_grad(ipt, 2))
                        tau_contraction = tau_contraction + tau(1)%array(i, j, k)* &
                                          0.5_dp*(kin_grad(ipt, 1) + kin_grad(ipt, 2))
                     ELSE
                        DO ispin = 1, nspins
                           density_contraction = density_contraction + &
                                                 rho_r(ispin)%array(i, j, k)*density_grad(ipt, ispin)
                           tau_contraction = tau_contraction + &
                                             tau(ispin)%array(i, j, k)*kin_grad(ipt, ispin)
                        END DO
                     END IF
                  END DO
               END DO
            END DO
            CALL rho_r(1)%pw_grid%para%group%sum(density_contraction)
            CALL rho_r(1)%pw_grid%para%group%sum(tau_contraction)
            IF (rho_r(1)%pw_grid%para%group%mepos == 0) THEN
               iw = cp_logger_get_default_io_unit()
               IF (iw > 0) THEN
                  WRITE (iw, "(T2,A,1X,ES20.10)") &
                     "SKALA_GPW| XC density-gradient contraction", density_contraction
                  WRITE (iw, "(T2,A,1X,ES20.10)") &
                     "SKALA_GPW| XC kinetic-gradient contraction", tau_contraction
               END IF
            END IF
         END IF
         IF (compute_virial) THEN
            IF (native_grid_diagnostics) virial_before = virial_xc
            CALL build_virial_from_feature_grads(virial_xc, rho_set, rho_r, grad_grad)
            IF (native_grid_diagnostics) THEN
               CALL print_virial_delta("feature-gradient", virial_xc - virial_before, &
                                       rho_r(1)%pw_grid%para%group%mepos == 0)
               virial_before = virial_xc
            END IF
            IF (.NOT. have_atom_coord_grad) THEN
               CALL torch_tensor_grad(features%coarse_0_atomic_coords_t, atom_coord_grad_t)
               have_atom_coord_grad = .TRUE.
            END IF
            CALL build_static_coordinate_virial(virial_xc, features, atom_coord_grad_t, &
                                                grid_coord_grad_t, &
                                                rho_r(1)%pw_grid%para%group%mepos == 0, &
                                                native_grid_diagnostics)
            IF (native_grid_diagnostics) THEN
               CALL print_virial_delta("static-coordinates", virial_xc - virial_before, &
                                       rho_r(1)%pw_grid%para%group%mepos == 0)
               virial_before = virial_xc
            END IF
            IF (features%atom_partition == skala_gpw_atom_partition_smooth) THEN
               CALL build_smooth_partition_virial(virial_xc, features, particle_set, cell, rho_r, &
                                                  grid_weight_grad_t, atomic_grid_weight_grad_t)
               IF (native_grid_diagnostics) THEN
                  CALL print_virial_delta("smooth-partition", virial_xc - virial_before, &
                                          rho_r(1)%pw_grid%para%group%mepos == 0)
                  virial_before = virial_xc
               END IF
            END IF
         END IF
         CALL omp_set_num_threads(omp_max_threads_restore)
         CALL build_vxc_from_feature_grads(vxc_rho, vxc_tau, rho_r, pw_pool, &
                                           density_grad, grad_grad, kin_grad, &
                                           xc_deriv_method_id)
         CALL timestop(phase_handle)

         CALL timeset("skala_gpw_grad_release", phase_handle)
         DEALLOCATE (density_grad, grad_grad, kin_grad)
         IF (have_atom_coord_grad) CALL torch_tensor_release(atom_coord_grad_t)
         CALL timestop(phase_handle)
      END IF

      CALL timeset("skala_gpw_cleanup", phase_handle)
      IF (.NOT. use_atom_subchunks .AND. has_atom_chunk_work) CALL torch_tensor_release(exc_tensor)
      CALL skala_gpw_feature_release(features)
      CALL xc_rho_set_release(rho_set, pw_pool=pw_pool)
      CALL torch_use_cuda(entry_torch_use_cuda)
      CALL omp_set_num_threads(omp_max_threads_restore)
      CALL timestop(phase_handle)

   END SUBROUTINE skala_gpw_eval

! **************************************************************************************************
!> \brief Cache the unmodified reference fields for the nonlocal Skala response.
!> \param rho_set Reference density, gradient and kinetic-energy density.
!> \param rho_r Real-space reference density.
!> \param tau_r Reference kinetic-energy density.
!> \param xc_section XC settings.
!> \param pw_pool Grid and Fourier transforms.
! **************************************************************************************************
   SUBROUTINE skala_gpw_fxc_prep(rho_set, rho_r, tau_r, xc_section, pw_pool)
      TYPE(xc_rho_set_type), INTENT(OUT)                 :: rho_set
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r, tau_r
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(pw_pool_type), POINTER                        :: pw_pool

      INTEGER                                            :: ispin
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         POINTER                                         :: tau_copy
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(xc_rho_cflags_type)                           :: needs

      IF (.NOT. ASSOCIATED(tau_r)) THEN
         CALL cp_abort(__LOCATION__, "Native Skala response requires kinetic-energy density.")
      END IF
      IF (SIZE(rho_r) == 1) THEN
         needs%rho = .TRUE.
         needs%drho = .TRUE.
         needs%tau = .TRUE.
      ELSE
         needs%rho_spin = .TRUE.
         needs%drho_spin = .TRUE.
         needs%tau_spin = .TRUE.
      END IF
      CALL xc_rho_set_create(rho_set, rho_r(1)%pw_grid%bounds_local, &
                             rho_cutoff=section_get_rval(xc_section, "DENSITY_CUTOFF"), &
                             drho_cutoff=section_get_rval(xc_section, "GRADIENT_CUTOFF"), &
                             tau_cutoff=section_get_rval(xc_section, "TAU_CUTOFF"))
      NULLIFY (rho_g)
      CALL xc_rho_set_update(rho_set, rho_r, rho_g, tau_r, needs, &
                             section_get_ival(xc_section, "XC_GRID%XC_DERIV"), &
                             section_get_ival(xc_section, "XC_GRID%XC_SMOOTH_RHO"), pw_pool)
      ! Unlike rho and its gradient, xc_rho_set_update borrows tau storage.
      ! A cached response reference must survive release of a transferred grid.
      DO ispin = 1, SIZE(tau_r)
         NULLIFY (tau_copy)
         CALL pw_pool%create_cr3d(tau_copy)
         tau_copy = tau_r(ispin)%array
         IF (SIZE(tau_r) == 1) THEN
            rho_set%tau => tau_copy
            rho_set%owns%tau = .TRUE.
         ELSE IF (ispin == 1) THEN
            rho_set%tau_a => tau_copy
         ELSE
            rho_set%tau_b => tau_copy
            rho_set%owns%tau_spin = .TRUE.
         END IF
      END DO
   END SUBROUTINE skala_gpw_fxc_prep

! **************************************************************************************************
!> \brief Apply the nonlocal Skala Hessian to a density and kinetic-density response.
!> \param rho0_set Reference fields.
!> \param rho1_r Density response.
!> \param tau1_r Kinetic-energy-density response.
!> \param xc_section XC settings.
!> \param weights Integration weights.
!> \param pw_pool Grid and Fourier transforms.
!> \param particle_set Fixed nuclei.
!> \param cell Fixed simulation cell.
!> \param fxc_rho XC potential response.
!> \param fxc_tau Kinetic-energy-density potential response.
! **************************************************************************************************
   SUBROUTINE skala_gpw_fxc(rho0_set, rho1_r, tau1_r, xc_section, weights, pw_pool, &
                            particle_set, cell, fxc_rho, fxc_tau)
      TYPE(xc_rho_set_type), INTENT(INOUT)               :: rho0_set
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho1_r, tau1_r
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(pw_r3d_rs_type), POINTER                      :: weights
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: fxc_rho, fxc_tau

      CHARACTER(LEN=default_path_length)                 :: model_path
      INTEGER                                            :: i, partition, selected_device
      LOGICAL                                            :: fp64, use_cuda
      REAL(KIND=dp)                                      :: exc
      REAL(KIND=dp), ALLOCATABLE                         :: density_grad(:, :), grad_grad(:, :, :), &
                                                            kin_grad(:, :)
      TYPE(section_vals_type), POINTER                   :: native_section
      TYPE(skala_gpw_feature_type)                       :: direction, reference
      TYPE(torch_tensor_type)                            :: directions(3), exc_tensor, responses(3)
      TYPE(xc_rho_set_type)                              :: rho1_set

      fp64 = .TRUE.
      partition = skala_gpw_atom_partition_smooth
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, "MODEL_FP64", l_val=fp64)
         CALL section_vals_val_get(native_section, "ATOM_PARTITION", i_val=partition)
      END IF
      IF (.NOT. fp64) THEN
         CALL cp_abort(__LOCATION__, "Native Skala response requires MODEL_FP64.")
      END IF
      SELECT CASE (partition)
      CASE (1)
         partition = skala_gpw_atom_partition_hard
      CASE (2)
         partition = skala_gpw_atom_partition_smooth
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, &
                       "Unknown SKALA_NATIVE%ATOM_PARTITION value.")
      END SELECT
      use_cuda = skala_execution_use_cuda(xc_section)
      CALL torch_use_cuda(use_cuda)
      selected_device = configure_native_grid_cuda(use_cuda, rho1_r(1)%pw_grid%para%group)
      CALL get_skala_model_path(xc_section, model_path)
      CALL ensure_model_loaded(model_path, selected_device, xc_section, higher_derivatives=.TRUE.)

      CALL skala_gpw_fxc_prep(rho1_set, rho1_r, tau1_r, xc_section, pw_pool)
      ! Both maps use the fixed SCF grid. The second map packs a signed direction,
      ! not a new physical density, without clipping or density normalization.
      CALL skala_gpw_feature_build(direction, rho1_set, rho1_r, particle_set, cell, &
                                   requires_grad=.FALSE., weights=weights, atom_partition=partition, &
                                   cuda_device=selected_device)
      ! The feature builder reuses dynamic tensors. Keep independent direction
      ! tensors before packing the reference into that cache.
      CALL torch_tensor_from_array(directions(1), direction%density)
      CALL torch_tensor_from_array(directions(2), direction%grad)
      CALL torch_tensor_from_array(directions(3), direction%kin)
      DO i = 1, SIZE(directions)
         CALL torch_tensor_to_device_leaf(directions(i), .FALSE.)
      END DO
      CALL skala_gpw_feature_build(reference, rho0_set, rho1_r, particle_set, cell, &
                                   requires_grad=.TRUE., weights=weights, atom_partition=partition, &
                                   cuda_device=selected_device)
      CALL skala_torch_model_get_exc(cached_model, reference%inputs, reference%grid_weights_t, exc_tensor, exc)
      CALL torch_tensor_hessian_vector(exc_tensor, &
                                       [reference%density_t, reference%grad_t, reference%kin_t], &
                                       directions, responses)
      CALL fetch_local_feature_grads(reference, density_grad, grad_grad, kin_grad, responses)
      CALL build_vxc_from_feature_grads(fxc_rho, fxc_tau, rho1_r, pw_pool, &
                                        density_grad, grad_grad, kin_grad, &
                                        section_get_ival(xc_section, "XC_GRID%XC_DERIV"))
      DO i = 1, SIZE(responses)
         CALL torch_tensor_release(responses(i))
         CALL torch_tensor_release(directions(i))
      END DO
      CALL torch_tensor_release(exc_tensor)
      CALL skala_gpw_feature_release(direction)
      CALL skala_gpw_feature_release(reference)
      CALL xc_rho_set_release(rho1_set)
      CALL torch_use_cuda(.TRUE.)
   END SUBROUTINE skala_gpw_fxc

! **************************************************************************************************
!> \brief Evaluate the derivative of native SKALA XC energy with respect to CP2K's external
!>        real-space integration-weight multiplier.
!> \param weight_deriv_r ...
!> \param rho_r ...
!> \param rho_g ...
!> \param tau ...
!> \param xc_section ...
!> \param weights ...
!> \param pw_pool ...
!> \param particle_set ...
!> \param cell ...
! **************************************************************************************************
   SUBROUTINE skala_gpw_weight_derivative(weight_deriv_r, rho_r, rho_g, tau, xc_section, &
                                          weights, pw_pool, particle_set, cell)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: weight_deriv_r
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: tau
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(pw_r3d_rs_type), POINTER                      :: weights
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell

      CHARACTER(LEN=default_path_length)                 :: model_path
      INTEGER :: feature_begin, feature_end, feature_pos, i, iatom, j, k, local_row, &
         native_grid_atom_partition, natom, nspins, omp_max_threads_restore, row, &
         selected_cuda_device, xc_deriv_method_id, xc_rho_smooth_id
      INTEGER, DIMENSION(2, 3)                           :: bo
      LOGICAL                                            :: lsd, native_grid_use_cuda
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: included
      REAL(KIND=dp)                                      :: exc, local_derivative
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: partition_weights
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: atom_coords_pbc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dweights_datom, dweights_dstrain
      REAL(KIND=dp), DIMENSION(3)                        :: grid_point
      REAL(KIND=dp), DIMENSION(:), POINTER               :: grid_weight_grad
      TYPE(section_vals_type), POINTER                   :: gauxc_section
      TYPE(skala_gpw_feature_type)                       :: features
      TYPE(torch_tensor_type)                            :: exc_tensor, grid_weight_grad_t
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: rho_set

      CPASSERT(ASSOCIATED(rho_r))
      CPASSERT(ASSOCIATED(rho_g))
      CPASSERT(ASSOCIATED(tau))
      CALL pw_zero(weight_deriv_r)
      omp_max_threads_restore = omp_get_max_threads()

      nspins = SIZE(rho_r)
      lsd = (nspins /= 1)
      CALL get_skala_model_path(xc_section, model_path)
      native_grid_use_cuda = skala_execution_use_cuda(xc_section)
      native_grid_atom_partition = skala_gpw_atom_partition_smooth
      gauxc_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(gauxc_section)) THEN
         CALL section_vals_val_get(gauxc_section, "ATOM_PARTITION", &
                                   i_val=native_grid_atom_partition)
      END IF
      SELECT CASE (native_grid_atom_partition)
      CASE (1)
         native_grid_atom_partition = skala_gpw_atom_partition_hard
      CASE (2)
         native_grid_atom_partition = skala_gpw_atom_partition_smooth
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, &
                       "Unknown SKALA_NATIVE%ATOM_PARTITION value.")
      END SELECT
      IF (native_grid_atom_partition == skala_gpw_atom_partition_hard) THEN
         native_grid_atom_partition = skala_gpw_atom_partition_smooth
      END IF

      entry_torch_use_cuda = torch_get_use_cuda()
      CALL torch_use_cuda(native_grid_use_cuda)
      selected_cuda_device = configure_native_grid_cuda( &
                             native_grid_use_cuda, rho_r(1)%pw_grid%para%group)
      CALL ensure_model_loaded(model_path, selected_cuda_device, xc_section)

      IF (lsd) THEN
         needs%rho_spin = .TRUE.
         needs%drho_spin = .TRUE.
         needs%tau_spin = .TRUE.
      ELSE
         needs%rho = .TRUE.
         needs%drho = .TRUE.
         needs%tau = .TRUE.
      END IF

      CALL section_vals_val_get(xc_section, "XC_GRID%XC_DERIV", i_val=xc_deriv_method_id)
      CALL section_vals_val_get(xc_section, "XC_GRID%XC_SMOOTH_RHO", i_val=xc_rho_smooth_id)

      CALL xc_rho_set_create(rho_set, &
                             rho_r(1)%pw_grid%bounds_local, &
                             rho_cutoff=section_get_rval(xc_section, "density_cutoff"), &
                             drho_cutoff=section_get_rval(xc_section, "gradient_cutoff"), &
                             tau_cutoff=section_get_rval(xc_section, "tau_cutoff"))
      CALL xc_rho_set_update(rho_set, rho_r, rho_g, tau, needs, &
                             xc_deriv_method_id, xc_rho_smooth_id, pw_pool)

      CALL skala_gpw_feature_build(features, rho_set, rho_r, particle_set, cell, &
                                   requires_grad=.FALSE., weights=weights, &
                                   requires_coordinate_grad=.FALSE., &
                                   requires_stress_grad=.TRUE., &
                                   use_atom_chunks=.FALSE., route_atom_chunks=.FALSE., &
                                   atom_partition=native_grid_atom_partition, &
                                   cuda_device=selected_cuda_device)
      CALL skala_torch_model_get_exc(cached_model, features%inputs, features%grid_weights_t, &
                                     exc_tensor, exc)
      CALL torch_tensor_backward_scalar(exc_tensor)
      NULLIFY (grid_weight_grad)
      CALL torch_tensor_grad(features%grid_weights_t, grid_weight_grad_t)
      CALL torch_tensor_data_ptr(grid_weight_grad_t, grid_weight_grad)

      natom = SIZE(particle_set)
      IF (native_grid_atom_partition == skala_gpw_atom_partition_smooth) THEN
         ALLOCATE (atom_coords_pbc(3, natom), included(natom), partition_weights(natom), &
                   dweights_datom(3, natom, natom), dweights_dstrain(3, 3, natom))
         DO iatom = 1, natom
            atom_coords_pbc(:, iatom) = pbc(particle_set(iatom)%r, cell, positive_range=.TRUE.)
         END DO
      END IF

      bo = rho_r(1)%pw_grid%bounds_local
      local_row = 0
      DO k = bo(1, 3), bo(2, 3)
         DO j = bo(1, 2), bo(2, 2)
            DO i = bo(1, 1), bo(2, 1)
               local_row = local_row + 1
               feature_begin = features%local_feature_offsets(local_row)
               feature_end = features%local_feature_offsets(local_row + 1) - 1
               local_derivative = 0.0_dp
               IF (native_grid_atom_partition == skala_gpw_atom_partition_hard) THEN
                  CPASSERT(feature_end == feature_begin)
                  row = features%local_feature_rows(feature_begin)
                  local_derivative = grid_weight_grad(row)
               ELSE
                  grid_point = native_grid_coordinate(rho_r(1)%pw_grid, [i, j, k])
                  CALL skala_gpw_smooth_partition_derivatives( &
                     grid_point, atom_coords_pbc, cell, partition_weights, included, &
                     dweights_datom, dweights_dstrain)
                  CPASSERT(feature_end - feature_begin + 1 == COUNT(included))
                  feature_pos = feature_begin
                  DO iatom = 1, natom
                     IF (.NOT. included(iatom)) CYCLE
                     row = features%local_feature_rows(feature_pos)
                     local_derivative = local_derivative + &
                                        partition_weights(iatom)*grid_weight_grad(row)
                     feature_pos = feature_pos + 1
                  END DO
                  CPASSERT(feature_pos == feature_end + 1)
               END IF
               weight_deriv_r%array(i, j, k) = local_derivative
            END DO
         END DO
      END DO
      CPASSERT(local_row == features%nflat_local)

      IF (ALLOCATED(atom_coords_pbc)) THEN
         DEALLOCATE (atom_coords_pbc, dweights_datom, dweights_dstrain, included, &
                     partition_weights)
      END IF
      CALL torch_tensor_release(grid_weight_grad_t)
      CALL torch_tensor_release(exc_tensor)
      CALL skala_gpw_feature_release(features)
      CALL xc_rho_set_release(rho_set, pw_pool=pw_pool)
      CALL torch_use_cuda(entry_torch_use_cuda)
      CALL omp_set_num_threads(omp_max_threads_restore)

   END SUBROUTINE skala_gpw_weight_derivative

! **************************************************************************************************
!> \brief Evaluate SKALA on a GAPW one-center atomic grid.
!> \param xc_section ...
!> \param grid_atom ...
!> \param group ...
!> \param atom_coord ...
!> \param rho ...
!> \param drho ...
!> \param tau ...
!> \param weights ...
!> \param lsd ...
!> \param nspins ...
!> \param na ...
!> \param nr ...
!> \param exc ...
!> \param vxc ...
!> \param vxg ...
!> \param vtau ...
!> \param energy_only ...
!> \param atom_force ...
!> \param atom_virial ...
! **************************************************************************************************
   SUBROUTINE skala_gapw_atom_vxc_of_r(xc_section, grid_atom, group, atom_coord, &
                                       rho, drho, tau, weights, lsd, nspins, na, nr, &
                                       exc, vxc, vxg, vtau, energy_only, atom_force, atom_virial)
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(grid_atom_type), POINTER                      :: grid_atom
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: atom_coord
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: rho
      REAL(KIND=dp), DIMENSION(:, :, :, :), POINTER      :: drho
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: tau
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: weights
      LOGICAL, INTENT(IN)                                :: lsd
      INTEGER, INTENT(IN)                                :: nspins, na, nr
      REAL(KIND=dp), INTENT(OUT)                         :: exc
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: vxc
      REAL(KIND=dp), DIMENSION(:, :, :, :), POINTER      :: vxg
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: vtau
      LOGICAL, INTENT(IN), OPTIONAL                      :: energy_only
      REAL(KIND=dp), DIMENSION(3), INTENT(OUT), OPTIONAL :: atom_force
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT), &
         OPTIONAL                                        :: atom_virial

      CHARACTER(LEN=default_path_length)                 :: model_path
      INTEGER                                            :: ia, idir, ir, jdir, nflat, &
                                                            omp_max_threads_restore, row, &
                                                            selected_cuda_device
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: atomic_grid_sizes
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:, :)  :: atomic_grid_size_bound_shape
      LOGICAL                                            :: my_energy_only, native_grid_use_cuda, &
                                                            need_coord_grad
      REAL(KIND=dp)                                      :: tmp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: atomic_grid_weights, grid_weights
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coarse_0_atomic_coords, density, &
                                                            grid_coords, kin
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: grad
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: atom_coord_grad, density_grad, &
                                                            grid_coord_grad, kin_grad
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: grad_grad
      TYPE(torch_dict_type)                              :: inputs
      TYPE(torch_tensor_type) :: atom_coord_grad_t, atomic_grid_size_bound_shape_t, &
         atomic_grid_sizes_t, atomic_grid_weights_t, coarse_0_atomic_coords_t, density_grad_t, &
         density_t, exc_tensor, grad_grad_t, grad_t, grid_coord_grad_t, grid_coords_t, &
         grid_weights_t, kin_grad_t, kin_t

      CPASSERT(ASSOCIATED(xc_section))
      CPASSERT(ASSOCIATED(grid_atom))
      CPASSERT(ASSOCIATED(rho))
      CPASSERT(ASSOCIATED(drho))
      CPASSERT(ASSOCIATED(tau))
      omp_max_threads_restore = omp_get_max_threads()

      my_energy_only = .FALSE.
      IF (PRESENT(energy_only)) my_energy_only = energy_only
      need_coord_grad = PRESENT(atom_force) .OR. PRESENT(atom_virial)
      exc = 0.0_dp
      IF (PRESENT(atom_force)) atom_force = 0.0_dp
      IF (PRESENT(atom_virial)) atom_virial = 0.0_dp
      IF (.NOT. my_energy_only) THEN
         vxc = 0.0_dp
         vxg = 0.0_dp
         vtau = 0.0_dp
      END IF

      CALL get_skala_model_path(xc_section, model_path)
      native_grid_use_cuda = skala_execution_use_cuda(xc_section)
      entry_torch_use_cuda = torch_get_use_cuda()
      CALL torch_use_cuda(native_grid_use_cuda)
      selected_cuda_device = configure_native_grid_cuda( &
                             native_grid_use_cuda, group)
      CALL ensure_model_loaded(model_path, selected_cuda_device, xc_section)

      nflat = na*nr
      ALLOCATE (density(nflat, 2), grad(nflat, 3, 2), kin(nflat, 2), &
                grid_coords(3, nflat), grid_weights(nflat), &
                atomic_grid_weights(nflat), atomic_grid_sizes(1), &
                coarse_0_atomic_coords(3, 1), atomic_grid_size_bound_shape(0, nflat))
      density = 0.0_dp
      grad = 0.0_dp
      kin = 0.0_dp
      grid_coords = 0.0_dp
      grid_weights = 0.0_dp
      atomic_grid_weights = 0.0_dp
      atomic_grid_sizes(1) = INT(nflat, KIND=int_8)
      atomic_grid_size_bound_shape = 0_int_8
      coarse_0_atomic_coords(:, 1) = atom_coord

      row = 0
      DO ir = 1, nr
         DO ia = 1, na
            row = row + 1
            grid_coords(1, row) = atom_coord(1) + grid_atom%rad(ir)* &
                                  grid_atom%sin_pol(ia)*grid_atom%cos_azi(ia)
            grid_coords(2, row) = atom_coord(2) + grid_atom%rad(ir)* &
                                  grid_atom%sin_pol(ia)*grid_atom%sin_azi(ia)
            grid_coords(3, row) = atom_coord(3) + grid_atom%rad(ir)*grid_atom%cos_pol(ia)
            grid_weights(row) = weights(ia, ir)
            atomic_grid_weights(row) = weights(ia, ir)
            IF (nspins == 1) THEN
               density(row, :) = 0.5_dp*rho(ia, ir, 1)
               DO idir = 1, 3
                  grad(row, idir, :) = 0.5_dp*drho(idir, ia, ir, 1)
               END DO
               kin(row, :) = 0.5_dp*tau(ia, ir, 1)
            ELSE
               density(row, :) = rho(ia, ir, 1:2)
               DO idir = 1, 3
                  grad(row, idir, :) = drho(idir, ia, ir, 1:2)
               END DO
               kin(row, :) = tau(ia, ir, 1:2)
            END IF
         END DO
      END DO

      CALL torch_tensor_from_array(grid_coords_t, grid_coords)
      CALL torch_tensor_to_device_leaf(grid_coords_t, need_coord_grad)
      CALL torch_tensor_from_array(grid_weights_t, grid_weights)
      CALL torch_tensor_to_device_leaf(grid_weights_t, .FALSE.)
      CALL torch_tensor_from_array(atomic_grid_weights_t, atomic_grid_weights)
      CALL torch_tensor_to_device_leaf(atomic_grid_weights_t, .FALSE.)
      CALL torch_tensor_from_array(atomic_grid_sizes_t, atomic_grid_sizes)
      CALL torch_tensor_to_device_leaf(atomic_grid_sizes_t, .FALSE.)
      CALL torch_tensor_from_array(atomic_grid_size_bound_shape_t, &
                                   atomic_grid_size_bound_shape)
      CALL torch_tensor_to_device_leaf(atomic_grid_size_bound_shape_t, .FALSE.)
      CALL torch_tensor_from_array(coarse_0_atomic_coords_t, coarse_0_atomic_coords)
      CALL torch_tensor_to_device_leaf(coarse_0_atomic_coords_t, need_coord_grad)
      CALL torch_tensor_from_array(density_t, density)
      CALL torch_tensor_to_device_leaf(density_t,.NOT. my_energy_only)
      CALL torch_tensor_from_array(grad_t, grad)
      CALL torch_tensor_to_device_leaf(grad_t,.NOT. my_energy_only)
      CALL torch_tensor_from_array(kin_t, kin)
      CALL torch_tensor_to_device_leaf(kin_t,.NOT. my_energy_only)

      CALL torch_dict_create(inputs)
      CALL torch_dict_insert(inputs, "grid_coords", grid_coords_t)
      CALL torch_dict_insert(inputs, "grid_weights", grid_weights_t)
      CALL torch_dict_insert(inputs, "atomic_grid_weights", atomic_grid_weights_t)
      CALL torch_dict_insert(inputs, "atomic_grid_sizes", atomic_grid_sizes_t)
      CALL torch_dict_insert(inputs, "atomic_grid_size_bound_shape", &
                             atomic_grid_size_bound_shape_t)
      CALL torch_dict_insert(inputs, "density", density_t)
      CALL torch_dict_insert(inputs, "grad", grad_t)
      CALL torch_dict_insert(inputs, "kin", kin_t)
      CALL torch_dict_insert(inputs, "coarse_0_atomic_coords", coarse_0_atomic_coords_t)

      CALL skala_torch_model_get_exc(cached_model, inputs, grid_weights_t, exc_tensor, exc)

      IF (.NOT. my_energy_only) THEN
         NULLIFY (atom_coord_grad, density_grad, grad_grad, grid_coord_grad, kin_grad)
         CALL torch_tensor_backward_scalar(exc_tensor)
         IF (need_coord_grad) THEN
            CALL torch_tensor_grad(grid_coords_t, grid_coord_grad_t)
            CALL torch_tensor_grad(coarse_0_atomic_coords_t, atom_coord_grad_t)
            CALL torch_tensor_data_ptr(grid_coord_grad_t, grid_coord_grad)
            CALL torch_tensor_data_ptr(atom_coord_grad_t, atom_coord_grad)
            IF (PRESENT(atom_force)) THEN
               atom_force(:) = atom_coord_grad(:, 1)
               DO row = 1, nflat
                  atom_force(:) = atom_force(:) + grid_coord_grad(:, row)
               END DO
            END IF
            IF (PRESENT(atom_virial)) THEN
               DO row = 1, nflat
                  DO idir = 1, 3
                     DO jdir = 1, 3
                        tmp = grid_coord_grad(idir, row)*coarse_0_atomic_coords(jdir, 1)
                        atom_virial(idir, jdir) = atom_virial(idir, jdir) + tmp
                     END DO
                  END DO
               END DO
               DO idir = 1, 3
                  DO jdir = 1, 3
                     tmp = atom_coord_grad(idir, 1)*coarse_0_atomic_coords(jdir, 1)
                     atom_virial(idir, jdir) = atom_virial(idir, jdir) + tmp
                  END DO
               END DO
            END IF
         END IF
         CALL torch_tensor_grad_batch3(density_t, grad_t, kin_t, density_grad_t, &
                                       grad_grad_t, kin_grad_t)
         CALL torch_tensor_data_ptr(density_grad_t, density_grad)
         CALL torch_tensor_data_ptr(grad_grad_t, grad_grad)
         CALL torch_tensor_data_ptr(kin_grad_t, kin_grad)

         row = 0
         DO ir = 1, nr
            DO ia = 1, na
               row = row + 1
               IF (lsd) THEN
                  vxc(ia, ir, 1:2) = density_grad(row, 1:2)
                  DO idir = 1, 3
                     vxg(idir, ia, ir, 1:2) = grad_grad(row, idir, 1:2)
                  END DO
                  vtau(ia, ir, 1:2) = kin_grad(row, 1:2)
               ELSE
                  vxc(ia, ir, 1) = 0.5_dp*(density_grad(row, 1) + density_grad(row, 2))
                  DO idir = 1, 3
                     vxg(idir, ia, ir, 1) = &
                        0.5_dp*(grad_grad(row, idir, 1) + grad_grad(row, idir, 2))
                  END DO
                  vtau(ia, ir, 1) = 0.5_dp*(kin_grad(row, 1) + kin_grad(row, 2))
               END IF
            END DO
         END DO

         CALL torch_tensor_release(density_grad_t)
         CALL torch_tensor_release(grad_grad_t)
         CALL torch_tensor_release(kin_grad_t)
         IF (need_coord_grad) THEN
            CALL torch_tensor_release(grid_coord_grad_t)
            CALL torch_tensor_release(atom_coord_grad_t)
         END IF
      END IF

      CALL torch_tensor_release(exc_tensor)
      CALL torch_tensor_release(density_t)
      CALL torch_tensor_release(grad_t)
      CALL torch_tensor_release(kin_t)
      CALL torch_tensor_release(grid_coords_t)
      CALL torch_tensor_release(grid_weights_t)
      CALL torch_tensor_release(atomic_grid_weights_t)
      CALL torch_tensor_release(atomic_grid_sizes_t)
      CALL torch_tensor_release(atomic_grid_size_bound_shape_t)
      CALL torch_tensor_release(coarse_0_atomic_coords_t)
      CALL torch_dict_release(inputs)
      DEALLOCATE (atomic_grid_size_bound_shape, atomic_grid_sizes, atomic_grid_weights, &
                  coarse_0_atomic_coords, density, grad, grid_coords, grid_weights, kin)
      CALL torch_use_cuda(entry_torch_use_cuda)
      CALL omp_set_num_threads(omp_max_threads_restore)

   END SUBROUTINE skala_gapw_atom_vxc_of_r

! **************************************************************************************************
!> \brief Evaluate a rank-local set of complete atom blocks and sum their SKALA energies.
!> \param xc_section ...
!> \param group ...
!> \param density ...
!> \param grad ...
!> \param kin ...
!> \param grid_coords ...
!> \param grid_weights ...
!> \param atomic_grid_weights ...
!> \param atomic_grid_sizes ...
!> \param atomic_coords ...
!> \param exc ...
!> \param density_grad_out ...
!> \param grad_grad_out ...
!> \param kin_grad_out ...
!> \param grid_coord_grad_out ...
!> \param grid_weight_grad_out ...
!> \param atomic_grid_weight_grad_out ...
!> \param atom_coord_grad_out ...
! **************************************************************************************************
   SUBROUTINE skala_gapw_atom_composite_energy(xc_section, group, density, grad, kin, &
                                               grid_coords, grid_weights, atomic_grid_weights, &
                                               atomic_grid_sizes, atomic_coords, exc, &
                                               density_grad_out, grad_grad_out, kin_grad_out, &
                                               grid_coord_grad_out, grid_weight_grad_out, &
                                               atomic_grid_weight_grad_out, atom_coord_grad_out)
      TYPE(section_vals_type), POINTER                   :: xc_section
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(IN)                                      :: density
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(IN)                                      :: grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(IN)                                      :: kin, grid_coords
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(IN)                                      :: grid_weights, atomic_grid_weights
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:), &
         INTENT(IN)                                      :: atomic_grid_sizes
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(IN)                                      :: atomic_coords
      REAL(KIND=dp), INTENT(OUT)                         :: exc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT), OPTIONAL                           :: density_grad_out
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT), OPTIONAL                           :: grad_grad_out
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT), OPTIONAL                           :: kin_grad_out, grid_coord_grad_out
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT), OPTIONAL                           :: grid_weight_grad_out, &
                                                            atomic_grid_weight_grad_out
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT), OPTIONAL                           :: atom_coord_grad_out

      CHARACTER(LEN=default_path_length)                 :: model_path
      INTEGER :: atom_begin, atom_count, chunk_max_rows, chunk_row_count, chunk_row_start, ichunk, &
         local_natom, local_nrow, max_grid_size, nchunks, omp_max_threads_restore, phase_handle, &
         selected_cuda_device
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:, :)  :: atomic_grid_size_bound_shape
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: chunk_atom_begin, chunk_atom_count, &
                                                            chunk_row_begin, chunk_row_counts
      LOGICAL :: active_rank, native_grid_atom_chunks, native_grid_use_cuda, &
         need_coordinate_derivatives, need_derivatives
      REAL(KIND=dp)                                      :: chunk_exc
      REAL(KIND=dp), DIMENSION(:), POINTER               :: atomic_grid_weight_grad, grid_weight_grad
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: atom_coord_grad, density_grad, &
                                                            grid_coord_grad, kin_grad
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: grad_grad
      TYPE(section_vals_type), POINTER                   :: gauxc_section
      TYPE(torch_dict_type)                              :: inputs
      TYPE(torch_tensor_type) :: atom_coord_grad_t, atomic_coords_chunk_t, &
         atomic_grid_size_bound_shape_t, atomic_grid_sizes_chunk_t, atomic_grid_sizes_t, &
         atomic_grid_weight_grad_t, atomic_grid_weights_chunk_t, density_chunk_t, density_grad_t, &
         exc_tensor, grad_chunk_t, grad_grad_t, grid_coord_grad_t, grid_coords_chunk_t, &
         grid_weight_grad_t, grid_weights_chunk_t, kin_chunk_t, kin_grad_t
      TYPE(torch_tensor_type), POINTER                   :: atomic_coords_t, atomic_grid_weights_t, &
                                                            density_t, grad_t, grid_coords_t, &
                                                            grid_weights_t, kin_t
      TYPE(torch_tensor_type), TARGET :: atomic_coords_local_t, atomic_grid_weights_local_t, &
         density_local_t, grad_local_t, grid_coords_local_t, grid_weights_local_t, kin_local_t

      CPASSERT(ASSOCIATED(xc_section))
      CPASSERT(SIZE(density, 1) == SIZE(grid_weights))
      CPASSERT(SIZE(density, 1) == SIZE(atomic_grid_weights))
      CPASSERT(SIZE(density, 1) == SIZE(grid_coords, 2))
      CPASSERT(SIZE(density, 1) == SIZE(grad, 1))
      CPASSERT(SIZE(density, 1) == SIZE(kin, 1))
      CPASSERT(SIZE(density, 2) == 2)
      CPASSERT(SIZE(grad, 2) == 3)
      CPASSERT(SIZE(grad, 3) == 2)
      CPASSERT(SIZE(kin, 2) == 2)
      CPASSERT(SIZE(atomic_grid_sizes) == SIZE(atomic_coords, 2))
      CPASSERT(SUM(atomic_grid_sizes) == INT(SIZE(density, 1), KIND=int_8))
      need_derivatives = PRESENT(density_grad_out)
      CPASSERT(PRESENT(grad_grad_out) .EQV. need_derivatives)
      CPASSERT(PRESENT(kin_grad_out) .EQV. need_derivatives)
      need_coordinate_derivatives = PRESENT(grid_coord_grad_out)
      CPASSERT(PRESENT(grid_weight_grad_out) .EQV. need_coordinate_derivatives)
      CPASSERT(PRESENT(atomic_grid_weight_grad_out) .EQV. need_coordinate_derivatives)
      CPASSERT(PRESENT(atom_coord_grad_out) .EQV. need_coordinate_derivatives)
      CPASSERT((.NOT. need_coordinate_derivatives) .OR. need_derivatives)
      omp_max_threads_restore = omp_get_max_threads()

      local_nrow = SIZE(density, 1)
      local_natom = SIZE(atomic_grid_sizes)
      active_rank = local_natom > 0
      CPASSERT(active_rank .EQV. (local_nrow > 0))

      CALL get_skala_model_path(xc_section, model_path)
      native_grid_use_cuda = skala_execution_use_cuda(xc_section)
      native_grid_atom_chunks = .TRUE.
      chunk_max_rows = -1
      gauxc_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(gauxc_section)) THEN
         CALL section_vals_val_get(gauxc_section, "ATOM_CHUNKS", &
                                   l_val=native_grid_atom_chunks)
         CALL section_vals_val_get(gauxc_section, "ATOM_CHUNK_MAX_ROWS", &
                                   i_val=chunk_max_rows)
      END IF
      IF (chunk_max_rows < -1) THEN
         CALL cp_abort(__LOCATION__, &
                       "SKALA_NATIVE%ATOM_CHUNK_MAX_ROWS must be -1, zero, or positive.")
      END IF
      IF (.NOT. native_grid_atom_chunks) chunk_max_rows = 0
      IF (chunk_max_rows == -1) THEN
         chunk_max_rows = auto_atom_composite_chunk_max_rows(atomic_grid_sizes, group)
      END IF
      entry_torch_use_cuda = torch_get_use_cuda()
      CALL torch_use_cuda(native_grid_use_cuda)
      selected_cuda_device = configure_native_grid_cuda( &
                             native_grid_use_cuda, group)
      exc = 0.0_dp
      IF (active_rank) THEN
         CALL timeset("skala_atom_tensor_setup", phase_handle)
         CALL ensure_model_loaded(model_path, selected_cuda_device, xc_section)
         CALL atom_composite_chunk_layout(atomic_grid_sizes, chunk_max_rows, &
                                          chunk_atom_begin, chunk_atom_count, &
                                          chunk_row_begin, chunk_row_counts)
         nchunks = SIZE(chunk_atom_begin)
         CPASSERT(nchunks > 0)

         IF (native_grid_use_cuda) THEN
            grid_coords_t => cached_atom_cuda_tensors%grid_coords_t
            grid_weights_t => cached_atom_cuda_tensors%grid_weights_t
            atomic_grid_weights_t => cached_atom_cuda_tensors%atomic_grid_weights_t
            atomic_coords_t => cached_atom_cuda_tensors%atomic_coords_t
            density_t => cached_atom_cuda_tensors%density_t
            grad_t => cached_atom_cuda_tensors%grad_t
            kin_t => cached_atom_cuda_tensors%kin_t
            CALL torch_tensor_reset_from_array( &
               grid_coords_t, grid_coords, need_coordinate_derivatives)
            CALL torch_tensor_reset_from_array( &
               grid_weights_t, grid_weights, need_coordinate_derivatives)
            CALL torch_tensor_reset_from_array( &
               atomic_grid_weights_t, atomic_grid_weights, need_coordinate_derivatives)
            CALL torch_tensor_reset_from_array( &
               atomic_coords_t, atomic_coords, need_coordinate_derivatives)
            CALL torch_tensor_reset_from_array(density_t, density, need_derivatives)
            CALL torch_tensor_reset_from_array(grad_t, grad, need_derivatives)
            CALL torch_tensor_reset_from_array(kin_t, kin, need_derivatives)
            cached_atom_cuda_tensors_active = .TRUE.
         ELSE
            grid_coords_t => grid_coords_local_t
            grid_weights_t => grid_weights_local_t
            atomic_grid_weights_t => atomic_grid_weights_local_t
            atomic_coords_t => atomic_coords_local_t
            density_t => density_local_t
            grad_t => grad_local_t
            kin_t => kin_local_t
            CALL torch_tensor_from_array(grid_coords_t, grid_coords)
            CALL torch_tensor_to_device_leaf(grid_coords_t, need_coordinate_derivatives)
            CALL torch_tensor_from_array(grid_weights_t, grid_weights)
            CALL torch_tensor_to_device_leaf(grid_weights_t, need_coordinate_derivatives)
            CALL torch_tensor_from_array(atomic_grid_weights_t, atomic_grid_weights)
            CALL torch_tensor_to_device_leaf(atomic_grid_weights_t, need_coordinate_derivatives)
            CALL torch_tensor_from_array(atomic_coords_t, atomic_coords)
            CALL torch_tensor_to_device_leaf(atomic_coords_t, need_coordinate_derivatives)
            CALL torch_tensor_from_array(density_t, density)
            CALL torch_tensor_to_device_leaf(density_t, need_derivatives)
            CALL torch_tensor_from_array(grad_t, grad)
            CALL torch_tensor_to_device_leaf(grad_t, need_derivatives)
            CALL torch_tensor_from_array(kin_t, kin)
            CALL torch_tensor_to_device_leaf(kin_t, need_derivatives)
         END IF
         CALL torch_tensor_from_array(atomic_grid_sizes_t, atomic_grid_sizes)
         CALL torch_tensor_to_device_leaf(atomic_grid_sizes_t, .FALSE.)
         CALL timestop(phase_handle)

         DO ichunk = 1, nchunks
            atom_begin = chunk_atom_begin(ichunk)
            atom_count = chunk_atom_count(ichunk)
            chunk_row_start = chunk_row_begin(ichunk)
            chunk_row_count = chunk_row_counts(ichunk)
            max_grid_size = INT(MAXVAL(atomic_grid_sizes( &
                                       atom_begin:atom_begin + atom_count - 1)))
            ALLOCATE (atomic_grid_size_bound_shape(0, max_grid_size))
            atomic_grid_size_bound_shape = 0_int_8

            CALL torch_tensor_narrow(grid_coords_t, 0, chunk_row_start - 1, &
                                     chunk_row_count, grid_coords_chunk_t)
            CALL torch_tensor_narrow(grid_weights_t, 0, chunk_row_start - 1, &
                                     chunk_row_count, grid_weights_chunk_t)
            CALL torch_tensor_narrow(atomic_grid_weights_t, 0, chunk_row_start - 1, &
                                     chunk_row_count, atomic_grid_weights_chunk_t)
            CALL torch_tensor_narrow(atomic_grid_sizes_t, 0, atom_begin - 1, &
                                     atom_count, atomic_grid_sizes_chunk_t)
            CALL torch_tensor_narrow(atomic_coords_t, 0, atom_begin - 1, &
                                     atom_count, atomic_coords_chunk_t)
            CALL torch_tensor_narrow(density_t, 1, chunk_row_start - 1, &
                                     chunk_row_count, density_chunk_t)
            CALL torch_tensor_narrow(grad_t, 2, chunk_row_start - 1, &
                                     chunk_row_count, grad_chunk_t)
            CALL torch_tensor_narrow(kin_t, 1, chunk_row_start - 1, &
                                     chunk_row_count, kin_chunk_t)
            CALL torch_tensor_from_array(atomic_grid_size_bound_shape_t, &
                                         atomic_grid_size_bound_shape)
            CALL torch_tensor_to_device_leaf(atomic_grid_size_bound_shape_t, .FALSE.)

            CALL torch_dict_create(inputs)
            CALL torch_dict_insert(inputs, "grid_coords", grid_coords_chunk_t)
            CALL torch_dict_insert(inputs, "grid_weights", grid_weights_chunk_t)
            CALL torch_dict_insert(inputs, "atomic_grid_weights", atomic_grid_weights_chunk_t)
            CALL torch_dict_insert(inputs, "atomic_grid_sizes", atomic_grid_sizes_chunk_t)
            CALL torch_dict_insert(inputs, "atomic_grid_size_bound_shape", &
                                   atomic_grid_size_bound_shape_t)
            CALL torch_dict_insert(inputs, "density", density_chunk_t)
            CALL torch_dict_insert(inputs, "grad", grad_chunk_t)
            CALL torch_dict_insert(inputs, "kin", kin_chunk_t)
            CALL torch_dict_insert(inputs, "coarse_0_atomic_coords", atomic_coords_chunk_t)

            CALL timeset("skala_atom_torch_forward", phase_handle)
            CALL skala_torch_model_get_exc(cached_model, inputs, grid_weights_chunk_t, &
                                           exc_tensor, chunk_exc)
            CALL timestop(phase_handle)
            exc = exc + chunk_exc
            IF (need_derivatives) THEN
               CALL timeset("skala_atom_torch_backward", phase_handle)
               CALL torch_tensor_backward_scalar(exc_tensor)
               CALL timestop(phase_handle)
            END IF

            CALL torch_tensor_release(exc_tensor)
            CALL torch_dict_release(inputs)
            CALL torch_tensor_release(grid_coords_chunk_t)
            CALL torch_tensor_release(grid_weights_chunk_t)
            CALL torch_tensor_release(atomic_grid_weights_chunk_t)
            CALL torch_tensor_release(atomic_grid_sizes_chunk_t)
            CALL torch_tensor_release(atomic_coords_chunk_t)
            CALL torch_tensor_release(density_chunk_t)
            CALL torch_tensor_release(grad_chunk_t)
            CALL torch_tensor_release(kin_chunk_t)
            CALL torch_tensor_release(atomic_grid_size_bound_shape_t)
            DEALLOCATE (atomic_grid_size_bound_shape)
         END DO
      END IF
      CALL group%sum(exc)

      IF (need_derivatives) THEN
         ALLOCATE (density_grad_out(local_nrow, 2), grad_grad_out(local_nrow, 3, 2), &
                   kin_grad_out(local_nrow, 2))
         density_grad_out = 0.0_dp
         grad_grad_out = 0.0_dp
         kin_grad_out = 0.0_dp
         IF (active_rank) THEN
            NULLIFY (density_grad, grad_grad, kin_grad)
            CALL timeset("skala_atom_grad_fetch", phase_handle)
            CALL torch_tensor_grad_batch3(density_t, grad_t, kin_t, density_grad_t, &
                                          grad_grad_t, kin_grad_t)
            CALL torch_tensor_data_ptr(density_grad_t, density_grad)
            CALL torch_tensor_data_ptr(grad_grad_t, grad_grad)
            CALL torch_tensor_data_ptr(kin_grad_t, kin_grad)
            density_grad_out(:, :) = density_grad
            grad_grad_out(:, :, :) = grad_grad
            kin_grad_out(:, :) = kin_grad
            CALL timestop(phase_handle)
         END IF

         IF (need_coordinate_derivatives) THEN
            IF (active_rank) CALL timeset("skala_atom_coord_grad_fetch", phase_handle)
            ALLOCATE (grid_coord_grad_out(3, local_nrow), grid_weight_grad_out(local_nrow), &
                      atomic_grid_weight_grad_out(local_nrow), atom_coord_grad_out(3, local_natom))
            grid_coord_grad_out = 0.0_dp
            grid_weight_grad_out = 0.0_dp
            atomic_grid_weight_grad_out = 0.0_dp
            atom_coord_grad_out = 0.0_dp
            IF (active_rank) THEN
               NULLIFY (atomic_grid_weight_grad, atom_coord_grad, grid_coord_grad, grid_weight_grad)
               CALL torch_tensor_grad(grid_coords_t, grid_coord_grad_t)
               CALL torch_tensor_grad(grid_weights_t, grid_weight_grad_t)
               CALL torch_tensor_grad(atomic_grid_weights_t, atomic_grid_weight_grad_t)
               CALL torch_tensor_grad(atomic_coords_t, atom_coord_grad_t)
               CALL torch_tensor_data_ptr(grid_coord_grad_t, grid_coord_grad)
               CALL torch_tensor_data_ptr(grid_weight_grad_t, grid_weight_grad)
               CALL torch_tensor_data_ptr(atomic_grid_weight_grad_t, atomic_grid_weight_grad)
               CALL torch_tensor_data_ptr(atom_coord_grad_t, atom_coord_grad)
               grid_coord_grad_out(:, :) = grid_coord_grad
               grid_weight_grad_out(:) = grid_weight_grad
               atomic_grid_weight_grad_out(:) = atomic_grid_weight_grad
               atom_coord_grad_out(:, :) = atom_coord_grad
               CALL torch_tensor_release(grid_coord_grad_t)
               CALL torch_tensor_release(grid_weight_grad_t)
               CALL torch_tensor_release(atomic_grid_weight_grad_t)
               CALL torch_tensor_release(atom_coord_grad_t)
               CALL timestop(phase_handle)
            END IF
         END IF
         IF (active_rank) THEN
            CALL torch_tensor_release(density_grad_t)
            CALL torch_tensor_release(grad_grad_t)
            CALL torch_tensor_release(kin_grad_t)
         END IF
      END IF

      IF (active_rank) THEN
         CALL timeset("skala_atom_tensor_release", phase_handle)
         IF (.NOT. native_grid_use_cuda) THEN
            CALL torch_tensor_release(density_t)
            CALL torch_tensor_release(grad_t)
            CALL torch_tensor_release(kin_t)
            CALL torch_tensor_release(grid_coords_t)
            CALL torch_tensor_release(grid_weights_t)
            CALL torch_tensor_release(atomic_grid_weights_t)
            CALL torch_tensor_release(atomic_coords_t)
         END IF
         CALL torch_tensor_release(atomic_grid_sizes_t)
         DEALLOCATE (chunk_atom_begin, chunk_atom_count, chunk_row_begin, chunk_row_counts)
         CALL timestop(phase_handle)
      END IF
      CALL torch_use_cuda(entry_torch_use_cuda)
      CALL omp_set_num_threads(omp_max_threads_restore)

   END SUBROUTINE skala_gapw_atom_composite_energy

! **************************************************************************************************
!> \brief Select an automatic row cap for atom-composite Torch calls.
!> \param atomic_grid_sizes ...
!> \param group ...
!> \return ...
! **************************************************************************************************
   FUNCTION auto_atom_composite_chunk_max_rows(atomic_grid_sizes, group) RESULT(max_rows)
      INTEGER(KIND=int_8), DIMENSION(:), INTENT(IN)      :: atomic_grid_sizes
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      INTEGER                                            :: max_rows

      INTEGER                                            :: local_max_atom_rows, local_natom, &
                                                            local_padded_rows

      local_padded_rows = 0
      local_natom = SIZE(atomic_grid_sizes)
      IF (local_natom > 0) THEN
         local_max_atom_rows = INT(MAXVAL(atomic_grid_sizes))
         IF (local_natom > atom_chunk_auto_max_rows .OR. &
             local_max_atom_rows > atom_chunk_auto_max_rows/local_natom) THEN
            local_padded_rows = atom_chunk_auto_max_rows + 1
         ELSE
            local_padded_rows = local_natom*local_max_atom_rows
         END IF
      END IF
      CALL group%max(local_padded_rows)
      IF (local_padded_rows <= atom_chunk_auto_max_rows) THEN
         max_rows = 0
         RETURN
      END IF
      max_rows = atom_chunk_auto_max_rows

   END FUNCTION auto_atom_composite_chunk_max_rows

! **************************************************************************************************
!> \brief Split contiguous atom-composite rows without dividing an atomic block.
!> \param atomic_grid_sizes ...
!> \param max_rows ...
!> \param atom_begin ...
!> \param atom_count ...
!> \param row_begin ...
!> \param row_count ...
! **************************************************************************************************
   SUBROUTINE atom_composite_chunk_layout(atomic_grid_sizes, max_rows, atom_begin, atom_count, &
                                          row_begin, row_count)
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:), &
         INTENT(IN)                                      :: atomic_grid_sizes
      INTEGER, INTENT(IN)                                :: max_rows
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: atom_begin, atom_count, row_begin, &
                                                            row_count

      INTEGER :: atom_begin_tmp, atom_count_tmp, atom_rows, chunk_atoms, chunk_max_atom_rows, &
         iatom, insert_at, natom, nchunks, padded_rows_tmp, row_begin_tmp, row_count_tmp, rows, &
         subchunk
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: padded_rows

      natom = SIZE(atomic_grid_sizes)
      CPASSERT(natom > 0)
      CPASSERT(ALL(atomic_grid_sizes > 0_int_8))
      IF (max_rows <= 0) THEN
         ALLOCATE (atom_begin(1), atom_count(1), row_begin(1), row_count(1))
         atom_begin(1) = 1
         atom_count(1) = natom
         row_begin(1) = 1
         row_count(1) = INT(SUM(atomic_grid_sizes))
         RETURN
      END IF

      nchunks = 1
      chunk_atoms = 0
      chunk_max_atom_rows = 0
      DO iatom = 1, natom
         atom_rows = INT(atomic_grid_sizes(iatom))
         IF (chunk_atoms > 0 .AND. &
             MAX(chunk_max_atom_rows, atom_rows) > max_rows/(chunk_atoms + 1)) THEN
            nchunks = nchunks + 1
            chunk_atoms = 0
            chunk_max_atom_rows = 0
         END IF
         chunk_atoms = chunk_atoms + 1
         chunk_max_atom_rows = MAX(chunk_max_atom_rows, atom_rows)
      END DO
      ALLOCATE (atom_begin(nchunks), atom_count(nchunks), row_begin(nchunks), row_count(nchunks))

      subchunk = 1
      atom_begin(subchunk) = 1
      row_begin(subchunk) = 1
      chunk_atoms = 0
      chunk_max_atom_rows = 0
      rows = 0
      DO iatom = 1, natom
         atom_rows = INT(atomic_grid_sizes(iatom))
         IF (chunk_atoms > 0 .AND. &
             MAX(chunk_max_atom_rows, atom_rows) > max_rows/(chunk_atoms + 1)) THEN
            atom_count(subchunk) = iatom - atom_begin(subchunk)
            row_count(subchunk) = rows
            subchunk = subchunk + 1
            atom_begin(subchunk) = iatom
            row_begin(subchunk) = row_begin(subchunk - 1) + row_count(subchunk - 1)
            chunk_atoms = 0
            chunk_max_atom_rows = 0
            rows = 0
         END IF
         chunk_atoms = chunk_atoms + 1
         chunk_max_atom_rows = MAX(chunk_max_atom_rows, atom_rows)
         rows = rows + atom_rows
      END DO
      atom_count(subchunk) = natom - atom_begin(subchunk) + 1
      row_count(subchunk) = rows
      CPASSERT(subchunk == nchunks)

      ALLOCATE (padded_rows(nchunks))
      DO subchunk = 1, nchunks
         iatom = atom_begin(subchunk) + atom_count(subchunk) - 1
         padded_rows(subchunk) = atom_count(subchunk)* &
                                 INT(MAXVAL(atomic_grid_sizes(atom_begin(subchunk):iatom)))
      END DO

      ! Largest blocks run first so CUDA allocations can be reused by all following calls.
      DO subchunk = 2, nchunks
         padded_rows_tmp = padded_rows(subchunk)
         atom_begin_tmp = atom_begin(subchunk)
         atom_count_tmp = atom_count(subchunk)
         row_begin_tmp = row_begin(subchunk)
         row_count_tmp = row_count(subchunk)
         insert_at = subchunk
         DO WHILE (insert_at > 1 .AND. padded_rows(insert_at - 1) < padded_rows_tmp)
            padded_rows(insert_at) = padded_rows(insert_at - 1)
            atom_begin(insert_at) = atom_begin(insert_at - 1)
            atom_count(insert_at) = atom_count(insert_at - 1)
            row_begin(insert_at) = row_begin(insert_at - 1)
            row_count(insert_at) = row_count(insert_at - 1)
            insert_at = insert_at - 1
         END DO
         padded_rows(insert_at) = padded_rows_tmp
         atom_begin(insert_at) = atom_begin_tmp
         atom_count(insert_at) = atom_count_tmp
         row_begin(insert_at) = row_begin_tmp
         row_count(insert_at) = row_count_tmp
      END DO
      DEALLOCATE (padded_rows)

   END SUBROUTINE atom_composite_chunk_layout

! **************************************************************************************************
!> \brief Add the explicit SKALA derivative with respect to atom-center coordinates.
!> \param atom_force ...
!> \param features ...
!> \param atom_coord_grad_t ...
!> \param root_rank ...
! **************************************************************************************************
   SUBROUTINE add_explicit_coordinate_force(atom_force, features, atom_coord_grad_t, root_rank)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: atom_force
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      TYPE(torch_tensor_type), INTENT(INOUT)             :: atom_coord_grad_t
      LOGICAL, INTENT(IN)                                :: root_rank

      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: atom_coord_grad

      NULLIFY (atom_coord_grad)
      CALL torch_tensor_grad(features%coarse_0_atomic_coords_t, atom_coord_grad_t)
      IF (root_rank) THEN
         CALL torch_tensor_data_ptr(atom_coord_grad_t, atom_coord_grad)
         CPASSERT(SIZE(atom_force, 1) == SIZE(atom_coord_grad, 1))
         CPASSERT(SIZE(atom_force, 2) == SIZE(atom_coord_grad, 2))
         atom_force(:, :) = atom_force(:, :) + atom_coord_grad(:, :)
      END IF

   END SUBROUTINE add_explicit_coordinate_force

! **************************************************************************************************
!> \brief Add the force from SMOOTH native-grid atom partition weights.
!> \param atom_force ...
!> \param features ...
!> \param particle_set ...
!> \param cell ...
!> \param rho_r ...
!> \param grid_weight_grad_t ...
!> \param atomic_grid_weight_grad_t ...
! **************************************************************************************************
   SUBROUTINE add_smooth_partition_force(atom_force, features, particle_set, cell, rho_r, &
                                         grid_weight_grad_t, atomic_grid_weight_grad_t)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: atom_force
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      TYPE(torch_tensor_type), INTENT(INOUT)             :: grid_weight_grad_t, &
                                                            atomic_grid_weight_grad_t

      INTEGER                                            :: feature_begin, feature_end, feature_pos, &
                                                            i, iatom, j, jatom, k, local_row, &
                                                            natom, row
      INTEGER, DIMENSION(2, 3)                           :: bo
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: included
      REAL(KIND=dp)                                      :: grid_base_weight, weight_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: weights
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: atom_coords_pbc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dweights_datom, dweights_dstrain
      REAL(KIND=dp), DIMENSION(3)                        :: grid_point
      REAL(KIND=dp), DIMENSION(:), POINTER               :: atomic_grid_weight_grad, grid_weight_grad

      NULLIFY (atomic_grid_weight_grad, grid_weight_grad)
      CALL torch_tensor_grad(features%grid_weights_t, grid_weight_grad_t)
      CALL torch_tensor_grad(features%atomic_grid_weights_t, atomic_grid_weight_grad_t)
      CALL torch_tensor_data_ptr(grid_weight_grad_t, grid_weight_grad)
      CALL torch_tensor_data_ptr(atomic_grid_weight_grad_t, atomic_grid_weight_grad)

      natom = SIZE(particle_set)
      CPASSERT(SIZE(atom_force, 1) == 3)
      CPASSERT(SIZE(atom_force, 2) == natom)
      ALLOCATE (atom_coords_pbc(3, natom), included(natom), weights(natom), &
                dweights_datom(3, natom, natom), dweights_dstrain(3, 3, natom))
      DO iatom = 1, natom
         atom_coords_pbc(:, iatom) = pbc(particle_set(iatom)%r, cell, positive_range=.TRUE.)
      END DO

      bo = rho_r(1)%pw_grid%bounds_local
      local_row = 0
      DO k = bo(1, 3), bo(2, 3)
         DO j = bo(1, 2), bo(2, 2)
            DO i = bo(1, 1), bo(2, 1)
               local_row = local_row + 1
               grid_point = native_grid_coordinate(rho_r(1)%pw_grid, [i, j, k])
               CALL skala_gpw_smooth_partition_derivatives(grid_point, atom_coords_pbc, cell, &
                                                           weights, included, dweights_datom, &
                                                           dweights_dstrain)
               feature_begin = features%local_feature_offsets(local_row)
               feature_end = features%local_feature_offsets(local_row + 1) - 1
               CPASSERT(feature_end - feature_begin + 1 == COUNT(included))
               grid_base_weight = 0.0_dp
               DO feature_pos = feature_begin, feature_end
                  row = features%local_feature_rows(feature_pos)
                  grid_base_weight = grid_base_weight + features%grid_weights(row)
               END DO
               feature_pos = feature_begin
               DO iatom = 1, natom
                  IF (.NOT. included(iatom)) CYCLE
                  row = features%local_feature_rows(feature_pos)
                  weight_grad = grid_base_weight*grid_weight_grad(row) + &
                                rho_r(1)%pw_grid%dvol*atomic_grid_weight_grad(row)* &
                                smooth_partition_atomic_weight_scale_derivative(weights(iatom))
                  DO jatom = 1, natom
                     atom_force(:, jatom) = atom_force(:, jatom) + &
                                            weight_grad*dweights_datom(:, jatom, iatom)
                  END DO
                  feature_pos = feature_pos + 1
               END DO
               CPASSERT(feature_pos == feature_end + 1)
            END DO
         END DO
      END DO
      CPASSERT(local_row == features%nflat_local)

      DEALLOCATE (atom_coords_pbc, dweights_datom, dweights_dstrain, included, weights)
      CALL torch_tensor_release(grid_weight_grad_t)
      CALL torch_tensor_release(atomic_grid_weight_grad_t)

   END SUBROUTINE add_smooth_partition_force

! **************************************************************************************************
!> \brief Add the virial from SMOOTH native-grid atom partition weights.
!> \param virial_xc ...
!> \param features ...
!> \param particle_set ...
!> \param cell ...
!> \param rho_r ...
!> \param grid_weight_grad_t ...
!> \param atomic_grid_weight_grad_t ...
! **************************************************************************************************
   SUBROUTINE build_smooth_partition_virial(virial_xc, features, particle_set, cell, rho_r, &
                                            grid_weight_grad_t, atomic_grid_weight_grad_t)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT)      :: virial_xc
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      TYPE(torch_tensor_type), INTENT(INOUT)             :: grid_weight_grad_t, &
                                                            atomic_grid_weight_grad_t

      INTEGER                                            :: feature_begin, feature_end, feature_pos, &
                                                            i, iatom, idir, j, jdir, k, local_row, &
                                                            natom, row
      INTEGER, DIMENSION(2, 3)                           :: bo
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: included
      REAL(KIND=dp)                                      :: grid_base_weight, tmp, weight_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: weights
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: atom_coords_pbc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dweights_datom, dweights_dstrain
      REAL(KIND=dp), DIMENSION(3)                        :: grid_point
      REAL(KIND=dp), DIMENSION(:), POINTER               :: atomic_grid_weight_grad, grid_weight_grad

      NULLIFY (atomic_grid_weight_grad, grid_weight_grad)
      CALL torch_tensor_grad(features%grid_weights_t, grid_weight_grad_t)
      CALL torch_tensor_grad(features%atomic_grid_weights_t, atomic_grid_weight_grad_t)
      CALL torch_tensor_data_ptr(grid_weight_grad_t, grid_weight_grad)
      CALL torch_tensor_data_ptr(atomic_grid_weight_grad_t, atomic_grid_weight_grad)

      natom = SIZE(particle_set)
      ALLOCATE (atom_coords_pbc(3, natom), included(natom), weights(natom), &
                dweights_datom(3, natom, natom), dweights_dstrain(3, 3, natom))
      DO iatom = 1, natom
         atom_coords_pbc(:, iatom) = pbc(particle_set(iatom)%r, cell, positive_range=.TRUE.)
      END DO

      bo = rho_r(1)%pw_grid%bounds_local
      local_row = 0
      DO k = bo(1, 3), bo(2, 3)
         DO j = bo(1, 2), bo(2, 2)
            DO i = bo(1, 1), bo(2, 1)
               local_row = local_row + 1
               grid_point = native_grid_coordinate(rho_r(1)%pw_grid, [i, j, k])
               CALL skala_gpw_smooth_partition_derivatives(grid_point, atom_coords_pbc, cell, &
                                                           weights, included, dweights_datom, &
                                                           dweights_dstrain)
               feature_begin = features%local_feature_offsets(local_row)
               feature_end = features%local_feature_offsets(local_row + 1) - 1
               CPASSERT(feature_end - feature_begin + 1 == COUNT(included))
               grid_base_weight = 0.0_dp
               DO feature_pos = feature_begin, feature_end
                  row = features%local_feature_rows(feature_pos)
                  grid_base_weight = grid_base_weight + features%grid_weights(row)
               END DO
               feature_pos = feature_begin
               DO iatom = 1, natom
                  IF (.NOT. included(iatom)) CYCLE
                  row = features%local_feature_rows(feature_pos)
                  weight_grad = grid_base_weight*grid_weight_grad(row) + &
                                rho_r(1)%pw_grid%dvol*atomic_grid_weight_grad(row)* &
                                smooth_partition_atomic_weight_scale_derivative(weights(iatom))
                  DO idir = 1, 3
                     DO jdir = 1, idir
                        tmp = weight_grad*dweights_dstrain(idir, jdir, iatom)
                        virial_xc(jdir, idir) = virial_xc(jdir, idir) + tmp
                        IF (idir /= jdir) virial_xc(idir, jdir) = virial_xc(idir, jdir) + tmp
                     END DO
                  END DO
                  feature_pos = feature_pos + 1
               END DO
               CPASSERT(feature_pos == feature_end + 1)
            END DO
         END DO
      END DO
      CPASSERT(local_row == features%nflat_local)

      DEALLOCATE (atom_coords_pbc, dweights_datom, dweights_dstrain, included, weights)
      CALL torch_tensor_release(grid_weight_grad_t)
      CALL torch_tensor_release(atomic_grid_weight_grad_t)

   END SUBROUTINE build_smooth_partition_virial

! **************************************************************************************************
!> \brief Return the Cartesian coordinate of a regular GPW grid point.
!> \param pw_grid ...
!> \param index ...
!> \return ...
! **************************************************************************************************
   FUNCTION native_grid_coordinate(pw_grid, index) RESULT(coord)
      TYPE(pw_grid_type), POINTER                        :: pw_grid
      INTEGER, DIMENSION(3), INTENT(IN)                  :: index
      REAL(KIND=dp), DIMENSION(3)                        :: coord

      INTEGER, DIMENSION(3)                              :: relative_index

      relative_index = index - pw_grid%bounds(1, :)
      coord = REAL(relative_index(1), KIND=dp)*pw_grid%dh(:, 1) + &
              REAL(relative_index(2), KIND=dp)*pw_grid%dh(:, 2) + &
              REAL(relative_index(3), KIND=dp)*pw_grid%dh(:, 3)

   END FUNCTION native_grid_coordinate

! **************************************************************************************************
!> \brief Evaluate a rank-local atom chunk as multiple atom-contiguous Torch subchunks.
!> \param features ...
!> \param group ...
!> \param max_rows ...
!> \param compute_grads ...
!> \param exc ...
!> \param density_grad ...
!> \param grad_grad ...
!> \param kin_grad ...
!> \param collapse_spin_grads ...
! **************************************************************************************************
   SUBROUTINE evaluate_atom_subchunks(features, group, max_rows, compute_grads, exc, &
                                      density_grad, grad_grad, kin_grad, collapse_spin_grads)
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      INTEGER, INTENT(IN)                                :: max_rows
      LOGICAL, INTENT(IN)                                :: compute_grads
      REAL(KIND=dp), INTENT(OUT)                         :: exc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: density_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: grad_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: kin_grad
      LOGICAL, INTENT(IN)                                :: collapse_spin_grads

      INTEGER :: isubchunk, nroute_grad_per_point, nroute_recv_points, nroute_send_points, &
         nsubchunks, phase_handle, subphase_handle
      INTEGER, ALLOCATABLE, DIMENSION(:) :: route_grad_return_recv_counts, &
         route_grad_return_recv_displs, route_grad_return_send_counts, &
         route_grad_return_send_displs, subchunk_atom_begin, subchunk_atom_count, &
         subchunk_row_begin, subchunk_row_count
      REAL(KIND=dp)                                      :: subchunk_exc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: recv_grad_buffer, send_grad_buffer
      TYPE(skala_gpw_feature_type)                       :: subchunk
      TYPE(torch_tensor_type)                            :: subchunk_exc_tensor

      CPASSERT(features%uses_atom_chunks)
      CPASSERT(max_rows > 0)
      CALL skala_gpw_atom_subchunk_layout(max_rows, subchunk_atom_begin, subchunk_atom_count, &
                                          subchunk_row_begin, subchunk_row_count)
      nsubchunks = SIZE(subchunk_atom_begin)

      exc = 0.0_dp
      IF (compute_grads) THEN
         CPASSERT(features%uses_atom_chunk_routing)
         nroute_recv_points = SUM(features%route_point_recv_counts)
         nroute_send_points = SIZE(features%route_send_local_rows)
         CPASSERT(SUM(features%route_point_send_counts) == nroute_send_points)
         CPASSERT(SIZE(features%route_chunk_offsets) == nroute_recv_points + 1)
         nroute_grad_per_point = ngrad_per_point
         IF (collapse_spin_grads) nroute_grad_per_point = ncollapsed_grad_per_point
         ALLOCATE (send_grad_buffer(MAX(1, nroute_grad_per_point*nroute_recv_points)), &
                   recv_grad_buffer(MAX(1, nroute_grad_per_point*nroute_send_points)), &
                   route_grad_return_send_counts(SIZE(features%route_point_recv_counts)), &
                   route_grad_return_send_displs(SIZE(features%route_point_recv_displs)), &
                   route_grad_return_recv_counts(SIZE(features%route_point_send_counts)), &
                   route_grad_return_recv_displs(SIZE(features%route_point_send_displs)))
         route_grad_return_send_counts(:) = &
            nroute_grad_per_point*features%route_point_recv_counts
         route_grad_return_send_displs(:) = &
            nroute_grad_per_point*features%route_point_recv_displs
         route_grad_return_recv_counts(:) = &
            nroute_grad_per_point*features%route_point_send_counts
         route_grad_return_recv_displs(:) = &
            nroute_grad_per_point*features%route_point_send_displs
      END IF

      CALL timeset("skala_gpw_atom_subchunks", phase_handle)
      DO isubchunk = 1, nsubchunks
         CALL timeset("skala_gpw_atom_subchunk_build", subphase_handle)
         CALL skala_gpw_feature_build_atom_subchunk_bounds(features, subchunk, &
                                                           subchunk_atom_begin(isubchunk), &
                                                           subchunk_atom_count(isubchunk), &
                                                           subchunk_row_begin(isubchunk), &
                                                           subchunk_row_count(isubchunk), &
                                                           compute_grads)
         CALL timestop(subphase_handle)
         CALL timeset("skala_gpw_atom_subchunk_forward", subphase_handle)
         CALL skala_torch_model_get_exc(cached_model, subchunk%inputs, &
                                        subchunk%grid_weights_t, subchunk_exc_tensor, &
                                        subchunk_exc)
         CALL timestop(subphase_handle)
         exc = exc + subchunk_exc
         IF (compute_grads) THEN
            CALL timeset("skala_gpw_atom_subchunk_backward", subphase_handle)
            CALL torch_tensor_backward_scalar(subchunk_exc_tensor)
            CALL timestop(subphase_handle)
         END IF
         CALL timeset("skala_gpw_atom_subchunk_release", subphase_handle)
         CALL torch_tensor_release(subchunk_exc_tensor)
         CALL skala_gpw_feature_release(subchunk)
         CALL timestop(subphase_handle)
      END DO
      IF (compute_grads .AND. features%chunk_feature_count > 0) THEN
         CALL timeset("skala_gpw_atom_subchunk_grad_pack", subphase_handle)
         CALL pack_atom_chunk_grads(features, send_grad_buffer, .TRUE., collapse_spin_grads)
         CALL timestop(subphase_handle)
      END IF
      CALL timestop(phase_handle)

      IF (compute_grads) THEN
         CALL timeset("skala_gpw_grad_route_comm", phase_handle)
         CALL group%alltoall(send_grad_buffer, route_grad_return_send_counts, &
                             route_grad_return_send_displs, recv_grad_buffer, &
                             route_grad_return_recv_counts, route_grad_return_recv_displs)
         CALL timestop(phase_handle)

         CALL timeset("skala_gpw_grad_route_scatter", phase_handle)
         CALL scatter_routed_atom_chunk_grads(features, recv_grad_buffer, collapse_spin_grads, &
                                              density_grad, grad_grad, kin_grad)
         CALL timestop(phase_handle)

         DEALLOCATE (recv_grad_buffer, route_grad_return_recv_counts, &
                     route_grad_return_recv_displs, route_grad_return_send_counts, &
                     route_grad_return_send_displs, send_grad_buffer)
      END IF
      DEALLOCATE (subchunk_atom_begin, subchunk_atom_count, subchunk_row_begin, subchunk_row_count)

   END SUBROUTINE evaluate_atom_subchunks

! **************************************************************************************************
!> \brief Select an automatic atom-subchunk row cap.
!> \param features ...
!> \param group ...
!> \return ...
! **************************************************************************************************
   FUNCTION auto_atom_chunk_max_rows(features, group) RESULT(max_rows)
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      INTEGER                                            :: max_rows

      INTEGER                                            :: local_rows_max, target_rows

      local_rows_max = features%chunk_feature_count
      CALL group%max(local_rows_max)
      IF (local_rows_max <= 0) THEN
         max_rows = 0
         RETURN
      END IF

      IF (group%num_pe > 1) THEN
         target_rows = CEILING(REAL(local_rows_max, KIND=dp)/2.0_dp)
         max_rows = atom_chunk_auto_row_quantum* &
                    ((target_rows + atom_chunk_auto_row_quantum - 1)/atom_chunk_auto_row_quantum)
      ELSE
         target_rows = NINT(REAL(local_rows_max, KIND=dp)/4.0_dp)
         max_rows = atom_chunk_auto_row_quantum* &
                    MAX(1, NINT(REAL(target_rows, KIND=dp)/ &
                                REAL(atom_chunk_auto_row_quantum, KIND=dp)))
      END IF
      max_rows = MAX(atom_chunk_auto_min_rows, MIN(atom_chunk_auto_max_rows, max_rows))

   END FUNCTION auto_atom_chunk_max_rows

! **************************************************************************************************
!> \brief Map full Torch feature gradients back to this rank's local grid order.
!> \param features ...
!> \param density_grad ...
!> \param grad_grad ...
!> \param kin_grad ...
!> \param derivatives Optional Hessian-vector result instead of accumulated gradients.
! **************************************************************************************************
   SUBROUTINE fetch_local_feature_grads(features, density_grad, grad_grad, kin_grad, derivatives)
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: density_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: grad_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: kin_grad
      TYPE(torch_tensor_type), INTENT(IN), OPTIONAL      :: derivatives(3)

      INTEGER                                            :: feature_pos, i, j, k, local_row, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: density_grad_all, kin_grad_all
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: grad_grad_all
      TYPE(torch_tensor_type)                            :: density_grad_t, grad_grad_t, kin_grad_t

      NULLIFY (density_grad_all, grad_grad_all, kin_grad_all)
      IF (PRESENT(derivatives)) THEN
         CALL torch_tensor_data_ptr(derivatives(1), density_grad_all)
         CALL torch_tensor_data_ptr(derivatives(2), grad_grad_all)
         CALL torch_tensor_data_ptr(derivatives(3), kin_grad_all)
      ELSE
         CALL get_feature_grad_views(features, density_grad_t, grad_grad_t, kin_grad_t, &
                                     density_grad_all, grad_grad_all, kin_grad_all)
      END IF
      CPASSERT(SIZE(density_grad_all, 1) == features%nflat)
      CPASSERT(SIZE(density_grad_all, 2) == 2)
      CPASSERT(SIZE(grad_grad_all, 1) == features%nflat)
      CPASSERT(SIZE(grad_grad_all, 2) == 3)
      CPASSERT(SIZE(grad_grad_all, 3) == 2)
      CPASSERT(SIZE(kin_grad_all, 1) == features%nflat)
      CPASSERT(SIZE(kin_grad_all, 2) == 2)

      ALLOCATE (density_grad(features%nflat_local, 2), &
                grad_grad(features%nflat_local, 3, 2), &
                kin_grad(features%nflat_local, 2))
      density_grad = 0.0_dp
      grad_grad = 0.0_dp
      kin_grad = 0.0_dp
      local_row = 0
      DO k = LBOUND(features%feature_index, 3), UBOUND(features%feature_index, 3)
         DO j = LBOUND(features%feature_index, 2), UBOUND(features%feature_index, 2)
            DO i = LBOUND(features%feature_index, 1), UBOUND(features%feature_index, 1)
               local_row = local_row + 1
               DO feature_pos = features%local_feature_offsets(local_row), &
                  features%local_feature_offsets(local_row + 1) - 1
                  row = features%local_feature_rows(feature_pos)
                  CPASSERT(row >= 1 .AND. row <= features%nflat)
                  density_grad(local_row, :) = density_grad(local_row, :) + &
                                               density_grad_all(row, :)
                  grad_grad(local_row, :, :) = grad_grad(local_row, :, :) + &
                                               grad_grad_all(row, :, :)
                  kin_grad(local_row, :) = kin_grad(local_row, :) + kin_grad_all(row, :)
               END DO
            END DO
         END DO
      END DO
      CPASSERT(local_row == features%nflat_local)

      IF (.NOT. PRESENT(derivatives)) THEN
         CALL torch_tensor_release(density_grad_t)
         CALL torch_tensor_release(grad_grad_t)
         CALL torch_tensor_release(kin_grad_t)
      END IF

   END SUBROUTINE fetch_local_feature_grads

! **************************************************************************************************
!> \brief Pack atom-chunk Torch gradients into CP2K communication buffers.
!> \param features ...
!> \param TARGET ...
!> \param route_to_return_positions ...
!> \param collapse_spin_grads ...
! **************************************************************************************************
   SUBROUTINE pack_atom_chunk_grads(features, TARGET, route_to_return_positions, &
                                    collapse_spin_grads)
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: target
      LOGICAL, INTENT(IN)                                :: route_to_return_positions
      LOGICAL, INTENT(IN), OPTIONAL                      :: collapse_spin_grads

      INTEGER                                            :: base, feature_pos, irow, &
                                                            ngrad_buffer_per_point, point_pos, &
                                                            target_points
      LOGICAL                                            :: my_collapse_spin_grads
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: chunk_density_grad, chunk_kin_grad
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: chunk_grad_grad
      TYPE(torch_tensor_type)                            :: density_grad_t, grad_grad_t, kin_grad_t

      my_collapse_spin_grads = .FALSE.
      IF (PRESENT(collapse_spin_grads)) my_collapse_spin_grads = collapse_spin_grads
      ngrad_buffer_per_point = ngrad_per_point
      IF (my_collapse_spin_grads) ngrad_buffer_per_point = ncollapsed_grad_per_point

      NULLIFY (chunk_density_grad, chunk_grad_grad, chunk_kin_grad)
      CALL get_feature_grad_views(features, density_grad_t, grad_grad_t, kin_grad_t, &
                                  chunk_density_grad, chunk_grad_grad, chunk_kin_grad)
      CPASSERT(MOD(SIZE(TARGET), ngrad_buffer_per_point) == 0)
      target_points = SIZE(TARGET)/ngrad_buffer_per_point
      CPASSERT(SIZE(chunk_density_grad, 1) == features%chunk_feature_count)
      CPASSERT(SIZE(chunk_grad_grad, 1) == features%chunk_feature_count)
      CPASSERT(SIZE(chunk_grad_grad, 2) == 3)
      CPASSERT(SIZE(chunk_kin_grad, 1) == features%chunk_feature_count)
      IF (features%uses_collapsed_rks_dynamic) THEN
         CPASSERT(my_collapse_spin_grads)
         CPASSERT(SIZE(chunk_density_grad, 2) == 1)
         CPASSERT(SIZE(chunk_grad_grad, 3) == 1)
         CPASSERT(SIZE(chunk_kin_grad, 2) == 1)
      ELSE
         CPASSERT(SIZE(chunk_density_grad, 2) == 2)
         CPASSERT(SIZE(chunk_grad_grad, 3) == 2)
         CPASSERT(SIZE(chunk_kin_grad, 2) == 2)
      END IF

      IF (route_to_return_positions) THEN
         CPASSERT(target_points == SIZE(features%route_chunk_offsets) - 1)
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP SHARED(chunk_density_grad, chunk_grad_grad, chunk_kin_grad, features, &
!$OMP        my_collapse_spin_grads, ngrad_buffer_per_point, TARGET, target_points) &
!$OMP PRIVATE(base, feature_pos, irow, point_pos)
         DO point_pos = 1, target_points
            base = ngrad_buffer_per_point*(point_pos - 1)
            TARGET(base + 1:base + ngrad_buffer_per_point) = 0.0_dp
            DO feature_pos = features%route_chunk_offsets(point_pos), &
               features%route_chunk_offsets(point_pos + 1) - 1
               irow = features%route_chunk_rows(feature_pos)
               CPASSERT(irow >= 1 .AND. irow <= features%chunk_feature_count)
               IF (my_collapse_spin_grads) THEN
                  IF (features%uses_collapsed_rks_dynamic) THEN
                     TARGET(base + 1) = TARGET(base + 1) + &
                                        0.5_dp*chunk_density_grad(irow, 1)
                     TARGET(base + 2) = TARGET(base + 2) + &
                                        0.5_dp*chunk_grad_grad(irow, 1, 1)
                     TARGET(base + 3) = TARGET(base + 3) + &
                                        0.5_dp*chunk_grad_grad(irow, 2, 1)
                     TARGET(base + 4) = TARGET(base + 4) + &
                                        0.5_dp*chunk_grad_grad(irow, 3, 1)
                     TARGET(base + 5) = TARGET(base + 5) + &
                                        0.5_dp*chunk_kin_grad(irow, 1)
                  ELSE
                     TARGET(base + 1) = TARGET(base + 1) + &
                                        0.5_dp*(chunk_density_grad(irow, 1) + &
                                                chunk_density_grad(irow, 2))
                     TARGET(base + 2) = TARGET(base + 2) + &
                                        0.5_dp*(chunk_grad_grad(irow, 1, 1) + &
                                                chunk_grad_grad(irow, 1, 2))
                     TARGET(base + 3) = TARGET(base + 3) + &
                                        0.5_dp*(chunk_grad_grad(irow, 2, 1) + &
                                                chunk_grad_grad(irow, 2, 2))
                     TARGET(base + 4) = TARGET(base + 4) + &
                                        0.5_dp*(chunk_grad_grad(irow, 3, 1) + &
                                                chunk_grad_grad(irow, 3, 2))
                     TARGET(base + 5) = TARGET(base + 5) + &
                                        0.5_dp*(chunk_kin_grad(irow, 1) + &
                                                chunk_kin_grad(irow, 2))
                  END IF
               ELSE
                  TARGET(base + 1:base + 2) = TARGET(base + 1:base + 2) + &
                                              chunk_density_grad(irow, :)
                  TARGET(base + 3) = TARGET(base + 3) + chunk_grad_grad(irow, 1, 1)
                  TARGET(base + 4) = TARGET(base + 4) + chunk_grad_grad(irow, 2, 1)
                  TARGET(base + 5) = TARGET(base + 5) + chunk_grad_grad(irow, 3, 1)
                  TARGET(base + 6) = TARGET(base + 6) + chunk_grad_grad(irow, 1, 2)
                  TARGET(base + 7) = TARGET(base + 7) + chunk_grad_grad(irow, 2, 2)
                  TARGET(base + 8) = TARGET(base + 8) + chunk_grad_grad(irow, 3, 2)
                  TARGET(base + 9:base + 10) = TARGET(base + 9:base + 10) + &
                                               chunk_kin_grad(irow, :)
               END IF
            END DO
         END DO
!$OMP END PARALLEL DO
      ELSE
         CPASSERT(target_points >= features%chunk_feature_count)
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP SHARED(chunk_density_grad, chunk_grad_grad, chunk_kin_grad, features, &
!$OMP        my_collapse_spin_grads, ngrad_buffer_per_point, TARGET) &
!$OMP PRIVATE(base, irow)
         DO irow = 1, features%chunk_feature_count
            base = ngrad_buffer_per_point*(irow - 1)
            IF (my_collapse_spin_grads) THEN
               IF (features%uses_collapsed_rks_dynamic) THEN
                  TARGET(base + 1) = 0.5_dp*chunk_density_grad(irow, 1)
                  TARGET(base + 2) = 0.5_dp*chunk_grad_grad(irow, 1, 1)
                  TARGET(base + 3) = 0.5_dp*chunk_grad_grad(irow, 2, 1)
                  TARGET(base + 4) = 0.5_dp*chunk_grad_grad(irow, 3, 1)
                  TARGET(base + 5) = 0.5_dp*chunk_kin_grad(irow, 1)
               ELSE
                  TARGET(base + 1) = 0.5_dp*(chunk_density_grad(irow, 1) + &
                                             chunk_density_grad(irow, 2))
                  TARGET(base + 2) = 0.5_dp*(chunk_grad_grad(irow, 1, 1) + &
                                             chunk_grad_grad(irow, 1, 2))
                  TARGET(base + 3) = 0.5_dp*(chunk_grad_grad(irow, 2, 1) + &
                                             chunk_grad_grad(irow, 2, 2))
                  TARGET(base + 4) = 0.5_dp*(chunk_grad_grad(irow, 3, 1) + &
                                             chunk_grad_grad(irow, 3, 2))
                  TARGET(base + 5) = 0.5_dp*(chunk_kin_grad(irow, 1) + &
                                             chunk_kin_grad(irow, 2))
               END IF
            ELSE
               TARGET(base + 1:base + 2) = chunk_density_grad(irow, :)
               TARGET(base + 3) = chunk_grad_grad(irow, 1, 1)
               TARGET(base + 4) = chunk_grad_grad(irow, 2, 1)
               TARGET(base + 5) = chunk_grad_grad(irow, 3, 1)
               TARGET(base + 6) = chunk_grad_grad(irow, 1, 2)
               TARGET(base + 7) = chunk_grad_grad(irow, 2, 2)
               TARGET(base + 8) = chunk_grad_grad(irow, 3, 2)
               TARGET(base + 9:base + 10) = chunk_kin_grad(irow, :)
            END IF
         END DO
!$OMP END PARALLEL DO
      END IF

      CALL torch_tensor_release(density_grad_t)
      CALL torch_tensor_release(grad_grad_t)
      CALL torch_tensor_release(kin_grad_t)

   END SUBROUTINE pack_atom_chunk_grads

! **************************************************************************************************
!> \brief Scatter routed atom-chunk gradients into local grid-row order.
!> \param features ...
!> \param recv_grad_buffer ...
!> \param collapse_spin_grads ...
!> \param density_grad ...
!> \param grad_grad ...
!> \param kin_grad ...
! **************************************************************************************************
   SUBROUTINE scatter_routed_atom_chunk_grads(features, recv_grad_buffer, collapse_spin_grads, &
                                              density_grad, grad_grad, kin_grad)
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: recv_grad_buffer
      LOGICAL, INTENT(IN)                                :: collapse_spin_grads
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: density_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: grad_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: kin_grad

      INTEGER                                            :: base, local_row, nflat_local, &
                                                            nroute_grad_per_point, nroute_points, &
                                                            point_pos, row_route_pos

      nflat_local = features%nflat_local
      nroute_points = SIZE(features%route_send_local_rows)
      nroute_grad_per_point = ngrad_per_point
      IF (collapse_spin_grads) nroute_grad_per_point = ncollapsed_grad_per_point
      CPASSERT(SIZE(recv_grad_buffer) >= nroute_grad_per_point*nroute_points)
      ALLOCATE (density_grad(nflat_local, 2), grad_grad(nflat_local, 3, 2), &
                kin_grad(nflat_local, 2))

!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP SHARED(collapse_spin_grads, density_grad, features, grad_grad, kin_grad, nflat_local, &
!$OMP        nroute_grad_per_point, nroute_points, recv_grad_buffer) &
!$OMP PRIVATE(base, local_row, point_pos, row_route_pos)
      DO local_row = 1, nflat_local
         density_grad(local_row, :) = 0.0_dp
         grad_grad(local_row, :, :) = 0.0_dp
         kin_grad(local_row, :) = 0.0_dp
         DO row_route_pos = features%route_row_offsets(local_row), &
            features%route_row_offsets(local_row + 1) - 1
            point_pos = features%route_row_positions(row_route_pos)
            CPASSERT(point_pos >= 1 .AND. point_pos <= nroute_points)
            base = nroute_grad_per_point*(point_pos - 1)
            IF (collapse_spin_grads) THEN
               density_grad(local_row, :) = density_grad(local_row, :) + &
                                            recv_grad_buffer(base + 1)
               grad_grad(local_row, 1, :) = grad_grad(local_row, 1, :) + &
                                            recv_grad_buffer(base + 2)
               grad_grad(local_row, 2, :) = grad_grad(local_row, 2, :) + &
                                            recv_grad_buffer(base + 3)
               grad_grad(local_row, 3, :) = grad_grad(local_row, 3, :) + &
                                            recv_grad_buffer(base + 4)
               kin_grad(local_row, :) = kin_grad(local_row, :) + recv_grad_buffer(base + 5)
            ELSE
               density_grad(local_row, :) = density_grad(local_row, :) + &
                                            recv_grad_buffer(base + 1:base + 2)
               grad_grad(local_row, 1, 1) = grad_grad(local_row, 1, 1) + &
                                            recv_grad_buffer(base + 3)
               grad_grad(local_row, 2, 1) = grad_grad(local_row, 2, 1) + &
                                            recv_grad_buffer(base + 4)
               grad_grad(local_row, 3, 1) = grad_grad(local_row, 3, 1) + &
                                            recv_grad_buffer(base + 5)
               grad_grad(local_row, 1, 2) = grad_grad(local_row, 1, 2) + &
                                            recv_grad_buffer(base + 6)
               grad_grad(local_row, 2, 2) = grad_grad(local_row, 2, 2) + &
                                            recv_grad_buffer(base + 7)
               grad_grad(local_row, 3, 2) = grad_grad(local_row, 3, 2) + &
                                            recv_grad_buffer(base + 8)
               kin_grad(local_row, :) = kin_grad(local_row, :) + &
                                        recv_grad_buffer(base + 9:base + 10)
            END IF
         END DO
      END DO
!$OMP END PARALLEL DO

   END SUBROUTINE scatter_routed_atom_chunk_grads

! **************************************************************************************************
!> \brief Return CPU views of autograd outputs for the SKALA dynamic feature tensors.
!> \param features ...
!> \param density_grad_t ...
!> \param grad_grad_t ...
!> \param kin_grad_t ...
!> \param density_grad ...
!> \param grad_grad ...
!> \param kin_grad ...
! **************************************************************************************************
   SUBROUTINE get_feature_grad_views(features, density_grad_t, grad_grad_t, kin_grad_t, &
                                     density_grad, grad_grad, kin_grad)
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      TYPE(torch_tensor_type), INTENT(INOUT)             :: density_grad_t, grad_grad_t, kin_grad_t
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: density_grad
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: grad_grad
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: kin_grad

      NULLIFY (density_grad, grad_grad, kin_grad)
      CALL torch_tensor_grad_batch3(features%density_t, features%grad_t, features%kin_t, &
                                    density_grad_t, grad_grad_t, kin_grad_t)
      CALL torch_tensor_data_ptr(density_grad_t, density_grad)
      CALL torch_tensor_data_ptr(grad_grad_t, grad_grad)
      CALL torch_tensor_data_ptr(kin_grad_t, kin_grad)

   END SUBROUTINE get_feature_grad_views

! **************************************************************************************************
!> \brief Fetch atom-chunk gradients and route them back to their local grid owners.
!> \param features ...
!> \param group ...
!> \param density_grad ...
!> \param grad_grad ...
!> \param kin_grad ...
! **************************************************************************************************
   SUBROUTINE fetch_and_gather_atom_chunk_grads(features, group, density_grad, grad_grad, &
                                                kin_grad)
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: density_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: grad_grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: kin_grad

      INTEGER :: base, feature_pos, i, j, k, local_row, nflat_local, nroute_grad_per_point, &
         nroute_recv_points, nroute_send_points, phase_handle, row
      INTEGER, ALLOCATABLE, DIMENSION(:) :: route_grad_return_recv_counts, &
         route_grad_return_recv_displs, route_grad_return_send_counts, &
         route_grad_return_send_displs
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: chunk_grad_buffer, global_grad_buffer, &
                                                            recv_grad_buffer, send_grad_buffer

      CPASSERT(features%uses_atom_chunks)

      nflat_local = features%nflat_local
      IF (features%uses_atom_chunk_routing) THEN
         nroute_recv_points = SUM(features%route_point_recv_counts)
         nroute_send_points = SIZE(features%route_send_local_rows)
         CPASSERT(SUM(features%route_point_send_counts) == nroute_send_points)
         CPASSERT(SIZE(features%route_chunk_offsets) == nroute_recv_points + 1)

         nroute_grad_per_point = ngrad_per_point
         IF (features%uses_collapsed_rks_dynamic) THEN
            nroute_grad_per_point = ncollapsed_grad_per_point
         END IF
         ALLOCATE (send_grad_buffer(MAX(1, nroute_grad_per_point*nroute_recv_points)), &
                   recv_grad_buffer(MAX(1, nroute_grad_per_point*nroute_send_points)), &
                   route_grad_return_send_counts(SIZE(features%route_point_recv_counts)), &
                   route_grad_return_send_displs(SIZE(features%route_point_recv_displs)), &
                   route_grad_return_recv_counts(SIZE(features%route_point_send_counts)), &
                   route_grad_return_recv_displs(SIZE(features%route_point_send_displs)))
         route_grad_return_send_counts(:) = &
            nroute_grad_per_point*features%route_point_recv_counts
         route_grad_return_send_displs(:) = &
            nroute_grad_per_point*features%route_point_recv_displs
         route_grad_return_recv_counts(:) = &
            nroute_grad_per_point*features%route_point_send_counts
         route_grad_return_recv_displs(:) = &
            nroute_grad_per_point*features%route_point_send_displs

         IF (features%chunk_feature_count > 0) THEN
            CALL timeset("skala_gpw_grad_torch_pack", phase_handle)
            CALL pack_atom_chunk_grads(features, send_grad_buffer, .TRUE., &
                                       features%uses_collapsed_rks_dynamic)
            CALL timestop(phase_handle)
         END IF

         CALL timeset("skala_gpw_grad_route_comm", phase_handle)
         CALL group%alltoall(send_grad_buffer, route_grad_return_send_counts, &
                             route_grad_return_send_displs, recv_grad_buffer, &
                             route_grad_return_recv_counts, route_grad_return_recv_displs)
         CALL timestop(phase_handle)

         CALL timeset("skala_gpw_grad_route_scatter", phase_handle)
         CALL scatter_routed_atom_chunk_grads(features, recv_grad_buffer, &
                                              features%uses_collapsed_rks_dynamic, &
                                              density_grad, grad_grad, kin_grad)
         CALL timestop(phase_handle)

         DEALLOCATE (recv_grad_buffer, route_grad_return_recv_counts, &
                     route_grad_return_recv_displs, route_grad_return_send_counts, &
                     route_grad_return_send_displs, send_grad_buffer)
      ELSE
         ALLOCATE (chunk_grad_buffer(MAX(1, ngrad_per_point*features%chunk_feature_count)), &
                   global_grad_buffer(ngrad_per_point*features%nflat))
         IF (features%chunk_feature_count > 0) THEN
            CALL timeset("skala_gpw_grad_torch_pack", phase_handle)
            CALL pack_atom_chunk_grads(features, chunk_grad_buffer, .FALSE.)
            CALL timestop(phase_handle)
         END IF

         CALL timeset("skala_gpw_grad_allgatherv", phase_handle)
         CALL group%allgatherv(chunk_grad_buffer, global_grad_buffer, &
                               features%chunk_grad_counts, features%chunk_grad_displs)
         CALL timestop(phase_handle)

         CALL timeset("skala_gpw_grad_scatter", phase_handle)
         ALLOCATE (density_grad(nflat_local, 2), grad_grad(nflat_local, 3, 2), &
                   kin_grad(nflat_local, 2))
         density_grad = 0.0_dp
         grad_grad = 0.0_dp
         kin_grad = 0.0_dp
         local_row = 0
         DO k = LBOUND(features%feature_index, 3), UBOUND(features%feature_index, 3)
            DO j = LBOUND(features%feature_index, 2), UBOUND(features%feature_index, 2)
               DO i = LBOUND(features%feature_index, 1), UBOUND(features%feature_index, 1)
                  local_row = local_row + 1
                  DO feature_pos = features%local_feature_offsets(local_row), &
                     features%local_feature_offsets(local_row + 1) - 1
                     row = features%local_feature_rows(feature_pos)
                     CPASSERT(row >= 1 .AND. row <= features%nflat)
                     base = ngrad_per_point*(row - 1)
                     density_grad(local_row, :) = density_grad(local_row, :) + &
                                                  global_grad_buffer(base + 1:base + 2)
                     grad_grad(local_row, 1, 1) = grad_grad(local_row, 1, 1) + &
                                                  global_grad_buffer(base + 3)
                     grad_grad(local_row, 2, 1) = grad_grad(local_row, 2, 1) + &
                                                  global_grad_buffer(base + 4)
                     grad_grad(local_row, 3, 1) = grad_grad(local_row, 3, 1) + &
                                                  global_grad_buffer(base + 5)
                     grad_grad(local_row, 1, 2) = grad_grad(local_row, 1, 2) + &
                                                  global_grad_buffer(base + 6)
                     grad_grad(local_row, 2, 2) = grad_grad(local_row, 2, 2) + &
                                                  global_grad_buffer(base + 7)
                     grad_grad(local_row, 3, 2) = grad_grad(local_row, 3, 2) + &
                                                  global_grad_buffer(base + 8)
                     kin_grad(local_row, :) = kin_grad(local_row, :) + &
                                              global_grad_buffer(base + 9:base + 10)
                  END DO
               END DO
            END DO
         END DO
         CALL timestop(phase_handle)
         DEALLOCATE (chunk_grad_buffer, global_grad_buffer)

      END IF

   END SUBROUTINE fetch_and_gather_atom_chunk_grads

! **************************************************************************************************
!> \brief Build the native SKALA XC virial from feature gradients.
!> \param virial_xc ...
!> \param rho_set ...
!> \param rho_r ...
!> \param grad_grad ...
! **************************************************************************************************
   SUBROUTINE build_virial_from_feature_grads(virial_xc, rho_set, rho_r, grad_grad)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT)      :: virial_xc
      TYPE(xc_rho_set_type), INTENT(IN)                  :: rho_set
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: grad_grad

      INTEGER                                            :: i, idir, ipt, ispin, j, jdir, k, nspins
      INTEGER, DIMENSION(2, 3)                           :: bo
      REAL(KIND=dp)                                      :: grad_i, tmp
      TYPE(cp_3d_r_cp_type), DIMENSION(3)                :: drho, drhoa, drhob

      nspins = SIZE(rho_r)
      bo = rho_r(1)%pw_grid%bounds_local
      ipt = 0

      IF (nspins == 1) THEN
         CALL xc_rho_set_get(rho_set, drho=drho)
         DO k = bo(1, 3), bo(2, 3)
            DO j = bo(1, 2), bo(2, 2)
               DO i = bo(1, 1), bo(2, 1)
                  ipt = ipt + 1
                  DO idir = 1, 3
                     grad_i = 0.5_dp*(grad_grad(ipt, idir, 1) + grad_grad(ipt, idir, 2))
                     DO jdir = 1, 3
                        tmp = -grad_i*drho(jdir)%array(i, j, k)
                        virial_xc(jdir, idir) = virial_xc(jdir, idir) + tmp
                     END DO
                  END DO
               END DO
            END DO
         END DO
      ELSE
         CALL xc_rho_set_get(rho_set, drhoa=drhoa, drhob=drhob)
         DO k = bo(1, 3), bo(2, 3)
            DO j = bo(1, 2), bo(2, 2)
               DO i = bo(1, 1), bo(2, 1)
                  ipt = ipt + 1
                  DO idir = 1, 3
                     DO jdir = 1, 3
                        tmp = 0.0_dp
                        DO ispin = 1, 2
                           IF (ispin == 1) THEN
                              tmp = tmp - grad_grad(ipt, idir, ispin)*drhoa(jdir)%array(i, j, k)
                           ELSE
                              tmp = tmp - grad_grad(ipt, idir, ispin)*drhob(jdir)%array(i, j, k)
                           END IF
                        END DO
                        virial_xc(jdir, idir) = virial_xc(jdir, idir) + tmp
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END IF

   END SUBROUTINE build_virial_from_feature_grads

! **************************************************************************************************
!> \brief Print a native SKALA XC virial contribution for diagnostics.
!> \param label ...
!> \param delta ...
!> \param root_rank ...
! **************************************************************************************************
   SUBROUTINE print_virial_delta(label, delta, root_rank)
      CHARACTER(LEN=*), INTENT(IN)                       :: label
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: delta
      LOGICAL, INTENT(IN)                                :: root_rank

      INTEGER                                            :: i, iw

      IF (.NOT. root_rank) RETURN
      iw = cp_logger_get_default_io_unit()
      IF (iw <= 0) RETURN
      WRITE (iw, "(T2,A,1X,A)") "SKALA_GPW| XC virial contribution", TRIM(label)
      DO i = 1, 3
         WRITE (iw, "(T2,A,1X,3ES20.10)") "SKALA_GPW|", delta(i, 1:3)
      END DO

   END SUBROUTINE print_virial_delta

! **************************************************************************************************
!> \brief Add explicit SKALA coordinate-feature contributions to the XC virial.
!> \param virial_xc ...
!> \param features ...
!> \param atom_coord_grad_t ...
!> \param grid_coord_grad_t ...
!> \param root_rank ...
!> \param print_components ...
! **************************************************************************************************
   SUBROUTINE build_static_coordinate_virial(virial_xc, features, atom_coord_grad_t, &
                                             grid_coord_grad_t, root_rank, print_components)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT)      :: virial_xc
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      TYPE(torch_tensor_type), INTENT(INOUT)             :: atom_coord_grad_t, grid_coord_grad_t
      LOGICAL, INTENT(IN)                                :: root_rank
      LOGICAL, INTENT(IN), OPTIONAL                      :: print_components

      INTEGER                                            :: feature_pos, i, iatom, idir, iw, j, &
                                                            jdir, k, local_row, row
      LOGICAL                                            :: my_print_components
      REAL(KIND=dp)                                      :: tmp
      REAL(KIND=dp), DIMENSION(3)                        :: atom_grad_sum, grid_grad_sum
      REAL(KIND=dp), DIMENSION(3, 3)                     :: atom_virial, grid_virial
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: atom_coord_grad, grid_coord_grad

      my_print_components = .FALSE.
      IF (PRESENT(print_components)) my_print_components = print_components

      NULLIFY (atom_coord_grad, grid_coord_grad)
      CALL torch_tensor_grad(features%grid_coords_t, grid_coord_grad_t)
      CALL torch_tensor_data_ptr(grid_coord_grad_t, grid_coord_grad)
      CALL torch_tensor_data_ptr(atom_coord_grad_t, atom_coord_grad)

      grid_virial = 0.0_dp
      atom_virial = 0.0_dp
      grid_grad_sum = 0.0_dp
      atom_grad_sum = 0.0_dp
      local_row = 0
      DO k = LBOUND(features%feature_index, 3), UBOUND(features%feature_index, 3)
         DO j = LBOUND(features%feature_index, 2), UBOUND(features%feature_index, 2)
            DO i = LBOUND(features%feature_index, 1), UBOUND(features%feature_index, 1)
               local_row = local_row + 1
               DO feature_pos = features%local_feature_offsets(local_row), &
                  features%local_feature_offsets(local_row + 1) - 1
                  row = features%local_feature_rows(feature_pos)
                  grid_grad_sum(:) = grid_grad_sum(:) + grid_coord_grad(:, row)
                  DO idir = 1, 3
                     DO jdir = 1, 3
                        tmp = grid_coord_grad(idir, row)*features%grid_coords(jdir, row)
                        grid_virial(idir, jdir) = grid_virial(idir, jdir) + tmp
                        virial_xc(idir, jdir) = virial_xc(idir, jdir) + tmp
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
      CPASSERT(local_row == features%nflat_local)

      IF (root_rank) THEN
         DO iatom = 1, SIZE(features%coarse_0_atomic_coords, 2)
            atom_grad_sum(:) = atom_grad_sum(:) + atom_coord_grad(:, iatom)
            DO idir = 1, 3
               DO jdir = 1, 3
                  tmp = atom_coord_grad(idir, iatom)*features%coarse_0_atomic_coords(jdir, iatom)
                  atom_virial(idir, jdir) = atom_virial(idir, jdir) + tmp
                  virial_xc(idir, jdir) = virial_xc(idir, jdir) + tmp
               END DO
            END DO
         END DO
      END IF

      IF (my_print_components .AND. root_rank) THEN
         iw = cp_logger_get_default_io_unit()
         IF (iw > 0) THEN
            CALL print_virial_delta("static-grid", grid_virial, .TRUE.)
            CALL print_virial_delta("static-atom", atom_virial, .TRUE.)
            WRITE (iw, "(T2,A,1X,3ES20.10)") "SKALA_GPW| XC coordinate gradient grid sum", &
               grid_grad_sum
            WRITE (iw, "(T2,A,1X,3ES20.10)") "SKALA_GPW| XC coordinate gradient atom sum", &
               atom_grad_sum
            WRITE (iw, "(T2,A,1X,3ES20.10)") "SKALA_GPW| XC coordinate gradient total sum", &
               grid_grad_sum + atom_grad_sum
         END IF
      END IF

      CALL torch_tensor_release(grid_coord_grad_t)

   END SUBROUTINE build_static_coordinate_virial

! **************************************************************************************************
!> \brief Add residual SKALA weight-feature contributions to the XC virial.
!> \param virial_xc ...
!> \param features ...
!> \param exc ...
!> \param grid_weight_grad_t ...
!> \param atomic_grid_weight_grad_t ...
!> \param root_rank ...
!> \param print_components ...
! **************************************************************************************************
   SUBROUTINE build_weight_virial(virial_xc, features, exc, grid_weight_grad_t, &
                                  atomic_grid_weight_grad_t, root_rank, print_components)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT)      :: virial_xc
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      REAL(KIND=dp), INTENT(IN)                          :: exc
      TYPE(torch_tensor_type), INTENT(INOUT)             :: grid_weight_grad_t, &
                                                            atomic_grid_weight_grad_t
      LOGICAL, INTENT(IN)                                :: root_rank
      LOGICAL, INTENT(IN), OPTIONAL                      :: print_components

      INTEGER                                            :: feature_pos, i, idir, iw, j, k, &
                                                            local_row, row
      LOGICAL                                            :: my_print_components
      REAL(KIND=dp)                                      :: atomic_tmp, exc_tmp, grid_tmp, tmp
      REAL(KIND=dp), DIMENSION(:), POINTER               :: atomic_grid_weight_grad, grid_weight_grad

      my_print_components = .FALSE.
      IF (PRESENT(print_components)) my_print_components = print_components

      NULLIFY (atomic_grid_weight_grad, grid_weight_grad)
      CALL torch_tensor_grad(features%grid_weights_t, grid_weight_grad_t)
      CALL torch_tensor_grad(features%atomic_grid_weights_t, atomic_grid_weight_grad_t)
      CALL torch_tensor_data_ptr(grid_weight_grad_t, grid_weight_grad)
      CALL torch_tensor_data_ptr(atomic_grid_weight_grad_t, atomic_grid_weight_grad)

      grid_tmp = 0.0_dp
      atomic_tmp = 0.0_dp
      local_row = 0
      DO k = LBOUND(features%feature_index, 3), UBOUND(features%feature_index, 3)
         DO j = LBOUND(features%feature_index, 2), UBOUND(features%feature_index, 2)
            DO i = LBOUND(features%feature_index, 1), UBOUND(features%feature_index, 1)
               local_row = local_row + 1
               DO feature_pos = features%local_feature_offsets(local_row), &
                  features%local_feature_offsets(local_row + 1) - 1
                  row = features%local_feature_rows(feature_pos)
                  grid_tmp = grid_tmp + grid_weight_grad(row)*features%grid_weights(row)
                  atomic_tmp = atomic_tmp + &
                               atomic_grid_weight_grad(row)*features%atomic_grid_weights(row)
               END DO
            END DO
         END DO
      END DO
      CPASSERT(local_row == features%nflat_local)
      exc_tmp = 0.0_dp
      IF (root_rank) exc_tmp = -exc
      tmp = grid_tmp + atomic_tmp + exc_tmp

      IF (my_print_components .AND. root_rank) THEN
         iw = cp_logger_get_default_io_unit()
         IF (iw > 0) THEN
            WRITE (iw, "(T2,A,1X,ES20.10)") "SKALA_GPW| XC virial weight grid", grid_tmp
            WRITE (iw, "(T2,A,1X,ES20.10)") "SKALA_GPW| XC virial weight atomic", atomic_tmp
            WRITE (iw, "(T2,A,1X,ES20.10)") "SKALA_GPW| XC virial weight final", exc_tmp
            WRITE (iw, "(T2,A,1X,ES20.10)") "SKALA_GPW| XC virial weight residual", tmp
         END IF
      END IF

      DO idir = 1, 3
         virial_xc(idir, idir) = virial_xc(idir, idir) + tmp
      END DO

      CALL torch_tensor_release(grid_weight_grad_t)
      CALL torch_tensor_release(atomic_grid_weight_grad_t)

   END SUBROUTINE build_weight_virial

! **************************************************************************************************
!> \brief Fill CP2K VXC real-space arrays from Torch feature gradients.
!> \param vxc_rho ...
!> \param vxc_tau ...
!> \param rho_r ...
!> \param pw_pool ...
!> \param density_grad ...
!> \param grad_grad ...
!> \param kin_grad ...
!> \param xc_deriv_method_id ...
!> \param global_grid_layout ...
! **************************************************************************************************
   SUBROUTINE build_vxc_from_feature_grads(vxc_rho, vxc_tau, rho_r, pw_pool, &
                                           density_grad, grad_grad, kin_grad, &
                                           xc_deriv_method_id, global_grid_layout)
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vxc_rho, vxc_tau, rho_r
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: density_grad
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: grad_grad
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: kin_grad
      INTEGER, INTENT(IN)                                :: xc_deriv_method_id
      LOGICAL, INTENT(IN), OPTIONAL                      :: global_grid_layout

      INTEGER                                            :: i, ipt, ispin, j, k, nspins
      INTEGER, DIMENSION(2, 3)                           :: bo
      LOGICAL                                            :: my_global_grid_layout, valid_spin_shape
      REAL(KIND=dp)                                      :: dvol_inv
      TYPE(pw_c1d_gs_type)                               :: tmp_g, vxc_g
      TYPE(pw_r3d_rs_type), DIMENSION(3)                 :: grad_pw

      nspins = SIZE(rho_r)
      bo = rho_r(1)%pw_grid%bounds_local
      dvol_inv = 1.0_dp/rho_r(1)%pw_grid%dvol
      my_global_grid_layout = .FALSE.
      IF (PRESENT(global_grid_layout)) my_global_grid_layout = global_grid_layout
      IF (my_global_grid_layout) THEN
         CPASSERT(SIZE(density_grad, 1) == PRODUCT(rho_r(1)%pw_grid%npts))
      END IF
      CPASSERT(SIZE(kin_grad, 2) == SIZE(density_grad, 2))
      CPASSERT(SIZE(grad_grad, 3) == SIZE(density_grad, 2))
      CPASSERT(SIZE(grad_grad, 2) == 3)
      valid_spin_shape = SIZE(density_grad, 2) == nspins .OR. &
                         (nspins == 1 .AND. SIZE(density_grad, 2) == 2)
      CPASSERT(valid_spin_shape)

      ALLOCATE (vxc_rho(nspins), vxc_tau(nspins))
      DO ispin = 1, nspins
         CALL pw_pool%create_pw(vxc_rho(ispin))
         CALL pw_pool%create_pw(vxc_tau(ispin))
         CALL pw_zero(vxc_rho(ispin))
         CALL pw_zero(vxc_tau(ispin))
      END DO

      IF (xc_requires_tmp_g(xc_deriv_method_id) .OR. rho_r(1)%pw_grid%spherical) THEN
         CALL pw_pool%create_pw(vxc_g)
         IF (.NOT. rho_r(1)%pw_grid%spherical) CALL pw_pool%create_pw(tmp_g)
      END IF

      DO ispin = 1, nspins
         DO i = 1, 3
            CALL pw_pool%create_pw(grad_pw(i))
            CALL pw_zero(grad_pw(i))
         END DO

         ipt = 0
         DO k = bo(1, 3), bo(2, 3)
            DO j = bo(1, 2), bo(2, 2)
               DO i = bo(1, 1), bo(2, 1)
                  IF (my_global_grid_layout) THEN
                     ipt = 1 + i - rho_r(1)%pw_grid%bounds(1, 1) + &
                           rho_r(1)%pw_grid%npts(1)*( &
                           j - rho_r(1)%pw_grid%bounds(1, 2) + &
                           rho_r(1)%pw_grid%npts(2)*( &
                           k - rho_r(1)%pw_grid%bounds(1, 3)))
                  ELSE
                     ipt = ipt + 1
                  END IF
                  IF (nspins == 1) THEN
                     IF (SIZE(density_grad, 2) == 1) THEN
                        vxc_rho(1)%array(i, j, k) = 0.5_dp*dvol_inv*density_grad(ipt, 1)
                        vxc_tau(1)%array(i, j, k) = 0.5_dp*dvol_inv*kin_grad(ipt, 1)
                        grad_pw(1)%array(i, j, k) = 0.5_dp*dvol_inv*grad_grad(ipt, 1, 1)
                        grad_pw(2)%array(i, j, k) = 0.5_dp*dvol_inv*grad_grad(ipt, 2, 1)
                        grad_pw(3)%array(i, j, k) = 0.5_dp*dvol_inv*grad_grad(ipt, 3, 1)
                     ELSE
                        vxc_rho(1)%array(i, j, k) = 0.5_dp*dvol_inv* &
                                                    (density_grad(ipt, 1) + density_grad(ipt, 2))
                        vxc_tau(1)%array(i, j, k) = 0.5_dp*dvol_inv* &
                                                    (kin_grad(ipt, 1) + kin_grad(ipt, 2))
                        grad_pw(1)%array(i, j, k) = 0.5_dp*dvol_inv* &
                                                    (grad_grad(ipt, 1, 1) + grad_grad(ipt, 1, 2))
                        grad_pw(2)%array(i, j, k) = 0.5_dp*dvol_inv* &
                                                    (grad_grad(ipt, 2, 1) + grad_grad(ipt, 2, 2))
                        grad_pw(3)%array(i, j, k) = 0.5_dp*dvol_inv* &
                                                    (grad_grad(ipt, 3, 1) + grad_grad(ipt, 3, 2))
                     END IF
                  ELSE
                     vxc_rho(ispin)%array(i, j, k) = dvol_inv*density_grad(ipt, ispin)
                     vxc_tau(ispin)%array(i, j, k) = dvol_inv*kin_grad(ipt, ispin)
                     grad_pw(1)%array(i, j, k) = dvol_inv*grad_grad(ipt, 1, ispin)
                     grad_pw(2)%array(i, j, k) = dvol_inv*grad_grad(ipt, 2, ispin)
                     grad_pw(3)%array(i, j, k) = dvol_inv*grad_grad(ipt, 3, ispin)
                  END IF
               END DO
            END DO
         END DO

         DO i = 1, 3
            CALL pw_scale(grad_pw(i), -1.0_dp)
         END DO
         CALL xc_pw_divergence(xc_deriv_method_id, grad_pw, tmp_g, vxc_g, vxc_rho(ispin))

         DO i = 1, 3
            CALL pw_pool%give_back_pw(grad_pw(i))
         END DO
      END DO

      IF (ASSOCIATED(vxc_g%pw_grid)) CALL pw_pool%give_back_pw(vxc_g)
      IF (ASSOCIATED(tmp_g%pw_grid)) CALL pw_pool%give_back_pw(tmp_g)

   END SUBROUTINE build_vxc_from_feature_grads

! **************************************************************************************************
!> \brief Print optional diagnostics for the CP2K-native SKALA GPW feature block.
!> \param features ...
!> \param print_active ...
! **************************************************************************************************
   SUBROUTINE print_native_grid_diagnostics(features, print_active)
      TYPE(skala_gpw_feature_type), INTENT(IN)           :: features
      LOGICAL, INTENT(IN)                                :: print_active

      INTEGER                                            :: atom_rows_max, atom_rows_min, &
                                                            chunk_rows_max, chunk_rows_min, iw
      REAL(KIND=dp)                                      :: chunk_imbalance

      IF (.NOT. print_active) RETURN

      iw = cp_logger_get_default_io_unit()
      IF (iw <= 0) RETURN
      WRITE (UNIT=iw, FMT="(/,T2,A,1X,ES19.11)") &
         "SKALA_GPW| Native grid feature electrons", features%electron_count
      WRITE (UNIT=iw, FMT="(T2,A,1X,ES19.11)") &
         "SKALA_GPW| Native grid feature spin moment", features%spin_moment
      WRITE (UNIT=iw, FMT="(T2,A,1X,ES19.11)") &
         "SKALA_GPW| Native grid feature kinetic integral", features%kinetic_integral
      WRITE (UNIT=iw, FMT="(T2,A,1X,ES19.11)") &
         "SKALA_GPW| Native grid feature weight sum", features%grid_weight_sum
      IF (ALLOCATED(features%atomic_grid_sizes)) THEN
         atom_rows_min = INT(MINVAL(features%atomic_grid_sizes))
         atom_rows_max = INT(MAXVAL(features%atomic_grid_sizes))
         WRITE (UNIT=iw, FMT="(T2,A,1X,I0,1X,A,1X,I0,1X,A,1X,I0)") &
            "SKALA_GPW| Native grid atom row range", atom_rows_min, "to", &
            atom_rows_max, "sum", INT(SUM(features%atomic_grid_sizes))
      END IF
      IF (features%uses_atom_chunks) THEN
         WRITE (UNIT=iw, FMT="(T2,A,1X,I0,1X,A,1X,I0)") &
            "SKALA_GPW| Native grid atom chunk rows", features%chunk_feature_count, &
            "of", features%nflat
         IF (ALLOCATED(features%chunk_grad_counts)) THEN
            chunk_rows_min = MINVAL(features%chunk_grad_counts)/ngrad_per_point
            chunk_rows_max = MAXVAL(features%chunk_grad_counts)/ngrad_per_point
            chunk_imbalance = REAL(chunk_rows_max, KIND=dp)/REAL(MAX(1, chunk_rows_min), KIND=dp)
            WRITE (UNIT=iw, FMT="(T2,A,1X,I0,1X,A,1X,I0,1X,A,1X,ES12.5)") &
               "SKALA_GPW| Native grid atom chunk row range", chunk_rows_min, &
               "to", chunk_rows_max, "imbalance", chunk_imbalance
         END IF
      END IF

   END SUBROUTINE print_native_grid_diagnostics

! **************************************************************************************************
!> \brief Resolve the GPU/CUDA execution mode for the SKALA_NATIVE path.
!> \param xc_section ...
!> \return true when Torch should run on CUDA
! **************************************************************************************************
   FUNCTION skala_execution_use_cuda(xc_section) RESULT(use_cuda)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: use_cuda

      INTEGER                                            :: gpu_mode
      TYPE(section_vals_type), POINTER                   :: gauxc_section, native_section

      gpu_mode = do_gpu_auto
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, "USE_GPU", i_val=gpu_mode)
      ELSE
         gauxc_section => get_gauxc_section(xc_section)
         IF (ASSOCIATED(gauxc_section)) THEN
            CALL section_vals_val_get(gauxc_section, "USE_GPU", i_val=gpu_mode)
         END IF
      END IF

      SELECT CASE (gpu_mode)
      CASE (do_gpu_auto)
#if defined(__LIBTORCH_CUDA)
         use_cuda = .TRUE.
#else
         use_cuda = .FALSE.
#endif
      CASE (do_gpu_host)
         use_cuda = .FALSE.
      CASE (do_gpu_device)
         use_cuda = .TRUE.
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "Unknown SKALA execution-space value.")
      END SELECT

      IF (use_cuda) THEN
         IF (.NOT. torch_cuda_is_available() .OR. torch_cuda_device_count() <= 0) THEN
            CALL cp_abort(__LOCATION__, &
                          "GPU execution was requested, but no usable CUDA device was "// &
                          "found. Set USE_GPU HOST to force CPU execution.")
         END IF
      END IF

   END FUNCTION skala_execution_use_cuda

! **************************************************************************************************
!> \brief Configure CUDA device selection for the native SKALA GPW Torch path.
!> \param use_cuda ...
!> \param group ...
!> \return selected CUDA device, or -1 when CUDA is disabled
! **************************************************************************************************
   FUNCTION configure_native_grid_cuda(use_cuda, group) RESULT(selected_device)
      LOGICAL, INTENT(IN)                                :: use_cuda
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      INTEGER                                            :: selected_device

      INTEGER                                            :: cuda_device_count, iw, pe
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: selected_devices

      selected_device = -1

      IF (.NOT. use_cuda) RETURN

      IF (.NOT. torch_cuda_is_available()) THEN
         cuda_device_count = 0
      ELSE
         cuda_device_count = torch_cuda_device_count()
      END IF
      IF (cuda_device_count <= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "GPU execution was requested, but no usable CUDA device was "// &
                       "found. Set USE_GPU HOST to force CPU execution.")
      END IF
      IF (offload_get_device_count() > 0) THEN
         selected_device = offload_get_chosen_device()
      ELSE
         selected_device = MOD(group%mepos, cuda_device_count)
      END IF
      IF (selected_device < 0 .OR. selected_device >= cuda_device_count) THEN
         CALL cp_abort(__LOCATION__, &
                       "CP2K selected CUDA device outside the range visible to Torch. "// &
                       "Check CUDA_VISIBLE_DEVICES and the offload device selection.")
      END IF

      ALLOCATE (selected_devices(group%num_pe))
      CALL group%allgather(selected_device, selected_devices)

      IF (group%mepos /= 0) THEN
         DEALLOCATE (selected_devices)
         RETURN
      END IF
      IF (selected_device == logged_cuda_device .AND. &
          cuda_device_count == logged_cuda_device_count .AND. &
          group%num_pe == logged_cuda_nproc) THEN
         DEALLOCATE (selected_devices)
         RETURN
      END IF

      iw = cp_logger_get_default_io_unit()
      IF (iw <= 0) THEN
         DEALLOCATE (selected_devices)
         RETURN
      END IF
      WRITE (UNIT=iw, FMT="(/,T2,A,1X,I0,1X,A,1X,I0)") &
         "SKALA_GPW| Native grid Torch CUDA device", selected_device, &
         "of", cuda_device_count
      WRITE (UNIT=iw, FMT="(T2,A)", ADVANCE="NO") &
         "SKALA_GPW| Native grid Torch CUDA rank devices"
      DO pe = 1, group%num_pe
         WRITE (UNIT=iw, FMT="(1X,I0,A,I0)", ADVANCE="NO") pe - 1, ":", selected_devices(pe)
      END DO
      WRITE (UNIT=iw, FMT=*)

      logged_cuda_device = selected_device
      logged_cuda_device_count = cuda_device_count
      logged_cuda_nproc = group%num_pe
      DEALLOCATE (selected_devices)

   END FUNCTION configure_native_grid_cuda

! **************************************************************************************************
!> \brief Load and cache the TorchScript SKALA model.
!> \param model_path ...
!> \param cuda_device ...
!> \param xc_section XC settings, including the native model precision.
!> \param higher_derivatives Require a model prepared for second input derivatives.
! **************************************************************************************************
   SUBROUTINE ensure_model_loaded(model_path, cuda_device, xc_section, higher_derivatives)
      CHARACTER(LEN=*), INTENT(IN)                       :: model_path
      INTEGER, INTENT(IN)                                :: cuda_device
      TYPE(section_vals_type), OPTIONAL, POINTER         :: xc_section
      LOGICAL, INTENT(IN), OPTIONAL                      :: higher_derivatives

      INTEGER                                            :: iw
      LOGICAL                                            :: fp64, prepare_derivatives
      TYPE(section_vals_type), POINTER                   :: native_section

      prepare_derivatives = .FALSE.
      IF (PRESENT(higher_derivatives)) prepare_derivatives = higher_derivatives
      fp64 = prepare_derivatives
      IF (PRESENT(xc_section)) THEN
         native_section => get_skala_native_section(xc_section)
         IF (ASSOCIATED(native_section)) THEN
            CALL section_vals_val_get(native_section, "MODEL_FP64", l_val=fp64)
         END IF
      END IF
      fp64 = fp64 .OR. prepare_derivatives

      IF (cached_model_loaded) THEN
         IF (TRIM(cached_model_path) == TRIM(model_path) .AND. &
             cached_model_cuda_device == cuda_device .AND. &
             (cached_model_fp64 .EQV. fp64) .AND. &
             (cached_model_higher_derivatives .EQV. prepare_derivatives)) RETURN
         CALL skala_torch_model_release(cached_model)
         cached_model_loaded = .FALSE.
      END IF

      CALL skala_torch_model_load(cached_model, TRIM(model_path), fp64=fp64, &
                                  higher_derivatives=prepare_derivatives)
      cached_model_path = model_path
      cached_model_cuda_device = cuda_device
      cached_model_higher_derivatives = prepare_derivatives
      cached_model_fp64 = fp64
      cached_model_loaded = .TRUE.

      IF (cuda_device >= 0) THEN
         iw = cp_logger_get_default_io_unit()
         IF (iw > 0) THEN
            WRITE (UNIT=iw, FMT="(T2,A,1X,I0)") &
               "SKALA_GPW| LibTorch CUDA model active on device", cuda_device
         END IF
      END IF

   END SUBROUTINE ensure_model_loaded

! **************************************************************************************************
!> \brief Resolve the SKALA TorchScript model path from the SKALA_NATIVE subsection.
!> \param xc_section ...
!> \param model_path ...
! **************************************************************************************************
   SUBROUTINE get_skala_model_path(xc_section, model_path)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      CHARACTER(LEN=default_path_length), INTENT(OUT)    :: model_path

      CHARACTER(LEN=default_path_length)                 :: model_key
      INTEGER                                            :: env_status
      LOGICAL                                            :: use_cuda
      TYPE(section_vals_type), POINTER                   :: gauxc_section, native_section

      use_cuda = skala_execution_use_cuda(xc_section)
      native_section => get_skala_native_section(xc_section)
      IF (ASSOCIATED(native_section)) THEN
         CALL section_vals_val_get(native_section, "MODEL", c_val=model_path)
      ELSE
         gauxc_section => get_gauxc_section(xc_section)
         IF (.NOT. ASSOCIATED(gauxc_section)) THEN
            CPABORT("Native SKALA GPW requires an XC_FUNCTIONAL%SKALA_NATIVE section")
         END IF
         CALL section_vals_val_get(gauxc_section, "MODEL", c_val=model_path)
      END IF
      model_key = ADJUSTL(model_path)
      CALL uppercase(model_key)
      IF (TRIM(model_key) == "NONE" .OR. TRIM(model_key) == "") THEN
         CPABORT("SKALA requires MODEL SKALA or a TorchScript model path")
      ELSE IF (TRIM(model_key) == "SKALA") THEN
         IF (use_cuda) THEN
            CALL GET_ENVIRONMENT_VARIABLE("SKALA_CUDA_MODEL", model_path, STATUS=env_status)
            IF (env_status /= 0 .OR. LEN_TRIM(model_path) == 0) THEN
               CALL cp_abort(__LOCATION__, &
                             "GPU execution of SKALA requires SKALA_CUDA_MODEL")
            END IF
         ELSE
            CALL GET_ENVIRONMENT_VARIABLE("SKALA_MODEL", model_path, STATUS=env_status)
            IF (env_status /= 0 .OR. LEN_TRIM(model_path) == 0) THEN
               CALL cp_abort(__LOCATION__, &
                             "SKALA requires the SKALA_MODEL environment variable")
            END IF
         END IF
      END IF

   END SUBROUTINE get_skala_model_path

! **************************************************************************************************
!> \brief Release all module-level SKALA/Torch caches.
! **************************************************************************************************
   SUBROUTINE skala_gpw_release_caches()
      IF (cached_model_loaded) THEN
         CALL skala_torch_model_release(cached_model)
         cached_model_loaded = .FALSE.
      END IF
      IF (cached_atom_cuda_tensors_active) THEN
         CALL torch_tensor_release(cached_atom_cuda_tensors%grid_coords_t)
         CALL torch_tensor_release(cached_atom_cuda_tensors%grid_weights_t)
         CALL torch_tensor_release(cached_atom_cuda_tensors%atomic_grid_weights_t)
         CALL torch_tensor_release(cached_atom_cuda_tensors%atomic_coords_t)
         CALL torch_tensor_release(cached_atom_cuda_tensors%density_t)
         CALL torch_tensor_release(cached_atom_cuda_tensors%grad_t)
         CALL torch_tensor_release(cached_atom_cuda_tensors%kin_t)
         cached_atom_cuda_tensors_active = .FALSE.
      END IF
      CALL skala_gpw_features_release_cache()
   END SUBROUTINE skala_gpw_release_caches

! **************************************************************************************************
!> \brief Return the CP2K-native SKALA functional subsection, if present.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION get_skala_native_section(xc_section) RESULT(native_section)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      TYPE(section_vals_type), POINTER                   :: native_section

      INTEGER                                            :: ifun
      TYPE(section_vals_type), POINTER                   :: functionals, xc_fun

      NULLIFY (native_section)
      IF (.NOT. ASSOCIATED(xc_section)) RETURN

      functionals => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
      IF (.NOT. ASSOCIATED(functionals)) RETURN

      ifun = 0
      DO
         ifun = ifun + 1
         xc_fun => section_vals_get_subs_vals2(functionals, i_section=ifun)
         IF (.NOT. ASSOCIATED(xc_fun)) EXIT
         IF (xc_fun%section%name == "SKALA_NATIVE") THEN
            native_section => xc_fun
            EXIT
         END IF
      END DO

   END FUNCTION get_skala_native_section

! **************************************************************************************************
!> \brief Return the first GAUXC functional subsection, if present.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION get_gauxc_section(xc_section) RESULT(gauxc_section)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      TYPE(section_vals_type), POINTER                   :: gauxc_section

      INTEGER                                            :: ifun
      TYPE(section_vals_type), POINTER                   :: functionals, xc_fun

      NULLIFY (gauxc_section)
      IF (.NOT. ASSOCIATED(xc_section)) RETURN

      functionals => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
      IF (.NOT. ASSOCIATED(functionals)) RETURN

      ifun = 0
      DO
         ifun = ifun + 1
         xc_fun => section_vals_get_subs_vals2(functionals, i_section=ifun)
         IF (.NOT. ASSOCIATED(xc_fun)) EXIT
         IF (xc_fun%section%name == "GAUXC") THEN
            gauxc_section => xc_fun
            EXIT
         END IF
      END DO

   END FUNCTION get_gauxc_section

END MODULE skala_gpw_functional
