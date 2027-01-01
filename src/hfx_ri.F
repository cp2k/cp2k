!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief RI-methods for HFX
! **************************************************************************************************

MODULE hfx_ri

   USE OMP_LIB,                         ONLY: omp_get_num_threads,&
                                              omp_get_thread_num
   USE arnoldi_api,                     ONLY: arnoldi_extremal
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_complete_redistribute, dbcsr_copy, dbcsr_create, dbcsr_desymmetrize, &
        dbcsr_distribution_get, dbcsr_distribution_release, dbcsr_distribution_type, dbcsr_filter, &
        dbcsr_get_info, dbcsr_get_num_blocks, dbcsr_multiply, dbcsr_p_type, dbcsr_release, &
        dbcsr_scale, dbcsr_type, dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, &
        dbcsr_type_symmetric
   USE cp_dbcsr_cholesky,               ONLY: cp_dbcsr_cholesky_decompose,&
                                              cp_dbcsr_cholesky_invert
   USE cp_dbcsr_contrib,                ONLY: dbcsr_add_on_diag,&
                                              dbcsr_dot,&
                                              dbcsr_frobenius_norm
   USE cp_dbcsr_diag,                   ONLY: cp_dbcsr_power
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              cp_dbcsr_dist2d_to_dist,&
                                              cp_dbcsr_m_by_n_from_row_template,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type,&
                                              cp_fm_write_unformatted
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE dbt_api,                         ONLY: &
        dbt_batched_contract_finalize, dbt_batched_contract_init, dbt_clear, dbt_contract, &
        dbt_copy, dbt_copy_matrix_to_tensor, dbt_copy_tensor_to_matrix, dbt_create, &
        dbt_default_distvec, dbt_destroy, dbt_distribution_destroy, dbt_distribution_new, &
        dbt_distribution_type, dbt_filter, dbt_get_block, dbt_get_info, dbt_get_num_blocks_total, &
        dbt_iterator_blocks_left, dbt_iterator_next_block, dbt_iterator_start, dbt_iterator_stop, &
        dbt_iterator_type, dbt_mp_environ_pgrid, dbt_nd_mp_comm, dbt_pgrid_create, &
        dbt_pgrid_destroy, dbt_pgrid_type, dbt_put_block, dbt_reserve_blocks, dbt_scale, dbt_type
   USE distribution_2d_types,           ONLY: distribution_2d_type
   USE hfx_types,                       ONLY: alloc_containers,&
                                              block_ind_type,&
                                              dealloc_containers,&
                                              hfx_compression_type,&
                                              hfx_ri_init,&
                                              hfx_ri_release,&
                                              hfx_ri_type
   USE input_constants,                 ONLY: hfx_ri_do_2c_cholesky,&
                                              hfx_ri_do_2c_diag,&
                                              hfx_ri_do_2c_iter
   USE input_cp2k_hfx,                  ONLY: ri_mo,&
                                              ri_pmat
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE iterate_matrix,                  ONLY: invert_hotelling,&
                                              matrix_sqrt_newton_schulz
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              int_8
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_cart_type,&
                                              mp_comm_type,&
                                              mp_para_env_type
   USE orbital_pointers,                ONLY: nso
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_mo_types,                     ONLY: has_uniform_occupation,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type,&
                                              release_neighbor_list_sets
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_tensors,                      ONLY: &
        build_2c_derivatives, build_2c_integrals, build_2c_neighbor_lists, build_3c_derivatives, &
        build_3c_integrals, build_3c_neighbor_lists, calc_2c_virial, calc_3c_virial, &
        compress_tensor, decompress_tensor, get_tensor_occupancy, neighbor_list_3c_destroy
   USE qs_tensors_types,                ONLY: create_2c_tensor,&
                                              create_3c_tensor,&
                                              create_tensor_batches,&
                                              distribution_3d_create,&
                                              distribution_3d_type,&
                                              neighbor_list_3c_type,&
                                              split_block_sizes
   USE qs_upf_inverse_hfx,              ONLY: qs_upf_inverse_hfx_lattice_centers,&
                                              qs_upf_inverse_hfx_lattice_tensor
   USE qs_upf_inverse_lattice,          ONLY: qs_upf_inverse_lattice_prepare
   USE qs_upf_inverse_ri,               ONLY: qs_upf_inverse_ri_forces,&
                                              qs_upf_inverse_ri_integrals
   USE qs_upf_inverse_types,            ONLY: qs_upf_exchange_ao,&
                                              qs_upf_inverse_scf_type,&
                                              qs_upf_inverse_type
   USE string_utilities,                ONLY: uppercase
   USE uspp_augmentation,               ONLY: uspp_augmentation_type
   USE util,                            ONLY: sort
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

!$ USE OMP_LIB, ONLY: omp_get_num_threads

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: hfx_ri_upf_state
   PUBLIC :: hfx_ri_update_ks, hfx_ri_update_forces, get_force_from_3c_trace, get_2c_der_force, &
             get_idx_to_atom, print_ri_hfx, hfx_ri_pre_scf_calc_tensors, check_inverse

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri'
CONTAINS

! **************************************************************************************************
!> \brief Switches the RI_FLAVOR from MO to RHO or vice-versa
!> \param ri_data ...
!> \param qs_env ...
!> \note As a side product, the ri_data is mostly reinitialized and the integrals recomputed
! **************************************************************************************************
   SUBROUTINE switch_ri_flavor(ri_data, qs_env)
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'switch_ri_flavor'

      INTEGER                                            :: handle, n_mem, new_flavor
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      NULLIFY (qs_kind_set, particle_set, atomic_kind_set, para_env, dft_control)

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env, dft_control=dft_control, atomic_kind_set=atomic_kind_set, &
                      particle_set=particle_set, qs_kind_set=qs_kind_set)

      CALL hfx_ri_release(ri_data, write_stats=.FALSE.)

      IF (ri_data%flavor == ri_pmat) THEN
         new_flavor = ri_mo
      ELSE
         new_flavor = ri_pmat
      END IF
      ri_data%flavor = new_flavor

      n_mem = ri_data%n_mem_input
      ri_data%n_mem_input = ri_data%n_mem_flavor_switch
      ri_data%n_mem_flavor_switch = n_mem

      CALL hfx_ri_init(ri_data, qs_kind_set, particle_set, atomic_kind_set, para_env)

      !Need to recalculate the integrals in the new flavor
      !TODO: should we backup the integrals and symmetrize/desymmetrize them instead of recomputing ?!?
      !      that only makes sense if actual integral calculation is not negligible
      IF (ri_data%flavor == ri_pmat) THEN
         CALL hfx_ri_pre_scf_Pmat(qs_env, ri_data)
      ELSE
         CALL hfx_ri_pre_scf_mo(qs_env, ri_data, dft_control%nspins)
      END IF

      IF (ri_data%unit_nr > 0) THEN
         IF (ri_data%flavor == ri_pmat) THEN
            WRITE (ri_data%unit_nr, '(T2,A)') "HFX_RI_INFO| temporarily switched to RI_FLAVOR RHO"
         ELSE
            WRITE (ri_data%unit_nr, '(T2,A)') "HFX_RI_INFO| temporarily switched to RI_FLAVOR MO"
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE switch_ri_flavor

! **************************************************************************************************
!> \brief Pre-SCF steps in MO flavor of RI HFX
!>
!> Calculate 2-center & 3-center integrals (see hfx_ri_pre_scf_calc_tensors) and contract
!> K(P, S) = sum_R K_2(P, R)^{-1} K_1(R, S)^{1/2}
!> B(mu, lambda, R) = sum_P int_3c(mu, lambda, P) K(P, R)
!> \param qs_env ...
!> \param ri_data ...
!> \param nspins ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_pre_scf_mo(qs_env, ri_data, nspins)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      INTEGER, INTENT(IN)                                :: nspins

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'hfx_ri_pre_scf_mo'

      INTEGER                                            :: handle, handle2, ispin, n_dependent, &
                                                            unit_nr, unit_nr_dbcsr
      REAL(KIND=dp)                                      :: threshold
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(dbcsr_type), DIMENSION(1) :: dbcsr_work_1, dbcsr_work_2, t_2c_int_mat, t_2c_op_pot, &
         t_2c_op_pot_sqrt, t_2c_op_pot_sqrt_inv, t_2c_op_RI, t_2c_op_RI_inv
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:)          :: t_2c_int, t_2c_work
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_int
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      unit_nr_dbcsr = ri_data%unit_nr_dbcsr
      unit_nr = ri_data%unit_nr

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)

      CALL timeset(routineN//"_int", handle2)

      ALLOCATE (t_2c_int(1), t_2c_work(1), t_3c_int(1, 1))
      CALL hfx_ri_pre_scf_calc_tensors(qs_env, ri_data, t_2c_op_RI, t_2c_op_pot, t_3c_int)

      CALL timestop(handle2)

      CALL timeset(routineN//"_2c", handle2)
      IF (.NOT. ri_data%same_op) THEN
         SELECT CASE (ri_data%t2c_method)
         CASE (hfx_ri_do_2c_iter)
            CALL dbcsr_create(t_2c_op_RI_inv(1), template=t_2c_op_RI(1), matrix_type=dbcsr_type_no_symmetry)
            threshold = MAX(ri_data%filter_eps, 1.0e-12_dp)
            CALL invert_hotelling(t_2c_op_RI_inv(1), t_2c_op_RI(1), threshold=threshold, silent=.FALSE.)
         CASE (hfx_ri_do_2c_cholesky)
            CALL dbcsr_copy(t_2c_op_RI_inv(1), t_2c_op_RI(1))
            CALL cp_dbcsr_cholesky_decompose(t_2c_op_RI_inv(1), para_env=para_env, blacs_env=blacs_env)
            CALL cp_dbcsr_cholesky_invert(t_2c_op_RI_inv(1), para_env=para_env, blacs_env=blacs_env, uplo_to_full=.TRUE.)
         CASE (hfx_ri_do_2c_diag)
            CALL dbcsr_copy(t_2c_op_RI_inv(1), t_2c_op_RI(1))
            CALL cp_dbcsr_power(t_2c_op_RI_inv(1), -1.0_dp, ri_data%eps_eigval, n_dependent, &
                                para_env, blacs_env, verbose=ri_data%unit_nr_dbcsr > 0)
         END SELECT

         IF (ri_data%check_2c_inv) THEN
            CALL check_inverse(t_2c_op_RI_inv(1), t_2c_op_RI(1), unit_nr=unit_nr)
         END IF

         CALL dbcsr_release(t_2c_op_RI(1))

         SELECT CASE (ri_data%t2c_method)
         CASE (hfx_ri_do_2c_iter)
            CALL dbcsr_create(t_2c_op_pot_sqrt(1), template=t_2c_op_pot(1), matrix_type=dbcsr_type_symmetric)
            CALL dbcsr_create(t_2c_op_pot_sqrt_inv(1), template=t_2c_op_pot(1), matrix_type=dbcsr_type_symmetric)
            CALL matrix_sqrt_newton_schulz(t_2c_op_pot_sqrt(1), t_2c_op_pot_sqrt_inv(1), t_2c_op_pot(1), &
                                           ri_data%filter_eps, ri_data%t2c_sqrt_order, ri_data%eps_lanczos, &
                                           ri_data%max_iter_lanczos)

            CALL dbcsr_release(t_2c_op_pot_sqrt_inv(1))
         CASE (hfx_ri_do_2c_diag, hfx_ri_do_2c_cholesky)
            CALL dbcsr_copy(t_2c_op_pot_sqrt(1), t_2c_op_pot(1))
            CALL cp_dbcsr_power(t_2c_op_pot_sqrt(1), 0.5_dp, ri_data%eps_eigval, n_dependent, &
                                para_env, blacs_env, verbose=ri_data%unit_nr_dbcsr > 0)
         END SELECT

         !We need S^-1 and (P|Q) for the forces.
         CALL dbt_create(t_2c_op_RI_inv(1), t_2c_work(1))
         CALL dbt_copy_matrix_to_tensor(t_2c_op_RI_inv(1), t_2c_work(1))
         CALL dbt_copy(t_2c_work(1), ri_data%t_2c_inv(1, 1), move_data=.TRUE.)
         CALL dbt_destroy(t_2c_work(1))
         CALL dbt_filter(ri_data%t_2c_inv(1, 1), ri_data%filter_eps)

         CALL dbt_create(t_2c_op_pot(1), t_2c_work(1))
         CALL dbt_copy_matrix_to_tensor(t_2c_op_pot(1), t_2c_work(1))
         CALL dbt_copy(t_2c_work(1), ri_data%t_2c_pot(1, 1), move_data=.TRUE.)
         CALL dbt_destroy(t_2c_work(1))
         CALL dbt_filter(ri_data%t_2c_pot(1, 1), ri_data%filter_eps)

         IF (ri_data%check_2c_inv) THEN
            CALL check_sqrt(t_2c_op_pot(1), matrix_sqrt=t_2c_op_pot_sqrt(1), unit_nr=unit_nr)
         END IF
         CALL dbcsr_create(t_2c_int_mat(1), template=t_2c_op_pot(1), matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_multiply("N", "N", 1.0_dp, t_2c_op_RI_inv(1), t_2c_op_pot_sqrt(1), &
                             0.0_dp, t_2c_int_mat(1), filter_eps=ri_data%filter_eps)
         CALL dbcsr_release(t_2c_op_RI_inv(1))
         CALL dbcsr_release(t_2c_op_pot_sqrt(1))
      ELSE
         SELECT CASE (ri_data%t2c_method)
         CASE (hfx_ri_do_2c_iter)
            CALL dbcsr_create(t_2c_int_mat(1), template=t_2c_op_pot(1), matrix_type=dbcsr_type_symmetric)
            CALL dbcsr_create(t_2c_op_pot_sqrt(1), template=t_2c_op_pot(1), matrix_type=dbcsr_type_symmetric)
            CALL matrix_sqrt_newton_schulz(t_2c_op_pot_sqrt(1), t_2c_int_mat(1), t_2c_op_pot(1), &
                                           ri_data%filter_eps, ri_data%t2c_sqrt_order, ri_data%eps_lanczos, &
                                           ri_data%max_iter_lanczos)
            CALL dbcsr_release(t_2c_op_pot_sqrt(1))
         CASE (hfx_ri_do_2c_diag, hfx_ri_do_2c_cholesky)
            CALL dbcsr_copy(t_2c_int_mat(1), t_2c_op_pot(1))
            CALL cp_dbcsr_power(t_2c_int_mat(1), -0.5_dp, ri_data%eps_eigval, n_dependent, &
                                para_env, blacs_env, verbose=ri_data%unit_nr_dbcsr > 0)
         END SELECT
         IF (ri_data%check_2c_inv) THEN
            CALL check_sqrt(t_2c_op_pot(1), matrix_sqrt_inv=t_2c_int_mat(1), unit_nr=unit_nr)
         END IF

         !We need (P|Q)^-1 for the forces
         CALL dbcsr_copy(dbcsr_work_1(1), t_2c_int_mat(1))
         CALL dbcsr_create(dbcsr_work_2(1), template=t_2c_int_mat(1))
         CALL dbcsr_multiply("N", "N", 1.0_dp, dbcsr_work_1(1), t_2c_int_mat(1), 0.0_dp, dbcsr_work_2(1))
         CALL dbcsr_release(dbcsr_work_1(1))
         CALL dbt_create(dbcsr_work_2(1), t_2c_work(1))
         CALL dbt_copy_matrix_to_tensor(dbcsr_work_2(1), t_2c_work(1))
         CALL dbcsr_release(dbcsr_work_2(1))
         CALL dbt_copy(t_2c_work(1), ri_data%t_2c_inv(1, 1), move_data=.TRUE.)
         CALL dbt_destroy(t_2c_work(1))
         CALL dbt_filter(ri_data%t_2c_inv(1, 1), ri_data%filter_eps)
      END IF

      CALL dbcsr_release(t_2c_op_pot(1))

      CALL dbt_create(t_2c_int_mat(1), t_2c_int(1), name="(RI|RI)")
      CALL dbt_copy_matrix_to_tensor(t_2c_int_mat(1), t_2c_int(1))
      CALL dbcsr_release(t_2c_int_mat(1))
      DO ispin = 1, nspins
         CALL dbt_copy(t_2c_int(1), ri_data%t_2c_int(ispin, 1))
      END DO
      CALL dbt_destroy(t_2c_int(1))
      CALL timestop(handle2)

      CALL timeset(routineN//"_3c", handle2)
      CALL dbt_copy(t_3c_int(1, 1), ri_data%t_3c_int_ctr_1(1, 1), order=[2, 1, 3], move_data=.TRUE.)
      CALL dbt_filter(ri_data%t_3c_int_ctr_1(1, 1), ri_data%filter_eps)
      CALL dbt_copy(ri_data%t_3c_int_ctr_1(1, 1), ri_data%t_3c_int_ctr_2(1, 1))
      CALL dbt_destroy(t_3c_int(1, 1))
      CALL timestop(handle2)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_pre_scf_mo

! **************************************************************************************************
!> \brief ...
!> \param matrix_1 ...
!> \param matrix_2 ...
!> \param name ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE check_inverse(matrix_1, matrix_2, name, unit_nr)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_1, matrix_2
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: name
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=default_string_length)               :: name_prv
      REAL(KIND=dp)                                      :: error, frob_matrix, frob_matrix_base
      TYPE(dbcsr_type)                                   :: matrix_tmp

      IF (PRESENT(name)) THEN
         name_prv = name
      ELSE
         CALL dbcsr_get_info(matrix_1, name=name_prv)
      END IF

      CALL dbcsr_create(matrix_tmp, template=matrix_1)
      CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_1, matrix_2, &
                          0.0_dp, matrix_tmp)
      frob_matrix_base = dbcsr_frobenius_norm(matrix_tmp)
      CALL dbcsr_add_on_diag(matrix_tmp, -1.0_dp)
      frob_matrix = dbcsr_frobenius_norm(matrix_tmp)
      error = frob_matrix/frob_matrix_base
      IF (unit_nr > 0) THEN
         WRITE (UNIT=unit_nr, FMT="(T3,A,A,A,T73,ES8.1)") &
            "HFX_RI_INFO| Error for INV(", TRIM(name_prv), "):", error
      END IF

      CALL dbcsr_release(matrix_tmp)
   END SUBROUTINE check_inverse

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param matrix_sqrt ...
!> \param matrix_sqrt_inv ...
!> \param name ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE check_sqrt(matrix, matrix_sqrt, matrix_sqrt_inv, name, unit_nr)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      TYPE(dbcsr_type), INTENT(IN), OPTIONAL             :: matrix_sqrt, matrix_sqrt_inv
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: name
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=default_string_length)               :: name_prv
      REAL(KIND=dp)                                      :: frob_matrix
      TYPE(dbcsr_type)                                   :: matrix_copy, matrix_tmp

      IF (PRESENT(name)) THEN
         name_prv = name
      ELSE
         CALL dbcsr_get_info(matrix, name=name_prv)
      END IF
      IF (PRESENT(matrix_sqrt)) THEN
         CALL dbcsr_create(matrix_tmp, template=matrix)
         CALL dbcsr_copy(matrix_copy, matrix_sqrt)
         CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_sqrt, matrix_copy, &
                             0.0_dp, matrix_tmp)
         CALL dbcsr_add(matrix_tmp, matrix, 1.0_dp, -1.0_dp)
         frob_matrix = dbcsr_frobenius_norm(matrix_tmp)
         IF (unit_nr > 0) THEN
            WRITE (UNIT=unit_nr, FMT="(T3,A,A,A,T73,ES8.1)") &
               "HFX_RI_INFO| Error for SQRT(", TRIM(name_prv), "):", frob_matrix
         END IF
         CALL dbcsr_release(matrix_tmp)
         CALL dbcsr_release(matrix_copy)
      END IF

      IF (PRESENT(matrix_sqrt_inv)) THEN
         CALL dbcsr_create(matrix_tmp, template=matrix)
         CALL dbcsr_copy(matrix_copy, matrix_sqrt_inv)
         CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_sqrt_inv, matrix_copy, &
                             0.0_dp, matrix_tmp)
         CALL check_inverse(matrix_tmp, matrix, name="SQRT("//TRIM(name_prv)//")", unit_nr=unit_nr)
         CALL dbcsr_release(matrix_tmp)
         CALL dbcsr_release(matrix_copy)
      END IF

   END SUBROUTINE check_sqrt

! **************************************************************************************************
!> \brief Calculate 2-center and 3-center integrals
!>
!> 2c: K_1(P, R) = (P|v1|R) and K_2(P, R) = (P|v2|R)
!> 3c: int_3c(mu, lambda, P) = (mu lambda |v2| P)
!> v_1 is HF operator, v_2 is RI metric
!> \param qs_env ...
!> \param ri_data ...
!> \param t_2c_int_RI K_2(P, R) note: even with k-point, only need on central cell
!> \param t_2c_int_pot K_1(P, R)
!> \param t_3c_int int_3c(mu, lambda, P)
!> \param do_kpoints ...
!> \notes the integral tensor arrays are already allocated on entry
! **************************************************************************************************
   SUBROUTINE hfx_ri_pre_scf_calc_tensors(qs_env, ri_data, t_2c_int_RI, t_2c_int_pot, t_3c_int, do_kpoints)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(dbcsr_type), DIMENSION(:), INTENT(OUT)        :: t_2c_int_RI, t_2c_int_pot
      TYPE(dbt_type), DIMENSION(:, :)                    :: t_3c_int
      LOGICAL, INTENT(IN), OPTIONAL                      :: do_kpoints

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_pre_scf_calc_tensors'

      CHARACTER                                          :: symm
      INTEGER                                            :: handle, i_img, i_mem, ibasis, j_img, &
                                                            n_mem, natom, nblks, nimg, nkind, &
                                                            nthreads
      INTEGER(int_8)                                     :: nze
      INTEGER, ALLOCATABLE, DIMENSION(:) :: dist_AO_1, dist_AO_2, dist_RI, dist_RI_ext, &
         ends_array_mc_block_int, ends_array_mc_int, sizes_AO, sizes_RI, sizes_RI_ext, &
         sizes_RI_ext_split, starts_array_mc_block_int, starts_array_mc_int
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_bsize, row_bsize
      INTEGER, DIMENSION(3)                              :: pcoord, pdims
      LOGICAL                                            :: converged, do_kpoints_prv, &
                                                            inverse_transition
      REAL(dp)                                           :: max_ev, min_ev, occ, RI_range
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_distribution_type)                      :: dbcsr_dist
      TYPE(dbt_distribution_type)                        :: t_dist
      TYPE(dbt_pgrid_type)                               :: pgrid
      TYPE(dbt_type)                                     :: t_3c_tmp
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_int_batched
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(distribution_2d_type), POINTER                :: dist_2d
      TYPE(distribution_3d_type)                         :: dist_3d
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:), TARGET                            :: basis_set_AO, basis_set_RI
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis, ri_basis
      TYPE(mp_cart_type)                                 :: mp_comm_t3c
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_3c_type)                        :: nl_3c
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl_2c_pot, nl_2c_RI
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_upf_inverse_scf_type), POINTER             :: inverse

      CALL timeset(routineN, handle)
      NULLIFY (col_bsize, row_bsize, dist_2d, nl_2c_pot, nl_2c_RI, &
               particle_set, qs_kind_set, ks_env, para_env)

      CALL get_qs_env(qs_env, natom=natom, nkind=nkind, qs_kind_set=qs_kind_set, particle_set=particle_set, &
                      distribution_2d=dist_2d, ks_env=ks_env, dft_control=dft_control, para_env=para_env)

      RI_range = 0.0_dp
      do_kpoints_prv = .FALSE.
      IF (PRESENT(do_kpoints)) do_kpoints_prv = do_kpoints
      nimg = 1
      IF (do_kpoints_prv) THEN
         nimg = ri_data%nimg
         RI_range = ri_data%kp_RI_range
      END IF
      inverse_transition = .FALSE.
      IF (do_kpoints_prv) inverse_transition = hfx_ri_upf_state(qs_env, inverse)

      ALLOCATE (sizes_RI(natom), sizes_AO(natom))
      ALLOCATE (basis_set_RI(nkind), basis_set_AO(nkind))
      CALL basis_set_list_setup(basis_set_RI, ri_data%ri_basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=sizes_RI, basis=basis_set_RI)
      CALL basis_set_list_setup(basis_set_AO, ri_data%orb_basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=sizes_AO, basis=basis_set_AO)

      DO ibasis = 1, SIZE(basis_set_AO)
         orb_basis => basis_set_AO(ibasis)%gto_basis_set
         ri_basis => basis_set_RI(ibasis)%gto_basis_set
         ! interaction radii should be based on eps_pgf_orb controlled in RI section
         ! (since hartree-fock needs very tight eps_pgf_orb for Kohn-Sham/Fock matrix but eps_pgf_orb
         ! can be much looser in RI HFX since no systematic error is introduced with tensor sparsity)
         CALL init_interaction_radii_orb_basis(orb_basis, ri_data%eps_pgf_orb)
         CALL init_interaction_radii_orb_basis(ri_basis, ri_data%eps_pgf_orb)
      END DO

      n_mem = ri_data%n_mem
      CALL create_tensor_batches(sizes_RI, n_mem, starts_array_mc_int, ends_array_mc_int, &
                                 starts_array_mc_block_int, ends_array_mc_block_int)

      DEALLOCATE (starts_array_mc_int, ends_array_mc_int)

      !We separate the K-points and standard 3c integrals, because handle quite differently
      IF (.NOT. do_kpoints_prv) THEN

         nthreads = 1
!$       nthreads = omp_get_num_threads()
         pdims = 0
         CALL dbt_pgrid_create(para_env, pdims, pgrid, tensor_dims=[MAX(1, natom/(n_mem*nthreads)), natom, natom])

         ALLOCATE (t_3c_int_batched(1, 1))
         CALL create_3c_tensor(t_3c_int_batched(1, 1), dist_RI, dist_AO_1, dist_AO_2, pgrid, &
                               sizes_RI, sizes_AO, sizes_AO, map1=[1], map2=[2, 3], &
                               name="(RI | AO AO)")

         CALL get_qs_env(qs_env, nkind=nkind, particle_set=particle_set, atomic_kind_set=atomic_kind_set)
         CALL dbt_mp_environ_pgrid(pgrid, pdims, pcoord)
         CALL mp_comm_t3c%create(pgrid%mp_comm_2d, 3, pdims)
         CALL distribution_3d_create(dist_3d, dist_RI, dist_AO_1, dist_AO_2, &
                                     nkind, particle_set, mp_comm_t3c, own_comm=.TRUE.)
         DEALLOCATE (dist_RI, dist_AO_1, dist_AO_2)

         CALL create_3c_tensor(t_3c_int(1, 1), dist_RI, dist_AO_1, dist_AO_2, ri_data%pgrid, &
                               ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                               map1=[1], map2=[2, 3], &
                               name="O (RI AO | AO)")

         CALL build_3c_neighbor_lists(nl_3c, basis_set_RI, basis_set_AO, basis_set_AO, dist_3d, ri_data%ri_metric, &
                                      "HFX_3c_nl", qs_env, op_pos=1, sym_jk=.TRUE., own_dist=.TRUE.)

         DO i_mem = 1, n_mem
            CALL build_3c_integrals(t_3c_int_batched, ri_data%filter_eps/2, qs_env, nl_3c, &
                                    basis_set_RI, basis_set_AO, basis_set_AO, &
                                    ri_data%ri_metric, int_eps=ri_data%eps_schwarz, op_pos=1, &
                                    desymmetrize=.FALSE., &
                                    bounds_i=[starts_array_mc_block_int(i_mem), ends_array_mc_block_int(i_mem)])
            CALL dbt_copy(t_3c_int_batched(1, 1), t_3c_int(1, 1), summation=.TRUE., move_data=.TRUE.)
            CALL dbt_filter(t_3c_int(1, 1), ri_data%filter_eps/2)
         END DO

         CALL dbt_destroy(t_3c_int_batched(1, 1))

         CALL neighbor_list_3c_destroy(nl_3c)

         CALL dbt_create(t_3c_int(1, 1), t_3c_tmp)

         IF (ri_data%flavor == ri_pmat) THEN ! desymmetrize
            ! desymmetrize
            CALL dbt_copy(t_3c_int(1, 1), t_3c_tmp)
            CALL dbt_copy(t_3c_tmp, t_3c_int(1, 1), order=[1, 3, 2], summation=.TRUE., move_data=.TRUE.)

            CALL get_ks_env(ks_env, upf_inverse=inverse)
            IF (ASSOCIATED(inverse)) THEN
               CALL qs_upf_inverse_ri_integrals(inverse, qs_kind_set, basis_set_RI, particle_set, t_3c_int(1, 1), ri_data%ri_metric)
            END IF

            ! For RI-RHO filter_eps_storage is reserved for screening tensor contracted with RI-metric
            ! with RI metric but not to bare integral tensor
            CALL dbt_filter(t_3c_int(1, 1), ri_data%filter_eps)
         ELSE
            CALL dbt_filter(t_3c_int(1, 1), ri_data%filter_eps_storage/2)
         END IF

         CALL dbt_destroy(t_3c_tmp)

      ELSE !do_kpoints

         nthreads = 1
!$       nthreads = omp_get_num_threads()
         pdims = 0
         CALL dbt_pgrid_create(para_env, pdims, pgrid, tensor_dims=[natom, natom, MAX(1, natom/(n_mem*nthreads))])

         !In k-points HFX, we stack all images along the RI direction in the same tensors, in order
         !to avoid storing nimg x ncell_RI different tensors (very memory intensive)
         nblks = SIZE(ri_data%bsizes_RI_split)
         ALLOCATE (sizes_RI_ext(natom*ri_data%ncell_RI), sizes_RI_ext_split(nblks*ri_data%ncell_RI))
         DO i_img = 1, ri_data%ncell_RI
            sizes_RI_ext((i_img - 1)*natom + 1:i_img*natom) = sizes_RI(:)
            sizes_RI_ext_split((i_img - 1)*nblks + 1:i_img*nblks) = ri_data%bsizes_RI_split(:)
         END DO

         CALL create_3c_tensor(t_3c_tmp, dist_AO_1, dist_AO_2, dist_RI, &
                               pgrid, sizes_AO, sizes_AO, sizes_RI, map1=[1, 2], map2=[3], &
                               name="(AO AO | RI)")
         CALL dbt_destroy(t_3c_tmp)

         !For the integrals to work, the distribution along the RI direction must be repeated
         ALLOCATE (dist_RI_ext(natom*ri_data%ncell_RI))
         DO i_img = 1, ri_data%ncell_RI
            dist_RI_ext((i_img - 1)*natom + 1:i_img*natom) = dist_RI(:)
         END DO

         ALLOCATE (t_3c_int_batched(nimg, 1))
         CALL dbt_distribution_new(t_dist, pgrid, dist_AO_1, dist_AO_2, dist_RI_ext)
         CALL dbt_create(t_3c_int_batched(1, 1), "KP_3c_ints", t_dist, [1, 2], [3], &
                         sizes_AO, sizes_AO, sizes_RI_ext)
         DO i_img = 2, nimg
            CALL dbt_create(t_3c_int_batched(1, 1), t_3c_int_batched(i_img, 1))
         END DO
         CALL dbt_distribution_destroy(t_dist)

         CALL get_qs_env(qs_env, nkind=nkind, particle_set=particle_set, atomic_kind_set=atomic_kind_set)
         CALL dbt_mp_environ_pgrid(pgrid, pdims, pcoord)
         CALL mp_comm_t3c%create(pgrid%mp_comm_2d, 3, pdims)
         CALL distribution_3d_create(dist_3d, dist_AO_1, dist_AO_2, dist_RI, &
                                     nkind, particle_set, mp_comm_t3c, own_comm=.TRUE.)
         DEALLOCATE (dist_RI, dist_AO_1, dist_AO_2)

         ! create 3c tensor for storage of ints
         IF (inverse_transition) THEN
            ! The AO pair spans at most 2*RI_range and the auxiliary site
            ! is within RI_range of its first AO center.
            CALL build_3c_neighbor_lists(nl_3c, basis_set_AO, basis_set_AO, basis_set_RI, dist_3d, &
                                         ri_data%ri_metric, "HFX_3c_nl", qs_env, op_pos=2, sym_ij=.FALSE., &
                                         own_dist=.TRUE., max_jk_distance=3.0_dp*RI_range)
         ELSE
            CALL build_3c_neighbor_lists(nl_3c, basis_set_AO, basis_set_AO, basis_set_RI, dist_3d, ri_data%ri_metric, &
                                         "HFX_3c_nl", qs_env, op_pos=2, sym_ij=.FALSE., own_dist=.TRUE.)
         END IF

         CALL create_3c_tensor(t_3c_int(1, 1), dist_RI, dist_AO_1, dist_AO_2, ri_data%pgrid, &
                               sizes_RI_ext_split, ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                               map1=[1], map2=[2, 3], &
                               name="O (RI AO | AO)")
         DO j_img = 2, nimg
            CALL dbt_create(t_3c_int(1, 1), t_3c_int(1, j_img))
         END DO

         CALL dbt_create(t_3c_int(1, 1), t_3c_tmp)
         DO i_mem = 1, n_mem
            CALL build_3c_integrals(t_3c_int_batched, ri_data%filter_eps, qs_env, nl_3c, &
                                    basis_set_AO, basis_set_AO, basis_set_RI, &
                                    ri_data%ri_metric, int_eps=ri_data%eps_schwarz, op_pos=2, &
                                    desymmetrize=.FALSE., do_kpoints=.TRUE., do_hfx_kpoints=.TRUE., &
                                    bounds_k=[starts_array_mc_block_int(i_mem), ends_array_mc_block_int(i_mem)], &
                                    RI_range=RI_range, img_to_RI_cell=ri_data%img_to_RI_cell)

            DO i_img = 1, nimg
               !we start with (mu^0 sigma^i | P^j) and finish with (P^i | mu^0 sigma^j)
               CALL get_tensor_occupancy(t_3c_int_batched(i_img, 1), nze, occ)
               IF (nze > 0) THEN
                  CALL dbt_copy(t_3c_int_batched(i_img, 1), t_3c_tmp, order=[3, 2, 1], move_data=.TRUE.)
                  CALL dbt_filter(t_3c_tmp, ri_data%filter_eps)
                  CALL dbt_copy(t_3c_tmp, t_3c_int(1, i_img), order=[1, 3, 2], &
                                summation=.TRUE., move_data=.TRUE.)
               END IF
            END DO
         END DO

         DO i_img = 1, nimg
            CALL dbt_destroy(t_3c_int_batched(i_img, 1))
         END DO
         DEALLOCATE (t_3c_int_batched)
         CALL neighbor_list_3c_destroy(nl_3c)
         CALL dbt_destroy(t_3c_tmp)
         IF (inverse_transition) CALL inverse_3c_lattice_integrals(qs_env, inverse, &
                                                                   ri_data, basis_set_RI, particle_set, qs_kind_set, t_3c_int(1, :))
      END IF
      CALL dbt_pgrid_destroy(pgrid)

      CALL build_2c_neighbor_lists(nl_2c_pot, basis_set_RI, basis_set_RI, ri_data%hfx_pot, &
                                   "HFX_2c_nl_pot", qs_env, sym_ij=.NOT. do_kpoints_prv, &
                                   dist_2d=dist_2d)

      CALL cp_dbcsr_dist2d_to_dist(dist_2d, dbcsr_dist)
      ALLOCATE (row_bsize(SIZE(sizes_RI)))
      ALLOCATE (col_bsize(SIZE(sizes_RI)))
      row_bsize(:) = sizes_RI
      col_bsize(:) = sizes_RI

      !Use non-symmetric nl and matrices for k-points
      symm = dbcsr_type_symmetric
      IF (do_kpoints_prv) symm = dbcsr_type_no_symmetry

      CALL dbcsr_create(t_2c_int_pot(1), "(R|P) HFX", dbcsr_dist, symm, row_bsize, col_bsize)
      DO i_img = 2, nimg
         CALL dbcsr_create(t_2c_int_pot(i_img), template=t_2c_int_pot(1))
      END DO

      IF (.NOT. ri_data%same_op) THEN
         CALL dbcsr_create(t_2c_int_RI(1), "(R|P) HFX", dbcsr_dist, symm, row_bsize, col_bsize)
         DO i_img = 2, nimg
            CALL dbcsr_create(t_2c_int_RI(i_img), template=t_2c_int_RI(1))
         END DO
      END IF
      DEALLOCATE (col_bsize, row_bsize)

      CALL dbcsr_distribution_release(dbcsr_dist)

      CALL build_2c_integrals(t_2c_int_pot, ri_data%filter_eps_2c, qs_env, nl_2c_pot, basis_set_RI, basis_set_RI, &
                              ri_data%hfx_pot, do_kpoints=do_kpoints_prv, do_hfx_kpoints=do_kpoints_prv)
      CALL release_neighbor_list_sets(nl_2c_pot)

      IF (.NOT. ri_data%same_op) THEN
         IF (inverse_transition) THEN
            ! Two auxiliaries in the same local fitting domain are at most 2*RI_range apart.
            CALL build_2c_neighbor_lists(nl_2c_RI, basis_set_RI, basis_set_RI, ri_data%ri_metric, &
                                         "HFX_2c_nl_RI", qs_env, sym_ij=.FALSE., dist_2d=dist_2d, &
                                         max_distance=2.0_dp*RI_range)
         ELSE
            CALL build_2c_neighbor_lists(nl_2c_RI, basis_set_RI, basis_set_RI, ri_data%ri_metric, &
                                         "HFX_2c_nl_RI", qs_env, sym_ij=.NOT. do_kpoints_prv, dist_2d=dist_2d)
         END IF

         CALL build_2c_integrals(t_2c_int_RI, ri_data%filter_eps_2c, qs_env, nl_2c_RI, basis_set_RI, basis_set_RI, &
                                 ri_data%ri_metric, do_kpoints=do_kpoints_prv, do_hfx_kpoints=do_kpoints_prv)

         CALL release_neighbor_list_sets(nl_2c_RI)
      END IF

      DO ibasis = 1, SIZE(basis_set_AO)
         orb_basis => basis_set_AO(ibasis)%gto_basis_set
         ri_basis => basis_set_RI(ibasis)%gto_basis_set
         ! reset interaction radii of orb basis
         CALL init_interaction_radii_orb_basis(orb_basis, dft_control%qs_control%eps_pgf_orb)
         CALL init_interaction_radii_orb_basis(ri_basis, dft_control%qs_control%eps_pgf_orb)
      END DO

      IF (ri_data%calc_condnum) THEN
         CALL arnoldi_extremal(t_2c_int_pot(1), max_ev, min_ev, threshold=ri_data%eps_lanczos, &
                               max_iter=ri_data%max_iter_lanczos, converged=converged)

         IF (.NOT. converged) THEN
            CPWARN("Not converged: unreliable condition number estimate of (P|Q) matrix (HFX potential).")
         END IF

         IF (ri_data%unit_nr > 0) THEN
            WRITE (ri_data%unit_nr, '(T2,A)') "2-Norm Condition Number of (P|Q) integrals (HFX potential)"
            IF (min_ev > 0) THEN
               WRITE (ri_data%unit_nr, '(T4,A,ES11.3E3,T32,A,ES11.3E3,A4,ES11.3E3,T63,A,F8.4)') &
                  "CN : max/min ev: ", max_ev, " / ", min_ev, "=", max_ev/min_ev, "Log(2-CN):", LOG10(max_ev/min_ev)
            ELSE
               WRITE (ri_data%unit_nr, '(T4,A,ES11.3E3,T32,A,ES11.3E3,T63,A)') &
                  "CN : max/min ev: ", max_ev, " / ", min_ev, "Log(CN): infinity"
            END IF
         END IF

         IF (.NOT. ri_data%same_op) THEN
            CALL arnoldi_extremal(t_2c_int_RI(1), max_ev, min_ev, threshold=ri_data%eps_lanczos, &
                                  max_iter=ri_data%max_iter_lanczos, converged=converged)

            IF (.NOT. converged) THEN
               CPWARN("Not converged: unreliable condition number estimate of (P|Q) matrix (RI metric).")
            END IF

            IF (ri_data%unit_nr > 0) THEN
               WRITE (ri_data%unit_nr, '(T2,A)') "2-Norm Condition Number of (P|Q) integrals (RI metric)"
               IF (min_ev > 0) THEN
                  WRITE (ri_data%unit_nr, '(T4,A,ES11.3E3,T32,A,ES11.3E3,A4,ES11.3E3,T63,A,F8.4)') &
                     "CN : max/min ev: ", max_ev, " / ", min_ev, "=", max_ev/min_ev, "Log(2-CN):", LOG10(max_ev/min_ev)
               ELSE
                  WRITE (ri_data%unit_nr, '(T4,A,ES11.3E3,T32,A,ES11.3E3,T63,A)') &
                     "CN : max/min ev: ", max_ev, " / ", min_ev, "Log(CN): infinity"
               END IF
            END IF
         END IF
      END IF

      CALL timestop(handle)
   END SUBROUTINE hfx_ri_pre_scf_calc_tensors

! **************************************************************************************************
!> \brief Return the orbital-basis UPF state for an explicit k-point calculation.
!> \param qs_env Quickstep environment
!> \param inverse Borrowed state with the full set of Bloch contributions
!> \return True for an active UPF k-point calculation
! **************************************************************************************************
   FUNCTION hfx_ri_upf_state(qs_env, inverse) RESULT(active)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_upf_inverse_scf_type), POINTER             :: inverse
      LOGICAL                                            :: active

      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      CALL get_qs_env(qs_env, ks_env=ks_env)
      CALL get_ks_env(ks_env, upf_inverse=inverse)
      active = ASSOCIATED(inverse)
      IF (active) active = inverse%enabled .AND. ASSOCIATED(inverse%bloch%kpoints)
   END FUNCTION hfx_ri_upf_state

! **************************************************************************************************
!> \brief Add original transition integrals in the native physical AO and RI image ordering.
!>        This precedes image reordering and the per-atom local RI inverse. The unfiltered
!>        correction can create blocks absent from ordinary Gaussian three-center integrals.
!> \param qs_env ...
!> \param inverse Active UPF state
!> \param ri_data ...
!> \param basis_set_RI ...
!> \param atoms ...
!> \param kinds ...
!> \param integrals ...
! **************************************************************************************************
   SUBROUTINE inverse_3c_lattice_integrals(qs_env, inverse, ri_data, basis_set_RI, atoms, kinds, integrals)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_upf_inverse_scf_type), POINTER             :: inverse
      TYPE(hfx_ri_type), INTENT(IN)                      :: ri_data
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_RI(:)
      TYPE(particle_type), INTENT(IN)                    :: atoms(:)
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(dbt_type), INTENT(INOUT)                      :: integrals(:)

      COMPLEX(dp), POINTER                               :: coefficients(:, :, :)
      INTEGER                                            :: atom, info, kind
      INTEGER, ALLOCATABLE                               :: center_images(:, :)
      INTEGER, POINTER                                   :: cells(:, :), coefficient_images(:, :)
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: bases(:)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_upf_inverse_type), POINTER                 :: frame
      TYPE(uspp_augmentation_type), POINTER              :: augmentation(:)

      CALL get_qs_env(qs_env, dft_control=control, kpoints=kpoints)
      CPASSERT(ASSOCIATED(kpoints))
      CPASSERT(SIZE(inverse%bloch%frames) > 0)
      frame => qs_upf_exchange_ao(inverse%bloch)
      augmentation => inverse%bloch%augmentation%kinds
      CPASSERT(ri_data%flavor == ri_pmat)
      CALL get_kpoint_info(kpoints, index_to_cell=cells)
      CPASSERT(ri_data%nimg == SIZE(integrals) .AND. ri_data%nimg <= SIZE(cells, 2))
      CPASSERT(SIZE(ri_data%RI_cell_to_img) == ri_data%ncell_RI)
      CPASSERT(ALL(ri_data%RI_cell_to_img > 0) .AND. ALL(ri_data%RI_cell_to_img <= SIZE(cells, 2)))
      ALLOCATE (bases(SIZE(atoms)))
      DO atom = 1, SIZE(atoms)
         kind = atoms(atom)%atomic_kind%kind_number
         bases(atom)%gto_basis_set => basis_set_RI(kind)%gto_basis_set
      END DO
      NULLIFY (coefficient_images, coefficients)
      IF (frame%atom_local) THEN
         ALLOCATE (center_images, SOURCE=frame%images)
      ELSE
         IF (.NOT. inverse%lattice%ready) THEN
            CALL qs_upf_inverse_lattice_prepare(frame, inverse%lattice, control%qs_control%eps_ppnl, info)
            SELECT CASE (info)
            CASE (1, 2)
               CPABORT("Could not solve the periodic inverse equations for RI exchange")
            CASE (3)
               CPABORT("The uniform inverse RI coefficient bound is inconclusive")
            CASE (4)
               CPABORT("The requested accuracy for the periodic RI coefficients cannot be reached")
            CASE (5)
               CPABORT("The periodic RI coefficient array exceeds the supported index range")
            END SELECT
            CPASSERT(info == 0 .AND. inverse%lattice%ready)
         END IF
         coefficient_images => inverse%lattice%inverse%images
         coefficients => inverse%lattice%coefficients
         CALL qs_upf_inverse_hfx_lattice_centers(coefficient_images, cells(:, 1:ri_data%nimg), center_images)
      END IF
      CALL qs_upf_inverse_hfx_lattice_tensor(frame, kinds, augmentation, bases, &
                                             cells(:, ri_data%RI_cell_to_img), cells(:, 1:ri_data%nimg), &
                                             center_images, integrals, metric=ri_data%ri_metric, &
                                             coefficient_images=coefficient_images, coupled_coefficients=coefficients, &
                                             native_cell_shifts=inverse%bloch%native_cell_shifts)
   END SUBROUTINE inverse_3c_lattice_integrals

! **************************************************************************************************
!> \brief Pre-SCF steps in rho flavor of RI HFX
!>
!> K(P, S) = sum_{R,Q} K_2(P, R)^{-1} K_1(R, Q) K_2(Q, S)^{-1}
!> Calculate B(mu, lambda, R) = sum_P int_3c(mu, lambda, P) K(P, R)
!> \param qs_env ...
!> \param ri_data ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_pre_scf_Pmat(qs_env, ri_data)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_pre_scf_Pmat'

      INTEGER                                            :: handle, handle2, i_mem, j_mem, &
                                                            n_dependent, unit_nr, unit_nr_dbcsr
      INTEGER(int_8)                                     :: nflop, nze, nze_O
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: batch_ranges_AO, batch_ranges_RI
      INTEGER, DIMENSION(2, 1)                           :: bounds_i
      INTEGER, DIMENSION(2, 2)                           :: bounds_j
      INTEGER, DIMENSION(3)                              :: dims_3c
      REAL(KIND=dp)                                      :: compression_factor, memory_3c, occ, &
                                                            threshold
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(dbcsr_type), DIMENSION(1)                     :: t_2c_int_mat, t_2c_op_pot, t_2c_op_RI, &
                                                            t_2c_tmp, t_2c_tmp_2
      TYPE(dbt_type)                                     :: t_3c_2
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:)          :: t_2c_int, t_2c_work
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_int_1
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      unit_nr_dbcsr = ri_data%unit_nr_dbcsr
      unit_nr = ri_data%unit_nr

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)

      CALL timeset(routineN//"_int", handle2)

      ALLOCATE (t_2c_int(1), t_2c_work(1), t_3c_int_1(1, 1))
      CALL hfx_ri_pre_scf_calc_tensors(qs_env, ri_data, t_2c_op_RI, t_2c_op_pot, t_3c_int_1)

      CALL dbt_copy(t_3c_int_1(1, 1), ri_data%t_3c_int_ctr_3(1, 1), order=[1, 2, 3], move_data=.TRUE.)

      CALL dbt_destroy(t_3c_int_1(1, 1))

      CALL timestop(handle2)

      CALL timeset(routineN//"_2c", handle2)

      IF (ri_data%same_op) t_2c_op_RI(1) = t_2c_op_pot(1)
      CALL dbcsr_create(t_2c_int_mat(1), template=t_2c_op_RI(1), matrix_type=dbcsr_type_no_symmetry)
      threshold = MAX(ri_data%filter_eps, 1.0e-12_dp)

      SELECT CASE (ri_data%t2c_method)
      CASE (hfx_ri_do_2c_iter)
         CALL invert_hotelling(t_2c_int_mat(1), t_2c_op_RI(1), &
                               threshold=threshold, silent=.FALSE.)
      CASE (hfx_ri_do_2c_cholesky)
         CALL dbcsr_copy(t_2c_int_mat(1), t_2c_op_RI(1))
         CALL cp_dbcsr_cholesky_decompose(t_2c_int_mat(1), para_env=para_env, blacs_env=blacs_env)
         CALL cp_dbcsr_cholesky_invert(t_2c_int_mat(1), para_env=para_env, blacs_env=blacs_env, uplo_to_full=.TRUE.)
      CASE (hfx_ri_do_2c_diag)
         CALL dbcsr_copy(t_2c_int_mat(1), t_2c_op_RI(1))
         CALL cp_dbcsr_power(t_2c_int_mat(1), -1.0_dp, ri_data%eps_eigval, n_dependent, &
                             para_env, blacs_env, verbose=ri_data%unit_nr_dbcsr > 0)
      END SELECT

      IF (ri_data%check_2c_inv) THEN
         CALL check_inverse(t_2c_int_mat(1), t_2c_op_RI(1), unit_nr=unit_nr)
      END IF

      !Need to save the (P|Q)^-1 tensor for forces (inverse metric if not same_op)
      CALL dbt_create(t_2c_int_mat(1), t_2c_work(1))
      CALL dbt_copy_matrix_to_tensor(t_2c_int_mat(1), t_2c_work(1))
      CALL dbt_copy(t_2c_work(1), ri_data%t_2c_inv(1, 1), move_data=.TRUE.)
      CALL dbt_destroy(t_2c_work(1))
      CALL dbt_filter(ri_data%t_2c_inv(1, 1), ri_data%filter_eps)
      IF (.NOT. ri_data%same_op) THEN
         !Also save the RI (P|Q) integral
         CALL dbt_create(t_2c_op_pot(1), t_2c_work(1))
         CALL dbt_copy_matrix_to_tensor(t_2c_op_pot(1), t_2c_work(1))
         CALL dbt_copy(t_2c_work(1), ri_data%t_2c_pot(1, 1), move_data=.TRUE.)
         CALL dbt_destroy(t_2c_work(1))
         CALL dbt_filter(ri_data%t_2c_pot(1, 1), ri_data%filter_eps)
      END IF

      IF (ri_data%same_op) THEN
         CALL dbcsr_release(t_2c_op_pot(1))
      ELSE
         CALL dbcsr_create(t_2c_tmp(1), template=t_2c_op_RI(1), matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_create(t_2c_tmp_2(1), template=t_2c_op_RI(1), matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_release(t_2c_op_RI(1))
         CALL dbcsr_multiply('N', 'N', 1.0_dp, t_2c_int_mat(1), t_2c_op_pot(1), 0.0_dp, t_2c_tmp(1), &
                             filter_eps=ri_data%filter_eps)

         CALL dbcsr_release(t_2c_op_pot(1))
         CALL dbcsr_multiply('N', 'N', 1.0_dp, t_2c_tmp(1), t_2c_int_mat(1), 0.0_dp, t_2c_tmp_2(1), &
                             filter_eps=ri_data%filter_eps)
         CALL dbcsr_release(t_2c_tmp(1))
         CALL dbcsr_release(t_2c_int_mat(1))
         t_2c_int_mat(1) = t_2c_tmp_2(1)
      END IF

      CALL dbt_create(t_2c_int_mat(1), t_2c_int(1), name="(RI|RI)")
      CALL dbt_copy_matrix_to_tensor(t_2c_int_mat(1), t_2c_int(1))
      CALL dbcsr_release(t_2c_int_mat(1))
      CALL dbt_copy(t_2c_int(1), ri_data%t_2c_int(1, 1), move_data=.TRUE.)
      CALL dbt_destroy(t_2c_int(1))
      CALL dbt_filter(ri_data%t_2c_int(1, 1), ri_data%filter_eps)

      CALL timestop(handle2)

      CALL dbt_create(ri_data%t_3c_int_ctr_3(1, 1), t_3c_2)

      CALL dbt_get_info(ri_data%t_3c_int_ctr_3(1, 1), nfull_total=dims_3c)

      memory_3c = 0.0_dp
      nze_O = 0

      ALLOCATE (batch_ranges_RI(ri_data%n_mem_RI + 1))
      ALLOCATE (batch_ranges_AO(ri_data%n_mem + 1))
      batch_ranges_RI(:ri_data%n_mem_RI) = ri_data%starts_array_RI_mem_block(:)
      batch_ranges_RI(ri_data%n_mem_RI + 1) = ri_data%ends_array_RI_mem_block(ri_data%n_mem_RI) + 1
      batch_ranges_AO(:ri_data%n_mem) = ri_data%starts_array_mem_block(:)
      batch_ranges_AO(ri_data%n_mem + 1) = ri_data%ends_array_mem_block(ri_data%n_mem) + 1

      CALL dbt_batched_contract_init(ri_data%t_3c_int_ctr_3(1, 1), batch_range_1=batch_ranges_RI, &
                                     batch_range_2=batch_ranges_AO)
      CALL dbt_batched_contract_init(t_3c_2, batch_range_1=batch_ranges_RI, &
                                     batch_range_2=batch_ranges_AO)

      DO i_mem = 1, ri_data%n_mem_RI
         bounds_i(:, 1) = [ri_data%starts_array_RI_mem(i_mem), ri_data%ends_array_RI_mem(i_mem)]

         CALL dbt_batched_contract_init(ri_data%t_2c_int(1, 1))
         DO j_mem = 1, ri_data%n_mem
            bounds_j(:, 1) = [ri_data%starts_array_mem(j_mem), ri_data%ends_array_mem(j_mem)]
            bounds_j(:, 2) = [1, dims_3c(3)]
            CALL timeset(routineN//"_RIx3C", handle2)
            CALL dbt_contract(1.0_dp, ri_data%t_2c_int(1, 1), ri_data%t_3c_int_ctr_3(1, 1), &
                              0.0_dp, t_3c_2, &
                              contract_1=[2], notcontract_1=[1], &
                              contract_2=[1], notcontract_2=[2, 3], &
                              map_1=[1], map_2=[2, 3], filter_eps=ri_data%filter_eps_storage, &
                              bounds_2=bounds_i, &
                              bounds_3=bounds_j, &
                              unit_nr=unit_nr_dbcsr, &
                              flop=nflop)

            ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
            CALL timestop(handle2)

            CALL timeset(routineN//"_copy_2", handle2)
            CALL dbt_copy(t_3c_2, ri_data%t_3c_int_ctr_1(1, 1), order=[2, 1, 3], move_data=.TRUE.)

            CALL get_tensor_occupancy(ri_data%t_3c_int_ctr_1(1, 1), nze, occ)
            nze_O = nze_O + nze

            CALL compress_tensor(ri_data%t_3c_int_ctr_1(1, 1), ri_data%blk_indices(j_mem, i_mem)%ind, &
                                 ri_data%store_3c(j_mem, i_mem), ri_data%filter_eps_storage, memory_3c)

            CALL timestop(handle2)
         END DO
         CALL dbt_batched_contract_finalize(ri_data%t_2c_int(1, 1))
      END DO
      CALL dbt_batched_contract_finalize(t_3c_2)
      CALL dbt_batched_contract_finalize(ri_data%t_3c_int_ctr_3(1, 1))

      CALL para_env%sum(memory_3c)
      compression_factor = REAL(nze_O, dp)*1.0E-06_dp*8.0_dp/memory_3c

      IF (unit_nr > 0) THEN
         WRITE (UNIT=unit_nr, FMT="((T3,A,T66,F11.2,A4))") &
            "MEMORY_INFO| Memory for 3-center HFX integrals (compressed):", memory_3c, ' MiB'

         WRITE (UNIT=unit_nr, FMT="((T3,A,T60,F21.2))") &
            "MEMORY_INFO| Compression factor:                  ", compression_factor
      END IF

      CALL dbt_clear(ri_data%t_2c_int(1, 1))
      CALL dbt_destroy(t_3c_2)

      CALL dbt_copy(ri_data%t_3c_int_ctr_3(1, 1), ri_data%t_3c_int_ctr_2(1, 1), order=[2, 1, 3], move_data=.TRUE.)

      CALL timestop(handle)
   END SUBROUTINE hfx_ri_pre_scf_Pmat

! **************************************************************************************************
!> \brief Sorts 2d indices w.r.t. rows and columns
!> \param blk_ind ...
! **************************************************************************************************
   SUBROUTINE sort_unique_blkind_2d(blk_ind)
      INTEGER, ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: blk_ind

      INTEGER                                            :: end_ind, iblk, iblk_all, irow, nblk, &
                                                            ncols, start_ind
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ind_1, ind_2, sort_1, sort_2
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: blk_ind_tmp

      nblk = SIZE(blk_ind, 1)

      ALLOCATE (sort_1(nblk))
      ALLOCATE (ind_1(nblk))

      sort_1(:) = blk_ind(:, 1)
      CALL sort(sort_1, nblk, ind_1)

      blk_ind(:, :) = blk_ind(ind_1, :)

      start_ind = 1

      DO WHILE (start_ind <= nblk)
         irow = blk_ind(start_ind, 1)
         end_ind = start_ind

         IF (end_ind + 1 <= nblk) THEN
         DO WHILE (blk_ind(end_ind + 1, 1) == irow)
            end_ind = end_ind + 1
            IF (end_ind + 1 > nblk) EXIT
         END DO
         END IF

         ncols = end_ind - start_ind + 1
         ALLOCATE (sort_2(ncols))
         ALLOCATE (ind_2(ncols))
         sort_2(:) = blk_ind(start_ind:end_ind, 2)
         CALL sort(sort_2, ncols, ind_2)
         ind_2 = ind_2 + start_ind - 1

         blk_ind(start_ind:end_ind, :) = blk_ind(ind_2, :)
         start_ind = end_ind + 1

         DEALLOCATE (sort_2, ind_2)
      END DO

      ALLOCATE (blk_ind_tmp(nblk, 2))
      blk_ind_tmp = 0

      iblk = 0
      DO iblk_all = 1, nblk
         IF (iblk >= 1) THEN
            IF (ALL(blk_ind_tmp(iblk, :) == blk_ind(iblk_all, :))) THEN
               CYCLE
            END IF
         END IF
         iblk = iblk + 1
         blk_ind_tmp(iblk, :) = blk_ind(iblk_all, :)
      END DO
      nblk = iblk

      DEALLOCATE (blk_ind)
      ALLOCATE (blk_ind(nblk, 2))

      blk_ind(:, :) = blk_ind_tmp(:nblk, :)

   END SUBROUTINE sort_unique_blkind_2d

! **************************************************************************************************
!> \brief Copy only occupied orbitals for RI exchange and its derivatives.
!> \param qs_env Quickstep environment.
!> \param mo Molecular orbitals for one spin.
!> \param ispin Spin index.
!> \param for_forces Apply the density scaling used for the exchange derivatives.
!> \param mo_coeff_b Occupied orbitals weighted by the square root of the occupation.
! **************************************************************************************************
   SUBROUTINE get_ri_mo_coeffs(qs_env, mo, ispin, for_forces, mo_coeff_b)
      TYPE(qs_environment_type), INTENT(IN)              :: qs_env
      TYPE(mo_set_type), INTENT(IN)                      :: mo
      INTEGER, INTENT(IN)                                :: ispin
      LOGICAL, INTENT(IN)                                :: for_forces
      TYPE(dbcsr_type), INTENT(INOUT)                    :: mo_coeff_b

      REAL(dp)                                           :: weight

      CPASSERT(has_uniform_occupation(mo, last_mo=mo%homo))
      CPASSERT(has_uniform_occupation(mo, first_mo=mo%homo + 1, occupation=0.0_dp))
      IF (mo%use_mo_coeff_b .AND. mo%homo == mo%nmo) THEN
         CALL dbcsr_copy(mo_coeff_b, mo%mo_coeff_b)
      ELSE
         CALL cp_dbcsr_m_by_n_from_row_template(mo_coeff_b, mo%mo_coeff_b, mo%homo)
         IF (mo%use_mo_coeff_b) THEN
            CALL dbcsr_complete_redistribute(mo%mo_coeff_b, mo_coeff_b)
         ELSE
            CALL copy_fm_to_dbcsr(mo%mo_coeff, mo_coeff_b, ncol=mo%homo)
         END IF
      END IF

      ! Match the auxiliary density used by RI_FLAVOR RHO. ADMMP scales it only for forces.
      weight = mo%maxocc
      IF (ASSOCIATED(qs_env%admm_env)) THEN
         ASSOCIATE (admm => qs_env%admm_env)
            IF (admm%charge_constrain .OR. (for_forces .AND. admm%do_admmp)) weight = weight*admm%gsi(ispin)
         END ASSOCIATE
      END IF
      CALL dbcsr_scale(mo_coeff_b, SQRT(weight))

   END SUBROUTINE get_ri_mo_coeffs

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param ri_data ...
!> \param ks_matrix ...
!> \param ehfx ...
!> \param mos ...
!> \param rho_ao ...
!> \param geometry_did_change ...
!> \param nspins ...
!> \param hf_fraction ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_update_ks(qs_env, ri_data, ks_matrix, ehfx, mos, rho_ao, &
                               geometry_did_change, nspins, hf_fraction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix
      REAL(KIND=dp), INTENT(OUT)                         :: ehfx
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: mos
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      LOGICAL, INTENT(IN)                                :: geometry_did_change
      INTEGER, INTENT(IN)                                :: nspins
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'hfx_ri_update_ks'

      CHARACTER(1)                                       :: mtype
      INTEGER                                            :: handle, handle2, i, ispin, j
      INTEGER(int_8)                                     :: nblks
      LOGICAL                                            :: is_antisymmetric
      REAL(dp)                                           :: etmp, fac
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: my_ks_matrix, my_rho_ao
      TYPE(dbcsr_type), DIMENSION(2)                     :: mo_coeff_b
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      IF (nspins == 1) THEN
         fac = 0.5_dp*hf_fraction
      ELSE
         fac = 1.0_dp*hf_fraction
      END IF

      !If incoming asymmetric matrices, need to convert to normal
      NULLIFY (my_ks_matrix, my_rho_ao)
      CALL dbcsr_get_info(ks_matrix(1, 1)%matrix, matrix_type=mtype)
      is_antisymmetric = mtype == dbcsr_type_antisymmetric
      IF (is_antisymmetric) THEN
         ALLOCATE (my_ks_matrix(SIZE(ks_matrix, 1), SIZE(ks_matrix, 2)))
         ALLOCATE (my_rho_ao(SIZE(rho_ao, 1), SIZE(rho_ao, 2)))

         DO i = 1, SIZE(ks_matrix, 1)
            DO j = 1, SIZE(ks_matrix, 2)
               ALLOCATE (my_ks_matrix(i, j)%matrix, my_rho_ao(i, j)%matrix)
               CALL dbcsr_create(my_ks_matrix(i, j)%matrix, template=ks_matrix(i, j)%matrix, &
                                 matrix_type=dbcsr_type_no_symmetry)
               CALL dbcsr_desymmetrize(ks_matrix(i, j)%matrix, my_ks_matrix(i, j)%matrix)
               CALL dbcsr_create(my_rho_ao(i, j)%matrix, template=rho_ao(i, j)%matrix, &
                                 matrix_type=dbcsr_type_no_symmetry)
               CALL dbcsr_desymmetrize(rho_ao(i, j)%matrix, my_rho_ao(i, j)%matrix)
            END DO
         END DO
      ELSE
         my_ks_matrix => ks_matrix
         my_rho_ao => rho_ao
      END IF

      !Case analysis on RI_FLAVOR: we switch if the input flavor is MO, there is no provided MO, and
      !                            the current flavor is not yet RHO. We switch back to MO if there are
      !                            MOs available and the current flavor is actually RHO
      IF (ri_data%input_flavor == ri_mo .AND. (.NOT. PRESENT(mos)) .AND. ri_data%flavor == ri_mo) THEN
         CALL switch_ri_flavor(ri_data, qs_env)
      ELSE IF (ri_data%input_flavor == ri_mo .AND. PRESENT(mos) .AND. ri_data%flavor == ri_pmat) THEN
         CALL switch_ri_flavor(ri_data, qs_env)
      END IF

      SELECT CASE (ri_data%flavor)
      CASE (ri_mo)
         CPASSERT(PRESENT(mos))
         CALL timeset(routineN//"_MO", handle2)

         DO ispin = 1, nspins
            CALL get_ri_mo_coeffs(qs_env, mos(ispin), ispin, .FALSE., mo_coeff_b(ispin))
         END DO

         CALL timestop(handle2)

         CALL hfx_ri_update_ks_mo(qs_env, ri_data, my_ks_matrix, mo_coeff_b, &
                                  geometry_did_change, nspins, fac)
      CASE (ri_pmat)

         NULLIFY (para_env)
         CALL get_qs_env(qs_env, para_env=para_env)
         DO ispin = 1, SIZE(my_rho_ao, 1)
            nblks = dbcsr_get_num_blocks(my_rho_ao(ispin, 1)%matrix)
            CALL para_env%sum(nblks)
            IF (nblks == 0) THEN
               CPABORT("received empty density matrix")
            END IF
         END DO

         CALL hfx_ri_update_ks_pmat(qs_env, ri_data, my_ks_matrix, my_rho_ao, &
                                    geometry_did_change, nspins, fac)

      END SELECT

      DO ispin = 1, nspins
         CALL dbcsr_release(mo_coeff_b(ispin))
      END DO

      DO ispin = 1, nspins
         CALL dbcsr_filter(my_ks_matrix(ispin, 1)%matrix, ri_data%filter_eps)
      END DO

      CALL timeset(routineN//"_energy", handle2)
      ! Calculate the exchange energy
      ehfx = 0.0_dp
      DO ispin = 1, nspins
         CALL dbcsr_dot(my_ks_matrix(ispin, 1)%matrix, my_rho_ao(ispin, 1)%matrix, &
                        etmp)
         ehfx = ehfx + 0.5_dp*etmp

      END DO
      CALL timestop(handle2)

      !Anti-symmetric case
      IF (is_antisymmetric) THEN
         DO i = 1, SIZE(ks_matrix, 1)
            DO j = 1, SIZE(ks_matrix, 2)
               CALL dbcsr_complete_redistribute(my_ks_matrix(i, j)%matrix, ks_matrix(i, j)%matrix)
               CALL dbcsr_complete_redistribute(my_rho_ao(i, j)%matrix, rho_ao(i, j)%matrix)
            END DO
         END DO
         CALL dbcsr_deallocate_matrix_set(my_ks_matrix)
         CALL dbcsr_deallocate_matrix_set(my_rho_ao)
      END IF

      CALL timestop(handle)
   END SUBROUTINE hfx_ri_update_ks

! **************************************************************************************************
!> \brief Calculate Fock (AKA Kohn-Sham) matrix in MO flavor
!>
!> C(mu, i) (MO coefficients)
!> M(mu, i, R) = sum_nu B(mu, nu, R) C(nu, i)
!> KS(mu, lambda) = sum_{i,R} M(mu, i, R) M(lambda, i, R)
!> \param qs_env ...
!> \param ri_data ...
!> \param ks_matrix ...
!> \param mo_coeff C(mu, i)
!> \param geometry_did_change ...
!> \param nspins ...
!> \param fac ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_update_ks_mo(qs_env, ri_data, ks_matrix, mo_coeff, &
                                  geometry_did_change, nspins, fac)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(dbcsr_p_type), DIMENSION(:, :)                :: ks_matrix
      TYPE(dbcsr_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      LOGICAL, INTENT(IN)                                :: geometry_did_change
      INTEGER, INTENT(IN)                                :: nspins
      REAL(dp), INTENT(IN)                               :: fac

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_update_ks_mo'

      INTEGER                                            :: bsize, bsum, comm_2d_handle, handle, &
                                                            handle2, i_mem, iblock, iproc, ispin, &
                                                            n_mem, n_mos, nblock, unit_nr_dbcsr
      INTEGER(int_8)                                     :: nblks, nflop
      INTEGER, ALLOCATABLE, DIMENSION(:) :: batch_ranges_1, batch_ranges_2, dist1, dist2, dist3, &
         mem_end, mem_end_block_1, mem_end_block_2, mem_size, mem_start, mem_start_block_1, &
         mem_start_block_2, mo_bsizes_1, mo_bsizes_2
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: bounds
      INTEGER, DIMENSION(2)                              :: pdims_2d
      INTEGER, DIMENSION(3)                              :: pdims
      LOGICAL                                            :: do_initialize
      REAL(dp)                                           :: t1, t2
      TYPE(dbcsr_distribution_type)                      :: ks_dist
      TYPE(dbt_pgrid_type)                               :: pgrid, pgrid_2d
      TYPE(dbt_type)                                     :: ks_t, ks_t_mat, mo_coeff_t, &
                                                            mo_coeff_t_split
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_int_mo_1, t_3c_int_mo_2
      TYPE(mp_comm_type)                                 :: comm_2d
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(ks_matrix, 2) == 1)

      unit_nr_dbcsr = ri_data%unit_nr_dbcsr

      IF (geometry_did_change) THEN
         CALL hfx_ri_pre_scf_mo(qs_env, ri_data, nspins)
      END IF

      nblks = dbt_get_num_blocks_total(ri_data%t_3c_int_ctr_1(1, 1))
      IF (nblks == 0) THEN
         CPABORT("3-center integrals are not available (first call requires geometry_did_change=.TRUE.)")
      END IF

      DO ispin = 1, nspins
         nblks = dbt_get_num_blocks_total(ri_data%t_2c_int(ispin, 1))
         IF (nblks == 0) THEN
            CPABORT("2-center integrals are not available (first call requires geometry_did_change=.TRUE.)")
         END IF
      END DO

      IF (.NOT. ALLOCATED(ri_data%t_3c_int_mo)) THEN
         do_initialize = .TRUE.
         CPASSERT(.NOT. ALLOCATED(ri_data%t_3c_ctr_RI))
         CPASSERT(.NOT. ALLOCATED(ri_data%t_3c_ctr_KS))
         CPASSERT(.NOT. ALLOCATED(ri_data%t_3c_ctr_KS_copy))
         ALLOCATE (ri_data%t_3c_int_mo(nspins, 1, 1))
         ALLOCATE (ri_data%t_3c_ctr_RI(nspins, 1, 1))
         ALLOCATE (ri_data%t_3c_ctr_KS(nspins, 1, 1))
         ALLOCATE (ri_data%t_3c_ctr_KS_copy(nspins, 1, 1))
      ELSE
         do_initialize = .FALSE.
      END IF

      CALL get_qs_env(qs_env, para_env=para_env)

      ALLOCATE (bounds(2, 1))

      CALL dbcsr_get_info(ks_matrix(1, 1)%matrix, distribution=ks_dist)
      CALL dbcsr_distribution_get(ks_dist, group=comm_2d_handle, nprows=pdims_2d(1), npcols=pdims_2d(2))

      CALL comm_2d%set_handle(comm_2d_handle)
      pgrid_2d = dbt_nd_mp_comm(comm_2d, [1], [2], pdims_2d=pdims_2d)

      CALL create_2c_tensor(ks_t, dist1, dist2, pgrid_2d, ri_data%bsizes_AO_fit, ri_data%bsizes_AO_fit, &
                            name="(AO | AO)")

      DEALLOCATE (dist1, dist2)

      CALL para_env%sync()
      t1 = m_walltime()

      ALLOCATE (t_3c_int_mo_1(1, 1), t_3c_int_mo_2(1, 1))
      DO ispin = 1, nspins

         CALL dbcsr_get_info(mo_coeff(ispin), nfullcols_total=n_mos)
         ALLOCATE (mo_bsizes_2(n_mos))
         mo_bsizes_2 = 1

         CALL create_tensor_batches(mo_bsizes_2, ri_data%n_mem, mem_start, mem_end, &
                                    mem_start_block_2, mem_end_block_2)
         n_mem = ri_data%n_mem
         ALLOCATE (mem_size(n_mem))

         DO i_mem = 1, n_mem
            bsize = SUM(mo_bsizes_2(mem_start_block_2(i_mem):mem_end_block_2(i_mem)))
            mem_size(i_mem) = bsize
         END DO

         CALL split_block_sizes(mem_size, mo_bsizes_1, ri_data%max_bsize_MO)
         ALLOCATE (mem_start_block_1(n_mem))
         ALLOCATE (mem_end_block_1(n_mem))
         nblock = SIZE(mo_bsizes_1)
         iblock = 0
         DO i_mem = 1, n_mem
            bsum = 0
            DO
               iblock = iblock + 1
               CPASSERT(iblock <= nblock)
               bsum = bsum + mo_bsizes_1(iblock)
               IF (bsum == mem_size(i_mem)) THEN
                  IF (i_mem == 1) THEN
                     mem_start_block_1(i_mem) = 1
                  ELSE
                     mem_start_block_1(i_mem) = mem_end_block_1(i_mem - 1) + 1
                  END IF
                  mem_end_block_1(i_mem) = iblock
                  EXIT
               END IF
            END DO
         END DO

         ALLOCATE (batch_ranges_1(ri_data%n_mem + 1))
         batch_ranges_1(:ri_data%n_mem) = mem_start_block_1(:)
         batch_ranges_1(ri_data%n_mem + 1) = mem_end_block_1(ri_data%n_mem) + 1

         ALLOCATE (batch_ranges_2(ri_data%n_mem + 1))
         batch_ranges_2(:ri_data%n_mem) = mem_start_block_2(:)
         batch_ranges_2(ri_data%n_mem + 1) = mem_end_block_2(ri_data%n_mem) + 1

         iproc = para_env%mepos

         CALL create_3c_tensor(t_3c_int_mo_1(1, 1), dist1, dist2, dist3, ri_data%pgrid_1, &
                               ri_data%bsizes_AO_split, ri_data%bsizes_RI_split, mo_bsizes_1, &
                               [1, 2], [3], &
                               name="(AO RI | MO)")

         DEALLOCATE (dist1, dist2, dist3)

         CALL create_3c_tensor(t_3c_int_mo_2(1, 1), dist1, dist2, dist3, ri_data%pgrid_2, &
                               mo_bsizes_1, ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, &
                               [1], [2, 3], &
                               name="(MO | RI AO)")

         DEALLOCATE (dist1, dist2, dist3)

         CALL create_2c_tensor(mo_coeff_t_split, dist1, dist2, pgrid_2d, ri_data%bsizes_AO_split, mo_bsizes_1, &
                               name="(AO | MO)")

         DEALLOCATE (dist1, dist2)

         CPASSERT(n_mos/ri_data%n_mem > 0)

         IF (do_initialize) THEN
            pdims(:) = 0

            CALL dbt_pgrid_create(para_env, pdims, pgrid, &
                                  tensor_dims=[SIZE(ri_data%bsizes_RI_fit), &
                                               (n_mos - 1)/ri_data%n_mem + 1, &
                                               SIZE(ri_data%bsizes_AO_fit)])
            CALL create_3c_tensor(ri_data%t_3c_int_mo(ispin, 1, 1), dist1, dist2, dist3, pgrid, &
                                  ri_data%bsizes_RI_fit, mo_bsizes_2, ri_data%bsizes_AO_fit, &
                                  [1], [2, 3], &
                                  name="(RI | MO AO)")

            DEALLOCATE (dist1, dist2, dist3)

            CALL create_3c_tensor(ri_data%t_3c_ctr_KS(ispin, 1, 1), dist1, dist2, dist3, pgrid, &
                                  ri_data%bsizes_RI_fit, mo_bsizes_2, ri_data%bsizes_AO_fit, &
                                  [1, 2], [3], &
                                  name="(RI MO | AO)")
            DEALLOCATE (dist1, dist2, dist3)
            CALL dbt_pgrid_destroy(pgrid)

            CALL dbt_create(ri_data%t_3c_int_mo(ispin, 1, 1), ri_data%t_3c_ctr_RI(ispin, 1, 1), name="(RI | MO AO)")
            CALL dbt_create(ri_data%t_3c_ctr_KS(ispin, 1, 1), ri_data%t_3c_ctr_KS_copy(ispin, 1, 1))
         END IF

         CALL dbt_create(mo_coeff(ispin), mo_coeff_t, name="MO coeffs")
         CALL dbt_copy_matrix_to_tensor(mo_coeff(ispin), mo_coeff_t)
         CALL dbt_copy(mo_coeff_t, mo_coeff_t_split, move_data=.TRUE.)
         CALL dbt_filter(mo_coeff_t_split, ri_data%filter_eps_mo)
         CALL dbt_destroy(mo_coeff_t)

         CALL dbt_batched_contract_init(ks_t)
         CALL dbt_batched_contract_init(ri_data%t_3c_ctr_KS(ispin, 1, 1), batch_range_2=batch_ranges_2)
         CALL dbt_batched_contract_init(ri_data%t_3c_ctr_KS_copy(ispin, 1, 1), batch_range_2=batch_ranges_2)

         CALL dbt_batched_contract_init(ri_data%t_2c_int(ispin, 1))
         CALL dbt_batched_contract_init(ri_data%t_3c_int_mo(ispin, 1, 1), batch_range_2=batch_ranges_2)
         CALL dbt_batched_contract_init(ri_data%t_3c_ctr_RI(ispin, 1, 1), batch_range_2=batch_ranges_2)

         DO i_mem = 1, n_mem

            bounds(:, 1) = [mem_start(i_mem), mem_end(i_mem)]

            CALL dbt_batched_contract_init(mo_coeff_t_split)
            CALL dbt_batched_contract_init(ri_data%t_3c_int_ctr_1(1, 1))
            CALL dbt_batched_contract_init(t_3c_int_mo_1(1, 1), &
                                           batch_range_3=batch_ranges_1)
            CALL timeset(routineN//"_MOx3C_R", handle2)
            CALL dbt_contract(1.0_dp, mo_coeff_t_split, ri_data%t_3c_int_ctr_1(1, 1), &
                              0.0_dp, t_3c_int_mo_1(1, 1), &
                              contract_1=[1], notcontract_1=[2], &
                              contract_2=[3], notcontract_2=[1, 2], &
                              map_1=[3], map_2=[1, 2], &
                              bounds_2=bounds, &
                              filter_eps=ri_data%filter_eps_mo/2, &
                              unit_nr=unit_nr_dbcsr, &
                              move_data=.FALSE., &
                              flop=nflop)

            ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

            CALL timestop(handle2)
            CALL dbt_batched_contract_finalize(mo_coeff_t_split)
            CALL dbt_batched_contract_finalize(ri_data%t_3c_int_ctr_1(1, 1))
            CALL dbt_batched_contract_finalize(t_3c_int_mo_1(1, 1))

            CALL timeset(routineN//"_copy_1", handle2)
            CALL dbt_copy(t_3c_int_mo_1(1, 1), ri_data%t_3c_int_mo(ispin, 1, 1), order=[3, 1, 2], move_data=.TRUE.)
            CALL timestop(handle2)

            CALL dbt_batched_contract_init(mo_coeff_t_split)
            CALL dbt_batched_contract_init(ri_data%t_3c_int_ctr_2(1, 1))
            CALL dbt_batched_contract_init(t_3c_int_mo_2(1, 1), &
                                           batch_range_1=batch_ranges_1)

            CALL timeset(routineN//"_MOx3C_L", handle2)
            CALL dbt_contract(1.0_dp, mo_coeff_t_split, ri_data%t_3c_int_ctr_2(1, 1), &
                              0.0_dp, t_3c_int_mo_2(1, 1), &
                              contract_1=[1], notcontract_1=[2], &
                              contract_2=[1], notcontract_2=[2, 3], &
                              map_1=[1], map_2=[2, 3], &
                              bounds_2=bounds, &
                              filter_eps=ri_data%filter_eps_mo/2, &
                              unit_nr=unit_nr_dbcsr, &
                              move_data=.FALSE., &
                              flop=nflop)

            ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

            CALL timestop(handle2)

            CALL dbt_batched_contract_finalize(mo_coeff_t_split)
            CALL dbt_batched_contract_finalize(ri_data%t_3c_int_ctr_2(1, 1))
            CALL dbt_batched_contract_finalize(t_3c_int_mo_2(1, 1))

            CALL timeset(routineN//"_copy_1", handle2)
            CALL dbt_copy(t_3c_int_mo_2(1, 1), ri_data%t_3c_int_mo(ispin, 1, 1), order=[2, 1, 3], &
                          summation=.TRUE., move_data=.TRUE.)

            CALL dbt_filter(ri_data%t_3c_int_mo(ispin, 1, 1), ri_data%filter_eps_mo)
            CALL timestop(handle2)

            CALL timeset(routineN//"_RIx3C", handle2)

            CALL dbt_contract(1.0_dp, ri_data%t_2c_int(ispin, 1), ri_data%t_3c_int_mo(ispin, 1, 1), &
                              0.0_dp, ri_data%t_3c_ctr_RI(ispin, 1, 1), &
                              contract_1=[1], notcontract_1=[2], &
                              contract_2=[1], notcontract_2=[2, 3], &
                              map_1=[1], map_2=[2, 3], filter_eps=ri_data%filter_eps, &
                              unit_nr=unit_nr_dbcsr, &
                              flop=nflop)

            ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

            CALL timestop(handle2)

            CALL timeset(routineN//"_copy_2", handle2)

            ! note: this copy should not involve communication (same block sizes, same 3d distribution on same process grid)
            CALL dbt_copy(ri_data%t_3c_ctr_RI(ispin, 1, 1), ri_data%t_3c_ctr_KS(ispin, 1, 1), move_data=.TRUE.)
            CALL dbt_copy(ri_data%t_3c_ctr_KS(ispin, 1, 1), ri_data%t_3c_ctr_KS_copy(ispin, 1, 1))
            CALL timestop(handle2)

            CALL timeset(routineN//"_3Cx3C", handle2)
            CALL dbt_contract(-fac, ri_data%t_3c_ctr_KS(ispin, 1, 1), ri_data%t_3c_ctr_KS_copy(ispin, 1, 1), &
                              1.0_dp, ks_t, &
                              contract_1=[1, 2], notcontract_1=[3], &
                              contract_2=[1, 2], notcontract_2=[3], &
                              map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps/n_mem, &
                              unit_nr=unit_nr_dbcsr, move_data=.TRUE., &
                              flop=nflop)

            ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

            CALL timestop(handle2)
         END DO

         CALL dbt_batched_contract_finalize(ks_t)
         CALL dbt_batched_contract_finalize(ri_data%t_3c_ctr_KS(ispin, 1, 1))
         CALL dbt_batched_contract_finalize(ri_data%t_3c_ctr_KS_copy(ispin, 1, 1))

         CALL dbt_batched_contract_finalize(ri_data%t_2c_int(ispin, 1))
         CALL dbt_batched_contract_finalize(ri_data%t_3c_int_mo(ispin, 1, 1))
         CALL dbt_batched_contract_finalize(ri_data%t_3c_ctr_RI(ispin, 1, 1))

         CALL dbt_destroy(t_3c_int_mo_1(1, 1))
         CALL dbt_destroy(t_3c_int_mo_2(1, 1))
         CALL dbt_clear(ri_data%t_3c_int_mo(ispin, 1, 1))

         CALL dbt_destroy(mo_coeff_t_split)

         CALL dbt_filter(ks_t, ri_data%filter_eps)

         CALL dbt_create(ks_matrix(ispin, 1)%matrix, ks_t_mat)
         CALL dbt_copy(ks_t, ks_t_mat, move_data=.TRUE.)
         CALL dbt_copy_tensor_to_matrix(ks_t_mat, ks_matrix(ispin, 1)%matrix, summation=.TRUE.)
         CALL dbt_destroy(ks_t_mat)

         DEALLOCATE (mem_end, mem_start, mo_bsizes_2, mem_size, mem_start_block_1, mem_end_block_1, &
                     mem_start_block_2, mem_end_block_2, batch_ranges_1, batch_ranges_2)

      END DO

      CALL dbt_pgrid_destroy(pgrid_2d)
      CALL dbt_destroy(ks_t)

      CALL para_env%sync()
      t2 = m_walltime()

      ri_data%dbcsr_time = ri_data%dbcsr_time + t2 - t1

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_update_ks_mo

! **************************************************************************************************
!> \brief Calculate Fock (AKA Kohn-Sham) matrix in rho flavor
!>
!> M(mu, lambda, R) = sum_{nu} int_3c(mu, nu, R) P(nu, lambda)
!> KS(mu, lambda) = sum_{nu,R} B(mu, nu, R) M(lambda, nu, R)
!> \param qs_env ...
!> \param ri_data ...
!> \param ks_matrix ...
!> \param rho_ao ...
!> \param geometry_did_change ...
!> \param nspins ...
!> \param fac ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_update_ks_Pmat(qs_env, ri_data, ks_matrix, rho_ao, &
                                    geometry_did_change, nspins, fac)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(dbcsr_p_type), DIMENSION(:, :)                :: ks_matrix, rho_ao
      LOGICAL, INTENT(IN)                                :: geometry_did_change
      INTEGER, INTENT(IN)                                :: nspins
      REAL(dp), INTENT(IN)                               :: fac

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_update_ks_Pmat'

      INTEGER                                            :: handle, handle2, i_mem, ispin, j_mem, &
                                                            n_mem, n_mem_RI, unit_nr, unit_nr_dbcsr
      INTEGER(int_8)                                     :: flops_ks_max, flops_p_max, nblks, nflop, &
                                                            nze, nze_3c, nze_3c_1, nze_3c_2, &
                                                            nze_ks, nze_rho
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: batch_ranges_AO, batch_ranges_RI, dist1, &
                                                            dist2
      INTEGER, DIMENSION(2, 1)                           :: bounds_i
      INTEGER, DIMENSION(2, 2)                           :: bounds_ij, bounds_j
      INTEGER, DIMENSION(3)                              :: dims_3c
      REAL(dp)                                           :: memory_3c, occ, occ_3c, occ_3c_1, &
                                                            occ_3c_2, occ_ks, occ_rho, t1, t2, &
                                                            unused
      TYPE(dbt_type)                                     :: ks_t, ks_tmp, rho_ao_tmp, t_3c_1, &
                                                            t_3c_3, tensor_old
      TYPE(mp_para_env_type), POINTER                    :: para_env

      IF (.NOT. fac > EPSILON(0.0_dp)) RETURN

      CALL timeset(routineN, handle)

      NULLIFY (para_env)

      ! get a useful output_unit
      unit_nr_dbcsr = ri_data%unit_nr_dbcsr
      unit_nr = ri_data%unit_nr

      CALL get_qs_env(qs_env, para_env=para_env)

      CPASSERT(SIZE(ks_matrix, 2) == 1)

      IF (geometry_did_change) THEN
         CALL hfx_ri_pre_scf_Pmat(qs_env, ri_data)
         DO ispin = 1, nspins
            CALL dbt_scale(ri_data%rho_ao_t(ispin, 1), 0.0_dp)
            CALL dbt_scale(ri_data%ks_t(ispin, 1), 0.0_dp)
         END DO
      END IF

      nblks = dbt_get_num_blocks_total(ri_data%t_3c_int_ctr_2(1, 1))
      IF (nblks == 0) THEN
         CPABORT("3-center integrals are not available (first call requires geometry_did_change=.TRUE.)")
      END IF

      n_mem = ri_data%n_mem
      n_mem_RI = ri_data%n_mem_RI

      CALL dbt_create(ks_matrix(1, 1)%matrix, ks_tmp)
      CALL dbt_create(rho_ao(1, 1)%matrix, rho_ao_tmp)

      CALL create_2c_tensor(ks_t, dist1, dist2, ri_data%pgrid_2d, &
                            ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                            name="(AO | AO)")
      DEALLOCATE (dist1, dist2)

      CALL dbt_create(ri_data%t_3c_int_ctr_2(1, 1), t_3c_1)
      CALL dbt_create(ri_data%t_3c_int_ctr_1(1, 1), t_3c_3)

      CALL para_env%sync()
      t1 = m_walltime()

      flops_ks_max = 0; flops_p_max = 0

      ALLOCATE (batch_ranges_RI(ri_data%n_mem_RI + 1))
      ALLOCATE (batch_ranges_AO(ri_data%n_mem + 1))
      batch_ranges_RI(:ri_data%n_mem_RI) = ri_data%starts_array_RI_mem_block(:)
      batch_ranges_RI(ri_data%n_mem_RI + 1) = ri_data%ends_array_RI_mem_block(ri_data%n_mem_RI) + 1
      batch_ranges_AO(:ri_data%n_mem) = ri_data%starts_array_mem_block(:)
      batch_ranges_AO(ri_data%n_mem + 1) = ri_data%ends_array_mem_block(ri_data%n_mem) + 1

      memory_3c = 0.0_dp
      DO ispin = 1, nspins

         CALL get_tensor_occupancy(ri_data%t_3c_int_ctr_2(1, 1), nze_3c, occ_3c)

         nze_rho = 0
         occ_rho = 0.0_dp
         nze_3c_1 = 0
         occ_3c_1 = 0.0_dp
         nze_3c_2 = 0
         occ_3c_2 = 0.0_dp

         CALL dbt_copy_matrix_to_tensor(rho_ao(ispin, 1)%matrix, rho_ao_tmp)

         ! We work with Delta P, the difference between the previous and current SCF
         ! density matrices, to increase sparsity. For low-spin ROKS, consecutive calls
         ! may correspond to different spin configurations within the same SCF iteration.
         CALL dbt_scale(ri_data%rho_ao_t(ispin, 1), -1.0_dp)
         CALL dbt_copy(rho_ao_tmp, ri_data%rho_ao_t(ispin, 1), summation=.TRUE., move_data=.TRUE.)

         CALL get_tensor_occupancy(ri_data%rho_ao_t(ispin, 1), nze_rho, occ_rho)

         CALL dbt_batched_contract_init(ri_data%t_3c_int_ctr_1(1, 1), batch_range_1=batch_ranges_AO, &
                                        batch_range_2=batch_ranges_RI)
         CALL dbt_batched_contract_init(t_3c_3, batch_range_1=batch_ranges_AO, batch_range_2=batch_ranges_RI)

         CALL dbt_create(ri_data%t_3c_int_ctr_1(1, 1), tensor_old)

         DO i_mem = 1, n_mem

            CALL dbt_batched_contract_init(ri_data%rho_ao_t(ispin, 1))
            CALL dbt_batched_contract_init(ri_data%t_3c_int_ctr_2(1, 1), batch_range_2=batch_ranges_RI, &
                                           batch_range_3=batch_ranges_AO)
            CALL dbt_batched_contract_init(t_3c_1, batch_range_2=batch_ranges_RI, batch_range_3=batch_ranges_AO)
            DO j_mem = 1, n_mem_RI

               CALL timeset(routineN//"_Px3C", handle2)

               CALL dbt_get_info(t_3c_1, nfull_total=dims_3c)
               bounds_i(:, 1) = [ri_data%starts_array_mem(i_mem), ri_data%ends_array_mem(i_mem)]
               bounds_j(:, 1) = [1, dims_3c(1)]
               bounds_j(:, 2) = [ri_data%starts_array_RI_mem(j_mem), ri_data%ends_array_RI_mem(j_mem)]

               CALL dbt_contract(1.0_dp, ri_data%rho_ao_t(ispin, 1), ri_data%t_3c_int_ctr_2(1, 1), &
                                 0.0_dp, t_3c_1, &
                                 contract_1=[2], notcontract_1=[1], &
                                 contract_2=[3], notcontract_2=[1, 2], &
                                 map_1=[3], map_2=[1, 2], filter_eps=ri_data%filter_eps, &
                                 bounds_2=bounds_i, &
                                 bounds_3=bounds_j, &
                                 unit_nr=unit_nr_dbcsr, &
                                 flop=nflop)

               CALL timestop(handle2)

               ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

               CALL get_tensor_occupancy(t_3c_1, nze, occ)
               nze_3c_1 = nze_3c_1 + nze
               occ_3c_1 = occ_3c_1 + occ

               CALL timeset(routineN//"_copy_2", handle2)
               CALL dbt_copy(t_3c_1, t_3c_3, order=[3, 2, 1], move_data=.TRUE.)
               CALL timestop(handle2)

               bounds_ij(:, 1) = [ri_data%starts_array_mem(i_mem), ri_data%ends_array_mem(i_mem)]
               bounds_ij(:, 2) = [ri_data%starts_array_RI_mem(j_mem), ri_data%ends_array_RI_mem(j_mem)]

               CALL decompress_tensor(tensor_old, ri_data%blk_indices(i_mem, j_mem)%ind, &
                                      ri_data%store_3c(i_mem, j_mem), ri_data%filter_eps_storage)

               CALL dbt_copy(tensor_old, ri_data%t_3c_int_ctr_1(1, 1), move_data=.TRUE.)

               CALL get_tensor_occupancy(ri_data%t_3c_int_ctr_1(1, 1), nze, occ)
               nze_3c_2 = nze_3c_2 + nze
               occ_3c_2 = occ_3c_2 + occ
               CALL timeset(routineN//"_KS", handle2)
               CALL dbt_batched_contract_init(ks_t)
               CALL dbt_contract(-fac, ri_data%t_3c_int_ctr_1(1, 1), t_3c_3, &
                                 1.0_dp, ks_t, &
                                 contract_1=[1, 2], notcontract_1=[3], &
                                 contract_2=[1, 2], notcontract_2=[3], &
                                 map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps/n_mem, &
                                 bounds_1=bounds_ij, &
                                 unit_nr=unit_nr_dbcsr, &
                                 flop=nflop, move_data=.TRUE.)

               CALL dbt_batched_contract_finalize(ks_t, unit_nr=unit_nr_dbcsr)
               CALL timestop(handle2)

               ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

            END DO
            CALL dbt_batched_contract_finalize(ri_data%rho_ao_t(ispin, 1), unit_nr=unit_nr_dbcsr)
            CALL dbt_batched_contract_finalize(ri_data%t_3c_int_ctr_2(1, 1))
            CALL dbt_batched_contract_finalize(t_3c_1)
         END DO
         CALL dbt_batched_contract_finalize(ri_data%t_3c_int_ctr_1(1, 1))
         CALL dbt_batched_contract_finalize(t_3c_3)

         DO j_mem = 1, n_mem_RI
            DO i_mem = 1, n_mem
               ASSOCIATE (blk_indices => ri_data%blk_indices(i_mem, j_mem), t_3c => ri_data%t_3c_int_ctr_1(1, 1))
                  CALL decompress_tensor(tensor_old, blk_indices%ind, &
                                         ri_data%store_3c(i_mem, j_mem), ri_data%filter_eps_storage)
                  CALL dbt_copy(tensor_old, t_3c, move_data=.TRUE.)

                  unused = 0
                  CALL compress_tensor(t_3c, blk_indices%ind, ri_data%store_3c(i_mem, j_mem), &
                                       ri_data%filter_eps_storage, unused)
               END ASSOCIATE
            END DO
         END DO

         CALL dbt_destroy(tensor_old)

         CALL get_tensor_occupancy(ks_t, nze_ks, occ_ks)

         !rho_ao_t holds the density difference, and ks_t is built upon it => need the full picture
         CALL dbt_copy_matrix_to_tensor(rho_ao(ispin, 1)%matrix, rho_ao_tmp)
         CALL dbt_copy(rho_ao_tmp, ri_data%rho_ao_t(ispin, 1), move_data=.TRUE.)
         CALL dbt_copy(ks_t, ri_data%ks_t(ispin, 1), summation=.TRUE., move_data=.TRUE.)

         CALL dbt_copy(ri_data%ks_t(ispin, 1), ks_tmp)
         CALL dbt_copy_tensor_to_matrix(ks_tmp, ks_matrix(ispin, 1)%matrix, summation=.TRUE.)
         CALL dbt_clear(ks_tmp)

         IF (unit_nr > 0 .AND. geometry_did_change) THEN
            WRITE (unit_nr, '(T6,A,T63,ES7.1,1X,A1,1X,F7.3,A1)') &
               'Occupancy of density matrix P:', REAL(nze_rho, dp), '/', occ_rho*100, '%'
            WRITE (unit_nr, '(T6,A,T63,ES7.1,1X,A1,1X,F7.3,A1)') &
               'Occupancy of 3c ints:', REAL(nze_3c, dp), '/', occ_3c*100, '%'
            WRITE (unit_nr, '(T6,A,T63,ES7.1,1X,A1,1X,F7.3,A1)') &
               'Occupancy after contraction with K:', REAL(nze_3c_2, dp), '/', occ_3c_2*100, '%'
            WRITE (unit_nr, '(T6,A,T63,ES7.1,1X,A1,1X,F7.3,A1)') &
               'Occupancy after contraction with P:', REAL(nze_3c_1, dp), '/', occ_3c_1*100, '%'
            WRITE (unit_nr, '(T6,A,T63,ES7.1,1X,A1,1X,F7.3,A1)') &
               'Occupancy of Kohn-Sham matrix:', REAL(nze_ks, dp), '/', occ_ks*100, '%'
         END IF

      END DO

      CALL para_env%sync()
      t2 = m_walltime()

      ri_data%dbcsr_time = ri_data%dbcsr_time + t2 - t1

      CALL dbt_destroy(t_3c_1)
      CALL dbt_destroy(t_3c_3)

      CALL dbt_destroy(rho_ao_tmp)
      CALL dbt_destroy(ks_t)
      CALL dbt_destroy(ks_tmp)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_update_ks_Pmat

! **************************************************************************************************
!> \brief Implementation based on the MO flavor
!> \param qs_env ...
!> \param ri_data ...
!> \param nspins ...
!> \param hf_fraction ...
!> \param mo_coeff ...
!> \param use_virial ...
!> \note There is no response code for forces with the MO flavor
! **************************************************************************************************
   SUBROUTINE hfx_ri_forces_mo(qs_env, ri_data, nspins, hf_fraction, mo_coeff, use_virial)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      INTEGER, INTENT(IN)                                :: nspins
      REAL(dp), INTENT(IN)                               :: hf_fraction
      TYPE(dbcsr_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      LOGICAL, INTENT(IN), OPTIONAL                      :: use_virial

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'hfx_ri_forces_mo'

      INTEGER :: dummy_int, handle, i_mem, i_xyz, ibasis, ispin, j_mem, k_mem, n_mem, n_mem_input, &
         n_mem_input_RI, n_mem_RI, n_mem_RI_fit, n_mos, natom, nkind, unit_nr_dbcsr
      INTEGER(int_8)                                     :: nflop
      INTEGER, ALLOCATABLE, DIMENSION(:) :: atom_of_kind, batch_blk_end, batch_blk_start, &
         batch_end, batch_end_RI, batch_end_RI_fit, batch_ranges, batch_ranges_RI, &
         batch_ranges_RI_fit, batch_start, batch_start_RI, batch_start_RI_fit, bsizes_MO, dist1, &
         dist2, dist3, idx_to_at_AO, idx_to_at_RI, kind_of
      INTEGER, DIMENSION(2, 1)                           :: bounds_ctr_1d
      INTEGER, DIMENSION(2, 2)                           :: bounds_ctr_2d
      INTEGER, DIMENSION(3)                              :: pdims
      LOGICAL                                            :: use_virial_prv
      REAL(dp)                                           :: pref, spin_fac, t1, t2
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(block_ind_type), ALLOCATABLE, DIMENSION(:, :) :: t_3c_der_AO_ind, t_3c_der_RI_ind
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dbt_pgrid_type)                               :: pgrid_1, pgrid_2
      TYPE(dbt_type) :: t_2c_RI, t_2c_RI_inv, t_2c_RI_met, t_2c_RI_PQ, t_2c_tmp, t_3c_0, t_3c_1, &
         t_3c_2, t_3c_3, t_3c_4, t_3c_5, t_3c_6, t_3c_ao_ri_ao, t_3c_ao_ri_mo, t_3c_desymm, &
         t_3c_mo_ri_ao, t_3c_mo_ri_mo, t_3c_ri_ao_ao, t_3c_RI_ctr, t_3c_ri_mo_mo, &
         t_3c_ri_mo_mo_fit, t_3c_work, t_mo_coeff, t_mo_cpy
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:) :: t_2c_der_metric, t_2c_der_RI, t_2c_MO_AO, &
         t_2c_MO_AO_ctr, t_3c_der_AO, t_3c_der_AO_ctr_1, t_3c_der_RI, t_3c_der_RI_ctr_1, &
         t_3c_der_RI_ctr_2
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:), TARGET                            :: basis_set_AO, basis_set_RI
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis, ri_basis
      TYPE(hfx_compression_type), ALLOCATABLE, &
         DIMENSION(:, :)                                 :: t_3c_der_AO_comp, t_3c_der_RI_comp
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      ! 1) Precompute the derivatives that are needed (3c, 3c RI and metric)
      ! 2) Go over batched of occupied MOs so as to save memory and optimize contractions
      ! 3) Contract all 3c integrals and derivatives with MO coeffs
      ! 4) Contract relevant quantities with the inverse 2c RI (metric or pot)
      ! 5) First force contribution with the 2c RI derivative d/dx (Q|R)
      ! 6) If metric, do the additional contraction  with S_pq^-1 (Q|R)
      ! 7) Do the force contribution due to 3c integrals (a'b|P) and (ab|P')
      ! 8) If metric, do the last force contribution due to d/dx S^-1 (First contract (ab|P), then S^-1)

      use_virial_prv = .FALSE.
      IF (PRESENT(use_virial)) use_virial_prv = use_virial
      IF (use_virial_prv) THEN
         CPABORT("Stress tensor with RI-HFX MO flavor not implemented.")
      END IF

      unit_nr_dbcsr = ri_data%unit_nr_dbcsr

      CALL get_qs_env(qs_env, natom=natom, particle_set=particle_set, nkind=nkind, &
                      atomic_kind_set=atomic_kind_set, cell=cell, force=force, &
                      matrix_s=matrix_s, para_env=para_env, dft_control=dft_control, &
                      qs_kind_set=qs_kind_set)

      pdims(:) = 0
      CALL dbt_pgrid_create(para_env, pdims, pgrid_1, tensor_dims=[SIZE(ri_data%bsizes_AO_split), &
                                                                   SIZE(ri_data%bsizes_RI_split), &
                                                                   SIZE(ri_data%bsizes_AO_split)])
      pdims(:) = 0
      CALL dbt_pgrid_create(para_env, pdims, pgrid_2, tensor_dims=[SIZE(ri_data%bsizes_RI_split), &
                                                                   SIZE(ri_data%bsizes_AO_split), &
                                                                   SIZE(ri_data%bsizes_AO_split)])

      CALL create_3c_tensor(t_3c_ao_ri_ao, dist1, dist2, dist3, pgrid_1, &
                            ri_data%bsizes_AO_split, ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, &
                            [1, 2], [3], name="(AO RI | AO)")
      DEALLOCATE (dist1, dist2, dist3)
      CALL create_3c_tensor(t_3c_ri_ao_ao, dist1, dist2, dist3, pgrid_2, &
                            ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                            [1], [2, 3], name="(RI | AO AO)")
      DEALLOCATE (dist1, dist2, dist3)

      ALLOCATE (basis_set_RI(nkind), basis_set_AO(nkind))
      CALL basis_set_list_setup(basis_set_RI, ri_data%ri_basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, basis=basis_set_RI)
      CALL basis_set_list_setup(basis_set_AO, ri_data%orb_basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, basis=basis_set_AO)

      DO ibasis = 1, SIZE(basis_set_AO)
         orb_basis => basis_set_AO(ibasis)%gto_basis_set
         CALL init_interaction_radii_orb_basis(orb_basis, ri_data%eps_pgf_orb)
         ri_basis => basis_set_RI(ibasis)%gto_basis_set
         CALL init_interaction_radii_orb_basis(ri_basis, ri_data%eps_pgf_orb)
      END DO

      ALLOCATE (t_2c_der_metric(3), t_2c_der_RI(3), t_2c_MO_AO(3), t_2c_MO_AO_ctr(3), t_3c_der_AO(3), &
                t_3c_der_AO_ctr_1(3), t_3c_der_RI(3), t_3c_der_RI_ctr_1(3), t_3c_der_RI_ctr_2(3))

      ! 1) Precompute the derivatives
      CALL precalc_derivatives(t_3c_der_RI_comp, t_3c_der_AO_comp, t_3c_der_RI_ind, t_3c_der_AO_ind, &
                               t_2c_der_RI, t_2c_der_metric, t_3c_ri_ao_ao, &
                               basis_set_AO, basis_set_RI, ri_data, qs_env)

      DO ibasis = 1, SIZE(basis_set_AO)
         orb_basis => basis_set_AO(ibasis)%gto_basis_set
         ri_basis => basis_set_RI(ibasis)%gto_basis_set
         CALL init_interaction_radii_orb_basis(orb_basis, dft_control%qs_control%eps_pgf_orb)
         CALL init_interaction_radii_orb_basis(ri_basis, dft_control%qs_control%eps_pgf_orb)
      END DO

      n_mem = SIZE(t_3c_der_RI_comp, 1)
      DO i_xyz = 1, 3
         CALL dbt_create(t_3c_ao_ri_ao, t_3c_der_RI(i_xyz))
         CALL dbt_create(t_3c_ao_ri_ao, t_3c_der_AO(i_xyz))

         DO i_mem = 1, n_mem
            CALL decompress_tensor(t_3c_ri_ao_ao, t_3c_der_RI_ind(i_mem, i_xyz)%ind, &
                                   t_3c_der_RI_comp(i_mem, i_xyz), ri_data%filter_eps_storage)
            CALL dbt_copy(t_3c_ri_ao_ao, t_3c_der_RI(i_xyz), order=[2, 1, 3], move_data=.TRUE., summation=.TRUE.)

            CALL decompress_tensor(t_3c_ri_ao_ao, t_3c_der_AO_ind(i_mem, i_xyz)%ind, &
                                   t_3c_der_AO_comp(i_mem, i_xyz), ri_data%filter_eps_storage)
            CALL dbt_copy(t_3c_ri_ao_ao, t_3c_der_AO(i_xyz), order=[2, 1, 3], move_data=.TRUE., summation=.TRUE.)
         END DO
      END DO

      DO i_xyz = 1, 3
         DO i_mem = 1, n_mem
            CALL dealloc_containers(t_3c_der_AO_comp(i_mem, i_xyz), dummy_int)
            CALL dealloc_containers(t_3c_der_RI_comp(i_mem, i_xyz), dummy_int)
         END DO
      END DO
      DEALLOCATE (t_3c_der_AO_ind, t_3c_der_RI_ind)

      ! Get the 3c integrals (desymmetrized)
      CALL dbt_create(t_3c_ao_ri_ao, t_3c_desymm)
      CALL dbt_copy(ri_data%t_3c_int_ctr_1(1, 1), t_3c_desymm)
      CALL dbt_copy(ri_data%t_3c_int_ctr_1(1, 1), t_3c_desymm, order=[3, 2, 1], &
                    summation=.TRUE., move_data=.TRUE.)

      CALL dbt_destroy(t_3c_ao_ri_ao)
      CALL dbt_destroy(t_3c_ri_ao_ao)

      ! Some utilities
      spin_fac = 0.5_dp
      IF (nspins == 2) spin_fac = 1.0_dp

      ALLOCATE (idx_to_at_RI(SIZE(ri_data%bsizes_RI_split)))
      CALL get_idx_to_atom(idx_to_at_RI, ri_data%bsizes_RI_split, ri_data%bsizes_RI)

      ALLOCATE (idx_to_at_AO(SIZE(ri_data%bsizes_AO_split)))
      CALL get_idx_to_atom(idx_to_at_AO, ri_data%bsizes_AO_split, ri_data%bsizes_AO)

      CALL get_atomic_kind_set(atomic_kind_set, kind_of=kind_of, atom_of_kind=atom_of_kind)

      ! 2-center RI tensors
      CALL create_2c_tensor(t_2c_RI, dist1, dist2, ri_data%pgrid_2d, &
                            ri_data%bsizes_RI_split, ri_data%bsizes_RI_split, name="(RI | RI)")
      DEALLOCATE (dist1, dist2)

      CALL create_2c_tensor(t_2c_RI_PQ, dist1, dist2, ri_data%pgrid_2d, &
                            ri_data%bsizes_RI_fit, ri_data%bsizes_RI_fit, name="(RI | RI)")
      DEALLOCATE (dist1, dist2)

      IF (.NOT. ri_data%same_op) THEN
         !precompute the (P|Q)*S^-1 product
         CALL dbt_create(t_2c_RI_PQ, t_2c_RI_inv)
         CALL dbt_create(t_2c_RI_PQ, t_2c_RI_met)
         CALL dbt_create(ri_data%t_2c_inv(1, 1), t_2c_tmp)

         CALL dbt_contract(1.0_dp, ri_data%t_2c_inv(1, 1), ri_data%t_2c_pot(1, 1), &
                           0.0_dp, t_2c_tmp, &
                           contract_1=[2], notcontract_1=[1], &
                           contract_2=[1], notcontract_2=[2], &
                           map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                           unit_nr=unit_nr_dbcsr, flop=nflop)
         ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

         CALL dbt_copy(t_2c_tmp, t_2c_RI_inv, move_data=.TRUE.)
         CALL dbt_destroy(t_2c_tmp)
      END IF

      !3 loops in MO force evaluations. To be consistent with input MEMORY_CUT, need to take the cubic root
      !No need to cut memory further because SCF tensors already dense
      n_mem_input = FLOOR((ri_data%n_mem_input - 0.1_dp)**(1._dp/3._dp)) + 1
      n_mem_input_RI = FLOOR((ri_data%n_mem_input - 0.1_dp)/n_mem_input**2) + 1

      !batches on RI_split and RI_fit blocks
      n_mem_RI = n_mem_input_RI
      CALL create_tensor_batches(ri_data%bsizes_RI_split, n_mem_RI, batch_start_RI, batch_end_RI, &
                                 batch_blk_start, batch_blk_end)
      ALLOCATE (batch_ranges_RI(n_mem_RI + 1))
      batch_ranges_RI(1:n_mem_RI) = batch_blk_start(1:n_mem_RI)
      batch_ranges_RI(n_mem_RI + 1) = batch_blk_end(n_mem_RI) + 1
      DEALLOCATE (batch_blk_start, batch_blk_end)

      n_mem_RI_fit = n_mem_input_RI
      CALL create_tensor_batches(ri_data%bsizes_RI_fit, n_mem_RI_fit, batch_start_RI_fit, batch_end_RI_fit, &
                                 batch_blk_start, batch_blk_end)
      ALLOCATE (batch_ranges_RI_fit(n_mem_RI_fit + 1))
      batch_ranges_RI_fit(1:n_mem_RI_fit) = batch_blk_start(1:n_mem_RI_fit)
      batch_ranges_RI_fit(n_mem_RI_fit + 1) = batch_blk_end(n_mem_RI_fit) + 1
      DEALLOCATE (batch_blk_start, batch_blk_end)

      DO ispin = 1, nspins

         ! 2 )Prepare the batches for this spin
         CALL dbcsr_get_info(mo_coeff(ispin), nfullcols_total=n_mos)
         !note: optimized GPU block size for SCF is 64x1x64. Here we do 8x8x64
         CALL split_block_sizes([n_mos], bsizes_MO, max_size=FLOOR(SQRT(ri_data%max_bsize_MO - 0.1_dp)) + 1)

         !batching on MO blocks
         n_mem = n_mem_input
         CALL create_tensor_batches(bsizes_MO, n_mem, batch_start, batch_end, &
                                    batch_blk_start, batch_blk_end)
         ALLOCATE (batch_ranges(n_mem + 1))
         batch_ranges(1:n_mem) = batch_blk_start(1:n_mem)
         batch_ranges(n_mem + 1) = batch_blk_end(n_mem) + 1
         DEALLOCATE (batch_blk_start, batch_blk_end)

         ! Initialize the different tensors needed (Note: keep MO coeffs as (MO | AO) for less transpose)
         CALL create_2c_tensor(t_mo_coeff, dist1, dist2, ri_data%pgrid_2d, bsizes_MO, &
                               ri_data%bsizes_AO_split, name="MO coeffs")
         DEALLOCATE (dist1, dist2)
         CALL dbt_create(mo_coeff(ispin), t_2c_tmp, name="MO coeffs")
         CALL dbt_copy_matrix_to_tensor(mo_coeff(ispin), t_2c_tmp)
         CALL dbt_copy(t_2c_tmp, t_mo_coeff, order=[2, 1], move_data=.TRUE.)
         CALL dbt_destroy(t_2c_tmp)

         CALL dbt_create(t_mo_coeff, t_mo_cpy)
         CALL dbt_copy(t_mo_coeff, t_mo_cpy)
         DO i_xyz = 1, 3
            CALL dbt_create(t_mo_coeff, t_2c_MO_AO_ctr(i_xyz))
            CALL dbt_create(t_mo_coeff, t_2c_MO_AO(i_xyz))
         END DO

         CALL create_3c_tensor(t_3c_ao_ri_mo, dist1, dist2, dist3, pgrid_1, ri_data%bsizes_AO_split, &
                               ri_data%bsizes_RI_split, bsizes_MO, [1, 2], [3], name="(AO RI| MO)")
         DEALLOCATE (dist1, dist2, dist3)

         CALL dbt_create(t_3c_ao_ri_mo, t_3c_0)
         CALL dbt_destroy(t_3c_ao_ri_mo)

         CALL create_3c_tensor(t_3c_mo_ri_ao, dist1, dist2, dist3, pgrid_1, bsizes_MO, ri_data%bsizes_RI_split, &
                               ri_data%bsizes_AO_split, [1, 2], [3], name="(MO RI | AO)")
         DEALLOCATE (dist1, dist2, dist3)
         CALL dbt_create(t_3c_mo_ri_ao, t_3c_1)

         DO i_xyz = 1, 3
            CALL dbt_create(t_3c_mo_ri_ao, t_3c_der_RI_ctr_1(i_xyz))
            CALL dbt_create(t_3c_mo_ri_ao, t_3c_der_AO_ctr_1(i_xyz))
         END DO

         CALL create_3c_tensor(t_3c_mo_ri_mo, dist1, dist2, dist3, pgrid_1, bsizes_MO, &
                               ri_data%bsizes_RI_split, bsizes_MO, [1, 2], [3], name="(MO RI | MO)")
         DEALLOCATE (dist1, dist2, dist3)
         CALL dbt_create(t_3c_mo_ri_mo, t_3c_work)

         CALL create_3c_tensor(t_3c_ri_mo_mo, dist1, dist2, dist3, pgrid_2, ri_data%bsizes_RI_split, &
                               bsizes_MO, bsizes_MO, [1], [2, 3], name="(RI| MO MO)")
         DEALLOCATE (dist1, dist2, dist3)

         CALL dbt_create(t_3c_ri_mo_mo, t_3c_2)
         CALL dbt_create(t_3c_ri_mo_mo, t_3c_3)
         CALL dbt_create(t_3c_ri_mo_mo, t_3c_RI_ctr)
         DO i_xyz = 1, 3
            CALL dbt_create(t_3c_ri_mo_mo, t_3c_der_RI_ctr_2(i_xyz))
         END DO

         !Very large RI_fit blocks => new pgrid to make sure distribution is ideal
         pdims(:) = 0
         CALL create_3c_tensor(t_3c_ri_mo_mo_fit, dist1, dist2, dist3, pgrid_2, ri_data%bsizes_RI_fit, &
                               bsizes_MO, bsizes_MO, [1], [2, 3], name="(RI| MO MO)")
         DEALLOCATE (dist1, dist2, dist3)

         CALL dbt_create(t_3c_ri_mo_mo_fit, t_3c_4)
         CALL dbt_create(t_3c_ri_mo_mo_fit, t_3c_5)
         CALL dbt_create(t_3c_ri_mo_mo_fit, t_3c_6)

         CALL dbt_batched_contract_init(t_3c_desymm, batch_range_2=batch_ranges_RI)
         CALL dbt_batched_contract_init(t_3c_0, batch_range_2=batch_ranges_RI, batch_range_3=batch_ranges)

         DO i_xyz = 1, 3
            CALL dbt_batched_contract_init(t_3c_der_AO(i_xyz), batch_range_2=batch_ranges_RI)
            CALL dbt_batched_contract_init(t_3c_der_RI(i_xyz), batch_range_2=batch_ranges_RI)
         END DO

         CALL para_env%sync()
         t1 = m_walltime()

         ! 2) Loop over batches
         DO i_mem = 1, n_mem

            bounds_ctr_1d(1, 1) = batch_start(i_mem)
            bounds_ctr_1d(2, 1) = batch_end(i_mem)

            bounds_ctr_2d(1, 1) = 1
            bounds_ctr_2d(2, 1) = SUM(ri_data%bsizes_AO)

            ! 3) Do the first AO to MO contraction here
            CALL timeset(routineN//"_AO2MO_1", handle)
            CALL dbt_batched_contract_init(t_mo_coeff)
            DO k_mem = 1, n_mem_RI
               bounds_ctr_2d(1, 2) = batch_start_RI(k_mem)
               bounds_ctr_2d(2, 2) = batch_end_RI(k_mem)

               CALL dbt_contract(1.0_dp, t_mo_coeff, t_3c_desymm, &
                                 1.0_dp, t_3c_0, &
                                 contract_1=[2], notcontract_1=[1], &
                                 contract_2=[3], notcontract_2=[1, 2], &
                                 map_1=[3], map_2=[1, 2], filter_eps=ri_data%filter_eps, &
                                 bounds_2=bounds_ctr_1d, &
                                 bounds_3=bounds_ctr_2d, &
                                 unit_nr=unit_nr_dbcsr, flop=nflop)
               ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
            END DO
            CALL dbt_copy(t_3c_0, t_3c_1, order=[3, 2, 1], move_data=.TRUE.)

            DO i_xyz = 1, 3
               DO k_mem = 1, n_mem_RI
                  bounds_ctr_2d(1, 2) = batch_start_RI(k_mem)
                  bounds_ctr_2d(2, 2) = batch_end_RI(k_mem)

                  CALL dbt_contract(1.0_dp, t_mo_coeff, t_3c_der_AO(i_xyz), &
                                    1.0_dp, t_3c_0, &
                                    contract_1=[2], notcontract_1=[1], &
                                    contract_2=[3], notcontract_2=[1, 2], &
                                    map_1=[3], map_2=[1, 2], filter_eps=ri_data%filter_eps, &
                                    bounds_2=bounds_ctr_1d, &
                                    bounds_3=bounds_ctr_2d, &
                                    unit_nr=unit_nr_dbcsr, flop=nflop)
                  ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
               END DO
               CALL dbt_copy(t_3c_0, t_3c_der_AO_ctr_1(i_xyz), order=[3, 2, 1], move_data=.TRUE.)

               DO k_mem = 1, n_mem_RI
                  bounds_ctr_2d(1, 2) = batch_start_RI(k_mem)
                  bounds_ctr_2d(2, 2) = batch_end_RI(k_mem)

                  CALL dbt_contract(1.0_dp, t_mo_coeff, t_3c_der_RI(i_xyz), &
                                    1.0_dp, t_3c_0, &
                                    contract_1=[2], notcontract_1=[1], &
                                    contract_2=[3], notcontract_2=[1, 2], &
                                    map_1=[3], map_2=[1, 2], filter_eps=ri_data%filter_eps, &
                                    bounds_2=bounds_ctr_1d, &
                                    bounds_3=bounds_ctr_2d, &
                                    unit_nr=unit_nr_dbcsr, flop=nflop)
                  ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
               END DO
               CALL dbt_copy(t_3c_0, t_3c_der_RI_ctr_1(i_xyz), order=[3, 2, 1], move_data=.TRUE.)
            END DO
            CALL dbt_batched_contract_finalize(t_mo_coeff)
            CALL timestop(handle)

            CALL dbt_batched_contract_init(t_3c_1, batch_range_1=batch_ranges, batch_range_2=batch_ranges_RI)
            CALL dbt_batched_contract_init(t_3c_work, batch_range_1=batch_ranges, batch_range_2=batch_ranges_RI, &
                                           batch_range_3=batch_ranges)
            CALL dbt_batched_contract_init(t_3c_2, batch_range_2=batch_ranges, batch_range_3=batch_ranges)
            CALL dbt_batched_contract_init(t_3c_3, batch_range_1=batch_ranges_RI, &
                                           batch_range_2=batch_ranges, batch_range_3=batch_ranges)

            CALL dbt_batched_contract_init(t_3c_4, batch_range_1=batch_ranges_RI_fit, &
                                           batch_range_2=batch_ranges, batch_range_3=batch_ranges)
            CALL dbt_batched_contract_init(t_3c_5, batch_range_2=batch_ranges, batch_range_3=batch_ranges)

            DO i_xyz = 1, 3
               CALL dbt_batched_contract_init(t_3c_der_RI_ctr_1(i_xyz), batch_range_1=batch_ranges, &
                                              batch_range_2=batch_ranges_RI)
               CALL dbt_batched_contract_init(t_3c_der_AO_ctr_1(i_xyz), batch_range_1=batch_ranges, &
                                              batch_range_2=batch_ranges_RI)

            END DO

            IF (.NOT. ri_data%same_op) THEN
               CALL dbt_batched_contract_init(t_3c_6, batch_range_2=batch_ranges, batch_range_3=batch_ranges)
            END IF

            DO j_mem = 1, n_mem

               bounds_ctr_1d(1, 1) = batch_start(j_mem)
               bounds_ctr_1d(2, 1) = batch_end(j_mem)

               bounds_ctr_2d(1, 1) = batch_start(i_mem)
               bounds_ctr_2d(2, 1) = batch_end(i_mem)

               ! 3) Do the second AO to MO contraction here, followed by the S^-1 contraction
               CALL timeset(routineN//"_AO2MO_2", handle)
               CALL dbt_batched_contract_init(t_mo_coeff)
               DO k_mem = 1, n_mem_RI
                  bounds_ctr_2d(1, 2) = batch_start_RI(k_mem)
                  bounds_ctr_2d(2, 2) = batch_end_RI(k_mem)

                  CALL dbt_contract(1.0_dp, t_mo_coeff, t_3c_1, &
                                    1.0_dp, t_3c_work, &
                                    contract_1=[2], notcontract_1=[1], &
                                    contract_2=[3], notcontract_2=[1, 2], &
                                    map_1=[3], map_2=[1, 2], filter_eps=ri_data%filter_eps, &
                                    bounds_2=bounds_ctr_1d, &
                                    bounds_3=bounds_ctr_2d, &
                                    unit_nr=unit_nr_dbcsr, flop=nflop)
                  ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
               END DO
               CALL dbt_batched_contract_finalize(t_mo_coeff)
               CALL timestop(handle)

               bounds_ctr_2d(1, 1) = batch_start(i_mem)
               bounds_ctr_2d(2, 1) = batch_end(i_mem)
               bounds_ctr_2d(1, 2) = batch_start(j_mem)
               bounds_ctr_2d(2, 2) = batch_end(j_mem)

               ! 4) Contract 3c MO integrals with S^-1 as well
               CALL timeset(routineN//"_2c_inv", handle)
               CALL dbt_copy(t_3c_work, t_3c_3, order=[2, 1, 3], move_data=.TRUE.)
               DO k_mem = 1, n_mem_RI
                  bounds_ctr_1d(1, 1) = batch_start_RI(k_mem)
                  bounds_ctr_1d(2, 1) = batch_end_RI(k_mem)

                  CALL dbt_batched_contract_init(ri_data%t_2c_inv(1, 1))
                  CALL dbt_contract(1.0_dp, ri_data%t_2c_inv(1, 1), t_3c_3, &
                                    1.0_dp, t_3c_2, &
                                    contract_1=[2], notcontract_1=[1], &
                                    contract_2=[1], notcontract_2=[2, 3], &
                                    map_1=[1], map_2=[2, 3], filter_eps=ri_data%filter_eps, &
                                    bounds_1=bounds_ctr_1d, &
                                    bounds_3=bounds_ctr_2d, &
                                    unit_nr=unit_nr_dbcsr, flop=nflop)
                  ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
                  CALL dbt_batched_contract_finalize(ri_data%t_2c_inv(1, 1))
               END DO
               CALL dbt_copy(t_3c_ri_mo_mo, t_3c_3)
               CALL timestop(handle)

               !Only contract (ab|P') with MO coeffs since need AO rep for the force of (a'b|P)
               bounds_ctr_1d(1, 1) = batch_start(j_mem)
               bounds_ctr_1d(2, 1) = batch_end(j_mem)

               bounds_ctr_2d(1, 1) = batch_start(i_mem)
               bounds_ctr_2d(2, 1) = batch_end(i_mem)

               CALL timeset(routineN//"_AO2MO_2", handle)
               CALL dbt_batched_contract_init(t_mo_coeff)
               DO i_xyz = 1, 3
                  DO k_mem = 1, n_mem_RI
                     bounds_ctr_2d(1, 2) = batch_start_RI(k_mem)
                     bounds_ctr_2d(2, 2) = batch_end_RI(k_mem)

                     CALL dbt_contract(1.0_dp, t_mo_coeff, t_3c_der_RI_ctr_1(i_xyz), &
                                       1.0_dp, t_3c_work, &
                                       contract_1=[2], notcontract_1=[1], &
                                       contract_2=[3], notcontract_2=[1, 2], &
                                       map_1=[3], map_2=[1, 2], filter_eps=ri_data%filter_eps, &
                                       bounds_2=bounds_ctr_1d, &
                                       bounds_3=bounds_ctr_2d, &
                                       unit_nr=unit_nr_dbcsr, flop=nflop)
                     ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
                  END DO
                  CALL dbt_copy(t_3c_work, t_3c_der_RI_ctr_2(i_xyz), order=[2, 1, 3], move_data=.TRUE.)
               END DO
               CALL dbt_batched_contract_finalize(t_mo_coeff)
               CALL timestop(handle)

               bounds_ctr_2d(1, 1) = batch_start(i_mem)
               bounds_ctr_2d(2, 1) = batch_end(i_mem)
               bounds_ctr_2d(1, 2) = batch_start(j_mem)
               bounds_ctr_2d(2, 2) = batch_end(j_mem)

               ! 5) Force due to d/dx (P|Q)
               CALL timeset(routineN//"_PQ_der", handle)
               CALL dbt_copy(t_3c_2, t_3c_4, move_data=.TRUE.)
               CALL dbt_copy(t_3c_4, t_3c_5)
               DO k_mem = 1, n_mem_RI_fit
                  bounds_ctr_1d(1, 1) = batch_start_RI_fit(k_mem)
                  bounds_ctr_1d(2, 1) = batch_end_RI_fit(k_mem)

                  CALL dbt_batched_contract_init(t_2c_RI_PQ)
                  CALL dbt_contract(1.0_dp, t_3c_4, t_3c_5, &
                                    1.0_dp, t_2c_RI_PQ, &
                                    contract_1=[2, 3], notcontract_1=[1], &
                                    contract_2=[2, 3], notcontract_2=[1], &
                                    bounds_1=bounds_ctr_2d, &
                                    bounds_2=bounds_ctr_1d, &
                                    map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                                    unit_nr=unit_nr_dbcsr, flop=nflop)
                  ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
                  CALL dbt_batched_contract_finalize(t_2c_RI_PQ)
               END DO
               CALL timestop(handle)

               ! 6) If metric, do the additional contraction  with S_pq^-1 (Q|R) (not on the derivatives)
               IF (.NOT. ri_data%same_op) THEN
                  CALL timeset(routineN//"_metric", handle)
                  DO k_mem = 1, n_mem_RI_fit
                     bounds_ctr_1d(1, 1) = batch_start_RI_fit(k_mem)
                     bounds_ctr_1d(2, 1) = batch_end_RI_fit(k_mem)

                     CALL dbt_batched_contract_init(t_2c_RI_inv)
                     CALL dbt_contract(1.0_dp, t_2c_RI_inv, t_3c_4, &
                                       1.0_dp, t_3c_6, &
                                       contract_1=[2], notcontract_1=[1], &
                                       contract_2=[1], notcontract_2=[2, 3], &
                                       bounds_1=bounds_ctr_1d, &
                                       bounds_3=bounds_ctr_2d, &
                                       map_1=[1], map_2=[2, 3], filter_eps=ri_data%filter_eps, &
                                       unit_nr=unit_nr_dbcsr, flop=nflop)
                     ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
                     CALL dbt_batched_contract_finalize(t_2c_RI_inv)
                  END DO
                  CALL dbt_copy(t_3c_6, t_3c_4, move_data=.TRUE.)

                  ! 8) and get the force due to d/dx S^-1
                  DO k_mem = 1, n_mem_RI_fit
                     bounds_ctr_1d(1, 1) = batch_start_RI_fit(k_mem)
                     bounds_ctr_1d(2, 1) = batch_end_RI_fit(k_mem)

                     CALL dbt_batched_contract_init(t_2c_RI_met)
                     CALL dbt_contract(1.0_dp, t_3c_4, t_3c_5, &
                                       1.0_dp, t_2c_RI_met, &
                                       contract_1=[2, 3], notcontract_1=[1], &
                                       contract_2=[2, 3], notcontract_2=[1], &
                                       bounds_1=bounds_ctr_2d, &
                                       bounds_2=bounds_ctr_1d, &
                                       map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                                       unit_nr=unit_nr_dbcsr, flop=nflop)
                     ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
                     CALL dbt_batched_contract_finalize(t_2c_RI_met)
                  END DO
                  CALL timestop(handle)
               END IF
               CALL dbt_copy(t_3c_ri_mo_mo_fit, t_3c_5)

               ! 7) Do the force contribution due to 3c integrals (a'b|P) and (ab|P')

               ! (ab|P')
               CALL timeset(routineN//"_3c_RI", handle)
               pref = -0.5_dp*2.0_dp*hf_fraction*spin_fac
               CALL dbt_copy(t_3c_4, t_3c_RI_ctr, move_data=.TRUE.)
               CALL get_force_from_3c_trace(force, t_3c_RI_ctr, t_3c_der_RI_ctr_2, atom_of_kind, kind_of, &
                                            idx_to_at_RI, pref)
               CALL timestop(handle)

               ! (a'b|P) Note that derivative remains in AO rep until the actual force evaluation,
               ! which also prevents doing a direct 3-center trace
               bounds_ctr_2d(1, 1) = batch_start(i_mem)
               bounds_ctr_2d(2, 1) = batch_end(i_mem)

               bounds_ctr_1d(1, 1) = batch_start(j_mem)
               bounds_ctr_1d(2, 1) = batch_end(j_mem)

               CALL timeset(routineN//"_3c_AO", handle)
               CALL dbt_copy(t_3c_RI_ctr, t_3c_work, order=[2, 1, 3], move_data=.TRUE.)
               DO i_xyz = 1, 3

                  CALL dbt_batched_contract_init(t_2c_MO_AO_ctr(i_xyz))
                  DO k_mem = 1, n_mem_RI
                     bounds_ctr_2d(1, 2) = batch_start_RI(k_mem)
                     bounds_ctr_2d(2, 2) = batch_end_RI(k_mem)

                     CALL dbt_contract(1.0_dp, t_3c_work, t_3c_der_AO_ctr_1(i_xyz), &
                                       1.0_dp, t_2c_MO_AO_ctr(i_xyz), &
                                       contract_1=[1, 2], notcontract_1=[3], &
                                       contract_2=[1, 2], notcontract_2=[3], &
                                       map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                                       bounds_1=bounds_ctr_2d, &
                                       bounds_2=bounds_ctr_1d, &
                                       unit_nr=unit_nr_dbcsr, flop=nflop)
                     ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
                  END DO
                  CALL dbt_batched_contract_finalize(t_2c_MO_AO_ctr(i_xyz))
               END DO
               CALL timestop(handle)

            END DO !j_mem
            CALL dbt_batched_contract_finalize(t_3c_1)
            CALL dbt_batched_contract_finalize(t_3c_work)
            CALL dbt_batched_contract_finalize(t_3c_2)
            CALL dbt_batched_contract_finalize(t_3c_3)
            CALL dbt_batched_contract_finalize(t_3c_4)
            CALL dbt_batched_contract_finalize(t_3c_5)

            DO i_xyz = 1, 3
               CALL dbt_batched_contract_finalize(t_3c_der_RI_ctr_1(i_xyz))
               CALL dbt_batched_contract_finalize(t_3c_der_AO_ctr_1(i_xyz))
            END DO

            IF (.NOT. ri_data%same_op) THEN
               CALL dbt_batched_contract_finalize(t_3c_6)
            END IF

         END DO !i_mem
         CALL dbt_batched_contract_finalize(t_3c_desymm)
         CALL dbt_batched_contract_finalize(t_3c_0)

         DO i_xyz = 1, 3
            CALL dbt_batched_contract_finalize(t_3c_der_AO(i_xyz))
            CALL dbt_batched_contract_finalize(t_3c_der_RI(i_xyz))
         END DO

         !Force contribution due to 3-center AO derivatives (a'b|P)
         pref = -0.5_dp*4.0_dp*hf_fraction*spin_fac
         DO i_xyz = 1, 3
            CALL dbt_copy(t_2c_MO_AO_ctr(i_xyz), t_2c_MO_AO(i_xyz), move_data=.TRUE.) !ensures matching distributions
            CALL get_mo_ao_force(force, t_mo_cpy, t_2c_MO_AO(i_xyz), atom_of_kind, kind_of, idx_to_at_AO, pref, i_xyz)
            CALL dbt_clear(t_2c_MO_AO(i_xyz))
         END DO

         !Force contribution of d/dx (P|Q)
         pref = 0.5_dp*hf_fraction*spin_fac
         IF (.NOT. ri_data%same_op) pref = -pref

         !Making sure dists of the t_2c_RI tensors match
         CALL dbt_copy(t_2c_RI_PQ, t_2c_RI, move_data=.TRUE.)
         CALL get_2c_der_force(force, t_2c_RI, t_2c_der_RI, atom_of_kind, &
                               kind_of, idx_to_at_RI, pref)
         CALL dbt_clear(t_2c_RI)

         !Force contribution due to the inverse metric
         IF (.NOT. ri_data%same_op) THEN
            pref = 0.5_dp*2.0_dp*hf_fraction*spin_fac

            CALL dbt_copy(t_2c_RI_met, t_2c_RI, move_data=.TRUE.)
            CALL get_2c_der_force(force, t_2c_RI, t_2c_der_metric, atom_of_kind, &
                                  kind_of, idx_to_at_RI, pref)
            CALL dbt_clear(t_2c_RI)
         END IF

         CALL dbt_destroy(t_3c_0)
         CALL dbt_destroy(t_3c_1)
         CALL dbt_destroy(t_3c_2)
         CALL dbt_destroy(t_3c_3)
         CALL dbt_destroy(t_3c_4)
         CALL dbt_destroy(t_3c_5)
         CALL dbt_destroy(t_3c_6)
         CALL dbt_destroy(t_3c_work)
         CALL dbt_destroy(t_3c_RI_ctr)
         CALL dbt_destroy(t_3c_mo_ri_ao)
         CALL dbt_destroy(t_3c_mo_ri_mo)
         CALL dbt_destroy(t_3c_ri_mo_mo)
         CALL dbt_destroy(t_3c_ri_mo_mo_fit)
         CALL dbt_destroy(t_mo_coeff)
         CALL dbt_destroy(t_mo_cpy)
         DO i_xyz = 1, 3
            CALL dbt_destroy(t_2c_MO_AO(i_xyz))
            CALL dbt_destroy(t_2c_MO_AO_ctr(i_xyz))
            CALL dbt_destroy(t_3c_der_RI_ctr_1(i_xyz))
            CALL dbt_destroy(t_3c_der_AO_ctr_1(i_xyz))
            CALL dbt_destroy(t_3c_der_RI_ctr_2(i_xyz))
         END DO
         DEALLOCATE (batch_ranges, batch_start, batch_end)
      END DO !ispin

      ! Clean-up
      CALL dbt_pgrid_destroy(pgrid_1)
      CALL dbt_pgrid_destroy(pgrid_2)
      CALL dbt_destroy(t_3c_desymm)
      CALL dbt_destroy(t_2c_RI)
      CALL dbt_destroy(t_2c_RI_PQ)
      IF (.NOT. ri_data%same_op) THEN
         CALL dbt_destroy(t_2c_RI_met)
         CALL dbt_destroy(t_2c_RI_inv)
      END IF
      DO i_xyz = 1, 3
         CALL dbt_destroy(t_3c_der_AO(i_xyz))
         CALL dbt_destroy(t_3c_der_RI(i_xyz))
         CALL dbt_destroy(t_2c_der_RI(i_xyz))
         IF (.NOT. ri_data%same_op) CALL dbt_destroy(t_2c_der_metric(i_xyz))
      END DO
      CALL dbt_copy(ri_data%t_3c_int_ctr_2(1, 1), ri_data%t_3c_int_ctr_1(1, 1))

      CALL para_env%sync()
      t2 = m_walltime()

      ri_data%dbcsr_time = ri_data%dbcsr_time + t2 - t1

   END SUBROUTINE hfx_ri_forces_mo

! **************************************************************************************************
!> \brief New sparser implementation
!> \param qs_env ...
!> \param ri_data ...
!> \param nspins ...
!> \param hf_fraction ...
!> \param rho_ao ...
!> \param rho_ao_resp ...
!> \param use_virial ...
!> \param resp_only ...
!> \param rescale_factor ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_forces_Pmat(qs_env, ri_data, nspins, hf_fraction, rho_ao, rho_ao_resp, &
                                 use_virial, resp_only, rescale_factor)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      INTEGER, INTENT(IN)                                :: nspins
      REAL(dp), INTENT(IN)                               :: hf_fraction
      TYPE(dbcsr_p_type), DIMENSION(:, :)                :: rho_ao
      TYPE(dbcsr_p_type), DIMENSION(:), OPTIONAL         :: rho_ao_resp
      LOGICAL, INTENT(IN), OPTIONAL                      :: use_virial, resp_only
      REAL(dp), INTENT(IN), OPTIONAL                     :: rescale_factor

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_forces_Pmat'

      INTEGER                                            :: dummy_int, handle, i_mem, i_spin, i_xyz, &
                                                            ibasis, j_mem, j_xyz, k_mem, k_xyz, &
                                                            n_mem, n_mem_RI, natom, nkind, &
                                                            unit_nr_dbcsr
      INTEGER(int_8)                                     :: nflop
      INTEGER, ALLOCATABLE, DIMENSION(:) :: atom_of_kind, batch_end, batch_end_RI, batch_ranges, &
         batch_ranges_RI, batch_start, batch_start_RI, dist1, dist2, dist3, idx_to_at_AO, &
         idx_to_at_RI, kind_of
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_bsize, row_bsize
      INTEGER, DIMENSION(2, 1)                           :: ibounds, jbounds, kbounds
      INTEGER, DIMENSION(2, 2)                           :: ijbounds
      INTEGER, DIMENSION(2, 3)                           :: bounds_cpy
      LOGICAL                                            :: do_resp, inverse_exchange, &
                                                            resp_only_prv, use_virial_prv
      REAL(dp)                                           :: pref, spin_fac, t1, t2
      REAL(dp), DIMENSION(3, 3)                          :: work_virial
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(block_ind_type), ALLOCATABLE, DIMENSION(:, :) :: t_3c_der_AO_ind, t_3c_der_RI_ind
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_distribution_type), POINTER             :: dbcsr_dist
      TYPE(dbcsr_type)                                   :: dbcsr_tmp, virial_trace
      TYPE(dbt_type) :: rho_ao_1, rho_ao_2, t_2c_RI, t_2c_RI_tmp, t_2c_tmp, t_2c_virial, t_3c_1, &
         t_3c_2, t_3c_3, t_3c_4, t_3c_5, t_3c_ao_ri_ao, t_3c_help_1, t_3c_help_2, t_3c_int, &
         t_3c_int_2, t_3c_inverse_covector, t_3c_ri_ao_ao, t_3c_sparse, t_3c_virial, t_R, t_SVS
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:)          :: t_2c_der_metric, t_2c_der_RI, &
                                                            t_3c_der_AO, t_3c_der_RI
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:), TARGET                            :: basis_set_AO, basis_set_RI
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis, ri_basis
      TYPE(hfx_compression_type), ALLOCATABLE, &
         DIMENSION(:, :)                                 :: t_3c_der_AO_comp, t_3c_der_RI_comp
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_3c_type)                        :: nl_3c
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl_2c_met, nl_2c_pot
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_upf_inverse_scf_type), POINTER             :: inverse
      TYPE(virial_type), POINTER                         :: virial

      !The idea is the following: we need to compute the gradients
      ! d/dx [P_ab P_cd (acP) S^-1_PQ (Q|R) S^-1_RS (Sbd)]
      ! Which we do in a few steps:
      ! 1) Contract the density matrices with the 3c integrals: M_acS = P_ab P_cd (Sbd)
      ! 2) Calculate the 3c contributions: d/dx (acP) [S^-1_PQ (Q|R) S^-1_RS M_acS]
      !    For maximum perf, we first multiply all 2c matrices together, than contract with retain_sparsity
      ! 3) Contract the 3c integrals and the M tensor together in order to only work with 2c quantities:
      !    R_PS = (acP) M_acS
      ! 4) From there, we can easily calculate the 2c contributions to the force:
      !    Potential: [S^-1*R*S^-1]_QR d/dx (Q|R)
      !    Metric:    [S^-1*R*S^-1*(Q|R)*S^-1]_UV d/dx S_UV

      NULLIFY (particle_set, virial, cell, force, atomic_kind_set, nl_2c_pot, nl_2c_met)
      NULLIFY (orb_basis, ri_basis, qs_kind_set, particle_set, dft_control, dbcsr_dist)

      use_virial_prv = .FALSE.
      IF (PRESENT(use_virial)) use_virial_prv = use_virial

      do_resp = .FALSE.
      IF (PRESENT(rho_ao_resp)) THEN
         IF (ASSOCIATED(rho_ao_resp(1)%matrix)) do_resp = .TRUE.
      END IF

      resp_only_prv = .FALSE.
      IF (PRESENT(resp_only)) resp_only_prv = resp_only

      unit_nr_dbcsr = ri_data%unit_nr_dbcsr

      CALL get_qs_env(qs_env, natom=natom, particle_set=particle_set, nkind=nkind, &
                      atomic_kind_set=atomic_kind_set, virial=virial, &
                      cell=cell, force=force, para_env=para_env, dft_control=dft_control, &
                      qs_kind_set=qs_kind_set, dbcsr_dist=dbcsr_dist, ks_env=ks_env)

      CALL create_3c_tensor(t_3c_ao_ri_ao, dist1, dist2, dist3, ri_data%pgrid_1, &
                            ri_data%bsizes_AO_split, ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, &
                            [1, 2], [3], name="(AO RI | AO)")
      DEALLOCATE (dist1, dist2, dist3)

      CALL create_3c_tensor(t_3c_ri_ao_ao, dist1, dist2, dist3, ri_data%pgrid_2, &
                            ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                            [1], [2, 3], name="(RI | AO AO)")
      DEALLOCATE (dist1, dist2, dist3)

      CALL get_ks_env(ks_env, upf_inverse=inverse)
      inverse_exchange = ASSOCIATED(inverse)
      IF (inverse_exchange) THEN
         IF (do_resp .OR. resp_only_prv) CPABORT("USPP and PAW RI response forces are not implemented yet")
         CALL dbt_create(t_3c_ri_ao_ao, t_3c_inverse_covector)
      END IF
      ALLOCATE (basis_set_RI(nkind), basis_set_AO(nkind))
      CALL basis_set_list_setup(basis_set_RI, ri_data%ri_basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, basis=basis_set_RI)
      CALL basis_set_list_setup(basis_set_AO, ri_data%orb_basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, basis=basis_set_AO)

      DO ibasis = 1, SIZE(basis_set_AO)
         orb_basis => basis_set_AO(ibasis)%gto_basis_set
         CALL init_interaction_radii_orb_basis(orb_basis, ri_data%eps_pgf_orb)
         ri_basis => basis_set_RI(ibasis)%gto_basis_set
         CALL init_interaction_radii_orb_basis(ri_basis, ri_data%eps_pgf_orb)
      END DO

      ! Precompute the derivatives
      ALLOCATE (t_2c_der_metric(3), t_2c_der_RI(3), t_3c_der_AO(3), t_3c_der_RI(3))
      IF (use_virial) THEN
         CALL precalc_derivatives(t_3c_der_RI_comp, t_3c_der_AO_comp, t_3c_der_RI_ind, t_3c_der_AO_ind, &
                                  t_2c_der_RI, t_2c_der_metric, t_3c_ri_ao_ao, &
                                  basis_set_AO, basis_set_RI, ri_data, qs_env, &
                                  nl_2c_pot=nl_2c_pot, nl_2c_met=nl_2c_met, &
                                  nl_3c_out=nl_3c, t_3c_virial=t_3c_virial)

         ALLOCATE (col_bsize(natom), row_bsize(natom))
         col_bsize(:) = ri_data%bsizes_RI
         row_bsize(:) = ri_data%bsizes_RI
         CALL dbcsr_create(virial_trace, "virial_trace", dbcsr_dist, dbcsr_type_no_symmetry, row_bsize, col_bsize)
         CALL dbt_create(virial_trace, t_2c_virial)
         DEALLOCATE (col_bsize, row_bsize)
      ELSE
         CALL precalc_derivatives(t_3c_der_RI_comp, t_3c_der_AO_comp, t_3c_der_RI_ind, t_3c_der_AO_ind, &
                                  t_2c_der_RI, t_2c_der_metric, t_3c_ri_ao_ao, &
                                  basis_set_AO, basis_set_RI, ri_data, qs_env)
      END IF

      ! Keep track of derivative sparsity to be able to use retain_sparsity in contraction
      CALL dbt_create(t_3c_ri_ao_ao, t_3c_sparse)
      DO i_xyz = 1, 3
         DO i_mem = 1, SIZE(t_3c_der_RI_comp, 1)
            CALL decompress_tensor(t_3c_ri_ao_ao, t_3c_der_RI_ind(i_mem, i_xyz)%ind, &
                                   t_3c_der_RI_comp(i_mem, i_xyz), ri_data%filter_eps_storage)
            CALL dbt_copy(t_3c_ri_ao_ao, t_3c_sparse, summation=.TRUE., move_data=.TRUE.)

            CALL decompress_tensor(t_3c_ri_ao_ao, t_3c_der_AO_ind(i_mem, i_xyz)%ind, &
                                   t_3c_der_AO_comp(i_mem, i_xyz), ri_data%filter_eps_storage)
            CALL dbt_copy(t_3c_ri_ao_ao, t_3c_sparse, summation=.TRUE.)
            CALL dbt_copy(t_3c_ri_ao_ao, t_3c_sparse, order=[1, 3, 2], summation=.TRUE., move_data=.TRUE.)
         END DO
      END DO

      DO i_xyz = 1, 3
         CALL dbt_create(t_3c_ri_ao_ao, t_3c_der_RI(i_xyz))
         CALL dbt_create(t_3c_ri_ao_ao, t_3c_der_AO(i_xyz))
      END DO

      ! Some utilities
      spin_fac = 0.5_dp
      IF (nspins == 2) spin_fac = 1.0_dp
      IF (PRESENT(rescale_factor)) spin_fac = spin_fac*rescale_factor

      ALLOCATE (idx_to_at_RI(SIZE(ri_data%bsizes_RI_split)))
      CALL get_idx_to_atom(idx_to_at_RI, ri_data%bsizes_RI_split, ri_data%bsizes_RI)

      ALLOCATE (idx_to_at_AO(SIZE(ri_data%bsizes_AO_split)))
      CALL get_idx_to_atom(idx_to_at_AO, ri_data%bsizes_AO_split, ri_data%bsizes_AO)

      CALL get_atomic_kind_set(atomic_kind_set, kind_of=kind_of, atom_of_kind=atom_of_kind)

      ! Go over batches of the 2 AO indices to save memory
      n_mem = ri_data%n_mem
      ALLOCATE (batch_start(n_mem), batch_end(n_mem))
      batch_start(:) = ri_data%starts_array_mem(:)
      batch_end(:) = ri_data%ends_array_mem(:)

      ALLOCATE (batch_ranges(n_mem + 1))
      batch_ranges(:n_mem) = ri_data%starts_array_mem_block(:)
      batch_ranges(n_mem + 1) = ri_data%ends_array_mem_block(n_mem) + 1

      n_mem_RI = ri_data%n_mem_RI
      ALLOCATE (batch_start_RI(n_mem_RI), batch_end_RI(n_mem_RI))
      batch_start_RI(:) = ri_data%starts_array_RI_mem(:)
      batch_end_RI(:) = ri_data%ends_array_RI_mem(:)

      ALLOCATE (batch_ranges_RI(n_mem_RI + 1))
      batch_ranges_RI(:n_mem_RI) = ri_data%starts_array_RI_mem_block(:)
      batch_ranges_RI(n_mem_RI + 1) = ri_data%ends_array_RI_mem_block(n_mem_RI) + 1

      ! Pre-create all the needed tensors
      CALL create_2c_tensor(rho_ao_1, dist1, dist2, ri_data%pgrid_2d, &
                            ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                            name="(AO | AO)")
      DEALLOCATE (dist1, dist2)
      CALL dbt_create(rho_ao_1, rho_ao_2)

      CALL create_2c_tensor(t_2c_RI, dist1, dist2, ri_data%pgrid_2d, &
                            ri_data%bsizes_RI_split, ri_data%bsizes_RI_split, name="(RI | RI)")
      DEALLOCATE (dist1, dist2)
      CALL dbt_create(t_2c_RI, t_SVS)
      CALL dbt_create(t_2c_RI, t_R)
      CALL dbt_create(t_2c_RI, t_2c_RI_tmp)

      CALL dbt_create(t_3c_ao_ri_ao, t_3c_1)
      CALL dbt_create(t_3c_ao_ri_ao, t_3c_2)
      CALL dbt_create(t_3c_ri_ao_ao, t_3c_3)
      CALL dbt_create(t_3c_ri_ao_ao, t_3c_4)
      CALL dbt_create(t_3c_ri_ao_ao, t_3c_5)
      CALL dbt_create(t_3c_ri_ao_ao, t_3c_help_1)
      CALL dbt_create(t_3c_ri_ao_ao, t_3c_help_2)

      CALL dbt_create(t_3c_ao_ri_ao, t_3c_int)
      CALL dbt_copy(ri_data%t_3c_int_ctr_2(1, 1), t_3c_int)

      CALL dbt_create(t_3c_ri_ao_ao, t_3c_int_2)

      CALL para_env%sync()
      t1 = m_walltime()

      !Pre-calculate the necessary 2-center quantities
      IF (.NOT. ri_data%same_op) THEN
         !S^-1 * V * S^-1
         CALL dbt_contract(1.0_dp, ri_data%t_2c_inv(1, 1), ri_data%t_2c_pot(1, 1), 0.0_dp, t_2c_RI, &
                           contract_1=[2], notcontract_1=[1], &
                           contract_2=[1], notcontract_2=[2], &
                           map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                           unit_nr=unit_nr_dbcsr, flop=nflop)
         ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

         CALL dbt_contract(1.0_dp, t_2c_RI, ri_data%t_2c_inv(1, 1), 0.0_dp, t_SVS, &
                           contract_1=[2], notcontract_1=[1], &
                           contract_2=[1], notcontract_2=[2], &
                           map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                           unit_nr=unit_nr_dbcsr, flop=nflop)
         ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
      ELSE
         ! Simply V^-1
         CALL dbt_copy(ri_data%t_2c_inv(1, 1), t_SVS)
      END IF

      CALL dbt_batched_contract_init(t_3c_int, batch_range_1=batch_ranges, batch_range_3=batch_ranges)
      CALL dbt_batched_contract_init(t_3c_int_2, batch_range_1=batch_ranges_RI, &
                                     batch_range_2=batch_ranges, batch_range_3=batch_ranges)
      CALL dbt_batched_contract_init(t_3c_1, batch_range_1=batch_ranges, batch_range_3=batch_ranges)
      CALL dbt_batched_contract_init(t_3c_2, batch_range_1=batch_ranges, batch_range_3=batch_ranges)
      CALL dbt_batched_contract_init(t_3c_3, batch_range_1=batch_ranges_RI, &
                                     batch_range_2=batch_ranges, batch_range_3=batch_ranges)
      CALL dbt_batched_contract_init(t_3c_4, batch_range_1=batch_ranges_RI, &
                                     batch_range_2=batch_ranges, batch_range_3=batch_ranges)
      CALL dbt_batched_contract_init(t_3c_5, batch_range_1=batch_ranges_RI, &
                                     batch_range_2=batch_ranges, batch_range_3=batch_ranges)
      CALL dbt_batched_contract_init(t_3c_sparse, batch_range_1=batch_ranges_RI, &
                                     batch_range_2=batch_ranges, batch_range_3=batch_ranges)

      DO i_spin = 1, nspins

         !Prepare Pmat in tensor format
         CALL dbt_create(rho_ao(i_spin, 1)%matrix, t_2c_tmp)
         CALL dbt_copy_matrix_to_tensor(rho_ao(i_spin, 1)%matrix, t_2c_tmp)
         CALL dbt_copy(t_2c_tmp, rho_ao_1, move_data=.TRUE.)
         CALL dbt_destroy(t_2c_tmp)

         IF (.NOT. do_resp) THEN
            CALL dbt_copy(rho_ao_1, rho_ao_2)
         ELSE IF (do_resp .AND. resp_only_prv) THEN

            CALL dbt_create(rho_ao_resp(i_spin)%matrix, t_2c_tmp)
            CALL dbt_copy_matrix_to_tensor(rho_ao_resp(i_spin)%matrix, t_2c_tmp)
            CALL dbt_copy(t_2c_tmp, rho_ao_2)
            !symmetry allows to take 2*P_resp rasther than explicitly take all cross products
            CALL dbt_copy(t_2c_tmp, rho_ao_2, summation=.TRUE., move_data=.TRUE.)
            CALL dbt_destroy(t_2c_tmp)
         ELSE

            !if not resp_only, need P-P_resp and P+P_resp
            CALL dbt_copy(rho_ao_1, rho_ao_2)
            CALL dbcsr_create(dbcsr_tmp, template=rho_ao_resp(i_spin)%matrix)
            CALL dbcsr_add(dbcsr_tmp, rho_ao_resp(i_spin)%matrix, 0.0_dp, -1.0_dp)
            CALL dbt_create(dbcsr_tmp, t_2c_tmp)
            CALL dbt_copy_matrix_to_tensor(dbcsr_tmp, t_2c_tmp)
            CALL dbt_copy(t_2c_tmp, rho_ao_1, summation=.TRUE., move_data=.TRUE.)
            CALL dbcsr_release(dbcsr_tmp)

            CALL dbt_copy_matrix_to_tensor(rho_ao_resp(i_spin)%matrix, t_2c_tmp)
            CALL dbt_copy(t_2c_tmp, rho_ao_2, summation=.TRUE., move_data=.TRUE.)
            CALL dbt_destroy(t_2c_tmp)

         END IF
         work_virial = 0.0_dp

         CALL timeset(routineN//"_3c", handle)
         !Start looping of the batches
         DO i_mem = 1, n_mem
            ibounds(:, 1) = [batch_start(i_mem), batch_end(i_mem)]

            CALL dbt_batched_contract_init(rho_ao_1)
            CALL dbt_contract(1.0_dp, rho_ao_1, t_3c_int, 0.0_dp, t_3c_1, &
                              contract_1=[1], notcontract_1=[2], &
                              contract_2=[3], notcontract_2=[1, 2], &
                              map_1=[3], map_2=[1, 2], filter_eps=ri_data%filter_eps, &
                              bounds_2=ibounds, unit_nr=unit_nr_dbcsr, flop=nflop)
            ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
            CALL dbt_batched_contract_finalize(rho_ao_1)

            CALL dbt_copy(t_3c_1, t_3c_2, order=[3, 2, 1], move_data=.TRUE.)

            DO j_mem = 1, n_mem
               jbounds(:, 1) = [batch_start(j_mem), batch_end(j_mem)]

               CALL dbt_batched_contract_init(rho_ao_2)
               CALL dbt_contract(1.0_dp, rho_ao_2, t_3c_2, 0.0_dp, t_3c_1, &
                                 contract_1=[1], notcontract_1=[2], &
                                 contract_2=[3], notcontract_2=[1, 2], &
                                 map_1=[3], map_2=[1, 2], filter_eps=ri_data%filter_eps, &
                                 bounds_2=jbounds, unit_nr=unit_nr_dbcsr, flop=nflop)
               ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
               CALL dbt_batched_contract_finalize(rho_ao_2)

               bounds_cpy(:, 1) = [batch_start(i_mem), batch_end(i_mem)]
               bounds_cpy(:, 2) = [1, SUM(ri_data%bsizes_RI)]
               bounds_cpy(:, 3) = [batch_start(j_mem), batch_end(j_mem)]
               CALL dbt_copy(t_3c_int, t_3c_int_2, order=[2, 1, 3], bounds=bounds_cpy)
               CALL dbt_copy(t_3c_1, t_3c_3, order=[2, 1, 3], move_data=.TRUE.)

               ijbounds(:, 1) = ibounds(:, 1)
               ijbounds(:, 2) = jbounds(:, 1)

               DO k_mem = 1, n_mem_RI
                  kbounds(:, 1) = [batch_start_RI(k_mem), batch_end_RI(k_mem)]

                  bounds_cpy(:, 1) = [batch_start_RI(k_mem), batch_end_RI(k_mem)]
                  bounds_cpy(:, 2) = [batch_start(i_mem), batch_end(i_mem)]
                  bounds_cpy(:, 3) = [batch_start(j_mem), batch_end(j_mem)]
                  CALL dbt_copy(t_3c_sparse, t_3c_4, bounds=bounds_cpy)

                  !Contract with the 2-center product S^-1 * V * S^-1 while keeping sparsity of derivatives
                  CALL dbt_batched_contract_init(t_SVS)
                  CALL dbt_contract(1.0_dp, t_SVS, t_3c_3, 0.0_dp, t_3c_4, &
                                    contract_1=[2], notcontract_1=[1], &
                                    contract_2=[1], notcontract_2=[2, 3], &
                                    map_1=[1], map_2=[2, 3], filter_eps=ri_data%filter_eps, &
                                    bounds_2=kbounds, bounds_3=ijbounds, &
                                    retain_sparsity=.NOT. inverse_exchange, unit_nr=unit_nr_dbcsr, flop=nflop)
                  ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
                  ! Augmentation may reach blocks outside the Gaussian derivative sparsity pattern.
                  IF (inverse_exchange) CALL dbt_copy(t_3c_4, t_3c_inverse_covector, summation=.TRUE.)
                  CALL dbt_batched_contract_finalize(t_SVS)

                  CALL dbt_copy(t_3c_4, t_3c_5, summation=.TRUE., move_data=.TRUE.)

                  !Contract R_PS = (acP) M_acS
                  CALL dbt_batched_contract_init(t_R)
                  CALL dbt_contract(1.0_dp, t_3c_int_2, t_3c_3, 1.0_dp, t_R, &
                                    contract_1=[2, 3], notcontract_1=[1], &
                                    contract_2=[2, 3], notcontract_2=[1], &
                                    map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                                    bounds_1=ijbounds, bounds_3=kbounds, &
                                    unit_nr=unit_nr_dbcsr, flop=nflop)
                  ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop
                  CALL dbt_batched_contract_finalize(t_R)

               END DO !k_mem
            END DO !j_mem

            CALL dbt_copy(t_3c_5, t_3c_help_1, move_data=.TRUE.)

            !The force from the 3c derivatives
            pref = -0.5_dp*2.0_dp*hf_fraction*spin_fac

            DO k_mem = 1, SIZE(t_3c_der_RI_comp, 1)
               DO i_xyz = 1, 3
                  CALL dbt_clear(t_3c_der_RI(i_xyz))
                  CALL decompress_tensor(t_3c_der_RI(i_xyz), t_3c_der_RI_ind(k_mem, i_xyz)%ind, &
                                         t_3c_der_RI_comp(k_mem, i_xyz), ri_data%filter_eps_storage)
               END DO
               CALL get_force_from_3c_trace(force, t_3c_help_1, t_3c_der_RI, atom_of_kind, kind_of, &
                                            idx_to_at_RI, pref)
            END DO

            pref = -0.5_dp*4.0_dp*hf_fraction*spin_fac
            IF (do_resp) THEN
               pref = 0.5_dp*pref
               CALL dbt_copy(t_3c_help_1, t_3c_help_2, order=[1, 3, 2])
            END IF

            DO k_mem = 1, SIZE(t_3c_der_AO_comp, 1)
               DO i_xyz = 1, 3
                  CALL dbt_clear(t_3c_der_AO(i_xyz))
                  CALL decompress_tensor(t_3c_der_AO(i_xyz), t_3c_der_AO_ind(k_mem, i_xyz)%ind, &
                                         t_3c_der_AO_comp(k_mem, i_xyz), ri_data%filter_eps_storage)
               END DO
               CALL get_force_from_3c_trace(force, t_3c_help_1, t_3c_der_AO, atom_of_kind, kind_of, &
                                            idx_to_at_AO, pref, deriv_dim=2)

               IF (do_resp) THEN
                  CALL get_force_from_3c_trace(force, t_3c_help_2, t_3c_der_AO, atom_of_kind, kind_of, &
                                               idx_to_at_AO, pref, deriv_dim=2)
               END IF
            END DO

            !The 3c virial contribution. Note: only fraction of integrals corresponding to i_mem calculated
            IF (use_virial) THEN
               pref = -0.5_dp*2.0_dp*hf_fraction*spin_fac
               CALL dbt_copy(t_3c_help_1, t_3c_virial, move_data=.TRUE.)
               CALL calc_3c_virial(work_virial, t_3c_virial, pref, qs_env, nl_3c, basis_set_RI, &
                                   basis_set_AO, basis_set_AO, ri_data%ri_metric, &
                                   der_eps=ri_data%eps_schwarz_forces, op_pos=1)

               CALL dbt_clear(t_3c_virial)
            END IF

            CALL dbt_clear(t_3c_help_1)
            CALL dbt_clear(t_3c_help_2)
         END DO !i_mem
         CALL timestop(handle)

         CALL timeset(routineN//"_2c", handle)
         !Now we deal with all the 2-center quantities
         !Calculate S^-1 * R * S^-1
         CALL dbt_contract(1.0_dp, ri_data%t_2c_inv(1, 1), t_R, 0.0_dp, t_2c_RI_tmp, &
                           contract_1=[2], notcontract_1=[1], &
                           contract_2=[1], notcontract_2=[2], &
                           map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                           unit_nr=unit_nr_dbcsr, flop=nflop)
         ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

         CALL dbt_contract(1.0_dp, t_2c_RI_tmp, ri_data%t_2c_inv(1, 1), 0.0_dp, t_2c_RI, &
                           contract_1=[2], notcontract_1=[1], &
                           contract_2=[1], notcontract_2=[2], &
                           map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                           unit_nr=unit_nr_dbcsr, flop=nflop)
         ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

         !Calculate the potential contribution to the force: [S^-1*R*S^-1]_QR d/dx (Q|R)
         pref = 0.5_dp*hf_fraction*spin_fac
         IF (.NOT. ri_data%same_op) pref = -pref
         CALL get_2c_der_force(force, t_2c_RI, t_2c_der_RI, atom_of_kind, kind_of, idx_to_at_RI, pref)

         !Calculate the contribution to the virial on the fly
         IF (use_virial_prv) THEN
            CALL dbt_copy(t_2c_RI, t_2c_virial)
            CALL dbt_copy_tensor_to_matrix(t_2c_virial, virial_trace)
            CALL calc_2c_virial(work_virial, virial_trace, pref, qs_env, nl_2c_pot, &
                                basis_set_RI, basis_set_RI, ri_data%hfx_pot)
         END IF

         !And that from the metric: [S^-1*R*S^-1*(Q|R)*S^-1]_UV d/dx S_UV
         IF (.NOT. ri_data%same_op) THEN
            CALL dbt_contract(1.0_dp, t_2c_RI, ri_data%t_2c_pot(1, 1), 0.0_dp, t_2c_RI_tmp, &
                              contract_1=[2], notcontract_1=[1], &
                              contract_2=[1], notcontract_2=[2], &
                              map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                              unit_nr=unit_nr_dbcsr, flop=nflop)
            ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

            CALL dbt_contract(1.0_dp, t_2c_RI_tmp, ri_data%t_2c_inv(1, 1), 0.0_dp, t_2c_RI, &
                              contract_1=[2], notcontract_1=[1], &
                              contract_2=[1], notcontract_2=[2], &
                              map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps, &
                              unit_nr=unit_nr_dbcsr, flop=nflop)
            ri_data%dbcsr_nflop = ri_data%dbcsr_nflop + nflop

            pref = 0.5_dp*2.0_dp*hf_fraction*spin_fac
            CALL get_2c_der_force(force, t_2c_RI, t_2c_der_metric, atom_of_kind, kind_of, idx_to_at_RI, pref)

            IF (use_virial_prv) THEN
               CALL dbt_copy(t_2c_RI, t_2c_virial)
               CALL dbt_copy_tensor_to_matrix(t_2c_virial, virial_trace)
               CALL calc_2c_virial(work_virial, virial_trace, pref, qs_env, nl_2c_met, &
                                   basis_set_RI, basis_set_RI, ri_data%ri_metric)
            END IF
         END IF
         CALL dbt_clear(t_2c_RI)
         CALL dbt_clear(t_2c_RI_tmp)
         CALL dbt_clear(t_R)
         CALL dbt_clear(t_3c_help_1)
         CALL dbt_clear(t_3c_help_2)
         CALL timestop(handle)

         IF (use_virial_prv) THEN
            DO k_xyz = 1, 3
               DO j_xyz = 1, 3
                  DO i_xyz = 1, 3
                     virial%pv_fock_4c(i_xyz, j_xyz) = virial%pv_fock_4c(i_xyz, j_xyz) &
                                                       + work_virial(i_xyz, k_xyz)*cell%hmat(j_xyz, k_xyz)
                  END DO
               END DO
            END DO
         END IF
      END DO !i_spin

      IF (inverse_exchange) THEN
         CALL dbt_scale(t_3c_inverse_covector, -hf_fraction*spin_fac)
         CALL qs_upf_inverse_ri_forces(inverse, qs_kind_set, basis_set_RI, particle_set, &
                                       t_3c_inverse_covector, force, atom_of_kind, use_virial_prv, virial, ri_data%ri_metric)
         CALL dbt_destroy(t_3c_inverse_covector)
      END IF

      CALL dbt_batched_contract_finalize(t_3c_int)
      CALL dbt_batched_contract_finalize(t_3c_int_2)
      CALL dbt_batched_contract_finalize(t_3c_1)
      CALL dbt_batched_contract_finalize(t_3c_2)
      CALL dbt_batched_contract_finalize(t_3c_3)
      CALL dbt_batched_contract_finalize(t_3c_4)
      CALL dbt_batched_contract_finalize(t_3c_5)
      CALL dbt_batched_contract_finalize(t_3c_sparse)

      CALL para_env%sync()
      t2 = m_walltime()

      CALL dbt_copy(t_3c_int, ri_data%t_3c_int_ctr_2(1, 1), move_data=.TRUE.)

      !clean-up
      CALL dbt_destroy(rho_ao_1)
      CALL dbt_destroy(rho_ao_2)
      CALL dbt_destroy(t_3c_ao_ri_ao)
      CALL dbt_destroy(t_3c_ri_ao_ao)
      CALL dbt_destroy(t_3c_int)
      CALL dbt_destroy(t_3c_int_2)
      CALL dbt_destroy(t_3c_1)
      CALL dbt_destroy(t_3c_2)
      CALL dbt_destroy(t_3c_3)
      CALL dbt_destroy(t_3c_4)
      CALL dbt_destroy(t_3c_5)
      CALL dbt_destroy(t_3c_help_1)
      CALL dbt_destroy(t_3c_help_2)
      CALL dbt_destroy(t_3c_sparse)
      CALL dbt_destroy(t_SVS)
      CALL dbt_destroy(t_R)
      CALL dbt_destroy(t_2c_RI)
      CALL dbt_destroy(t_2c_RI_tmp)

      DO i_xyz = 1, 3
         CALL dbt_destroy(t_3c_der_RI(i_xyz))
         CALL dbt_destroy(t_3c_der_AO(i_xyz))
         CALL dbt_destroy(t_2c_der_RI(i_xyz))
         IF (.NOT. ri_data%same_op) CALL dbt_destroy(t_2c_der_metric(i_xyz))
      END DO

      DO i_xyz = 1, 3
         DO i_mem = 1, SIZE(t_3c_der_AO_comp, 1)
            CALL dealloc_containers(t_3c_der_AO_comp(i_mem, i_xyz), dummy_int)
            CALL dealloc_containers(t_3c_der_RI_comp(i_mem, i_xyz), dummy_int)
         END DO
      END DO
      DEALLOCATE (t_3c_der_AO_ind, t_3c_der_RI_ind)

      DO ibasis = 1, SIZE(basis_set_AO)
         orb_basis => basis_set_AO(ibasis)%gto_basis_set
         ri_basis => basis_set_RI(ibasis)%gto_basis_set
         CALL init_interaction_radii_orb_basis(orb_basis, dft_control%qs_control%eps_pgf_orb)
         CALL init_interaction_radii_orb_basis(ri_basis, dft_control%qs_control%eps_pgf_orb)
      END DO

      IF (use_virial) THEN
         CALL release_neighbor_list_sets(nl_2c_met)
         CALL release_neighbor_list_sets(nl_2c_pot)
         CALL neighbor_list_3c_destroy(nl_3c)
         CALL dbcsr_release(virial_trace)
         CALL dbt_destroy(t_2c_virial)
         CALL dbt_destroy(t_3c_virial)
      END IF

   END SUBROUTINE hfx_ri_forces_Pmat

! **************************************************************************************************
!> \brief the general routine that calls the relevant force code
!> \param qs_env ...
!> \param ri_data ...
!> \param nspins ...
!> \param hf_fraction ...
!> \param rho_ao ...
!> \param rho_ao_resp ...
!> \param mos ...
!> \param use_virial ...
!> \param resp_only ...
!> \param rescale_factor ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_update_forces(qs_env, ri_data, nspins, hf_fraction, rho_ao, rho_ao_resp, &
                                   mos, use_virial, resp_only, rescale_factor)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      INTEGER, INTENT(IN)                                :: nspins
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL      :: rho_ao
      TYPE(dbcsr_p_type), DIMENSION(:), OPTIONAL         :: rho_ao_resp
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: mos
      LOGICAL, INTENT(IN), OPTIONAL                      :: use_virial, resp_only
      REAL(dp), INTENT(IN), OPTIONAL                     :: rescale_factor

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_update_forces'

      INTEGER                                            :: handle, ispin
      TYPE(dbcsr_type), DIMENSION(2)                     :: mo_coeff_b

      CALL timeset(routineN, handle)

      SELECT CASE (ri_data%flavor)
      CASE (ri_mo)
         CPASSERT(PRESENT(mos))
         DO ispin = 1, nspins
            CALL get_ri_mo_coeffs(qs_env, mos(ispin), ispin, .TRUE., mo_coeff_b(ispin))
         END DO

         CALL hfx_ri_forces_mo(qs_env, ri_data, nspins, hf_fraction, mo_coeff_b, use_virial)

      CASE (ri_pmat)

         CALL hfx_ri_forces_Pmat(qs_env, ri_data, nspins, hf_fraction, rho_ao, rho_ao_resp, use_virial, &
                                 resp_only, rescale_factor)
      END SELECT

      DO ispin = 1, nspins
         CALL dbcsr_release(mo_coeff_b(ispin))
      END DO

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_update_forces

! **************************************************************************************************
!> \brief Calculate the derivatives tensors for the force, in a format fit for contractions
!> \param t_3c_der_RI_comp compressed RI derivatives
!> \param t_3c_der_AO_comp compressed AO derivatives
!> \param t_3c_der_RI_ind ...
!> \param t_3c_der_AO_ind ...
!> \param t_2c_der_RI format based on standard atomic block sizes
!> \param t_2c_der_metric format based on standard atomic block sizes
!> \param ri_ao_ao_template ...
!> \param basis_set_AO ...
!> \param basis_set_RI ...
!> \param ri_data ...
!> \param qs_env ...
!> \param nl_2c_pot ...
!> \param nl_2c_met ...
!> \param nl_3c_out ...
!> \param t_3c_virial ...
! **************************************************************************************************
   SUBROUTINE precalc_derivatives(t_3c_der_RI_comp, t_3c_der_AO_comp, t_3c_der_RI_ind, t_3c_der_AO_ind, &
                                  t_2c_der_RI, t_2c_der_metric, ri_ao_ao_template, &
                                  basis_set_AO, basis_set_RI, ri_data, qs_env, &
                                  nl_2c_pot, nl_2c_met, nl_3c_out, t_3c_virial)

      TYPE(hfx_compression_type), ALLOCATABLE, &
         DIMENSION(:, :), INTENT(INOUT)                  :: t_3c_der_RI_comp, t_3c_der_AO_comp
      TYPE(block_ind_type), ALLOCATABLE, DIMENSION(:, :) :: t_3c_der_RI_ind, t_3c_der_AO_ind
      TYPE(dbt_type), DIMENSION(3), INTENT(OUT)          :: t_2c_der_RI, t_2c_der_metric
      TYPE(dbt_type), INTENT(INOUT)                      :: ri_ao_ao_template
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:), TARGET                            :: basis_set_AO, basis_set_RI
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: nl_2c_pot, nl_2c_met
      TYPE(neighbor_list_3c_type), OPTIONAL              :: nl_3c_out
      TYPE(dbt_type), INTENT(INOUT), OPTIONAL            :: t_3c_virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'precalc_derivatives'

      INTEGER                                            :: handle, i_mem, i_xyz, n_mem, natom, &
                                                            nkind, nthreads
      INTEGER(int_8)                                     :: nze, nze_tot
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: dist1, dist2, dist_AO_1, dist_AO_2, &
                                                            dist_RI, dummy_end, dummy_start, &
                                                            end_blocks, start_blocks
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_bsize, row_bsize
      INTEGER, DIMENSION(3)                              :: pcoord, pdims
      REAL(dp)                                           :: compression_factor, memory, occ
      TYPE(dbcsr_distribution_type)                      :: dbcsr_dist
      TYPE(dbcsr_type), DIMENSION(1, 3)                  :: t_2c_der_metric_prv, t_2c_der_RI_prv
      TYPE(dbt_pgrid_type)                               :: pgrid
      TYPE(dbt_type)                                     :: t_2c_template, t_2c_tmp, t_3c_template
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :, :)    :: t_3c_der_AO_prv, t_3c_der_RI_prv
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(distribution_2d_type), POINTER                :: dist_2d
      TYPE(distribution_3d_type)                         :: dist_3d, dist_3d_out
      TYPE(mp_cart_type)                                 :: mp_comm_t3c, mp_comm_t3c_out
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_3c_type)                        :: nl_3c
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl_2c
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      NULLIFY (qs_kind_set, dist_2d, nl_2c, particle_set, dft_control, para_env)

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, nkind=nkind, qs_kind_set=qs_kind_set, distribution_2d=dist_2d, natom=natom, &
                      particle_set=particle_set, dft_control=dft_control, para_env=para_env)

      !TODO: is such a pgrid correct?
      !Dealing with the 3c derivatives
      nthreads = 1
!$    nthreads = omp_get_num_threads()
      pdims = 0
      CALL dbt_pgrid_create(para_env, pdims, pgrid, tensor_dims=[MAX(1, natom/(ri_data%n_mem*nthreads)), natom, natom])

      CALL create_3c_tensor(t_3c_template, dist_RI, dist_AO_1, dist_AO_2, pgrid, &
                            ri_data%bsizes_RI, ri_data%bsizes_AO, ri_data%bsizes_AO, &
                            map1=[1], map2=[2, 3], &
                            name="der (RI AO | AO)")

      ALLOCATE (t_3c_der_AO_prv(1, 1, 3), t_3c_der_RI_prv(1, 1, 3))
      DO i_xyz = 1, 3
         CALL dbt_create(t_3c_template, t_3c_der_RI_prv(1, 1, i_xyz))
         CALL dbt_create(t_3c_template, t_3c_der_AO_prv(1, 1, i_xyz))
      END DO
      IF (PRESENT(t_3c_virial)) THEN
         CALL dbt_create(t_3c_template, t_3c_virial)
      END IF
      CALL dbt_destroy(t_3c_template)

      CALL dbt_mp_environ_pgrid(pgrid, pdims, pcoord)
      CALL mp_comm_t3c%create(pgrid%mp_comm_2d, 3, pdims)
      CALL distribution_3d_create(dist_3d, dist_RI, dist_AO_1, dist_AO_2, &
                                  nkind, particle_set, mp_comm_t3c, own_comm=.TRUE.)

      CALL build_3c_neighbor_lists(nl_3c, basis_set_RI, basis_set_AO, basis_set_AO, dist_3d, ri_data%ri_metric, &
                                   "HFX_3c_nl", qs_env, op_pos=1, sym_jk=.TRUE., own_dist=.TRUE.)

      IF (PRESENT(nl_3c_out)) THEN
         CALL dbt_mp_environ_pgrid(pgrid, pdims, pcoord)
         CALL mp_comm_t3c_out%create(pgrid%mp_comm_2d, 3, pdims)
         CALL distribution_3d_create(dist_3d_out, dist_RI, dist_AO_1, dist_AO_2, &
                                     nkind, particle_set, mp_comm_t3c_out, own_comm=.TRUE.)
         CALL build_3c_neighbor_lists(nl_3c_out, basis_set_RI, basis_set_AO, basis_set_AO, dist_3d_out, &
                                      ri_data%ri_metric, "HFX_3c_nl", qs_env, op_pos=1, sym_jk=.FALSE., &
                                      own_dist=.TRUE.)
      END IF
      DEALLOCATE (dist_RI, dist_AO_1, dist_AO_2)
      CALL dbt_pgrid_destroy(pgrid)

      n_mem = ri_data%n_mem
      CALL create_tensor_batches(ri_data%bsizes_RI, n_mem, dummy_start, dummy_end, &
                                 start_blocks, end_blocks)
      DEALLOCATE (dummy_start, dummy_end)

      ALLOCATE (t_3c_der_AO_comp(n_mem, 3), t_3c_der_RI_comp(n_mem, 3))
      ALLOCATE (t_3c_der_AO_ind(n_mem, 3), t_3c_der_RI_ind(n_mem, 3))

      memory = 0.0_dp
      nze_tot = 0
      DO i_mem = 1, n_mem
         CALL build_3c_derivatives(t_3c_der_RI_prv, t_3c_der_AO_prv, ri_data%filter_eps, qs_env, &
                                   nl_3c, basis_set_RI, basis_set_AO, basis_set_AO, &
                                   ri_data%ri_metric, der_eps=ri_data%eps_schwarz_forces, op_pos=1, &
                                   bounds_i=[start_blocks(i_mem), end_blocks(i_mem)])

         DO i_xyz = 1, 3
            CALL dbt_copy(t_3c_der_RI_prv(1, 1, i_xyz), ri_ao_ao_template, move_data=.TRUE.)
            CALL dbt_filter(ri_ao_ao_template, ri_data%filter_eps)
            CALL get_tensor_occupancy(ri_ao_ao_template, nze, occ)
            nze_tot = nze_tot + nze

            CALL alloc_containers(t_3c_der_RI_comp(i_mem, i_xyz), 1)
            CALL compress_tensor(ri_ao_ao_template, t_3c_der_RI_ind(i_mem, i_xyz)%ind, &
                                 t_3c_der_RI_comp(i_mem, i_xyz), ri_data%filter_eps_storage, memory)
            CALL dbt_clear(ri_ao_ao_template)

            !put AO derivative as middle index
            CALL dbt_copy(t_3c_der_AO_prv(1, 1, i_xyz), ri_ao_ao_template, order=[1, 3, 2], move_data=.TRUE.)
            CALL dbt_filter(ri_ao_ao_template, ri_data%filter_eps)
            CALL get_tensor_occupancy(ri_ao_ao_template, nze, occ)
            nze_tot = nze_tot + nze

            CALL alloc_containers(t_3c_der_AO_comp(i_mem, i_xyz), 1)
            CALL compress_tensor(ri_ao_ao_template, t_3c_der_AO_ind(i_mem, i_xyz)%ind, &
                                 t_3c_der_AO_comp(i_mem, i_xyz), ri_data%filter_eps_storage, memory)
            CALL dbt_clear(ri_ao_ao_template)
         END DO
      END DO

      CALL neighbor_list_3c_destroy(nl_3c)
      DO i_xyz = 1, 3
         CALL dbt_destroy(t_3c_der_RI_prv(1, 1, i_xyz))
         CALL dbt_destroy(t_3c_der_AO_prv(1, 1, i_xyz))
      END DO

      CALL para_env%sum(memory)
      compression_factor = REAL(nze_tot, dp)*1.0E-06_dp*8.0_dp/memory
      IF (ri_data%unit_nr > 0) THEN
         WRITE (UNIT=ri_data%unit_nr, FMT="((T3,A,T66,F11.2,A4))") &
            "MEMORY_INFO| Memory for 3-center HFX derivatives (compressed):", memory, ' MiB'

         WRITE (UNIT=ri_data%unit_nr, FMT="((T3,A,T60,F21.2))") &
            "MEMORY_INFO| Compression factor:                  ", compression_factor
      END IF

      !Deal with the 2-center derivatives
      CALL cp_dbcsr_dist2d_to_dist(dist_2d, dbcsr_dist)
      ALLOCATE (row_bsize(SIZE(ri_data%bsizes_RI)))
      ALLOCATE (col_bsize(SIZE(ri_data%bsizes_RI)))
      row_bsize(:) = ri_data%bsizes_RI
      col_bsize(:) = ri_data%bsizes_RI

      CALL build_2c_neighbor_lists(nl_2c, basis_set_RI, basis_set_RI, ri_data%hfx_pot, &
                                   "HFX_2c_nl_pot", qs_env, sym_ij=.TRUE., dist_2d=dist_2d)

      DO i_xyz = 1, 3
         CALL dbcsr_create(t_2c_der_RI_prv(1, i_xyz), "(R|P) HFX der", dbcsr_dist, &
                           dbcsr_type_antisymmetric, row_bsize, col_bsize)
      END DO

      CALL build_2c_derivatives(t_2c_der_RI_prv, ri_data%filter_eps_2c, qs_env, nl_2c, basis_set_RI, &
                                basis_set_RI, ri_data%hfx_pot)
      CALL release_neighbor_list_sets(nl_2c)

      IF (PRESENT(nl_2c_pot)) THEN
         NULLIFY (nl_2c_pot)
         CALL build_2c_neighbor_lists(nl_2c_pot, basis_set_RI, basis_set_RI, ri_data%hfx_pot, &
                                      "HFX_2c_nl_pot", qs_env, sym_ij=.FALSE., dist_2d=dist_2d)
      END IF

      !copy 2c derivative tensor into the standard format
      CALL create_2c_tensor(t_2c_template, dist1, dist2, ri_data%pgrid_2d, ri_data%bsizes_RI_split, &
                            ri_data%bsizes_RI_split, name='(RI| RI)')
      DEALLOCATE (dist1, dist2)

      DO i_xyz = 1, 3
         CALL dbt_create(t_2c_der_RI_prv(1, i_xyz), t_2c_tmp)
         CALL dbt_copy_matrix_to_tensor(t_2c_der_RI_prv(1, i_xyz), t_2c_tmp)

         CALL dbt_create(t_2c_template, t_2c_der_RI(i_xyz))
         CALL dbt_copy(t_2c_tmp, t_2c_der_RI(i_xyz), move_data=.TRUE.)

         CALL dbt_destroy(t_2c_tmp)
         CALL dbcsr_release(t_2c_der_RI_prv(1, i_xyz))
      END DO

      !Repeat with the metric, if required
      IF (.NOT. ri_data%same_op) THEN

         CALL build_2c_neighbor_lists(nl_2c, basis_set_RI, basis_set_RI, ri_data%ri_metric, &
                                      "HFX_2c_nl_RI", qs_env, sym_ij=.TRUE., dist_2d=dist_2d)

         DO i_xyz = 1, 3
            CALL dbcsr_create(t_2c_der_metric_prv(1, i_xyz), "(R|P) HFX der", dbcsr_dist, &
                              dbcsr_type_antisymmetric, row_bsize, col_bsize)
         END DO

         CALL build_2c_derivatives(t_2c_der_metric_prv, ri_data%filter_eps_2c, qs_env, nl_2c, &
                                   basis_set_RI, basis_set_RI, ri_data%ri_metric)
         CALL release_neighbor_list_sets(nl_2c)

         IF (PRESENT(nl_2c_met)) THEN
            NULLIFY (nl_2c_met)
            CALL build_2c_neighbor_lists(nl_2c_met, basis_set_RI, basis_set_RI, ri_data%ri_metric, &
                                         "HFX_2c_nl_RI", qs_env, sym_ij=.FALSE., dist_2d=dist_2d)
         END IF

         DO i_xyz = 1, 3
            CALL dbt_create(t_2c_der_metric_prv(1, i_xyz), t_2c_tmp)
            CALL dbt_copy_matrix_to_tensor(t_2c_der_metric_prv(1, i_xyz), t_2c_tmp)

            CALL dbt_create(t_2c_template, t_2c_der_metric(i_xyz))
            CALL dbt_copy(t_2c_tmp, t_2c_der_metric(i_xyz), move_data=.TRUE.)

            CALL dbt_destroy(t_2c_tmp)
            CALL dbcsr_release(t_2c_der_metric_prv(1, i_xyz))
         END DO

      END IF

      CALL dbt_destroy(t_2c_template)
      CALL dbcsr_distribution_release(dbcsr_dist)
      DEALLOCATE (row_bsize, col_bsize)

      CALL timestop(handle)

   END SUBROUTINE precalc_derivatives

! **************************************************************************************************
!> \brief This routines calculates the force contribution from a trace over 3D tensors, i.e.
!>        force = sum_ijk A_ijk B_ijk. An iteration over the blocks is made, which index determine
!>        the atom on which the force acts
!> \param force ...
!> \param t_3c_contr ...
!> \param t_3c_der ...
!> \param atom_of_kind ...
!> \param kind_of ...
!> \param idx_to_at ...
!> \param pref ...
!> \param do_mp2 ...
!> \param deriv_dim the dimension of the tensor corresponding to the derivative (by default 1)
! **************************************************************************************************
   SUBROUTINE get_force_from_3c_trace(force, t_3c_contr, t_3c_der, atom_of_kind, kind_of, idx_to_at, &
                                      pref, do_mp2, deriv_dim)

      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(dbt_type), INTENT(INOUT)                      :: t_3c_contr
      TYPE(dbt_type), DIMENSION(3), INTENT(INOUT)        :: t_3c_der
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_kind, kind_of, idx_to_at
      REAL(dp), INTENT(IN)                               :: pref
      LOGICAL, INTENT(IN), OPTIONAL                      :: do_mp2
      INTEGER, INTENT(IN), OPTIONAL                      :: deriv_dim

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_force_from_3c_trace'

      INTEGER                                            :: deriv_dim_prv, handle, i_xyz, iat, &
                                                            iat_of_kind, ikind, j_xyz
      INTEGER, DIMENSION(3)                              :: ind
      LOGICAL                                            :: do_mp2_prv, found
      REAL(dp)                                           :: new_force
      REAL(dp), ALLOCATABLE, DIMENSION(:, :, :), TARGET  :: contr_blk, der_blk
      REAL(dp), DIMENSION(3)                             :: scoord
      TYPE(dbt_iterator_type)                            :: iter

      CALL timeset(routineN, handle)

      do_mp2_prv = .FALSE.
      IF (PRESENT(do_mp2)) do_mp2_prv = do_mp2

      deriv_dim_prv = 1
      IF (PRESENT(deriv_dim)) deriv_dim_prv = deriv_dim

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(t_3c_der,t_3c_contr,force,do_mp2_prv,deriv_dim_prv,pref,idx_to_at,atom_of_kind,kind_of) &
!$OMP PRIVATE(i_xyz,j_xyz,iter,ind,der_blk,contr_blk,found,new_force,iat,iat_of_kind,ikind,scoord)
      DO i_xyz = 1, 3
         CALL dbt_iterator_start(iter, t_3c_der(i_xyz))
         DO WHILE (dbt_iterator_blocks_left(iter))
            CALL dbt_iterator_next_block(iter, ind)

            CALL dbt_get_block(t_3c_der(i_xyz), ind, der_blk, found)
            CPASSERT(found)
            CALL dbt_get_block(t_3c_contr, ind, contr_blk, found)

            IF (found) THEN

               !take the trace of the blocks
               new_force = pref*SUM(der_blk(:, :, :)*contr_blk(:, :, :))

               !the first index of the derivative tensor defines the atom
               iat = idx_to_at(ind(deriv_dim_prv))
               iat_of_kind = atom_of_kind(iat)
               ikind = kind_of(iat)

               IF (.NOT. do_mp2_prv) THEN
!$OMP ATOMIC
                  force(ikind)%fock_4c(i_xyz, iat_of_kind) = force(ikind)%fock_4c(i_xyz, iat_of_kind) &
                                                             + new_force
               ELSE
!$OMP ATOMIC
                  force(ikind)%mp2_non_sep(i_xyz, iat_of_kind) = force(ikind)%mp2_non_sep(i_xyz, iat_of_kind) &
                                                                 + new_force
               END IF

               DEALLOCATE (contr_blk)
            END IF
            DEALLOCATE (der_blk)
         END DO !iter
         CALL dbt_iterator_stop(iter)
      END DO
!$OMP END PARALLEL
      CALL timestop(handle)

   END SUBROUTINE get_force_from_3c_trace

! **************************************************************************************************
!> \brief Update the forces due to the derivative of the a 2-center product d/dR (Q|R)
!> \param force ...
!> \param t_2c_contr A precontracted tensor containing sum_abcdPS (ab|P)(P|Q)^-1 (R|S)^-1 (S|cd) P_ac P_bd
!> \param t_2c_der the d/dR (Q|R) tensor, in all 3 cartesian directions
!> \param atom_of_kind ...
!> \param kind_of ...
!> \param idx_to_at ...
!> \param pref ...
!> \param do_mp2 ...
!> \param do_ovlp ...
!> \note IMPORTANT: t_tc_contr and t_2c_der need to have the same distribution
! **************************************************************************************************
   SUBROUTINE get_2c_der_force(force, t_2c_contr, t_2c_der, atom_of_kind, kind_of, idx_to_at, &
                               pref, do_mp2, do_ovlp)

      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(dbt_type), INTENT(INOUT)                      :: t_2c_contr
      TYPE(dbt_type), DIMENSION(3), INTENT(INOUT)        :: t_2c_der
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_kind, kind_of, idx_to_at
      REAL(dp), INTENT(IN)                               :: pref
      LOGICAL, INTENT(IN), OPTIONAL                      :: do_mp2, do_ovlp

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_2c_der_force'

      INTEGER                                            :: handle, i_xyz, iat, iat_of_kind, ikind, &
                                                            j_xyz, jat, jat_of_kind, jkind
      INTEGER, DIMENSION(2)                              :: ind
      LOGICAL                                            :: do_mp2_prv, do_ovlp_prv, found
      REAL(dp)                                           :: new_force
      REAL(dp), ALLOCATABLE, DIMENSION(:, :), TARGET     :: contr_blk, der_blk
      REAL(dp), DIMENSION(3)                             :: scoord
      TYPE(dbt_iterator_type)                            :: iter

      !Loop over the blocks of d/dR (Q|R), contract with the corresponding block of t_2c_contr and
      !update the relevant force

      CALL timeset(routineN, handle)

      do_mp2_prv = .FALSE.
      IF (PRESENT(do_mp2)) do_mp2_prv = do_mp2

      do_ovlp_prv = .FALSE.
      IF (PRESENT(do_ovlp)) do_ovlp_prv = do_ovlp

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(t_2c_der,t_2c_contr,force,do_mp2_prv,do_ovlp_prv,pref,idx_to_at,atom_of_kind,kind_of) &
!$OMP PRIVATE(i_xyz,j_xyz,iter,ind,der_blk,contr_blk,found,new_force) &
!$OMP PRIVATE(iat,jat,iat_of_kind,jat_of_kind,ikind,jkind,scoord)
      DO i_xyz = 1, 3
         CALL dbt_iterator_start(iter, t_2c_der(i_xyz))
         DO WHILE (dbt_iterator_blocks_left(iter))
            CALL dbt_iterator_next_block(iter, ind)

            IF (ind(1) == ind(2)) CYCLE

            CALL dbt_get_block(t_2c_der(i_xyz), ind, der_blk, found)
            CPASSERT(found)
            CALL dbt_get_block(t_2c_contr, ind, contr_blk, found)

            IF (found) THEN

               !an element of d/dR (Q|R) corresponds to 2 things because of translational invariance
               !(Q'| R) = - (Q| R'), once wrt the center on Q, and once on R
               new_force = pref*SUM(der_blk(:, :)*contr_blk(:, :))

               iat = idx_to_at(ind(1))
               iat_of_kind = atom_of_kind(iat)
               ikind = kind_of(iat)

               IF (do_mp2_prv) THEN
!$OMP ATOMIC
                  force(ikind)%mp2_non_sep(i_xyz, iat_of_kind) = force(ikind)%mp2_non_sep(i_xyz, iat_of_kind) &
                                                                 + new_force
               ELSE IF (do_ovlp_prv) THEN
!$OMP ATOMIC
                  force(ikind)%overlap(i_xyz, iat_of_kind) = force(ikind)%overlap(i_xyz, iat_of_kind) &
                                                             + new_force
               ELSE
!$OMP ATOMIC
                  force(ikind)%fock_4c(i_xyz, iat_of_kind) = force(ikind)%fock_4c(i_xyz, iat_of_kind) &
                                                             + new_force
               END IF

               jat = idx_to_at(ind(2))
               jat_of_kind = atom_of_kind(jat)
               jkind = kind_of(jat)

               IF (do_mp2_prv) THEN
!$OMP ATOMIC
                  force(jkind)%mp2_non_sep(i_xyz, jat_of_kind) = force(jkind)%mp2_non_sep(i_xyz, jat_of_kind) &
                                                                 - new_force
               ELSE IF (do_ovlp_prv) THEN
!$OMP ATOMIC
                  force(jkind)%overlap(i_xyz, jat_of_kind) = force(jkind)%overlap(i_xyz, jat_of_kind) &
                                                             - new_force
               ELSE
!$OMP ATOMIC
                  force(jkind)%fock_4c(i_xyz, jat_of_kind) = force(jkind)%fock_4c(i_xyz, jat_of_kind) &
                                                             - new_force
               END IF

               DEALLOCATE (contr_blk)
            END IF

            DEALLOCATE (der_blk)
         END DO !iter
         CALL dbt_iterator_stop(iter)

      END DO !i_xyz
!$OMP END PARALLEL
      CALL timestop(handle)

   END SUBROUTINE get_2c_der_force

! **************************************************************************************************
!> \brief Get the force from a contraction of type SUM_a,beta (a|beta') C_a,beta, where beta is an AO
!>        and a is a MO
!> \param force ...
!> \param t_mo_coeff ...
!> \param t_2c_MO_AO ...
!> \param atom_of_kind ...
!> \param kind_of ...
!> \param idx_to_at ...
!> \param pref ...
!> \param i_xyz ...
! **************************************************************************************************
   SUBROUTINE get_MO_AO_force(force, t_mo_coeff, t_2c_MO_AO, atom_of_kind, kind_of, idx_to_at, pref, i_xyz)

      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(dbt_type), INTENT(INOUT)                      :: t_mo_coeff, t_2c_MO_AO
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_kind, kind_of, idx_to_at
      REAL(dp), INTENT(IN)                               :: pref
      INTEGER, INTENT(IN)                                :: i_xyz

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_MO_AO_force'

      INTEGER                                            :: handle, iat, iat_of_kind, ikind, j_xyz
      INTEGER, DIMENSION(2)                              :: ind
      LOGICAL                                            :: found
      REAL(dp)                                           :: new_force
      REAL(dp), ALLOCATABLE, DIMENSION(:, :), TARGET     :: mo_ao_blk, mo_coeff_blk
      REAL(dp), DIMENSION(3)                             :: scoord
      TYPE(dbt_iterator_type)                            :: iter

      CALL timeset(routineN, handle)

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(t_2c_MO_AO,t_mo_coeff,pref,force,idx_to_at,atom_of_kind,kind_of,i_xyz) &
!$OMP PRIVATE(iter,ind,mo_ao_blk,mo_coeff_blk,found,new_force,iat,iat_of_kind,ikind,scoord,j_xyz)
      CALL dbt_iterator_start(iter, t_2c_MO_AO)
      DO WHILE (dbt_iterator_blocks_left(iter))
         CALL dbt_iterator_next_block(iter, ind)

         CALL dbt_get_block(t_2c_MO_AO, ind, mo_ao_blk, found)
         CPASSERT(found)
         CALL dbt_get_block(t_mo_coeff, ind, mo_coeff_blk, found)

         IF (found) THEN

            new_force = pref*SUM(mo_ao_blk(:, :)*mo_coeff_blk(:, :))

            iat = idx_to_at(ind(2)) !AO index is column index
            iat_of_kind = atom_of_kind(iat)
            ikind = kind_of(iat)

!$OMP ATOMIC
            force(ikind)%fock_4c(i_xyz, iat_of_kind) = force(ikind)%fock_4c(i_xyz, iat_of_kind) &
                                                       + new_force

            DEALLOCATE (mo_coeff_blk)
         END IF

         DEALLOCATE (mo_ao_blk)
      END DO !iter
      CALL dbt_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE get_MO_AO_force

! **************************************************************************************************
!> \brief Print RI-HFX quantities, as required by the PRINT subsection
!> \param ri_data ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE print_ri_hfx(ri_data, qs_env)

      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=2)                                   :: symbol
      CHARACTER(LEN=8)                                   :: rifmt
      INTEGER                                            :: atype, i_RI, ia, ib, ibasis, ikind, &
                                                            iset, isgf, ishell, iso, l, m, natom, &
                                                            ncols, nkind, nrows, nset, nsgf, &
                                                            nspins, unit_nr
      INTEGER, DIMENSION(3)                              :: periodic
      INTEGER, DIMENSION(:), POINTER                     :: npgf, nshell
      INTEGER, DIMENSION(:, :), POINTER                  :: lshell
      LOGICAL                                            :: mult_by_S, print_density, &
                                                            print_ri_metric, skip_ri_metric
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: density_coeffs, density_coeffs_2
      REAL(dp), DIMENSION(3, 3)                          :: hmat
      REAL(dp), DIMENSION(:, :), POINTER                 :: zet
      REAL(dp), DIMENSION(:, :, :), POINTER              :: gcc
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: matrix_s_fm
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(dbcsr_type), DIMENSION(1)                     :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:), TARGET                            :: basis_set_AO, basis_set_RI
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis, ri_basis
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(section_vals_type), POINTER                   :: input, print_section

      NULLIFY (rho_ao, input, print_section, logger, rho, particle_set, qs_kind_set, ri_basis, &
               para_env, blacs_env, fm_struct, orb_basis, dft_control)

      CALL get_qs_env(qs_env, input=input, dft_control=dft_control)
      logger => cp_get_default_logger()
      print_density = .FALSE.
      print_ri_metric = .FALSE.

      !Do we print the RI density coeffs  and/or RI_metric 2c integrals?
      print_section => section_vals_get_subs_vals(input, "DFT%XC%HF%RI%PRINT")
      IF (BTEST(cp_print_key_should_output(logger%iter_info, print_section, "RI_DENSITY_COEFFS"), &
                cp_p_file)) print_density = .TRUE.
      IF (BTEST(cp_print_key_should_output(logger%iter_info, print_section, "RI_METRIC_2C_INTS"), &
                cp_p_file)) print_ri_metric = .TRUE.

      !common stuff
      IF (print_density .OR. print_ri_metric) THEN

         !Set up basis sets and interaction radii
         CALL get_qs_env(qs_env, nkind=nkind, qs_kind_set=qs_kind_set, particle_set=particle_set)
         ALLOCATE (basis_set_RI(nkind), basis_set_AO(nkind))
         CALL basis_set_list_setup(basis_set_RI, ri_data%ri_basis_type, qs_kind_set)
         CALL get_particle_set(particle_set, qs_kind_set, basis=basis_set_RI)
         CALL basis_set_list_setup(basis_set_AO, ri_data%orb_basis_type, qs_kind_set)
         CALL get_particle_set(particle_set, qs_kind_set, basis=basis_set_AO)

         DO ibasis = 1, nkind
            ri_basis => basis_set_RI(ibasis)%gto_basis_set
            CALL init_interaction_radii_orb_basis(ri_basis, ri_data%eps_pgf_orb)
            orb_basis => basis_set_AO(ibasis)%gto_basis_set
            CALL init_interaction_radii_orb_basis(orb_basis, ri_data%eps_pgf_orb)
         END DO
      END IF

      IF (print_density) THEN
         CALL get_qs_env(qs_env, rho=rho)
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao)
         nspins = SIZE(rho_ao, 1)

         CALL section_vals_val_get(print_section, "RI_DENSITY_COEFFS%MULTIPLY_BY_RI_2C_INTEGRALS", l_val=mult_by_s)
         CALL section_vals_val_get(print_section, "RI_DENSITY_COEFFS%SKIP_RI_METRIC", l_val=skip_ri_metric)

         IF (mult_by_s .AND. skip_ri_metric) THEN
            CPABORT("MULTIPLY_BY_RI_2C_INTEGRALS and SKIP_RI_METRIC are mutually exclusive.")
         END IF

         CALL get_RI_density_coeffs(density_coeffs, rho_ao, 1, basis_set_AO, basis_set_RI, &
                                    mult_by_s, skip_ri_metric, ri_data, qs_env)
         IF (nspins == 2) THEN
            CALL get_RI_density_coeffs(density_coeffs_2, rho_ao, 2, basis_set_AO, basis_set_RI, &
                                       mult_by_s, skip_ri_metric, ri_data, qs_env)
         END IF

         unit_nr = cp_print_key_unit_nr(logger, input, "DFT%XC%HF%RI%PRINT%RI_DENSITY_COEFFS", &
                                        extension=".dat", file_status="REPLACE", &
                                        file_action="WRITE", file_form="FORMATTED")

         CALL section_vals_val_get(print_section, "RI_DENSITY_COEFFS%FILE_FORMAT", c_val=rifmt)
         CALL uppercase(rifmt)

         IF (unit_nr > 0) THEN
            SELECT CASE (rifmt)
            CASE DEFAULT
               CPABORT("NA")
            CASE ("BASIC")
               IF (nspins == 1) THEN
                  WRITE (unit_nr, FMT="(A,A,A)") &
                     "# Coefficients of the electronic density projected on the RI_HFX basis for ", &
                     TRIM(logger%iter_info%project_name), " project"
                  DO i_RI = 1, SIZE(density_coeffs)
                     WRITE (unit_nr, FMT="(F20.12)") density_coeffs(i_RI)
                  END DO
               ELSE
                  WRITE (unit_nr, FMT="(A,A,A)") &
                     "# Coefficients of the electronic density projected on the RI_HFX basis for ", &
                     TRIM(logger%iter_info%project_name), " project. Spin up, spin down"
                  DO i_RI = 1, SIZE(density_coeffs)
                     WRITE (unit_nr, FMT="(F20.12,F20.12)") density_coeffs(i_RI), density_coeffs_2(i_RI)
                  END DO
               END IF
            CASE ("EXTENDED")
               WRITE (unit_nr, FMT="(A,A,A)") &
                  "# Coefficients of the electronic density projected on the RI_HFX basis for ", &
                  TRIM(logger%iter_info%project_name), " project"

               CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)
               CALL get_cell(cell, periodic=periodic, h=hmat)
               natom = SIZE(particle_set)
               ib = 0
               DO ia = 1, natom
                  CALL get_atomic_kind(particle_set(ia)%atomic_kind, kind_number=ikind)
                  ri_basis => basis_set_RI(ikind)%gto_basis_set
                  CALL get_gto_basis_set(gto_basis_set=ri_basis, nsgf=nsgf)
                  DO ibasis = 1, nsgf
                     ib = ib + 1
                     IF (nspins == 1) THEN
                        WRITE (unit_nr, FMT="(I10,3I7,F20.12)") ib, ia, ikind, ibasis, &
                           density_coeffs(ib)
                     ELSE
                        WRITE (unit_nr, FMT="(I10,3I7,F20.12,F20.12)") ib, ia, ikind, ibasis, &
                           density_coeffs(ib), density_coeffs_2(ib)
                     END IF
                  END DO
               END DO
               WRITE (unit_nr, FMT="(A)") "# Cell Periodicity "
               WRITE (unit_nr, FMT="(3I5)") periodic
               WRITE (unit_nr, FMT="(A)") "# Cell Matrix [Bohr]"
               WRITE (unit_nr, FMT="(3F20.12)") hmat(1, 1:3)
               WRITE (unit_nr, FMT="(3F20.12)") hmat(2, 1:3)
               WRITE (unit_nr, FMT="(3F20.12)") hmat(3, 1:3)
               WRITE (unit_nr, FMT="(A)") "# El  Type   Number                        Coordinates [Bohr]"
               DO ia = 1, natom
                  CALL get_atomic_kind(atomic_kind=particle_set(ia)%atomic_kind, &
                                       kind_number=atype, element_symbol=symbol)
                  WRITE (unit_nr, FMT="(2X,A2,I5,I10,3F20.12)") symbol, atype, ia, particle_set(ia)%r(1:3)
               END DO
               WRITE (unit_nr, FMT="(A)") "# Basis Set Information"
               DO ibasis = 1, nkind
                  ri_basis => basis_set_RI(ibasis)%gto_basis_set
                  CALL get_gto_basis_set(gto_basis_set=ri_basis, nsgf=nsgf, npgf=npgf, &
                                         zet=zet, gcc=gcc, &
                                         nset=nset, nshell=nshell, l=lshell)
                  WRITE (unit_nr, FMT="(A)") "# Basis      Functions"
                  WRITE (unit_nr, FMT="(I7,I15)") ibasis, nsgf
                  WRITE (unit_nr, FMT="(A)") "#  Nr.      l       m     set   shell "
                  isgf = 0
                  DO iset = 1, nset
                     DO ishell = 1, nshell(iset)
                        l = lshell(ishell, iset)
                        DO iso = 1, nso(l)
                           isgf = isgf + 1
                           m = iso - 1 - l
                           WRITE (unit_nr, FMT="(I6,I7,I8,2I8)") isgf, l, m, iset, ishell
                        END DO
                     END DO
                  END DO
                  WRITE (unit_nr, FMT="(A)") "#  Basis set exponents and contractions "
                  DO iset = 1, nset
                     WRITE (unit_nr, FMT="(I7)") iset
                     WRITE (unit_nr, FMT="(A)") "#  Exponent    Shells ...  "
                     DO m = 1, npgf(iset)
                        WRITE (unit_nr, FMT="(E18.12,50F18.12)") zet(m, iset), gcc(m, 1:nshell(iset), iset)
                     END DO
                  END DO

               END DO
            END SELECT
         END IF

         CALL cp_print_key_finished_output(unit_nr, logger, input, "DFT%XC%HF%RI%PRINT%RI_DENSITY_COEFFS")
      END IF

      IF (print_ri_metric) THEN
         !Recalculated the RI_metric 2c-integrals, as it is cheap, and not stored
         CALL calc_RI_2c_ints(matrix_s, basis_set_RI, ri_data, qs_env)

         !convert 2c integrals to fm for dumping
         CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)
         CALL dbcsr_get_info(matrix_s(1), nfullrows_total=nrows, nfullcols_total=ncols)
         CALL cp_fm_struct_create(fm_struct, context=blacs_env, para_env=para_env, &
                                  nrow_global=nrows, ncol_global=ncols)
         CALL cp_fm_create(matrix_s_fm, fm_struct)

         CALL copy_dbcsr_to_fm(matrix_s(1), matrix_s_fm)
         CALL dbcsr_release(matrix_s(1))

         unit_nr = cp_print_key_unit_nr(logger, input, "DFT%XC%HF%RI%PRINT%RI_METRIC_2C_INTS", &
                                        extension=".fm", file_status="REPLACE", &
                                        file_action="WRITE", file_form="UNFORMATTED")
         CALL cp_fm_write_unformatted(matrix_s_fm, unit_nr)

         CALL cp_print_key_finished_output(unit_nr, logger, input, "DFT%XC%HF%RI%PRINT%RI_METRIC_2C_INTS")

         CALL cp_fm_struct_release(fm_struct)
         CALL cp_fm_release(matrix_s_fm)
      END IF

      !clean-up
      IF (print_density .OR. print_ri_metric) THEN
         DO ibasis = 1, nkind
            ri_basis => basis_set_RI(ibasis)%gto_basis_set
            CALL init_interaction_radii_orb_basis(ri_basis, dft_control%qs_control%eps_pgf_orb)
            orb_basis => basis_set_AO(ibasis)%gto_basis_set
            CALL init_interaction_radii_orb_basis(orb_basis, dft_control%qs_control%eps_pgf_orb)
         END DO
      END IF

   END SUBROUTINE print_ri_hfx

! **************************************************************************************************
!> \brief Calculate the RI metric 2-center integrals
!> \param matrix_s ...
!> \param basis_set_RI ...
!> \param ri_data ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE calc_RI_2c_ints(matrix_s, basis_set_RI, ri_data, qs_env)

      TYPE(dbcsr_type), DIMENSION(1)                     :: matrix_s
      TYPE(gto_basis_set_p_type), DIMENSION(:)           :: basis_set_RI
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_bsize, row_bsize
      TYPE(dbcsr_distribution_type)                      :: dbcsr_dist
      TYPE(distribution_2d_type), POINTER                :: dist_2d
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl_2c

      NULLIFY (nl_2c, dist_2d, row_bsize, col_bsize)

      CALL get_qs_env(qs_env, distribution_2d=dist_2d)
      CALL cp_dbcsr_dist2d_to_dist(dist_2d, dbcsr_dist)
      ALLOCATE (row_bsize(SIZE(ri_data%bsizes_RI)))
      ALLOCATE (col_bsize(SIZE(ri_data%bsizes_RI)))
      row_bsize(:) = ri_data%bsizes_RI
      col_bsize(:) = ri_data%bsizes_RI

      CALL dbcsr_create(matrix_s(1), "RI metric", dbcsr_dist, dbcsr_type_symmetric, row_bsize, col_bsize)

      CALL build_2c_neighbor_lists(nl_2c, basis_set_RI, basis_set_RI, ri_data%ri_metric, &
                                   "HFX_2c_nl_pot", qs_env, sym_ij=.TRUE., dist_2d=dist_2d)
      CALL build_2c_integrals(matrix_s, ri_data%filter_eps_2c, qs_env, nl_2c, basis_set_RI, &
                              basis_set_RI, ri_data%ri_metric)

      CALL release_neighbor_list_sets(nl_2c)
      CALL dbcsr_distribution_release(dbcsr_dist)
      DEALLOCATE (row_bsize, col_bsize)

   END SUBROUTINE calc_RI_2c_ints

! **************************************************************************************************
!> \brief Projects the density on the RI basis and return the array of the RI coefficients
!> \param density_coeffs ...
!> \param rho_ao ...
!> \param ispin ...
!> \param basis_set_AO ...
!> \param basis_set_RI ...
!> \param multiply_by_S ...
!> \param skip_ri_metric ...
!> \param ri_data ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE get_RI_density_coeffs(density_coeffs, rho_ao, ispin, basis_set_AO, basis_set_RI, &
                                    multiply_by_S, skip_ri_metric, ri_data, qs_env)

      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: density_coeffs
      TYPE(dbcsr_p_type), DIMENSION(:, :)                :: rho_ao
      INTEGER, INTENT(IN)                                :: ispin
      TYPE(gto_basis_set_p_type), DIMENSION(:)           :: basis_set_AO, basis_set_RI
      LOGICAL, INTENT(IN)                                :: multiply_by_S, skip_ri_metric
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_RI_density_coeffs'

      INTEGER                                            :: a, b, handle, i_mem, idx, n_dependent, &
                                                            n_mem, n_mem_RI, natom, &
                                                            nblk_per_thread, nblks, nkind
      INTEGER(int_8)                                     :: nze
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: batch_block_end, batch_block_start, &
                                                            dist1, dist2, dist3, dummy1, dummy2, &
                                                            idx1, idx2, idx3
      INTEGER, DIMENSION(2)                              :: ind, pdims_2d
      INTEGER, DIMENSION(2, 3)                           :: bounds_cpy
      INTEGER, DIMENSION(3)                              :: dims_3c, pcoord_3d, pdims_3d
      LOGICAL                                            :: calc_ints, found
      REAL(dp)                                           :: occ, threshold
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: blk
      REAL(dp), ALLOCATABLE, DIMENSION(:, :, :)          :: blk_3d
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(dbcsr_type)                                   :: ri_2c_inv
      TYPE(dbcsr_type), DIMENSION(1)                     :: ri_2c_ints
      TYPE(dbt_distribution_type)                        :: dist_2d, dist_3d
      TYPE(dbt_iterator_type)                            :: iter
      TYPE(dbt_pgrid_type)                               :: pgrid_2d, pgrid_3d
      TYPE(dbt_type)                                     :: density_coeffs_t, density_tmp, rho_ao_t, &
                                                            rho_ao_t_3d, rho_ao_tmp, t2c_ri_ints, &
                                                            t2c_ri_inv, t2c_ri_tmp
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_int_batched
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(distribution_3d_type)                         :: dist_nl3c
      TYPE(mp_cart_type)                                 :: mp_comm_t3c
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_3c_type)                        :: nl_3c
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      NULLIFY (dft_control, para_env, blacs_env, particle_set, qs_kind_set)

      CALL timeset(routineN, handle)

      ! Projection of the density on the RI basis: n(r) = sum_pq sum_munu P_pq (pq|mu) (mu|nu)^-1 nu(r)
      !                                                 = sum_nu d_nu nu(r)
      ! the (pq|mu) (mu|nu)^-1 contraction is already stored in compressed format

      IF (.NOT. ri_data%flavor == ri_pmat) THEN
         CPABORT("Can only calculate and print the RI density coefficients within the RHO flavor of RI-HFX")
      END IF

      CALL get_qs_env(qs_env, dft_control=dft_control, para_env=para_env, blacs_env=blacs_env, nkind=nkind, &
                      particle_set=particle_set, qs_kind_set=qs_kind_set, natom=natom)
      n_mem = ri_data%n_mem
      n_mem_RI = ri_data%n_mem_RI

      ! Calculate RI 2c int tensor and its inverse. Skip this if requested
      IF (.NOT. skip_ri_metric) THEN
         CALL calc_RI_2c_ints(ri_2c_ints, basis_set_RI, ri_data, qs_env)
         CALL dbcsr_create(ri_2c_inv, template=ri_2c_ints(1), matrix_type=dbcsr_type_no_symmetry)

         SELECT CASE (ri_data%t2c_method)
         CASE (hfx_ri_do_2c_iter)
            threshold = MAX(ri_data%filter_eps, 1.0e-12_dp)
            CALL invert_hotelling(ri_2c_inv, ri_2c_ints(1), threshold=threshold, silent=.FALSE.)
         CASE (hfx_ri_do_2c_cholesky)
            CALL dbcsr_copy(ri_2c_inv, ri_2c_ints(1))
            CALL cp_dbcsr_cholesky_decompose(ri_2c_inv, para_env=para_env, blacs_env=blacs_env)
            CALL cp_dbcsr_cholesky_invert(ri_2c_inv, para_env=para_env, blacs_env=blacs_env, uplo_to_full=.TRUE.)
         CASE (hfx_ri_do_2c_diag)
            CALL dbcsr_copy(ri_2c_inv, ri_2c_ints(1))
            CALL cp_dbcsr_power(ri_2c_inv, -1.0_dp, ri_data%eps_eigval, n_dependent, &
                                para_env, blacs_env, verbose=ri_data%unit_nr_dbcsr > 0)
         END SELECT

         CALL dbt_create(ri_2c_ints(1), t2c_ri_tmp)
         CALL create_2c_tensor(t2c_ri_ints, dist1, dist2, ri_data%pgrid_2d, &
                               ri_data%bsizes_RI_split, ri_data%bsizes_RI_split, &
                               name="(RI | RI)")
         CALL dbt_create(t2c_ri_ints, t2c_ri_inv)

         CALL dbt_copy_matrix_to_tensor(ri_2c_ints(1), t2c_ri_tmp)
         CALL dbt_copy(t2c_ri_tmp, t2c_ri_ints, move_data=.TRUE.)
         CALL dbt_filter(t2c_ri_ints, ri_data%filter_eps)

         CALL dbt_copy_matrix_to_tensor(ri_2c_inv, t2c_ri_tmp)
         CALL dbt_copy(t2c_ri_tmp, t2c_ri_inv, move_data=.TRUE.)
         CALL dbt_filter(t2c_ri_inv, ri_data%filter_eps)

         CALL dbcsr_release(ri_2c_ints(1))
         CALL dbcsr_release(ri_2c_inv)
         CALL dbt_destroy(t2c_ri_tmp)
         DEALLOCATE (dist1, dist2)
      END IF

      ! The AO density tensor
      CALL dbt_create(rho_ao(ispin, 1)%matrix, rho_ao_tmp)
      CALL create_2c_tensor(rho_ao_t, dist1, dist2, ri_data%pgrid_2d, &
                            ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                            name="(AO | AO)")
      DEALLOCATE (dist1, dist2)

      CALL dbt_copy_matrix_to_tensor(rho_ao(ispin, 1)%matrix, rho_ao_tmp)
      CALL dbt_copy(rho_ao_tmp, rho_ao_t, move_data=.TRUE.)
      CALL dbt_filter(rho_ao_t, ri_data%filter_eps)
      CALL dbt_destroy(rho_ao_tmp)

      ! Put in in 3D
      ALLOCATE (dist1(SIZE(ri_data%bsizes_AO_split)), dist2(SIZE(ri_data%bsizes_AO_split)), dist3(1))
      dist3(1) = 0
      CALL dbt_get_info(rho_ao_t, pdims=pdims_2d, proc_dist_1=dist1, proc_dist_2=dist2)
      CALL dbt_default_distvec(1, 1, [1], dist3)

      pdims_3d(1) = pdims_2d(1)
      pdims_3d(2) = pdims_2d(2)
      pdims_3d(3) = 1

      CALL dbt_pgrid_create(para_env, pdims_3d, pgrid_3d)
      CALL dbt_distribution_new(dist_3d, pgrid_3d, dist1, dist2, dist3)
      CALL dbt_create(rho_ao_t_3d, "rho_ao_3d", dist_3d, [1, 2], [3], ri_data%bsizes_AO_split, &
                      ri_data%bsizes_AO_split, [1])
      DEALLOCATE (dist1, dist2, dist3)
      CALL dbt_pgrid_destroy(pgrid_3d)
      CALL dbt_distribution_destroy(dist_3d)

      ! copy density
      nblks = 0
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(rho_ao_t,nblks) &
!$OMP PRIVATE(iter,ind,blk,found)
      CALL dbt_iterator_start(iter, rho_ao_t)
      DO WHILE (dbt_iterator_blocks_left(iter))
         CALL dbt_iterator_next_block(iter, ind)
         CALL dbt_get_block(rho_ao_t, ind, blk, found)
         IF (found) THEN
!$OMP ATOMIC
            nblks = nblks + 1
            DEALLOCATE (blk)
         END IF
      END DO
      CALL dbt_iterator_stop(iter)
!$OMP END PARALLEL

      ALLOCATE (idx1(nblks), idx2(nblks), idx3(nblks))
      idx3 = 1
      nblks = 0
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(rho_ao_t,nblks,idx1,idx2) &
!$OMP PRIVATE(iter,ind,blk,found)
      CALL dbt_iterator_start(iter, rho_ao_t)
      DO WHILE (dbt_iterator_blocks_left(iter))
         CALL dbt_iterator_next_block(iter, ind)
         CALL dbt_get_block(rho_ao_t, ind, blk, found)
         IF (found) THEN
!$OMP CRITICAL(omp_get_RI_density_coeffs)
            nblks = nblks + 1
            idx1(nblks) = ind(1)
            idx2(nblks) = ind(2)
!$OMP END CRITICAL(omp_get_RI_density_coeffs)
            DEALLOCATE (blk)
         END IF
      END DO
      CALL dbt_iterator_stop(iter)
!$OMP END PARALLEL

!$OMP PARALLEL DEFAULT(NONE) SHARED(rho_ao_t_3d,nblks,idx1,idx2,idx3) PRIVATE(nblk_per_thread,A,b)
      nblk_per_thread = nblks/omp_get_num_threads() + 1
      a = omp_get_thread_num()*nblk_per_thread + 1
      b = MIN(a + nblk_per_thread, nblks)
      CALL dbt_reserve_blocks(rho_ao_t_3d, idx1(a:b), idx2(a:b), idx3(a:b))
!$OMP END PARALLEL

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(rho_ao_t,rho_ao_t_3d) &
!$OMP PRIVATE(iter,ind,blk,found,blk_3d)
      CALL dbt_iterator_start(iter, rho_ao_t)
      DO WHILE (dbt_iterator_blocks_left(iter))
         CALL dbt_iterator_next_block(iter, ind)
         CALL dbt_get_block(rho_ao_t, ind, blk, found)
         IF (found) THEN
            ALLOCATE (blk_3d(SIZE(blk, 1), SIZE(blk, 2), 1))
            blk_3d(:, :, 1) = blk(:, :)
!$OMP CRITICAL(omp_get_RI_density_coeffs)
            CALL dbt_put_block(rho_ao_t_3d, [ind(1), ind(2), 1], [SIZE(blk, 1), SIZE(blk, 2), 1], blk_3d)
!$OMP END CRITICAL(omp_get_RI_density_coeffs)
            DEALLOCATE (blk, blk_3d)
         END IF
      END DO
      CALL dbt_iterator_stop(iter)
!$OMP END PARALLEL

      ! The 1D tensor with the density coeffs
      pdims_2d(1) = para_env%num_pe
      pdims_2d(2) = 1

      ALLOCATE (dist1(SIZE(ri_data%bsizes_RI_split)), dist2(1))
      CALL dbt_default_distvec(SIZE(ri_data%bsizes_RI_split), pdims_2d(1), ri_data%bsizes_RI_split, dist1)
      CALL dbt_default_distvec(1, pdims_2d(2), [1], dist2)

      CALL dbt_pgrid_create(para_env, pdims_2d, pgrid_2d)
      CALL dbt_distribution_new(dist_2d, pgrid_2d, dist1, dist2)
      CALL dbt_create(density_coeffs_t, "density_coeffs", dist_2d, [1], [2], ri_data%bsizes_RI_split, [1])
      CALL dbt_create(density_coeffs_t, density_tmp)
      DEALLOCATE (dist1, dist2)
      CALL dbt_pgrid_destroy(pgrid_2d)
      CALL dbt_distribution_destroy(dist_2d)

      CALL dbt_get_info(ri_data%t_3c_int_ctr_3(1, 1), nfull_total=dims_3c)

      ! The 3c integrals tensor, in case we compute them here
      pdims_3d = 0
      CALL dbt_pgrid_create(para_env, pdims_3d, pgrid_3d, tensor_dims=[MAX(1, natom/n_mem), natom, natom])
      ALLOCATE (t_3c_int_batched(1, 1))
      CALL create_3c_tensor(t_3c_int_batched(1, 1), dist1, dist2, dist3, pgrid_3d, &
                            ri_data%bsizes_RI, ri_data%bsizes_AO, ri_data%bsizes_AO, map1=[1], map2=[2, 3], &
                            name="(RI | AO AO)")

      CALL dbt_mp_environ_pgrid(pgrid_3d, pdims_3d, pcoord_3d)
      CALL mp_comm_t3c%create(pgrid_3d%mp_comm_2d, 3, pdims_3d)
      CALL distribution_3d_create(dist_nl3c, dist1, dist2, dist3, nkind, particle_set, &
                                  mp_comm_t3c, own_comm=.TRUE.)
      DEALLOCATE (dist1, dist2, dist3)
      CALL dbt_pgrid_destroy(pgrid_3d)

      CALL build_3c_neighbor_lists(nl_3c, basis_set_RI, basis_set_AO, basis_set_AO, dist_nl3c, ri_data%ri_metric, &
                                   "HFX_3c_nl", qs_env, op_pos=1, sym_jk=.TRUE., own_dist=.TRUE.)

      n_mem = ri_data%n_mem
      CALL create_tensor_batches(ri_data%bsizes_RI, n_mem, dummy1, dummy2, batch_block_start, batch_block_end)

      calc_ints = .FALSE.
      CALL get_tensor_occupancy(ri_data%t_3c_int_ctr_2(1, 1), nze, occ)
      IF (nze == 0) calc_ints = .TRUE.

      DO i_mem = 1, n_mem
         IF (calc_ints) THEN
            CALL build_3c_integrals(t_3c_int_batched, ri_data%filter_eps, qs_env, nl_3c, &
                                    basis_set_RI, basis_set_AO, basis_set_AO, &
                                    ri_data%ri_metric, int_eps=ri_data%eps_schwarz, op_pos=1, &
                                    desymmetrize=.FALSE., &
                                    bounds_i=[batch_block_start(i_mem), batch_block_end(i_mem)])
            CALL dbt_copy(t_3c_int_batched(1, 1), ri_data%t_3c_int_ctr_3(1, 1), order=[1, 3, 2])
            CALL dbt_copy(t_3c_int_batched(1, 1), ri_data%t_3c_int_ctr_3(1, 1), move_data=.TRUE., summation=.TRUE.)
            CALL dbt_filter(ri_data%t_3c_int_ctr_3(1, 1), ri_data%filter_eps)
         ELSE
            bounds_cpy(:, 2) = [SUM(ri_data%bsizes_RI(1:batch_block_start(i_mem) - 1)) + 1, &
                                SUM(ri_data%bsizes_RI(1:batch_block_end(i_mem)))]
            bounds_cpy(:, 1) = [1, SUM(ri_data%bsizes_AO)]
            bounds_cpy(:, 3) = [1, SUM(ri_data%bsizes_AO)]
            CALL dbt_copy(ri_data%t_3c_int_ctr_2(1, 1), ri_data%t_3c_int_ctr_3(1, 1), &
                          order=[2, 1, 3], bounds=bounds_cpy)
         END IF

         !contract the integrals with the density P_pq (pq|R)
         CALL dbt_contract(1.0_dp, ri_data%t_3c_int_ctr_3(1, 1), rho_ao_t_3d, 0.0_dp, density_tmp, &
                           contract_1=[2, 3], notcontract_1=[1], &
                           contract_2=[1, 2], notcontract_2=[3], &
                           map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps)
         CALL dbt_clear(ri_data%t_3c_int_ctr_3(1, 1))

         IF (skip_ri_metric) THEN
            CALL dbt_copy(density_tmp, density_coeffs_t, move_data=.TRUE.)
         ELSE
            !contract the above vector with the inverse metric
            CALL dbt_contract(1.0_dp, t2c_ri_inv, density_tmp, 1.0_dp, density_coeffs_t, &
                              contract_1=[2], notcontract_1=[1], &
                              contract_2=[1], notcontract_2=[2], &
                              map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps)
         END IF

      END DO
      CALL neighbor_list_3c_destroy(nl_3c)

      IF (multiply_by_s) THEN
         CALL dbt_contract(1.0_dp, t2c_ri_ints, density_coeffs_t, 0.0_dp, density_tmp, &
                           contract_1=[2], notcontract_1=[1], &
                           contract_2=[1], notcontract_2=[2], &
                           map_1=[1], map_2=[2], filter_eps=ri_data%filter_eps)
         CALL dbt_copy(density_tmp, density_coeffs_t, move_data=.TRUE.)
      END IF

      ALLOCATE (density_coeffs(SUM(ri_data%bsizes_RI)))
      density_coeffs = 0.0_dp

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(density_coeffs_t,ri_data,density_coeffs) &
!$OMP PRIVATE(iter,ind,blk,found,idx)
      CALL dbt_iterator_start(iter, density_coeffs_t)
      DO WHILE (dbt_iterator_blocks_left(iter))
         CALL dbt_iterator_next_block(iter, ind)
         CALL dbt_get_block(density_coeffs_t, ind, blk, found)
         IF (found) THEN

            idx = SUM(ri_data%bsizes_RI_split(1:ind(1) - 1))
!$OMP CRITICAL(omp_get_RI_density_coeffs)
            density_coeffs(idx + 1:idx + ri_data%bsizes_RI_split(ind(1))) = blk(:, 1)
!$OMP END CRITICAL(omp_get_RI_density_coeffs)
            DEALLOCATE (blk)
         END IF
      END DO
      CALL dbt_iterator_stop(iter)
!$OMP END PARALLEL
      CALL para_env%sum(density_coeffs)

      CALL dbt_destroy(density_tmp)
      CALL dbt_destroy(rho_ao_t)
      CALL dbt_destroy(rho_ao_t_3d)
      CALL dbt_destroy(density_coeffs_t)
      CALL dbt_destroy(t_3c_int_batched(1, 1))

      IF (.NOT. skip_ri_metric) THEN
         CALL dbt_destroy(t2c_ri_ints)
         CALL dbt_destroy(t2c_ri_inv)
      END IF

      CALL timestop(handle)

   END SUBROUTINE get_RI_density_coeffs

! **************************************************************************************************
!> \brief a small utility function that returns the atom corresponding to a block of a split tensor
!> \param idx_to_at ...
!> \param bsizes_split ...
!> \param bsizes_orig ...
!> \return ...
! **************************************************************************************************
   SUBROUTINE get_idx_to_atom(idx_to_at, bsizes_split, bsizes_orig)
      INTEGER, DIMENSION(:), INTENT(INOUT)               :: idx_to_at
      INTEGER, DIMENSION(:), INTENT(IN)                  :: bsizes_split, bsizes_orig

      INTEGER                                            :: full_sum, iat, iblk, split_sum

      iat = 1
      full_sum = bsizes_orig(iat)
      split_sum = 0
      DO iblk = 1, SIZE(bsizes_split)
         split_sum = split_sum + bsizes_split(iblk)

         IF (split_sum > full_sum) THEN
            iat = iat + 1
            full_sum = full_sum + bsizes_orig(iat)
         END IF

         idx_to_at(iblk) = iat
      END DO

   END SUBROUTINE get_idx_to_atom

! **************************************************************************************************
!> \brief Function for calculating sqrt of a matrix
!> \param values ...
!> \return ...
! **************************************************************************************************
   FUNCTION my_sqrt(values)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: values
      REAL(KIND=dp), DIMENSION(SIZE(values))             :: my_sqrt

      my_sqrt = SQRT(values)
   END FUNCTION my_sqrt

! **************************************************************************************************
!> \brief Function for calculation inverse sqrt of a matrix
!> \param values ...
!> \return ...
! **************************************************************************************************
   FUNCTION my_invsqrt(values)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: values
      REAL(KIND=dp), DIMENSION(SIZE(values))             :: my_invsqrt

      my_invsqrt = SQRT(1.0_dp/values)
   END FUNCTION my_invsqrt
END MODULE hfx_ri
