!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief   DBCSR operations in CP2K
!> \author  Urban Borstnik
!> \date    2009-05-12
!> \version 0.8
!>
!> <b>Modification history:</b>
!> - Created 2009-05-12
!> - Generalized sm_fm_mulitply for matrices w/ different row/col block size (A. Bussy, 11.2018)
! **************************************************************************************************
MODULE cp_dbcsr_operations
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_get_info,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_complete_redistribute, dbcsr_convert_sizes_to_offsets, dbcsr_copy, &
        dbcsr_create, dbcsr_deallocate_matrix, dbcsr_desymmetrize, dbcsr_distribution_get, &
        dbcsr_distribution_new, dbcsr_distribution_release, dbcsr_distribution_type, &
        dbcsr_get_info, dbcsr_get_matrix_type, dbcsr_has_symmetry, dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block, dbcsr_iterator_readonly_start, dbcsr_iterator_start, &
        dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_multiply, dbcsr_p_type, dbcsr_release, &
        dbcsr_scale, dbcsr_type, dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, &
        dbcsr_type_symmetric, dbcsr_valid_index, dbcsr_verify_matrix
   USE cp_dbcsr_contrib,                ONLY: dbcsr_frobenius_norm,&
                                              dbcsr_reserve_all_blocks
   USE cp_fm_basic_linalg,              ONLY: cp_fm_gemm
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE distribution_2d_types,           ONLY: distribution_2d_get,&
                                              distribution_2d_type
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              int_8
   USE mathconstants,                   ONLY: sqrt2
   USE mathlib,                         ONLY: gcd,&
                                              lcm
   USE message_passing,                 ONLY: mp_cart_type,&
                                              mp_para_env_type

!$ USE OMP_LIB, ONLY: omp_get_max_threads, omp_get_thread_num, omp_get_num_threads
#include "base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'cp_dbcsr_operations'
   LOGICAL, PARAMETER :: debug_mod = .FALSE.

   INTEGER, SAVE, PUBLIC :: max_elements_per_block = 32

   ! A plan caches S/A routing for a source block layout and FM distribution.
   ! Use check_plan for sources whose layout can change. The owner must release
   ! the plan before releasing the FM structure. All owned storage is allocatable;
   ! no matrix data pointers or MPI requests are retained. Calls must be serialized.
   TYPE dbcsr_fm_thread_plan_type
      INTEGER, ALLOCATABLE :: blocks(:, :), slots(:)
   END TYPE dbcsr_fm_thread_plan_type

   TYPE, PUBLIC :: dbcsr_fm_copy_plan_type
      PRIVATE
      TYPE(cp_fm_struct_type), POINTER :: matrix_struct => NULL()
      CHARACTER :: matrix_type = " "
      TYPE(dbcsr_fm_thread_plan_type), ALLOCATABLE :: thread(:)
      INTEGER, ALLOCATABLE :: send_count(:), send_disp(:), recv_count(:), recv_disp(:), recv_index(:, :)
      REAL(KIND=dp), ALLOCATABLE :: send_values(:), recv_values(:)
   END TYPE dbcsr_fm_copy_plan_type

   PUBLIC :: copy_cfm_to_dbcsr, copy_dbcsr_to_cfm, create_dbcsr_from_fm_struct
   PUBLIC :: copy_cfm_re_to_dbcsr_bc, copy_cfm_im_to_dbcsr_bc
   PUBLIC :: copy_dbcsr_to_local, copy_local_to_dbcsr
   PUBLIC :: dbcsr_number_of_local_elements, copy_dbcsr_to_vector, copy_vector_to_dbcsr
   PUBLIC :: dbcsr_multiply_local, dbcsr_sum_many

   ! CP2K API emulation
   PUBLIC :: copy_fm_to_dbcsr, copy_dbcsr_to_fm, &
             cp_dbcsr_sm_fm_multiply, cp_dbcsr_plus_fm_fm_t, &
             copy_dbcsr_to_fm_bc, copy_fm_to_dbcsr_bc, cp_fm_to_dbcsr_row_template, &
             cp_dbcsr_m_by_n_from_template, cp_dbcsr_m_by_n_from_row_template, &
             dbcsr_create_dist_r_unrot

   ! distribution_2d_type compatibility
   PUBLIC :: cp_dbcsr_dist2d_to_dist

   PUBLIC :: dbcsr_copy_columns_hack

   ! matrix set
   PUBLIC :: dbcsr_allocate_matrix_set
   PUBLIC :: dbcsr_deallocate_matrix_set

   INTERFACE copy_dbcsr_to_local
      MODULE PROCEDURE copy_dbcsr_to_local_real, copy_dbcsr_to_local_complex
   END INTERFACE

   INTERFACE copy_local_to_dbcsr
      MODULE PROCEDURE copy_local_to_dbcsr_real, copy_local_to_dbcsr_complex
   END INTERFACE

   INTERFACE dbcsr_allocate_matrix_set
      MODULE PROCEDURE allocate_dbcsr_matrix_set_1d
      MODULE PROCEDURE allocate_dbcsr_matrix_set_2d
      MODULE PROCEDURE allocate_dbcsr_matrix_set_3d
      MODULE PROCEDURE allocate_dbcsr_matrix_set_4d
      MODULE PROCEDURE allocate_dbcsr_matrix_set_5d
   END INTERFACE

   INTERFACE dbcsr_deallocate_matrix_set
      MODULE PROCEDURE deallocate_dbcsr_matrix_set_1d
      MODULE PROCEDURE deallocate_dbcsr_matrix_set_2d
      MODULE PROCEDURE deallocate_dbcsr_matrix_set_3d
      MODULE PROCEDURE deallocate_dbcsr_matrix_set_4d
      MODULE PROCEDURE deallocate_dbcsr_matrix_set_5d
   END INTERFACE

CONTAINS

! **************************************************************************************************
!> \brief Sum local, nonsymmetric matrices in history order, using bounded per-worker storage.
!>        Pack and store outside OpenMP, including missing or transposed input blocks.
!> \param matrix_c independent output matrices
!> \param matrix_a input matrices, indexed by output and history entry; must not alias outputs
!> \param alpha coefficients of the history entries
! **************************************************************************************************
   SUBROUTINE dbcsr_sum_many(matrix_c, matrix_a, alpha)
      TYPE(dbcsr_p_type), INTENT(IN)                     :: matrix_c(:), matrix_a(:, :)
      REAL(dp), INTENT(IN)                               :: alpha(:)

      TYPE local_sum_type
         REAL(dp), ALLOCATABLE :: value(:, :), buffer(:, :)
      END TYPE local_sum_type

      INTEGER                                            :: first, i, j, k, n, nbatch, nworkers
      TYPE(local_sum_type), ALLOCATABLE                  :: work(:)

      CPASSERT(SIZE(matrix_c) == SIZE(matrix_a, 1))
      CPASSERT(SIZE(alpha) == SIZE(matrix_a, 2))
      IF (SIZE(matrix_c) == 0) RETURN
      nworkers = 1
!$    nworkers = MIN(SIZE(matrix_c), omp_get_max_threads())
      ALLOCATE (work(nworkers))
      DO first = 1, SIZE(matrix_c), nworkers
         nbatch = MIN(nworkers, SIZE(matrix_c) - first + 1)
         DO j = 1, nbatch
            CALL dbcsr_get_info(matrix_c(first + j - 1)%matrix, nfullrows_total=n, nfullcols_total=k)
            IF (ALLOCATED(work(j)%value)) THEN
               IF (SIZE(work(j)%value, 1) /= n .OR. SIZE(work(j)%value, 2) /= k) THEN
                  DEALLOCATE (work(j)%value, work(j)%buffer)
               END IF
            END IF
            IF (.NOT. ALLOCATED(work(j)%value)) ALLOCATE (work(j)%value(n, k), work(j)%buffer(n, k))
            work(j)%value(:, :) = 0.0_dp
         END DO
         DO i = 1, SIZE(alpha)
            DO j = 1, nbatch
               CALL copy_dbcsr_to_local(matrix_a(first + j - 1, i)%matrix, work(j)%buffer)
            END DO
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) NUM_THREADS(nbatch) IF(nbatch > 1) SHARED(work,alpha,i,nbatch)
            DO j = 1, nbatch
               work(j)%value(:, :) = work(j)%value(:, :) + alpha(i)*work(j)%buffer(:, :)
            END DO
!$OMP END PARALLEL DO
         END DO
         DO j = 1, nbatch
            CALL copy_local_to_dbcsr(matrix_c(first + j - 1)%matrix, work(j)%value)
         END DO
      END DO
   END SUBROUTINE dbcsr_sum_many

   ! The real and imaginary components can have different sparse block patterns.
   ! Traverse them independently. Passing dense%re or dense%im as an array
   ! argument can cause a full matrix temporary on each call.
   #:for suffix, dtype, parts in [('_real', 'REAL', [('', '')]), ('_complex', 'COMPLEX', [('_re', '%re'), ('_im', '%im')])]
      #:set matrices = ', '.join('matrix' + tag for tag, field in parts)
! **************************************************************************************************
!> \brief Load locally owned blocks of a nonsymmetric or symmetric DBCSR matrix into a dense array
!>        without redistribution.
      #:for tag, field in parts
!> \param matrix${tag}$ DBCSR matrix
      #:endfor
!> \param dense full local matrix
! **************************************************************************************************
      SUBROUTINE copy_dbcsr_to_local${suffix}$ (${matrices}$, dense)
         TYPE(dbcsr_type), INTENT(IN)                       :: ${matrices}$
         ${dtype}$ (dp), INTENT(OUT)                              :: dense(:, :)

         CHARACTER                                          :: mat_type
         INTEGER                                            :: col, iblk_col, iblk_row, nc, nr, row
         LOGICAL                                            :: is_sym, transposed
         REAL(dp), POINTER                                  :: block(:, :)
         TYPE(dbcsr_iterator_type)                          :: iter

         dense(:, :) = 0.0_dp
         #:for tag, field in parts
            mat_type = dbcsr_get_matrix_type(matrix${tag}$)
            is_sym = (mat_type == dbcsr_type_symmetric)
            CPASSERT(is_sym .OR. mat_type == dbcsr_type_no_symmetry)
            CALL dbcsr_iterator_readonly_start(iter, matrix${tag}$)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, row=iblk_row, column=iblk_col, &
                                              block=block, transposed=transposed, &
                                              row_size=nr, col_size=nc, row_offset=row, col_offset=col)
               ASSOCIATE (tile => dense(row:row + nr - 1, col:col + nc - 1))
               IF (transposed) THEN
                  tile${field}$ = TRANSPOSE(block)
               ELSE
                  tile${field}$ = block
               END IF
               IF (is_sym .AND. iblk_row /= iblk_col) THEN
                  ASSOCIATE (sym_tile => dense(col:col + nc - 1, row:row + nr - 1))
                     sym_tile${field}$ = TRANSPOSE(tile${field}$)
                  END ASSOCIATE
               END IF
               END ASSOCIATE
            END DO
            CALL dbcsr_iterator_stop(iter)
         #:endfor
      END SUBROUTINE copy_dbcsr_to_local${suffix}$

! **************************************************************************************************
!> \brief Store a replicated dense array into locally owned blocks of a nonsymmetric DBCSR matrix
!>        without redistribution.
      #:for tag, field in parts
!> \param matrix${tag}$ DBCSR matrix
      #:endfor
!> \param dense full local matrix
! **************************************************************************************************
      SUBROUTINE copy_local_to_dbcsr${suffix}$ (${matrices}$, dense)
         TYPE(dbcsr_type), INTENT(INOUT)                    :: ${matrices}$
         ${dtype}$ (dp), INTENT(IN)                               :: dense(:, :)

         INTEGER                                            :: col, nc, nr, row
         LOGICAL                                            :: transposed
         REAL(dp), POINTER                                  :: block(:, :)
         TYPE(dbcsr_iterator_type)                          :: iter

         #:for tag, field in parts
            CPASSERT(dbcsr_get_matrix_type(matrix${tag}$) == dbcsr_type_no_symmetry)
            CALL dbcsr_reserve_all_blocks(matrix${tag}$)
            CALL dbcsr_iterator_start(iter, matrix${tag}$)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, block=block, transposed=transposed, &
                                              row_size=nr, col_size=nc, row_offset=row, col_offset=col)
               ASSOCIATE (tile => dense(row:row + nr - 1, col:col + nc - 1))
               IF (transposed) THEN
                  block(:, :) = TRANSPOSE(tile${field}$)
               ELSE
                  block(:, :) = tile${field}$
               END IF
               END ASSOCIATE
            END DO
            CALL dbcsr_iterator_stop(iter)
         #:endfor
      END SUBROUTINE copy_local_to_dbcsr${suffix}$

   #:endfor

! **************************************************************************************************
!> \brief Number of elements in the local blocks of several matrices.
!> \param matrices ...
!> \return ...
! **************************************************************************************************
   INTEGER FUNCTION dbcsr_number_of_local_elements(matrices) RESULT(n)
      TYPE(dbcsr_p_type), INTENT(IN)                     :: matrices(:)

      INTEGER                                            :: col, i, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      n = 0
      DO i = 1, SIZE(matrices)
         CALL dbcsr_iterator_readonly_start(iter, matrices(i)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, block)
            n = n + SIZE(block)
         END DO
         CALL dbcsr_iterator_stop(iter)
      END DO
   END FUNCTION dbcsr_number_of_local_elements

! **************************************************************************************************
!> \brief Copy the local blocks of several matrices one after the other to a vector. Off-diagonal
!>        blocks of symmetric matrices are multiplied by SQRT(2). For matrices with the same blocks,
!>        the dot product of two vectors, summed over the MPI ranks, is then the sum of dbcsr_dot.
!> \param matrices ...
!> \param vector Can be longer than the local blocks, the rest is set to zero.
! **************************************************************************************************
   SUBROUTINE copy_dbcsr_to_vector(matrices, vector)
      TYPE(dbcsr_p_type), INTENT(IN)                     :: matrices(:)
      REAL(KIND=dp), INTENT(OUT)                         :: vector(:)

      INTEGER                                            :: col, i, n, row
      LOGICAL                                            :: symmetric
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      n = 0
      DO i = 1, SIZE(matrices)
         symmetric = dbcsr_has_symmetry(matrices(i)%matrix)
         CALL dbcsr_iterator_readonly_start(iter, matrices(i)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, block)
            vector(n + 1:n + SIZE(block)) = MERGE(sqrt2, 1.0_dp, symmetric .AND. row /= col)* &
                                            RESHAPE(block, [SIZE(block)])
            n = n + SIZE(block)
         END DO
         CALL dbcsr_iterator_stop(iter)
      END DO
      vector(n + 1:) = 0.0_dp
   END SUBROUTINE copy_dbcsr_to_vector

! **************************************************************************************************
!> \brief Copy a vector made by copy_dbcsr_to_vector back to the local blocks of the same matrices.
!> \param vector ...
!> \param matrices ...
! **************************************************************************************************
   SUBROUTINE copy_vector_to_dbcsr(vector, matrices)
      REAL(KIND=dp), INTENT(IN)                          :: vector(:)
      TYPE(dbcsr_p_type), INTENT(IN)                     :: matrices(:)

      INTEGER                                            :: col, i, n, row
      LOGICAL                                            :: symmetric
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      n = 0
      DO i = 1, SIZE(matrices)
         symmetric = dbcsr_has_symmetry(matrices(i)%matrix)
         CALL dbcsr_iterator_start(iter, matrices(i)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, block)
            block(:, :) = RESHAPE(vector(n + 1:n + SIZE(block)), SHAPE(block))/ &
                          MERGE(sqrt2, 1.0_dp, symmetric .AND. row /= col)
            n = n + SIZE(block)
         END DO
         CALL dbcsr_iterator_stop(iter)
      END DO
   END SUBROUTINE copy_vector_to_dbcsr

! **************************************************************************************************
!> \brief Copy a complex full matrix to a pair of real DBCSR matrices.
!> \param cfm complex source
!> \param matrix_re optional real part
!> \param matrix_im optional imaginary part
!> \param ncol copy only the leading columns
! **************************************************************************************************
   SUBROUTINE copy_cfm_to_dbcsr(cfm, matrix_re, matrix_im, ncol)
      TYPE(cp_cfm_type), INTENT(IN)                      :: cfm
      TYPE(dbcsr_type), INTENT(INOUT), OPTIONAL          :: matrix_re, matrix_im
      INTEGER, INTENT(IN), OPTIONAL                      :: ncol

      IF (PRESENT(matrix_re)) CALL copy_cfm_re_to_dbcsr(cfm, matrix_re, ncol=ncol)
      IF (PRESENT(matrix_im)) CALL copy_cfm_im_to_dbcsr(cfm, matrix_im, ncol=ncol)
   END SUBROUTINE copy_cfm_to_dbcsr

! **************************************************************************************************
!> \brief Copy real DBCSR components to a complex full matrix, treating an omitted component as zero.
!> \param matrix_re real part
!> \param matrix_im imaginary part
!> \param cfm complex destination
!> \param ncol number of source columns, preserving the remaining columns of cfm
!> \param copy_plans optional routing plans for the real and imaginary parts, respectively.
!>        Layouts are checked on each call. Discard the plans before releasing the CFM structure.
! **************************************************************************************************
   SUBROUTINE copy_dbcsr_to_cfm(matrix_re, matrix_im, cfm, ncol, copy_plans)
      TYPE(dbcsr_type), INTENT(IN), OPTIONAL             :: matrix_re, matrix_im
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: cfm
      INTEGER, INTENT(IN), OPTIONAL                      :: ncol
      TYPE(dbcsr_fm_copy_plan_type), INTENT(INOUT), &
         OPTIONAL                                        :: copy_plans(2)

      INTEGER                                            :: nc, nr

      CPASSERT(PRESENT(matrix_re) .OR. PRESENT(matrix_im))
      IF (.NOT. PRESENT(matrix_re) .OR. .NOT. PRESENT(matrix_im)) THEN
         CALL cp_cfm_get_info(cfm, nrow_local=nr, ncol_local=nc)
         IF (PRESENT(ncol)) nc = COUNT(cfm%matrix_struct%col_indices(1:nc) <= ncol)
         IF (.NOT. PRESENT(matrix_re)) cfm%local_data(1:nr, 1:nc)%re = 0.0_dp
         IF (.NOT. PRESENT(matrix_im)) cfm%local_data(1:nr, 1:nc)%im = 0.0_dp
      END IF
      IF (PRESENT(copy_plans)) THEN
         IF (PRESENT(matrix_re)) CALL copy_dbcsr_to_cfm_re(matrix_re, cfm, copy_plans(1), check_plan=.TRUE., ncol=ncol)
         IF (PRESENT(matrix_im)) CALL copy_dbcsr_to_cfm_im(matrix_im, cfm, copy_plans(2), check_plan=.TRUE., ncol=ncol)
      ELSE
         IF (PRESENT(matrix_re)) CALL copy_dbcsr_to_cfm_re(matrix_re, cfm, ncol=ncol)
         IF (PRESENT(matrix_im)) CALL copy_dbcsr_to_cfm_im(matrix_im, cfm, ncol=ncol)
      END IF
   END SUBROUTINE copy_dbcsr_to_cfm

! **************************************************************************************************
!> \brief Create an empty block-cyclic DBCSR matrix with the distribution of a full matrix.
!> \param fm_struct BLACS layout
!> \param bc_mat matrix to initialize
!> \param ncol restrict the layout to the leading columns
! **************************************************************************************************
   SUBROUTINE create_dbcsr_from_fm_struct(fm_struct, bc_mat, ncol)
      TYPE(cp_fm_struct_type), INTENT(IN)                :: fm_struct
      TYPE(dbcsr_type), INTENT(INOUT)                    :: bc_mat
      INTEGER, INTENT(IN), OPTIONAL                      :: ncol

      INTEGER                                            :: ncol_block, ncol_global, nrow_block, nrow_global
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk_size, row_blk_size
      TYPE(dbcsr_distribution_type)                      :: bc_dist

      ! Create a block-cyclic distribution compatible with the FM matrix.
      nrow_block = fm_struct%nrow_block
      ncol_block = fm_struct%ncol_block
      nrow_global = fm_struct%nrow_global
      ncol_global = fm_struct%ncol_global
      IF (PRESENT(ncol)) THEN
         CPASSERT(ncol >= 0 .AND. ncol <= ncol_global)
         ncol_global = ncol
      END IF
      ASSOCIATE (context => fm_struct%context)
         CPASSERT(ALL(context%cart_comm%mepos_cart == context%mepos))
         NULLIFY (col_blk_size, row_blk_size)
         CALL dbcsr_create_dist_block_cyclic(bc_dist, &
                                             nrows=nrow_global, ncolumns=ncol_global, & ! Actual full matrix size
                                             nrow_block=nrow_block, ncol_block=ncol_block, & ! BLACS parameters
                                             group_handle=context%cart_comm%get_handle(), &
                                             nprows=context%num_pe(1), &
                                             npcols=context%num_pe(2), &
                                             row_blk_sizes=row_blk_size, col_blk_sizes=col_blk_size) ! block-cyclic row/col sizes
      END ASSOCIATE

      ! Create the block-cyclic DBCSR matrix
      CALL dbcsr_create(bc_mat, "Block-cyclic ", bc_dist, &
                        dbcsr_type_no_symmetry, row_blk_size, col_blk_size, reuse_arrays=.TRUE.)
      CALL dbcsr_distribution_release(bc_dist)
   END SUBROUTINE create_dbcsr_from_fm_struct

   ! Select components inside the block copy. Passing a whole complex part
   ! as a real array can materialize all local columns, including padding.
   #:for name, fmtype, field in [('fm', 'cp_fm_type', ''), &
      ('cfm_re', 'cp_cfm_type', '%re'), &
      ('cfm_im', 'cp_cfm_type', '%im')]
      #:set fm_tile = 'fm%local_data(first_row(row):last_row(row), first_col(col):last_col(col))' + field
! **************************************************************************************************
!> \brief   Copy a BLACS matrix to a dbcsr matrix.
!>
!>          Copy one real component at a time through a block-cyclic matrix.
!> \param[in] fm              full matrix
!> \param[out] matrix         DBCSR matrix
!> \param[in] keep_sparsity   (optional) retains the sparsity of the input
!>                            matrix
!> \param[in] ncol            (optional) copy only the first ncol columns of fm
!> \date    2009-10-13
!> \par History
!>          2009-10-13 rewritten based on copy_dbcsr_to_fm
!> \author  Urban Borstnik
!> \version 2.0
! **************************************************************************************************
      SUBROUTINE copy_${name}$_to_dbcsr(fm, matrix, keep_sparsity, ncol)
         TYPE(${fmtype}$), INTENT(IN)                       :: fm
         TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
         LOGICAL, INTENT(IN), OPTIONAL                      :: keep_sparsity
         INTEGER, INTENT(IN), OPTIONAL                      :: ncol

         CHARACTER(LEN=*), PARAMETER                        :: routineN = 'copy_${name}$_to_dbcsr'

         INTEGER                                            :: handle, my_ncol, nfullcols_total, &
                                                               nfullrows_total
         LOGICAL                                            :: my_keep_sparsity
         TYPE(dbcsr_type)                                   :: bc_mat, redist_mat

         CALL timeset(routineN, handle)

         my_keep_sparsity = .FALSE.
         IF (PRESENT(keep_sparsity)) my_keep_sparsity = keep_sparsity

         my_ncol = fm%matrix_struct%ncol_global
         IF (PRESENT(ncol)) THEN
            CPASSERT(ncol >= 0 .AND. ncol <= fm%matrix_struct%ncol_global)
            my_ncol = ncol
         END IF

         CALL dbcsr_get_info(matrix, nfullrows_total=nfullrows_total, nfullcols_total=nfullcols_total)
         CPASSERT(fm%matrix_struct%nrow_global <= nfullrows_total)
         CPASSERT(my_ncol <= nfullcols_total)

         CALL copy_${name}$_to_dbcsr_bc(fm, bc_mat, ncol=my_ncol)

         IF (my_keep_sparsity) THEN
            CALL dbcsr_create(redist_mat, template=matrix)
            CALL dbcsr_complete_redistribute(bc_mat, redist_mat)
            CALL dbcsr_copy(matrix, redist_mat, keep_sparsity=.TRUE.)
            CALL dbcsr_release(redist_mat)
         ELSE
            CALL dbcsr_complete_redistribute(bc_mat, matrix)
         END IF

         CALL dbcsr_release(bc_mat)

         CALL timestop(handle)
      END SUBROUTINE copy_${name}$_to_dbcsr

! **************************************************************************************************
!> \brief   Copy a BLACS matrix to a dbcsr matrix with a special block-cyclic distribution,
!>           which requires no complete redistribution.
!> \param fm ...
!> \param bc_mat ...
!> \param ncol (optional) copy only the first ncol columns of fm
! **************************************************************************************************
      SUBROUTINE copy_${name}$_to_dbcsr_bc(fm, bc_mat, ncol)
         TYPE(${fmtype}$), INTENT(IN)                       :: fm
         TYPE(dbcsr_type), INTENT(INOUT)                    :: bc_mat
         INTEGER, INTENT(IN), OPTIONAL                      :: ncol

         CHARACTER(LEN=*), PARAMETER :: routineN = 'copy_${name}$_to_dbcsr_bc'

         INTEGER                                            :: col, handle, row
         INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_col, first_row, last_col, last_row
         REAL(KIND=dp), DIMENSION(:, :), POINTER            :: dbcsr_block
         TYPE(dbcsr_iterator_type)                          :: iter

         CALL timeset(routineN, handle)
         CALL create_dbcsr_from_fm_struct(fm%matrix_struct, bc_mat, ncol)
         CALL dbcsr_reserve_all_blocks(bc_mat)

         CALL calculate_fm_block_ranges(bc_mat, first_row, last_row, first_col, last_col)

         ! Copy the FM data to the block-cyclic DBCSR matrix.  This step
         ! could be skipped with appropriate DBCSR index manipulation.
!$OMP PARALLEL DEFAULT(NONE) PRIVATE(iter, row, col, dbcsr_block) &
!$OMP SHARED(bc_mat, last_row, first_row, last_col, first_col, fm)
         CALL dbcsr_iterator_start(iter, bc_mat)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, dbcsr_block)
            dbcsr_block(:, :) = ${fm_tile}$
         END DO
         CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

         CALL timestop(handle)
      END SUBROUTINE copy_${name}$_to_dbcsr_bc

! **************************************************************************************************
!> \brief Copy a DBCSR matrix to a BLACS matrix
!> \param[in] matrix          DBCSR matrix
!> \param[out] fm             full matrix
!> \param plan optional S/A routing plan; discard before releasing the FM structure
!> \param check_plan check for layout changes and collectively rebuild the plan;
!>        defaults to false for callers that guarantee fixed layouts and threads
!> \param ncol (optional) copy into the first ncol columns of fm, leaving remaining columns untouched
! **************************************************************************************************
      SUBROUTINE copy_dbcsr_to_${name}$ (matrix, fm, plan, check_plan, ncol)
         TYPE(dbcsr_type), INTENT(IN)                       :: matrix
         TYPE(${fmtype}$), INTENT(INOUT)                    :: fm
         TYPE(dbcsr_fm_copy_plan_type), INTENT(INOUT), TARGET, &
            OPTIONAL                                        :: plan
         LOGICAL, INTENT(IN), OPTIONAL                      :: check_plan
         INTEGER, INTENT(IN), OPTIONAL                      :: ncol

         CHARACTER(LEN=*), PARAMETER                        :: routineN = 'copy_dbcsr_to_${name}$'

         CHARACTER(LEN=default_string_length)               :: name
         INTEGER                                            :: group_handle, handle, k, my_ncol, nrecv, &
                                                               ncol_block, nfullcols_total, &
                                                               nfullrows_total, npcols, nprows, &
                                                               nrow_block
         INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk_size, row_blk_size
         LOGICAL                                            :: validate_plan
         TYPE(dbcsr_distribution_type)                      :: bc_dist, dist
         TYPE(dbcsr_fm_copy_plan_type), TARGET              :: local_plan
         TYPE(dbcsr_fm_copy_plan_type), POINTER             :: routing
         TYPE(dbcsr_type)                                   :: bc_mat, matrix_nosym

         CALL timeset(routineN, handle)
         validate_plan = .FALSE.
         IF (PRESENT(plan) .AND. PRESENT(check_plan)) validate_plan = check_plan

         my_ncol = fm%matrix_struct%ncol_global
         IF (PRESENT(ncol)) THEN
            CPASSERT(ncol >= 0 .AND. ncol <= fm%matrix_struct%ncol_global)
            my_ncol = ncol
         END IF

         ! check compatibility
         CALL dbcsr_get_info(matrix, &
                             name=name, &
                             distribution=dist, &
                             nfullrows_total=nfullrows_total, &
                             nfullcols_total=nfullcols_total)

         CPASSERT(fm%matrix_struct%nrow_global == nfullrows_total)
         CPASSERT(my_ncol == nfullcols_total)

         SELECT CASE (dbcsr_get_matrix_type(matrix))
         CASE (dbcsr_type_symmetric, dbcsr_type_antisymmetric)
            CPASSERT(my_ncol == fm%matrix_struct%ncol_global)
            routing => local_plan
            IF (PRESENT(plan)) routing => plan
            CALL exchange_dbcsr_to_fm_sym(matrix, fm%matrix_struct, routing, validate_plan)
            nrecv = SUM(routing%recv_count)
            fm%local_data(:, :) ${field}$ = 0.0_dp
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(fm, routing, nrecv) PRIVATE(k)
            DO k = 1, nrecv
               fm%local_data(routing%recv_index(1, k), routing%recv_index(2, k)) ${field}$ = routing%recv_values(k)
            END DO
!$OMP END PARALLEL DO
            CALL timestop(handle)
            RETURN
         END SELECT

         ! Other matrix types use the uncached redistribution path.
         IF (PRESENT(plan)) plan = dbcsr_fm_copy_plan_type()

         ! info about the full matrix
         nrow_block = fm%matrix_struct%nrow_block
         ncol_block = fm%matrix_struct%ncol_block

         ! Convert DBCSR to a block-cyclic
         NULLIFY (col_blk_size, row_blk_size)
         CALL dbcsr_distribution_get(dist, group=group_handle, nprows=nprows, npcols=npcols)
         CALL dbcsr_create_dist_block_cyclic(bc_dist, &
                                             nrows=nfullrows_total, ncolumns=nfullcols_total, &
                                             nrow_block=nrow_block, ncol_block=ncol_block, &
                                             group_handle=group_handle, nprows=nprows, npcols=npcols, &
                                             row_blk_sizes=row_blk_size, col_blk_sizes=col_blk_size)

         CALL dbcsr_create(bc_mat, "Block-cyclic"//name, bc_dist, &
                           dbcsr_type_no_symmetry, row_blk_size, col_blk_size, reuse_arrays=.TRUE.)
         CALL dbcsr_distribution_release(bc_dist)

         IF (dbcsr_get_matrix_type(matrix) == dbcsr_type_no_symmetry) THEN
            CALL dbcsr_complete_redistribute(matrix, bc_mat)
         ELSE
            CALL dbcsr_create(matrix_nosym, template=matrix, matrix_type=dbcsr_type_no_symmetry)
            CALL dbcsr_desymmetrize(matrix, matrix_nosym)
            CALL dbcsr_complete_redistribute(matrix_nosym, bc_mat)
            CALL dbcsr_release(matrix_nosym)
         END IF

         CALL copy_dbcsr_to_${name}$_bc(bc_mat, fm)

         CALL dbcsr_release(bc_mat)

         CALL timestop(handle)
      END SUBROUTINE copy_dbcsr_to_${name}$

! **************************************************************************************************
!> \brief Copy a DBCSR_BLACS matrix to a BLACS matrix
!> \param bc_mat DBCSR matrix
!> \param[out] fm             full matrix
! **************************************************************************************************
      SUBROUTINE copy_dbcsr_to_${name}$_bc(bc_mat, fm)
         TYPE(dbcsr_type), INTENT(IN)                       :: bc_mat
         TYPE(${fmtype}$), INTENT(INOUT)                    :: fm

         CHARACTER(LEN=*), PARAMETER :: routineN = 'copy_dbcsr_to_${name}$_bc'

         INTEGER                                            :: col, handle, ncol_local, row
         INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_col, first_row, last_col, last_row
         REAL(KIND=dp), DIMENSION(:, :), POINTER            :: dbcsr_block
         TYPE(dbcsr_iterator_type)                          :: iter

         CALL timeset(routineN, handle)

         CALL calculate_fm_block_ranges(bc_mat, first_row, last_row, first_col, last_col, &
                                        ncol_local=ncol_local)

         ! Now copy data to the FM matrix, leaving columns beyond bc_mat untouched.
         IF (ncol_local > 0) fm%local_data(:, 1:ncol_local) ${field}$ = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) PRIVATE(iter, row, col, dbcsr_block) &
!$OMP SHARED(bc_mat, last_row, first_row, last_col, first_col, fm)
         CALL dbcsr_iterator_readonly_start(iter, bc_mat)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, dbcsr_block)
            ${fm_tile}$ = dbcsr_block(:, :)
         END DO
         CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

         CALL timestop(handle)
      END SUBROUTINE copy_dbcsr_to_${name}$_bc

   #:endfor

! **************************************************************************************************
!> \brief Send S/A values using a routing plan, checking the block sequence while packing.
!>        Mutable sources require a collective check before using the cached routing.
!> \param matrix symmetric or antisymmetric DBCSR workspace
!> \param fms destination layout on the source communicator
!> \param plan reusable routing and buffers; no outstanding communication on return
!> \param check_plan rebuild collectively if the source layout, FM structure or threads change
! **************************************************************************************************
   SUBROUTINE exchange_dbcsr_to_fm_sym(matrix, fms, plan, check_plan)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(cp_fm_struct_type), POINTER, INTENT(IN)       :: fms
      TYPE(dbcsr_fm_copy_plan_type), INTENT(INOUT)       :: plan
      LOGICAL, INTENT(IN)                                :: check_plan

      INTEGER                                            :: attempt, col, col_offset, i, iblock, j, &
                                                            k, mirror, ncol, nrow, &
                                                            nthreads, pos, rebuild, row, &
                                                            row_offset, thread
      LOGICAL                                            :: block_matches, layout_matches, transposed
      REAL(KIND=dp)                                      :: symmetry_sign, value
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_para_env_type), POINTER                    :: para_env

      IF (.NOT. ALLOCATED(plan%thread)) CALL dbcsr_to_fm_plan_create(matrix, fms, plan)
      para_env => fms%context%para_env
      symmetry_sign = 1.0_dp
      IF (dbcsr_get_matrix_type(matrix) == dbcsr_type_antisymmetric) symmetry_sign = -1.0_dp

      DO attempt = 1, 2
         layout_matches = ASSOCIATED(plan%matrix_struct, fms) .AND. &
                          plan%matrix_type == dbcsr_get_matrix_type(matrix)
         rebuild = 0
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, plan, symmetry_sign, layout_matches) &
!$OMP PRIVATE(iter, row, col, block, transposed, row_offset, col_offset, nrow, ncol, &
!$OMP thread, nthreads, iblock, pos, mirror, i, j, k, value, block_matches) REDUCTION(MAX:rebuild)
         thread = 0
         nthreads = 1
!$       thread = omp_get_thread_num()
!$       nthreads = omp_get_num_threads()
         IF (.NOT. layout_matches .OR. nthreads /= SIZE(plan%thread)) THEN
            rebuild = 1
         ELSE
            iblock = 0
            pos = 0
            CALL dbcsr_iterator_readonly_start(iter, matrix)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, row, col, block, transposed=transposed, &
                                              row_size=nrow, col_size=ncol, row_offset=row_offset, col_offset=col_offset)
               iblock = iblock + 1
               block_matches = iblock <= SIZE(plan%thread(thread)%blocks, 2)
               IF (block_matches) block_matches = ALL(plan%thread(thread)%blocks(:, iblock) == &
                                                      [row, col, nrow, ncol, row_offset, col_offset])
               IF (.NOT. block_matches) THEN
                  rebuild = 1
                  EXIT
               END IF
               DO j = 1, ncol
                  DO i = 1, nrow
                     IF (transposed) THEN
                        value = symmetry_sign*block(j, i)
                     ELSE
                        value = block(i, j)
                     END IF
                     DO mirror = 1, 2
                        IF (mirror == 2 .AND. row == col) CYCLE
                        pos = pos + 1
                        k = plan%thread(thread)%slots(pos)
                        plan%send_values(k) = value
                        value = symmetry_sign*value
                     END DO
                  END DO
               END DO
            END DO
            CALL dbcsr_iterator_stop(iter)
            IF (iblock /= SIZE(plan%thread(thread)%blocks, 2) .OR. &
                pos /= SIZE(plan%thread(thread)%slots)) rebuild = 1
         END IF
!$OMP END PARALLEL
         IF (check_plan) CALL para_env%max(rebuild)
         IF (rebuild == 0) EXIT
         CPASSERT(check_plan .AND. attempt == 1)
         CALL dbcsr_to_fm_plan_create(matrix, fms, plan)
      END DO

      ! Counts and destination indices were exchanged once when the plan was built.
      CALL para_env%alltoall(plan%send_values, plan%send_count, plan%send_disp, &
                             plan%recv_values, plan%recv_count, plan%recv_disp)
   END SUBROUTINE exchange_dbcsr_to_fm_sym

! **************************************************************************************************
!> \brief Cache source-to-packet slots and destination FM indices, not source pointers.
!>        Counting and indexing use the same static DBCSR thread assignment. The
!>        plan is valid only while that assignment and both matrix layouts are fixed.
!> \param matrix symmetric or antisymmetric DBCSR workspace
!> \param fms destination full-matrix layout
!> \param plan new routing plan
! **************************************************************************************************
   SUBROUTINE dbcsr_to_fm_plan_create(matrix, fms, plan)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(cp_fm_struct_type), POINTER, INTENT(IN)       :: fms
      TYPE(dbcsr_fm_copy_plan_type), INTENT(OUT)         :: plan

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_to_fm_plan_create'

      INTEGER                                            :: col, col_offset, dest, handle, i, &
                                                            iblock, j, k, mirror, ncol, nproc, &
                                                            nrow, nthreads, pass, pos, row, &
                                                            row_offset, thread, x, y
      INTEGER(KIND=int_8)                                :: count, offset
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: local_pos
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:, :)  :: thread_pos
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: nblocks
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: send_index
      LOGICAL                                            :: transposed
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)
      plan%matrix_struct => fms
      plan%matrix_type = dbcsr_get_matrix_type(matrix)
      para_env => fms%context%para_env
      nproc = para_env%num_pe
      nthreads = 1
!$    nthreads = omp_get_max_threads()
      ALLOCATE (thread_pos(0:nproc - 1, 0:nthreads - 1), nblocks(0:nthreads - 1))
      ALLOCATE (plan%send_count(0:nproc - 1), plan%send_disp(0:nproc - 1), &
                plan%recv_count(0:nproc - 1), plan%recv_disp(0:nproc - 1))
      thread_pos(:, :) = 0
      nblocks(:) = 0

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(matrix, fms, nproc, nthreads, &
!$OMP thread_pos, nblocks, send_index, plan) &
!$OMP PRIVATE(iter, row, col, row_offset, col_offset, nrow, ncol, &
!$OMP thread, iblock, pos, pass, mirror, i, j, x, y, dest, k, offset, count, local_pos, transposed)
      thread = 0
!$    thread = omp_get_thread_num()
      ALLOCATE (local_pos(0:nproc - 1))
      local_pos(:) = 0
      DO pass = 1, 2
         iblock = 0
         pos = 0
         IF (pass == 2) THEN
!$OMP SINGLE
            CPASSERT(SUM(thread_pos) <= INT(HUGE(0), int_8)/2)
            plan%send_count(:) = INT(SUM(thread_pos, DIM=2))
!$          nthreads = omp_get_num_threads()
            ALLOCATE (plan%thread(0:nthreads - 1))
            DO k = 0, nthreads - 1
               ALLOCATE (plan%thread(k)%blocks(6, nblocks(k)), &
                         plan%thread(k)%slots(INT(SUM(thread_pos(:, k)))))
            END DO
            offset = 0
            DO dest = 0, nproc - 1
               plan%send_disp(dest) = INT(offset)
               DO k = 0, nthreads - 1
                  count = thread_pos(dest, k)
                  thread_pos(dest, k) = offset
                  offset = offset + count
               END DO
            END DO
            ALLOCATE (send_index(2, MAX(1, SUM(plan%send_count))), &
                      plan%send_values(MAX(1, SUM(plan%send_count))))
            send_index(:, :) = 0
            plan%send_values(:) = 0.0_dp
!$OMP END SINGLE
            local_pos(:) = thread_pos(:, thread)
         END IF
         CALL dbcsr_iterator_readonly_start(iter, matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, row_size=nrow, col_size=ncol, &
                                           row_offset=row_offset, col_offset=col_offset, transposed=transposed)
            iblock = iblock + 1
            IF (pass == 2) THEN
               plan%thread(thread)%blocks(:, iblock) = [row, col, nrow, ncol, row_offset, col_offset]
            END IF
            DO j = 1, ncol
               DO i = 1, nrow
                  DO mirror = 1, 2
                     IF (mirror == 2 .AND. row == col) CYCLE
                     x = row_offset + i - 1
                     y = col_offset + j - 1
                     IF (mirror == 2) THEN
                        x = col_offset + j - 1
                        y = row_offset + i - 1
                     END IF
                     dest = fms%context%blacs2mpi(fms%g2p_row(x), fms%g2p_col(y))
                     local_pos(dest) = local_pos(dest) + 1
                     IF (pass == 1) CYCLE
                     k = INT(local_pos(dest))
                     send_index(:, k) = [fms%g2l_row(x), fms%g2l_col(y)]
                     pos = pos + 1
                     plan%thread(thread)%slots(pos) = k
                  END DO
               END DO
            END DO
         END DO
         CALL dbcsr_iterator_stop(iter)
         IF (pass == 1) THEN
            thread_pos(:, thread) = local_pos(:)
            nblocks(thread) = iblock
         END IF
!$OMP BARRIER
      END DO
      DEALLOCATE (local_pos)
!$OMP END PARALLEL
      DEALLOCATE (thread_pos, nblocks)

      CALL para_env%alltoall(plan%send_count, plan%recv_count, 1)
      CPASSERT(SUM(INT(plan%recv_count, int_8)) <= INT(HUGE(0), int_8)/2)
      plan%recv_disp(0) = 0
      DO dest = 1, nproc - 1
         plan%recv_disp(dest) = plan%recv_disp(dest - 1) + plan%recv_count(dest - 1)
      END DO
      ALLOCATE (plan%recv_index(2, MAX(1, SUM(plan%recv_count))), &
                plan%recv_values(MAX(1, SUM(plan%recv_count))))
      plan%recv_index(:, :) = 0
      plan%recv_values(:) = 0.0_dp
      CALL para_env%alltoall(send_index, 2*plan%send_count, 2*plan%send_disp, &
                             plan%recv_index, 2*plan%recv_count, 2*plan%recv_disp)
      CALL timestop(handle)

   END SUBROUTINE dbcsr_to_fm_plan_create

! **************************************************************************************************
!> \brief Helper routine used to copy blocks from DBCSR into FM matrices and vice versa
!> \param bc_mat ...
!> \param first_row ...
!> \param last_row ...
!> \param first_col ...
!> \param last_col ...
!> \param ncol_local ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE calculate_fm_block_ranges(bc_mat, first_row, last_row, first_col, last_col, ncol_local)
      TYPE(dbcsr_type), INTENT(IN)                       :: bc_mat
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: first_row, last_row, first_col, last_col
      INTEGER, INTENT(OUT), OPTIONAL                     :: ncol_local

      INTEGER                                            :: col, nblkcols_local, nblkcols_total, &
                                                            nblkrows_local, nblkrows_total, row
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: local_col_sizes, local_row_sizes
      INTEGER, DIMENSION(:), POINTER                     :: col_blk_size, local_cols, local_rows, &
                                                            row_blk_size

      CALL dbcsr_get_info(bc_mat, &
                          nblkrows_total=nblkrows_total, &
                          nblkcols_total=nblkcols_total, &
                          nblkrows_local=nblkrows_local, &
                          nblkcols_local=nblkcols_local, &
                          local_rows=local_rows, &
                          local_cols=local_cols, &
                          row_blk_size=row_blk_size, &
                          col_blk_size=col_blk_size)

      ! calculate first_row and last_row
      ALLOCATE (local_row_sizes(nblkrows_total))
      local_row_sizes(:) = 0
      IF (nblkrows_local >= 1) THEN
         DO row = 1, nblkrows_local
            local_row_sizes(local_rows(row)) = row_blk_size(local_rows(row))
         END DO
      END IF
      ALLOCATE (first_row(nblkrows_total), last_row(nblkrows_total))
      CALL dbcsr_convert_sizes_to_offsets(local_row_sizes, first_row, last_row)
      DEALLOCATE (local_row_sizes)

      ! calculate first_col and last_col
      ALLOCATE (local_col_sizes(nblkcols_total))
      local_col_sizes(:) = 0
      IF (nblkcols_local >= 1) THEN
         DO col = 1, nblkcols_local
            local_col_sizes(local_cols(col)) = col_blk_size(local_cols(col))
         END DO
      END IF
      IF (PRESENT(ncol_local)) ncol_local = SUM(local_col_sizes)
      ALLOCATE (first_col(nblkcols_total), last_col(nblkcols_total))
      CALL dbcsr_convert_sizes_to_offsets(local_col_sizes, first_col, last_col)
      DEALLOCATE (local_col_sizes)

   END SUBROUTINE calculate_fm_block_ranges

! **************************************************************************************************
!> \brief hack for dbcsr_copy_columns
!> \param matrix_b ...
!> \param matrix_a ...
!> \param ncol ...
!> \param source_start ...
!> \param target_start ...
!> \param para_env ...
!> \param blacs_env ...
!> \author vw
! **************************************************************************************************
   SUBROUTINE dbcsr_copy_columns_hack(matrix_b, matrix_a, &
                                      ncol, source_start, target_start, para_env, blacs_env)

      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_b
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_a
      INTEGER, INTENT(IN)                                :: ncol, source_start, target_start
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env

      INTEGER                                            :: nfullcols_total, nfullrows_total
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: fm_matrix_a, fm_matrix_b

      NULLIFY (fm_struct)
      CALL dbcsr_get_info(matrix_a, nfullrows_total=nfullrows_total, nfullcols_total=nfullcols_total)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=nfullrows_total, &
                               ncol_global=nfullcols_total, para_env=para_env)
      CALL cp_fm_create(fm_matrix_a, fm_struct, name="fm_matrix_a")
      CALL cp_fm_struct_release(fm_struct)

      CALL dbcsr_get_info(matrix_b, nfullrows_total=nfullrows_total, nfullcols_total=nfullcols_total)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=nfullrows_total, &
                               ncol_global=nfullcols_total, para_env=para_env)
      CALL cp_fm_create(fm_matrix_b, fm_struct, name="fm_matrix_b")
      CALL cp_fm_struct_release(fm_struct)

      CALL copy_dbcsr_to_fm(matrix_a, fm_matrix_a)
      CALL copy_dbcsr_to_fm(matrix_b, fm_matrix_b)

      CALL cp_fm_to_fm(fm_matrix_a, fm_matrix_b, ncol, source_start, target_start)

      CALL copy_fm_to_dbcsr(fm_matrix_b, matrix_b)

      CALL cp_fm_release(fm_matrix_a)
      CALL cp_fm_release(fm_matrix_b)

   END SUBROUTINE dbcsr_copy_columns_hack

! **************************************************************************************************
!> \brief Creates a DBCSR distribution from a distribution_2d
!> \param[in] dist2d          distribution_2d
!> \param[out] dist           DBCSR distribution
!> \par History
!>    move form dbcsr_operation 01.2010
! **************************************************************************************************
   SUBROUTINE cp_dbcsr_dist2d_to_dist(dist2d, dist)
      TYPE(distribution_2d_type), INTENT(IN), TARGET     :: dist2d
      TYPE(dbcsr_distribution_type), INTENT(OUT)         :: dist

      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_dist, row_dist
      INTEGER, CONTIGUOUS, DIMENSION(:, :), POINTER      :: col_dist_data, row_dist_data
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(distribution_2d_type), POINTER                :: dist2d_p
      TYPE(mp_cart_type)                                 :: cart_comm

      dist2d_p => dist2d
      CALL distribution_2d_get(dist2d_p, &
                               row_distribution=row_dist_data, &
                               col_distribution=col_dist_data, &
                               blacs_env=blacs_env)
      CALL blacs_env%get(cart_comm=cart_comm)
      CPASSERT(ALL(cart_comm%mepos_cart == blacs_env%mepos))

      ! map to 1D arrays
      row_dist => row_dist_data(:, 1)
      col_dist => col_dist_data(:, 1)
      !row_cluster => row_dist_data(:, 2)
      !col_cluster => col_dist_data(:, 2)

      CALL dbcsr_distribution_new(dist, &
                                  group=cart_comm%get_handle(), &
                                  row_dist=row_dist, &
                                  col_dist=col_dist)

   END SUBROUTINE cp_dbcsr_dist2d_to_dist

! **************************************************************************************************
!> \brief multiply a dbcsr with a replicated array
!>        c = alpha_scalar * A (dbscr) * b + c
!> \param[in] matrix_a DBSCR matrxx
!> \param[in]  vec_b        vectors b
!> \param[inout] vec_c      vectors c
!> \param[in]  ncol         nbr of columns
!> \param[in]  alpha        alpha
!>
! **************************************************************************************************
   SUBROUTINE dbcsr_multiply_local(matrix_a, vec_b, vec_c, ncol, alpha)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_a
      REAL(dp), DIMENSION(:, :), INTENT(IN)              :: vec_b
      REAL(dp), DIMENSION(:, :), INTENT(INOUT)           :: vec_c
      INTEGER, INTENT(IN), OPTIONAL                      :: ncol
      REAL(dp), INTENT(IN), OPTIONAL                     :: alpha

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_multiply_local'

      INTEGER                                            :: col, coloff, my_ncol, nrows, row, &
                                                            rowoff, timing_handle
      LOGICAL                                            :: has_symm
      REAL(dp)                                           :: my_alpha, my_alpha2
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: vec_c_priv
      REAL(dp), DIMENSION(:, :), POINTER                 :: data_d
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, timing_handle)

      my_alpha = 1.0_dp
      IF (PRESENT(alpha)) my_alpha = alpha

      my_ncol = SIZE(vec_b, 2)
      IF (PRESENT(ncol)) my_ncol = ncol
      nrows = SIZE(vec_c, 1)

      my_alpha2 = 0.0_dp
      IF (dbcsr_get_matrix_type(matrix_a) == dbcsr_type_symmetric) my_alpha2 = my_alpha
      IF (dbcsr_get_matrix_type(matrix_a) == dbcsr_type_antisymmetric) my_alpha2 = -my_alpha

      has_symm = (dbcsr_get_matrix_type(matrix_a) == dbcsr_type_symmetric .OR. &
                  dbcsr_get_matrix_type(matrix_a) == dbcsr_type_antisymmetric)

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(matrix_a, vec_b, vec_c, my_alpha2, my_alpha, my_ncol, nrows, has_symm) &
!$OMP PRIVATE(iter, row, col, data_d, rowoff, coloff, vec_c_priv)
      ALLOCATE (vec_c_priv(nrows, my_ncol))
      vec_c_priv(:, :) = 0.0_dp
      CALL dbcsr_iterator_readonly_start(iter, matrix_a)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, data_d, row_offset=rowoff, col_offset=coloff)
         IF (my_ncol /= 1) THEN
            CALL dgemm('N', 'N', &
                       SIZE(data_d, 1), my_ncol, SIZE(data_d, 2), &
                       my_alpha, data_d(1, 1), SIZE(data_d, 1), &
                       vec_b(coloff, 1), SIZE(vec_b, 1), &
                       1.0_dp, vec_c_priv(rowoff, 1), nrows)
         ELSE
            CALL dgemv('N', SIZE(data_d, 1), SIZE(data_d, 2), &
                       my_alpha, data_d(1, 1), SIZE(data_d, 1), &
                       vec_b(coloff, 1), 1, &
                       1.0_dp, vec_c_priv(rowoff, 1), 1)
         END IF
         IF (has_symm .AND. row /= col) THEN
            IF (my_ncol /= 1) THEN
               CALL dgemm('T', 'N', &
                          SIZE(data_d, 2), my_ncol, SIZE(data_d, 1), &
                          my_alpha2, data_d(1, 1), SIZE(data_d, 1), &
                          vec_b(rowoff, 1), SIZE(vec_b, 1), &
                          1.0_dp, vec_c_priv(coloff, 1), nrows)
            ELSE
               CALL dgemv('T', SIZE(data_d, 1), SIZE(data_d, 2), &
                          my_alpha2, data_d(1, 1), SIZE(data_d, 1), &
                          vec_b(rowoff, 1), 1, &
                          1.0_dp, vec_c_priv(coloff, 1), 1)
            END IF
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP CRITICAL(dbcsr_multiply_local_crit)
      vec_c(:, 1:my_ncol) = vec_c(:, 1:my_ncol) + vec_c_priv(:, 1:my_ncol)
!$OMP END CRITICAL(dbcsr_multiply_local_crit)
      DEALLOCATE (vec_c_priv)
!$OMP END PARALLEL

      CALL timestop(timing_handle)
   END SUBROUTINE dbcsr_multiply_local

! **************************************************************************************************
!> \brief multiply a dbcsr with a fm matrix
!>
!> For backwards compatibility with BLAS XGEMM, this routine supports
!> the multiplication of matrices with incompatible dimensions.
!>
!> \param[in]  matrix         DBCSR matrix
!> \param fm_in full matrix
!> \param fm_out full matrix
!> \param[in]  ncol           nbr of columns
!> \param[in]  alpha          alpha
!> \param[in]  beta           beta
!>
! **************************************************************************************************
   SUBROUTINE cp_dbcsr_sm_fm_multiply(matrix, fm_in, fm_out, ncol, alpha, beta)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_in
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_out
      INTEGER, INTENT(IN)                                :: ncol
      REAL(dp), INTENT(IN), OPTIONAL                     :: alpha, beta

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_dbcsr_sm_fm_multiply'

      INTEGER                                            :: k_in, k_out, timing_handle, &
                                                            timing_handle_mult
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk_size, col_blk_size_right, &
                                                            col_dist, row_blk_size, row_dist
      REAL(dp)                                           :: my_alpha, my_beta
      TYPE(dbcsr_distribution_type)                      :: dist, dist_right_in, product_dist
      TYPE(dbcsr_type)                                   :: in, out

      CALL timeset(routineN, timing_handle)

      my_alpha = 1.0_dp
      my_beta = 0.0_dp
      IF (PRESENT(alpha)) my_alpha = alpha
      IF (PRESENT(beta)) my_beta = beta

      CALL cp_fm_get_info(fm_out, ncol_global=k_out)
      CALL cp_fm_get_info(fm_in, ncol_global=k_in)

      IF (ncol > 0 .AND. k_out > 0 .AND. k_in > 0) THEN
         CPASSERT(ncol <= k_in)
         CPASSERT(ncol <= k_out)
         CALL dbcsr_get_info(matrix, row_blk_size=row_blk_size, col_blk_size=col_blk_size, distribution=dist)
         CALL dbcsr_create_dist_r_unrot(dist_right_in, dist, ncol, col_blk_size_right)

         CALL dbcsr_create(in, "D", dist_right_in, dbcsr_type_no_symmetry, &
                           col_blk_size, col_blk_size_right)

         CALL dbcsr_distribution_get(dist, row_dist=row_dist)
         CALL dbcsr_distribution_get(dist_right_in, col_dist=col_dist)
         CALL dbcsr_distribution_new(product_dist, template=dist, &
                                     row_dist=row_dist, col_dist=col_dist)

         CALL dbcsr_create(out, "D", product_dist, dbcsr_type_no_symmetry, &
                           row_blk_size, col_blk_size_right)

         CALL copy_fm_to_dbcsr(fm_in, in, ncol=ncol)
         IF (my_beta /= 0.0_dp) THEN
            CALL copy_fm_to_dbcsr(fm_out, out, ncol=ncol)
         END IF

         CALL timeset(routineN//'_core', timing_handle_mult)
         CALL dbcsr_multiply("N", "N", my_alpha, matrix, in, my_beta, out)
         CALL timestop(timing_handle_mult)

         CALL copy_dbcsr_to_fm(out, fm_out, ncol=ncol)

         CALL dbcsr_release(in)
         CALL dbcsr_release(out)
         DEALLOCATE (col_blk_size_right)
         CALL dbcsr_distribution_release(dist_right_in)
         CALL dbcsr_distribution_release(product_dist)

      END IF

      CALL timestop(timing_handle)

   END SUBROUTINE cp_dbcsr_sm_fm_multiply

! **************************************************************************************************
!> \brief performs the multiplication sparse_matrix+dense_mat*dens_mat^T
!>        if matrix_g is not explicitly given, matrix_v^T will be used
!>        this can be important to save the necessary redistribute for a
!>        different matrix_g and increase performance.
!> \param sparse_matrix ...
!> \param matrix_v ...
!> \param matrix_g ...
!> \param ncol ...
!> \param alpha ...
!> \param keep_sparsity Determines if the sparsity of sparse_matrix is retained
!>        by default it is TRUE
!> \param symmetry_mode There are the following modes
!>        1:     sparse_matrix += 0.5*alpha*(v*g^T+g^T*v)    (symmetric update)
!>        -1:    sparse_matrix += 0.5*alpha*(v*g^T-g^T*v)    (skewsymmetric update)
!>        else:  sparse_matrix += alpha*v*g^T                (no symmetry, default)
!>        saves some redistribution steps
! **************************************************************************************************
   SUBROUTINE cp_dbcsr_plus_fm_fm_t(sparse_matrix, matrix_v, matrix_g, ncol, alpha, keep_sparsity, symmetry_mode)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: sparse_matrix
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_v
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: matrix_g
      INTEGER, INTENT(IN)                                :: ncol
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: alpha
      LOGICAL, INTENT(IN), OPTIONAL                      :: keep_sparsity
      INTEGER, INTENT(IN), OPTIONAL                      :: symmetry_mode

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_dbcsr_plus_fm_fm_t'

      INTEGER                                            :: k, my_symmetry_mode, nao, npcols, &
                                                            timing_handle
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk_size_left, col_dist_left, &
                                                            row_blk_size, row_dist
      LOGICAL                                            :: check_product, my_keep_sparsity
      REAL(KIND=dp)                                      :: my_alpha, norm
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: fm_matrix
      TYPE(dbcsr_distribution_type)                      :: dist_left, sparse_dist
      TYPE(dbcsr_type)                                   :: mat_g, mat_v, sparse_matrix2, &
                                                            sparse_matrix3

      check_product = .FALSE.

      CALL timeset(routineN, timing_handle)

      my_keep_sparsity = .TRUE.
      IF (PRESENT(keep_sparsity)) my_keep_sparsity = keep_sparsity

      my_symmetry_mode = 0
      IF (PRESENT(symmetry_mode)) my_symmetry_mode = symmetry_mode

      NULLIFY (col_dist_left)

      IF (ncol > 0) THEN
         IF (.NOT. dbcsr_valid_index(sparse_matrix)) THEN
            CPABORT("sparse_matrix must pre-exist")
         END IF
         !
         ! Setup matrix_v
         CALL cp_fm_get_info(matrix_v, ncol_global=k)
         CPASSERT(ncol <= k)
         CALL dbcsr_get_info(sparse_matrix, distribution=sparse_dist)
         CALL dbcsr_distribution_get(sparse_dist, npcols=npcols, row_dist=row_dist)
         CALL create_bl_distribution(col_dist_left, col_blk_size_left, ncol, npcols)
         CALL dbcsr_distribution_new(dist_left, template=sparse_dist, &
                                     row_dist=row_dist, col_dist=col_dist_left)
         DEALLOCATE (col_dist_left)
         CALL dbcsr_get_info(sparse_matrix, row_blk_size=row_blk_size)
         CALL dbcsr_create(mat_v, "DBCSR matrix_v", dist_left, dbcsr_type_no_symmetry, &
                           row_blk_size, col_blk_size_left)
         CALL copy_fm_to_dbcsr(matrix_v, mat_v, ncol=ncol)
         CALL dbcsr_verify_matrix(mat_v)
         !
         ! Setup matrix_g
         IF (PRESENT(matrix_g)) THEN
            CALL dbcsr_create(mat_g, "DBCSR matrix_g", dist_left, dbcsr_type_no_symmetry, &
                              row_blk_size, col_blk_size_left)
            CALL copy_fm_to_dbcsr(matrix_g, mat_g, ncol=ncol)
         END IF
         !
         DEALLOCATE (col_blk_size_left)
         CALL dbcsr_distribution_release(dist_left)
         !
         !
         IF (check_product) THEN
            CALL cp_fm_get_info(matrix_v, nrow_global=nao)
            CALL cp_fm_struct_create(fm_struct_tmp, context=matrix_v%matrix_struct%context, nrow_global=nao, &
                                     ncol_global=nao, para_env=matrix_v%matrix_struct%para_env)
            CALL cp_fm_create(fm_matrix, fm_struct_tmp, name="fm matrix")
            CALL cp_fm_struct_release(fm_struct_tmp)
            CALL copy_dbcsr_to_fm(sparse_matrix, fm_matrix)
            CALL dbcsr_copy(sparse_matrix3, sparse_matrix)
         END IF
         !
         my_alpha = 1.0_dp
         IF (PRESENT(alpha)) my_alpha = alpha
         IF (PRESENT(matrix_g)) THEN
            IF (my_symmetry_mode == 1) THEN
               ! Symmetric mode
               CALL dbcsr_multiply("N", "T", 0.5_dp*my_alpha, mat_v, mat_g, &
                                   1.0_dp, sparse_matrix, &
                                   retain_sparsity=my_keep_sparsity)
               CALL dbcsr_multiply("N", "T", 0.5_dp*my_alpha, mat_g, mat_v, &
                                   1.0_dp, sparse_matrix, &
                                   retain_sparsity=my_keep_sparsity)
            ELSE IF (my_symmetry_mode == -1) THEN
               ! Skewsymmetric mode
               CALL dbcsr_multiply("N", "T", 0.5_dp*my_alpha, mat_v, mat_g, &
                                   1.0_dp, sparse_matrix, &
                                   retain_sparsity=my_keep_sparsity)
               CALL dbcsr_multiply("N", "T", -0.5_dp*my_alpha, mat_g, mat_v, &
                                   1.0_dp, sparse_matrix, &
                                   retain_sparsity=my_keep_sparsity)
            ELSE
               ! Normal mode
               CALL dbcsr_multiply("N", "T", my_alpha, mat_v, mat_g, &
                                   1.0_dp, sparse_matrix, &
                                   retain_sparsity=my_keep_sparsity)
            END IF
         ELSE
            CALL dbcsr_multiply("N", "T", my_alpha, mat_v, mat_v, &
                                1.0_dp, sparse_matrix, &
                                retain_sparsity=my_keep_sparsity)
         END IF

         IF (check_product) THEN
            IF (PRESENT(matrix_g)) THEN
               IF (my_symmetry_mode == 1) THEN
                  CALL cp_fm_gemm("N", "T", nao, nao, ncol, 0.5_dp*my_alpha, matrix_v, matrix_g, &
                                  1.0_dp, fm_matrix)
                  CALL cp_fm_gemm("N", "T", nao, nao, ncol, 0.5_dp*my_alpha, matrix_g, matrix_v, &
                                  1.0_dp, fm_matrix)
               ELSE IF (my_symmetry_mode == -1) THEN
                  CALL cp_fm_gemm("N", "T", nao, nao, ncol, 0.5_dp*my_alpha, matrix_v, matrix_g, &
                                  1.0_dp, fm_matrix)
                  CALL cp_fm_gemm("N", "T", nao, nao, ncol, -0.5_dp*my_alpha, matrix_g, matrix_v, &
                                  1.0_dp, fm_matrix)
               ELSE
                  CALL cp_fm_gemm("N", "T", nao, nao, ncol, my_alpha, matrix_v, matrix_g, &
                                  1.0_dp, fm_matrix)
               END IF
            ELSE
               CALL cp_fm_gemm("N", "T", nao, nao, ncol, my_alpha, matrix_v, matrix_v, &
                               1.0_dp, fm_matrix)
            END IF

            CALL dbcsr_copy(sparse_matrix2, sparse_matrix)
            CALL dbcsr_scale(sparse_matrix2, alpha_scalar=0.0_dp)
            CALL copy_fm_to_dbcsr(fm_matrix, sparse_matrix2, keep_sparsity=my_keep_sparsity)
            CALL dbcsr_add(sparse_matrix2, sparse_matrix, alpha_scalar=1.0_dp, &
                           beta_scalar=-1.0_dp)
            norm = dbcsr_frobenius_norm(sparse_matrix2)
            WRITE (*, *) 'nao=', nao, ' k=', k, ' ncol=', ncol, ' my_alpha=', my_alpha
            WRITE (*, *) 'PRESENT (matrix_g)', PRESENT(matrix_g)
            WRITE (*, *) 'matrix_type=', dbcsr_get_matrix_type(sparse_matrix)
            WRITE (*, *) 'norm(sm+alpha*v*g^t - fm+alpha*v*g^t)/n=', norm/REAL(nao, dp)
            CALL dbcsr_release(sparse_matrix2)
            CALL dbcsr_release(sparse_matrix3)
            CALL cp_fm_release(fm_matrix)
         END IF
         CALL dbcsr_release(mat_v)
         IF (PRESENT(matrix_g)) CALL dbcsr_release(mat_g)
      END IF
      CALL timestop(timing_handle)

   END SUBROUTINE cp_dbcsr_plus_fm_fm_t

! **************************************************************************************************
!> \brief Utility function to copy a specially shaped fm to dbcsr_matrix
!>        The result matrix will be the matrix in dbcsr format
!>        with the row blocks sizes according to the block_sizes of the template
!>        and the col blocks sizes evenly blocked with the internal dbcsr conversion
!>        size (32 is the current default)
!> \param matrix ...
!> \param fm_in ...
!> \param template ...
! **************************************************************************************************
   SUBROUTINE cp_fm_to_dbcsr_row_template(matrix, fm_in, template)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_in
      TYPE(dbcsr_type), INTENT(IN)                       :: template

      INTEGER                                            :: k_in
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk_size_right_in, row_blk_size
      TYPE(dbcsr_distribution_type)                      :: dist_right_in, tmpl_dist

      CALL cp_fm_get_info(fm_in, ncol_global=k_in)

      CALL dbcsr_get_info(template, distribution=tmpl_dist)
      CALL dbcsr_create_dist_r_unrot(dist_right_in, tmpl_dist, k_in, col_blk_size_right_in)
      CALL dbcsr_get_info(template, row_blk_size=row_blk_size)
      CALL dbcsr_create(matrix, "D", dist_right_in, dbcsr_type_no_symmetry, &
                        row_blk_size, col_blk_size_right_in)

      CALL copy_fm_to_dbcsr(fm_in, matrix)
      DEALLOCATE (col_blk_size_right_in)
      CALL dbcsr_distribution_release(dist_right_in)

   END SUBROUTINE cp_fm_to_dbcsr_row_template

! **************************************************************************************************
!> \brief Utility function to create an arbitrary shaped dbcsr matrix
!>        with the same processor grid as the template matrix
!>        both row sizes and col sizes are evenly blocked with the internal
!>        dbcsr_conversion size (32 is the current default)
!> \param matrix dbcsr matrix to be created
!> \param template template dbcsr matrix giving its mp_env
!> \param m global row size of output matrix
!> \param n global col size of output matrix
!> \param sym ...
! **************************************************************************************************
   SUBROUTINE cp_dbcsr_m_by_n_from_template(matrix, template, m, n, sym)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix, template
      INTEGER, INTENT(IN)                                :: m, n
      CHARACTER, INTENT(IN), OPTIONAL                    :: sym

      CHARACTER                                          :: mysym
      INTEGER                                            :: npcols, nprows
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk_size, col_dist, row_blk_size, &
                                                            row_dist
      TYPE(dbcsr_distribution_type)                      :: dist_m_n, tmpl_dist

      CALL dbcsr_get_info(template, matrix_type=mysym, distribution=tmpl_dist)

      IF (PRESENT(sym)) mysym = sym

      NULLIFY (row_dist, col_dist)
      NULLIFY (row_blk_size, col_blk_size)
      !NULLIFY (row_cluster, col_cluster)

      CALL dbcsr_distribution_get(tmpl_dist, nprows=nprows, npcols=npcols)
      CALL create_bl_distribution(row_dist, row_blk_size, m, nprows)
      CALL create_bl_distribution(col_dist, col_blk_size, n, npcols)
      CALL dbcsr_distribution_new(dist_m_n, template=tmpl_dist, &
                                  row_dist=row_dist, col_dist=col_dist, &
                                  !row_cluster=row_cluster, col_cluster=col_cluster, &
                                  reuse_arrays=.TRUE.)

      CALL dbcsr_create(matrix, "m_n_template", dist_m_n, mysym, &
                        row_blk_size, col_blk_size, reuse_arrays=.TRUE.)
      CALL dbcsr_distribution_release(dist_m_n)

   END SUBROUTINE cp_dbcsr_m_by_n_from_template

! **************************************************************************************************
!> \brief Utility function to create dbcsr matrix, m x n matrix (n arbitrary)
!>        with the same processor grid and row distribution  as the template matrix
!>        col sizes are evenly blocked with the internal
!>        dbcsr_conversion size (32 is the current default)
!> \param matrix dbcsr matrix to be created
!> \param template template dbcsr matrix giving its mp_env
!> \param n global col size of output matrix
!> \param sym ...
! **************************************************************************************************
   SUBROUTINE cp_dbcsr_m_by_n_from_row_template(matrix, template, n, sym)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix, template
      INTEGER                                            :: n
      CHARACTER, OPTIONAL                                :: sym

      CHARACTER                                          :: mysym
      INTEGER                                            :: npcols
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk_size, col_dist, row_blk_size, &
                                                            row_dist
      TYPE(dbcsr_distribution_type)                      :: dist_m_n, tmpl_dist

      mysym = dbcsr_get_matrix_type(template)
      IF (PRESENT(sym)) mysym = sym

      CALL dbcsr_get_info(template, distribution=tmpl_dist)
      CALL dbcsr_distribution_get(tmpl_dist, &
                                  npcols=npcols, &
                                  row_dist=row_dist)

      NULLIFY (col_dist, col_blk_size)
      CALL create_bl_distribution(col_dist, col_blk_size, n, npcols)
      CALL dbcsr_distribution_new(dist_m_n, template=tmpl_dist, &
                                  row_dist=row_dist, col_dist=col_dist)

      CALL dbcsr_get_info(template, row_blk_size=row_blk_size)
      CALL dbcsr_create(matrix, "m_n_template", dist_m_n, mysym, row_blk_size, col_blk_size)

      DEALLOCATE (col_dist, col_blk_size)
      CALL dbcsr_distribution_release(dist_m_n)

   END SUBROUTINE cp_dbcsr_m_by_n_from_row_template

! **************************************************************************************************
!> \brief Distributes elements into blocks and into bins
!>
!> \param[out] block_distribution       block distribution to bins
!> \param[out] block_size       sizes of blocks
!> \param[in] nelements number of elements to bin
!> \param[in] nbins             number of bins
!> \par Term clarification
!>      An example: blocks are atom blocks and bins are process rows/columns.
! **************************************************************************************************
   SUBROUTINE create_bl_distribution(block_distribution, &
                                     block_size, nelements, nbins)
      INTEGER, DIMENSION(:), INTENT(OUT), POINTER        :: block_distribution, block_size
      INTEGER, INTENT(IN)                                :: nelements, nbins

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_bl_distribution', &
                                     routineP = moduleN//':'//routineN

      INTEGER                                            :: bin, blk_layer, element_stack, els, &
                                                            estimated_blocks, max_blocks_per_bin, &
                                                            nblks, nblocks, stat
      INTEGER, DIMENSION(:), POINTER                     :: blk_dist, blk_sizes

!   ---------------------------------------------------------------------------

      NULLIFY (block_distribution)
      NULLIFY (block_size)
      ! Define the sizes on which we build the distribution.
      IF (nelements > 0) THEN

         nblocks = CEILING(REAL(nelements, KIND=dp)/REAL(max_elements_per_block, KIND=dp))
         max_blocks_per_bin = CEILING(REAL(nblocks, KIND=dp)/REAL(nbins, KIND=dp))

         IF (debug_mod) THEN
            WRITE (*, '(1X,A,1X,A,I7,A,I7,A)') routineP, "For", nelements, &
               " elements and", nbins, " bins"
            WRITE (*, '(1X,A,1X,A,I7,A)') routineP, "There are", &
               max_elements_per_block, " max elements per block"
            WRITE (*, '(1X,A,1X,A,I7,A)') routineP, "There are", &
               nblocks, " blocks"
            WRITE (*, '(1X,A,1X,A,I7,A)') routineP, "There are", &
               max_blocks_per_bin, " max blocks/bin"
         END IF

         estimated_blocks = max_blocks_per_bin*nbins
         ALLOCATE (blk_dist(estimated_blocks), stat=stat)
         IF (stat /= 0) THEN
            CPABORT("blk_dist")
         END IF
         ALLOCATE (blk_sizes(estimated_blocks), stat=stat)
         IF (stat /= 0) THEN
            CPABORT("blk_sizes")
         END IF
         element_stack = 0
         nblks = 0
         DO blk_layer = 1, max_blocks_per_bin
            DO bin = 0, nbins - 1
               els = MIN(max_elements_per_block, nelements - element_stack)
               IF (els > 0) THEN
                  element_stack = element_stack + els
                  nblks = nblks + 1
                  blk_dist(nblks) = bin
                  blk_sizes(nblks) = els
                  IF (debug_mod) WRITE (*, '(1X,A,I5,A,I5,A,I5)') routineP//" Assigning", &
                     els, " elements as block", nblks, " to bin", bin
               END IF
            END DO
         END DO
         ! Create the output arrays.
         IF (nblks == estimated_blocks) THEN
            block_distribution => blk_dist
            block_size => blk_sizes
         ELSE
            ALLOCATE (block_distribution(nblks), stat=stat)
            IF (stat /= 0) THEN
               CPABORT("blk_dist")
            END IF
            block_distribution(:) = blk_dist(1:nblks)
            DEALLOCATE (blk_dist)
            ALLOCATE (block_size(nblks), stat=stat)
            IF (stat /= 0) THEN
               CPABORT("blk_sizes")
            END IF
            block_size(:) = blk_sizes(1:nblks)
            DEALLOCATE (blk_sizes)
         END IF
      ELSE
         ALLOCATE (block_distribution(0), stat=stat)
         IF (stat /= 0) THEN
            CPABORT("blk_dist")
         END IF
         ALLOCATE (block_size(0), stat=stat)
         IF (stat /= 0) THEN
            CPABORT("blk_sizes")
         END IF
      END IF
1579  FORMAT(I5, 1X, I5, 1X, I5, 1X, I5, 1X, I5, 1X, I5, 1X, I5, 1X, I5, 1X, I5, 1X, I5)
      IF (debug_mod) THEN
         WRITE (*, '(1X,A,A)') routineP//" Distribution"
         WRITE (*, 1579) block_distribution(:)
         WRITE (*, '(1X,A,A)') routineP//" Sizes"
         WRITE (*, 1579) block_size(:)
      END IF
   END SUBROUTINE create_bl_distribution

! **************************************************************************************************
!> \brief Creates a new distribution for the right matrix in a matrix
!>        multiplication with unrotated grid.
!> \param[out] dist_right     new distribution for the right matrix
!> \param[in] dist_left       the distribution of the left matrix
!> \param[in] ncolumns        number of columns in right matrix
!> \param[out] right_col_blk_sizes      sizes of blocks in the created column
!> \par The new row distribution for the right matrix is the same as the row
!>      distribution of the left matrix, while the column distribution is
!>      created so that it is appropriate to the parallel environment.
! **************************************************************************************************
   SUBROUTINE dbcsr_create_dist_r_unrot(dist_right, dist_left, ncolumns, &
                                        right_col_blk_sizes)
      TYPE(dbcsr_distribution_type), INTENT(OUT)         :: dist_right
      TYPE(dbcsr_distribution_type), INTENT(IN)          :: dist_left
      INTEGER, INTENT(IN)                                :: ncolumns
      INTEGER, DIMENSION(:), INTENT(OUT), POINTER        :: right_col_blk_sizes

      INTEGER                                            :: multiplicity, ncols, nimages, npcols, &
                                                            nprows
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: tmp_images
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: right_col_dist, right_row_dist
      INTEGER, DIMENSION(:), POINTER                     :: old_col_dist

      CALL dbcsr_distribution_get(dist_left, &
                                  ncols=ncols, &
                                  col_dist=old_col_dist, &
                                  nprows=nprows, &
                                  npcols=npcols)

      ! Create the column distribution
      CALL create_bl_distribution(right_col_dist, right_col_blk_sizes, ncolumns, npcols)
      ! Create an even row distribution.
      ALLOCATE (right_row_dist(ncols), tmp_images(ncols))
      nimages = lcm(nprows, npcols)/nprows
      multiplicity = nprows/gcd(nprows, npcols)
      CALL rebin_distribution(right_row_dist, tmp_images, old_col_dist, nprows, multiplicity, nimages)

      CALL dbcsr_distribution_new(dist_right, &
                                  template=dist_left, &
                                  row_dist=right_row_dist, &
                                  col_dist=right_col_dist, &
                                  !row_cluster=dummy,&
                                  !col_cluster=dummy,&
                                  reuse_arrays=.TRUE.)
      DEALLOCATE (tmp_images)
   END SUBROUTINE dbcsr_create_dist_r_unrot

! **************************************************************************************************
!> \brief Makes new distribution with decimation and multiplicity
!> \param[out] new_bins      new real distribution
!> \param[out] images        new image distribution
!> \param[in] source_bins    Basis for the new distribution and images
!> \param[in] nbins          number of bins in the new real distribution
!> \param[in] multiplicity   multiplicity
!> \param[in] nimages        number of images in the new distribution
!> \par Definition of multiplicity and nimages
!>      Multiplicity and decimation (number of images) are used to
!>      match process grid coordinates on non-square process
!>      grids. Given source_nbins and target_nbins, their relation is
!>                source_nbins * target_multiplicity
!>              = target_nbins * target_nimages.
!>      It is best when both multiplicity and nimages are small. To
!>      get these two factors, then, one can use the following formulas:
!>          nimages      = lcm(source_nbins, target_nbins) / target_nbins
!>          multiplicity = target_nbins / gcd(source_nbins, target_nbins)
!>      from the target's point of view (nimages = target_nimages).
!> \par Mapping
!>      The new distribution comprises of real bins and images within
!>      bins. These can be view as target_nbins*nimages virtual
!>      columns. These same virtual columns are also
!>      source_nbins*multiplicity in number. Therefore these virtual
!>      columns are mapped from source_nbins*multiplicity onto
!>      target_bins*nimages (each target bin has nimages images):
!>      Source 4: |1 2 3|4 5 6|7 8 9|A B C| (4*3)
!>      Target 6: |1 2|3 4|5 6|7 8|9 A|B C| (6*2)
!>      multiplicity=3, nimages=2, 12 virtual columns (1-C).
!>      Source bin elements are evenly mapped into one of multiplicity
!>      virtual columns. Other (non-even, block-size aware) mappings
!>      could be better.
! **************************************************************************************************
   SUBROUTINE rebin_distribution(new_bins, images, source_bins, &
                                 nbins, multiplicity, nimages)
      INTEGER, DIMENSION(:), INTENT(OUT)                 :: new_bins, images
      INTEGER, DIMENSION(:), INTENT(IN)                  :: source_bins
      INTEGER, INTENT(IN)                                :: nbins, multiplicity, nimages

      INTEGER                                            :: bin, i, old_nbins, virtual_bin
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bin_multiplier

!   ---------------------------------------------------------------------------

      IF (MOD(nbins*nimages, multiplicity) /= 0) THEN
         CPWARN("mulitplicity is not divisor of new process grid coordinate")
      END IF
      old_nbins = (nbins*nimages)/multiplicity
      ALLOCATE (bin_multiplier(0:old_nbins - 1))
      bin_multiplier(:) = 0
      DO i = 1, SIZE(new_bins)
         IF (i <= SIZE(source_bins)) THEN
            bin = source_bins(i)
         ELSE
            ! Fill remainder with a cyclic distribution
            bin = MOD(i, old_nbins)
         END IF
         virtual_bin = bin*multiplicity + bin_multiplier(bin)
         new_bins(i) = virtual_bin/nimages
         images(i) = 1 + MOD(virtual_bin, nimages)
         bin_multiplier(bin) = bin_multiplier(bin) + 1
         IF (bin_multiplier(bin) >= multiplicity) THEN
            bin_multiplier(bin) = 0
         END IF
      END DO
   END SUBROUTINE rebin_distribution

! **************************************************************************************************
!> \brief Creates a block-cyclic compatible distribution
!>
!>        All blocks in a dimension, except for possibly the last
!>        block, have the same size.
!> \param[out] dist           the elemental distribution
!> \param[in] nrows           number of full rows
!> \param[in] ncolumns        number of full columns
!> \param[in] nrow_block      size of row blocks
!> \param[in] ncol_block      size of column blocks
!> \param group_handle ...
!> \param nprows ...
!> \param npcols ...
!> \param[out] row_blk_sizes  row block sizes
!> \param[out] col_blk_sizes  column block sizes
! **************************************************************************************************
   SUBROUTINE dbcsr_create_dist_block_cyclic(dist, nrows, ncolumns, &
                                             nrow_block, ncol_block, group_handle, nprows, npcols, &
                                             row_blk_sizes, col_blk_sizes)
      TYPE(dbcsr_distribution_type), INTENT(OUT)         :: dist
      INTEGER, INTENT(IN)                                :: nrows, ncolumns, nrow_block, ncol_block, &
                                                            group_handle, nprows, npcols
      INTEGER, DIMENSION(:), INTENT(OUT), POINTER        :: row_blk_sizes, col_blk_sizes

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_create_dist_block_cyclic'

      INTEGER                                            :: nblkcols, nblkrows, pdim, sz
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: cd_data, rd_data

      ! Row sizes
      IF (nrow_block == 0) THEN
         nblkrows = 0
         sz = 0
      ELSE
         nblkrows = nrows/nrow_block
         sz = MOD(nrows, nrow_block)
      END IF
      IF (sz > 0) nblkrows = nblkrows + 1
      ALLOCATE (row_blk_sizes(nblkrows), rd_data(nblkrows))
      row_blk_sizes = nrow_block
      IF (sz /= 0) row_blk_sizes(nblkrows) = sz

      ! Column sizes
      IF (ncol_block == 0) THEN
         nblkcols = 0
         sz = 0
      ELSE
         nblkcols = ncolumns/ncol_block
         sz = MOD(ncolumns, ncol_block)
      END IF
      IF (sz > 0) nblkcols = nblkcols + 1
      ALLOCATE (col_blk_sizes(nblkcols), cd_data(nblkcols))
      col_blk_sizes = ncol_block
      IF (sz /= 0) col_blk_sizes(nblkcols) = sz
      !
      IF (debug_mod) THEN
         WRITE (*, *) routineN//" nrows,nrow_block,nblkrows=", &
            nrows, nrow_block, nblkrows
         WRITE (*, *) routineN//" ncols,ncol_block,nblkcols=", &
            ncolumns, ncol_block, nblkcols
      END IF
      ! Calculate process row distribution
      DO pdim = 0, MIN(nprows - 1, nblkrows - 1)
         rd_data(1 + pdim:nblkrows:nprows) = pdim
      END DO
      ! Calculate process column distribution
      DO pdim = 0, MIN(npcols - 1, nblkcols - 1)
         cd_data(1 + pdim:nblkcols:npcols) = pdim
      END DO
      !
      IF (debug_mod) THEN
         WRITE (*, *) routineN//" row_dist", &
            rd_data
         WRITE (*, *) routineN//" col_dist", &
            cd_data
      END IF
      !
      CALL dbcsr_distribution_new(dist, &
                                  group=group_handle, &
                                  row_dist=rd_data, &
                                  col_dist=cd_data, &
                                  reuse_arrays=.TRUE.)

   END SUBROUTINE dbcsr_create_dist_block_cyclic

! **************************************************************************************************
!> \brief   Allocate and initialize a real matrix 1-dimensional set.
!> \param[in,out] matrix_set  Set containing the DBCSR matrices
!> \param[in] nmatrix         Size of set
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE allocate_dbcsr_matrix_set_1d(matrix_set, nmatrix)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_set
      INTEGER, INTENT(IN)                                :: nmatrix

      INTEGER                                            :: imatrix

      IF (ASSOCIATED(matrix_set)) CALL dbcsr_deallocate_matrix_set(matrix_set)
      ALLOCATE (matrix_set(nmatrix))
      DO imatrix = 1, nmatrix
         NULLIFY (matrix_set(imatrix)%matrix)
      END DO
   END SUBROUTINE allocate_dbcsr_matrix_set_1d

! **************************************************************************************************
!> \brief   Allocate and initialize a real matrix 2-dimensional set.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \param[in] nmatrix         Size of set
!> \param mmatrix ...
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE allocate_dbcsr_matrix_set_2d(matrix_set, nmatrix, mmatrix)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_set
      INTEGER, INTENT(IN)                                :: nmatrix, mmatrix

      INTEGER                                            :: imatrix, jmatrix

      IF (ASSOCIATED(matrix_set)) CALL dbcsr_deallocate_matrix_set(matrix_set)
      ALLOCATE (matrix_set(nmatrix, mmatrix))
      DO jmatrix = 1, mmatrix
         DO imatrix = 1, nmatrix
            NULLIFY (matrix_set(imatrix, jmatrix)%matrix)
         END DO
      END DO
   END SUBROUTINE allocate_dbcsr_matrix_set_2d

! **************************************************************************************************
!> \brief   Allocate and initialize a real matrix 3-dimensional set.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \param[in] nmatrix         Size of set
!> \param mmatrix ...
!> \param pmatrix ...
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE allocate_dbcsr_matrix_set_3d(matrix_set, nmatrix, mmatrix, pmatrix)
      TYPE(dbcsr_p_type), DIMENSION(:, :, :), POINTER    :: matrix_set
      INTEGER, INTENT(IN)                                :: nmatrix, mmatrix, pmatrix

      INTEGER                                            :: imatrix, jmatrix, kmatrix

      IF (ASSOCIATED(matrix_set)) CALL dbcsr_deallocate_matrix_set(matrix_set)
      ALLOCATE (matrix_set(nmatrix, mmatrix, pmatrix))
      DO kmatrix = 1, pmatrix
         DO jmatrix = 1, mmatrix
            DO imatrix = 1, nmatrix
               NULLIFY (matrix_set(imatrix, jmatrix, kmatrix)%matrix)
            END DO
         END DO
      END DO
   END SUBROUTINE allocate_dbcsr_matrix_set_3d

! **************************************************************************************************
!> \brief   Allocate and initialize a real matrix 4-dimensional set.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \param[in] nmatrix         Size of set
!> \param mmatrix ...
!> \param pmatrix ...
!> \param qmatrix ...
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE allocate_dbcsr_matrix_set_4d(matrix_set, nmatrix, mmatrix, pmatrix, qmatrix)
      TYPE(dbcsr_p_type), DIMENSION(:, :, :, :), POINTER :: matrix_set
      INTEGER, INTENT(IN)                                :: nmatrix, mmatrix, pmatrix, qmatrix

      INTEGER                                            :: imatrix, jmatrix, kmatrix, lmatrix

      IF (ASSOCIATED(matrix_set)) CALL dbcsr_deallocate_matrix_set(matrix_set)
      ALLOCATE (matrix_set(nmatrix, mmatrix, pmatrix, qmatrix))
      DO lmatrix = 1, qmatrix
      DO kmatrix = 1, pmatrix
         DO jmatrix = 1, mmatrix
            DO imatrix = 1, nmatrix
               NULLIFY (matrix_set(imatrix, jmatrix, kmatrix, lmatrix)%matrix)
            END DO
         END DO
      END DO
      END DO
   END SUBROUTINE allocate_dbcsr_matrix_set_4d

! **************************************************************************************************
!> \brief   Allocate and initialize a real matrix 5-dimensional set.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \param[in] nmatrix         Size of set
!> \param mmatrix ...
!> \param pmatrix ...
!> \param qmatrix ...
!> \param smatrix ...
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE allocate_dbcsr_matrix_set_5d(matrix_set, nmatrix, mmatrix, pmatrix, qmatrix, smatrix)
      TYPE(dbcsr_p_type), DIMENSION(:, :, :, :, :), &
         POINTER                                         :: matrix_set
      INTEGER, INTENT(IN)                                :: nmatrix, mmatrix, pmatrix, qmatrix, &
                                                            smatrix

      INTEGER                                            :: hmatrix, imatrix, jmatrix, kmatrix, &
                                                            lmatrix

      IF (ASSOCIATED(matrix_set)) CALL dbcsr_deallocate_matrix_set(matrix_set)
      ALLOCATE (matrix_set(nmatrix, mmatrix, pmatrix, qmatrix, smatrix))
      DO hmatrix = 1, smatrix
      DO lmatrix = 1, qmatrix
      DO kmatrix = 1, pmatrix
         DO jmatrix = 1, mmatrix
            DO imatrix = 1, nmatrix
               NULLIFY (matrix_set(imatrix, jmatrix, kmatrix, lmatrix, hmatrix)%matrix)
            END DO
         END DO
      END DO
      END DO
      END DO
   END SUBROUTINE allocate_dbcsr_matrix_set_5d

   ! **************************************************************************************************
!> \brief Deallocate a real matrix set and release all of the member matrices.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE deallocate_dbcsr_matrix_set_1d(matrix_set)

      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_set

      INTEGER                                            :: imatrix

      IF (ASSOCIATED(matrix_set)) THEN
         DO imatrix = LBOUND(matrix_set, 1), UBOUND(matrix_set, 1)
            CALL dbcsr_deallocate_matrix(matrix_set(imatrix)%matrix)
         END DO
         DEALLOCATE (matrix_set)
      END IF

   END SUBROUTINE deallocate_dbcsr_matrix_set_1d

! **************************************************************************************************
!> \brief Deallocate a real matrix set and release all of the member matrices.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE deallocate_dbcsr_matrix_set_2d(matrix_set)

      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_set

      INTEGER                                            :: imatrix, jmatrix

      IF (ASSOCIATED(matrix_set)) THEN
         DO jmatrix = LBOUND(matrix_set, 2), UBOUND(matrix_set, 2)
            DO imatrix = LBOUND(matrix_set, 1), UBOUND(matrix_set, 1)
               CALL dbcsr_deallocate_matrix(matrix_set(imatrix, jmatrix)%matrix)
            END DO
         END DO
         DEALLOCATE (matrix_set)
      END IF
   END SUBROUTINE deallocate_dbcsr_matrix_set_2d

! **************************************************************************************************
!> \brief Deallocate a real matrix set and release all of the member matrices.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE deallocate_dbcsr_matrix_set_3d(matrix_set)

      TYPE(dbcsr_p_type), DIMENSION(:, :, :), POINTER    :: matrix_set

      INTEGER                                            :: imatrix, jmatrix, kmatrix

      IF (ASSOCIATED(matrix_set)) THEN
         DO kmatrix = LBOUND(matrix_set, 3), UBOUND(matrix_set, 3)
            DO jmatrix = LBOUND(matrix_set, 2), UBOUND(matrix_set, 2)
               DO imatrix = LBOUND(matrix_set, 1), UBOUND(matrix_set, 1)
                  CALL dbcsr_deallocate_matrix(matrix_set(imatrix, jmatrix, kmatrix)%matrix)
               END DO
            END DO
         END DO
         DEALLOCATE (matrix_set)
      END IF
   END SUBROUTINE deallocate_dbcsr_matrix_set_3d

! **************************************************************************************************
!> \brief Deallocate a real matrix set and release all of the member matrices.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE deallocate_dbcsr_matrix_set_4d(matrix_set)

      TYPE(dbcsr_p_type), DIMENSION(:, :, :, :), POINTER :: matrix_set

      INTEGER                                            :: imatrix, jmatrix, kmatrix, lmatrix

      IF (ASSOCIATED(matrix_set)) THEN
         DO lmatrix = LBOUND(matrix_set, 4), UBOUND(matrix_set, 4)
         DO kmatrix = LBOUND(matrix_set, 3), UBOUND(matrix_set, 3)
            DO jmatrix = LBOUND(matrix_set, 2), UBOUND(matrix_set, 2)
               DO imatrix = LBOUND(matrix_set, 1), UBOUND(matrix_set, 1)
                  CALL dbcsr_deallocate_matrix(matrix_set(imatrix, jmatrix, kmatrix, lmatrix)%matrix)
               END DO
            END DO
         END DO
         END DO
         DEALLOCATE (matrix_set)
      END IF
   END SUBROUTINE deallocate_dbcsr_matrix_set_4d

! **************************************************************************************************
!> \brief Deallocate a real matrix set and release all of the member matrices.
!> \param[in,out] matrix_set  Set containing the DBCSR matrix pointer type
!> \par History
!>      2009-08-17 Adapted from sparse_matrix_type for DBCSR
! **************************************************************************************************
   SUBROUTINE deallocate_dbcsr_matrix_set_5d(matrix_set)

      TYPE(dbcsr_p_type), DIMENSION(:, :, :, :, :), &
         POINTER                                         :: matrix_set

      INTEGER                                            :: hmatrix, imatrix, jmatrix, kmatrix, &
                                                            lmatrix

      IF (ASSOCIATED(matrix_set)) THEN
         DO hmatrix = LBOUND(matrix_set, 5), UBOUND(matrix_set, 5)
            DO lmatrix = LBOUND(matrix_set, 4), UBOUND(matrix_set, 4)
            DO kmatrix = LBOUND(matrix_set, 3), UBOUND(matrix_set, 3)
               DO jmatrix = LBOUND(matrix_set, 2), UBOUND(matrix_set, 2)
                  DO imatrix = LBOUND(matrix_set, 1), UBOUND(matrix_set, 1)
                     CALL dbcsr_deallocate_matrix(matrix_set(imatrix, jmatrix, kmatrix, lmatrix, hmatrix)%matrix)
                  END DO
               END DO
            END DO
            END DO
         END DO
         DEALLOCATE (matrix_set)
      END IF
   END SUBROUTINE deallocate_dbcsr_matrix_set_5d

END MODULE cp_dbcsr_operations
