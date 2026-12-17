!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: BSD-3-Clause                                                          !
!--------------------------------------------------------------------------------------------------!

MODULE dbm_tests
   USE OMP_LIB,                         ONLY: omp_get_wtime
   USE dbm_api,                         ONLY: &
        dbm_add, dbm_checksum, dbm_copy, dbm_create, dbm_create_from_template, &
        dbm_distribution_get, dbm_distribution_is_equal, dbm_distribution_new, &
        dbm_distribution_obj, dbm_distribution_release, dbm_get_block_p, dbm_get_col_block_sizes, &
        dbm_get_name, dbm_get_num_blocks, dbm_get_row_block_sizes, dbm_get_stored_coordinates, &
        dbm_is_created, dbm_iterator, dbm_iterator_blocks_left, dbm_iterator_next_block, &
        dbm_iterator_num_blocks, dbm_iterator_start, dbm_iterator_stop, dbm_maxabs, dbm_multiply, &
        dbm_put_block, dbm_release, dbm_reserve_blocks, dbm_set, dbm_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE machine,                         ONLY: m_flush
   USE message_passing,                 ONLY: mp_cart_type,&
                                              mp_comm_type,&
                                              mp_dims_create
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: dbm_run_tests, generate_larnv_seed

   INTEGER, PRIVATE, SAVE                                      :: randmat_counter = 0

CONTAINS

! **************************************************************************************************
!> \brief Tests the DBM library.
!> \param mp_group         MPI communicator
!> \param io_unit          Unit to write to, if not negative
!> \param matrix_sizes     Size of matrices to test
!> \param trs              Transposes of the two matrices
!> \param bs_m             Block sizes of the 1. dimension
!> \param bs_n             Block sizes of the 2. dimension
!> \param bs_k             Block sizes of the 3. dimension
!> \param sparsities       Sparsities of matrices to create
!> \param alpha            Alpha value to use in multiply
!> \param beta             Beta value to use in multiply
!> \param n_loops          Number of repetition for each multiplication
!> \param eps              Epsilon value for filtering
!> \param retain_sparsity  Retain the result matrix's sparsity
!> \param always_checksum  Checksum after each multiplication
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE dbm_run_tests(mp_group, io_unit, matrix_sizes, trs, &
                            bs_m, bs_n, bs_k, sparsities, alpha, beta, &
                            n_loops, eps, retain_sparsity, always_checksum)

      CLASS(mp_comm_type), INTENT(IN)                    :: mp_group
      INTEGER, INTENT(IN)                                :: io_unit
      INTEGER, DIMENSION(:), INTENT(IN)                  :: matrix_sizes
      LOGICAL, DIMENSION(2), INTENT(IN)                  :: trs
      INTEGER, DIMENSION(:), POINTER                     :: bs_m, bs_n, bs_k
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: sparsities
      REAL(KIND=dp), INTENT(IN)                          :: alpha, beta
      INTEGER, INTENT(IN)                                :: n_loops
      REAL(KIND=dp), INTENT(IN)                          :: eps
      LOGICAL, INTENT(IN)                                :: retain_sparsity, always_checksum

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbm_run_tests'

      INTEGER                                            :: bmax, bmin, handle
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_dist_a, col_dist_b, col_dist_c, &
                                                            row_dist_a, row_dist_b, row_dist_c, &
                                                            sizes_k, sizes_m, sizes_n
      INTEGER, DIMENSION(2)                              :: npdims
      TYPE(dbm_distribution_obj)                         :: dist_a, dist_b, dist_c
      TYPE(dbm_type), TARGET                             :: matrix_a, matrix_b, matrix_c
      TYPE(mp_cart_type)                                 :: cart_group

      CALL timeset(routineN, handle)

      ! Create MPI processor grid.
      npdims(:) = 0
      CALL mp_dims_create(mp_group%num_pe, npdims)
      CALL cart_group%create(mp_group, 2, npdims)
      npdims = cart_group%num_pe_cart

      ! Initialize random number generator.
      randmat_counter = 12341313

      ! Create the row/column block sizes.
      NULLIFY (sizes_k, sizes_m, sizes_n)
      IF (ASSOCIATED(bs_m)) THEN
         bmin = MINVAL(bs_m(2::2))
         bmax = MAXVAL(bs_m(2::2))
         CALL generate_mixed_block_sizes(sizes_m, matrix_sizes(1), bs_m)
      ELSE
         CALL generate_mixed_block_sizes(sizes_m, matrix_sizes(1), [1, 13, 2, 5])
         bmin = 5; bmax = 13
      END IF
      IF (ASSOCIATED(bs_n)) THEN
         bmin = MIN(bmin, MINVAL(bs_n(2::2)))
         bmax = MAX(bmax, MAXVAL(bs_n(2::2)))
         CALL generate_mixed_block_sizes(sizes_n, matrix_sizes(2), bs_n)
      ELSE
         CALL generate_mixed_block_sizes(sizes_n, matrix_sizes(2), [1, 13, 2, 5])
         bmin = MIN(bmin, 5); bmax = MAX(bmax, 13)
      END IF
      IF (ASSOCIATED(bs_k)) THEN
         bmin = MIN(bmin, MINVAL(bs_k(2::2)))
         bmax = MAX(bmax, MAXVAL(bs_k(2::2)))
         CALL generate_mixed_block_sizes(sizes_k, matrix_sizes(3), bs_k)
      ELSE
         CALL generate_mixed_block_sizes(sizes_k, matrix_sizes(3), [1, 13, 2, 5])
         bmin = MIN(bmin, 5); bmax = MAX(bmax, 13)
      END IF

      ! Create Matrix C
      CALL generate_1d_dist(row_dist_c, SIZE(sizes_m), npdims(1), sizes_m)
      CALL generate_1d_dist(col_dist_c, SIZE(sizes_n), npdims(2), sizes_n)
      CALL dbm_distribution_new(dist_c, cart_group, row_dist_c, col_dist_c)
      CALL dbm_create(matrix_c, "Matrix C", dist_c, sizes_m, sizes_n)
      CALL fill_matrix(matrix_c, sparsity=sparsities(3), group=cart_group)
      CALL dbm_distribution_release(dist_c)

      ! Create Matrix A
      IF (trs(1)) THEN
         CALL generate_1d_dist(row_dist_a, SIZE(sizes_k), npdims(1), sizes_k)
         CALL generate_1d_dist(col_dist_a, SIZE(sizes_m), npdims(2), sizes_m)
         CALL dbm_distribution_new(dist_a, cart_group, row_dist_a, col_dist_a)
         CALL dbm_create(matrix_a, "Matrix A", dist_a, sizes_k, sizes_m)
         CALL fill_matrix(matrix_a, sparsity=sparsities(1), group=cart_group)
         DEALLOCATE (row_dist_a, col_dist_a)
      ELSE
         CALL generate_1d_dist(col_dist_a, SIZE(sizes_k), npdims(2), sizes_k)
         CALL dbm_distribution_new(dist_a, cart_group, row_dist_c, col_dist_a)
         CALL dbm_create(matrix_a, "Matrix A", dist_a, sizes_m, sizes_k)
         CALL fill_matrix(matrix_a, sparsity=sparsities(1), group=cart_group)
         DEALLOCATE (col_dist_a)
      END IF
      CALL dbm_distribution_release(dist_a)

      ! Create Matrix B
      IF (trs(2)) THEN
         CALL generate_1d_dist(row_dist_b, SIZE(sizes_n), npdims(1), sizes_n)
         CALL generate_1d_dist(col_dist_b, SIZE(sizes_k), npdims(2), sizes_k)
         CALL dbm_distribution_new(dist_b, cart_group, row_dist_b, col_dist_b)
         CALL dbm_create(matrix_b, "Matrix B", dist_b, sizes_n, sizes_k)
         CALL fill_matrix(matrix_b, sparsity=sparsities(2), group=cart_group)
         DEALLOCATE (row_dist_b, col_dist_b)
      ELSE
         CALL generate_1d_dist(row_dist_b, SIZE(sizes_k), npdims(1), sizes_k)
         CALL dbm_distribution_new(dist_b, cart_group, row_dist_b, col_dist_c)
         CALL dbm_create(matrix_b, "Matrix B", dist_b, sizes_k, sizes_n)
         CALL fill_matrix(matrix_b, sparsity=sparsities(2), group=cart_group)
         DEALLOCATE (row_dist_b)
      END IF
      CALL dbm_distribution_release(dist_b)
      DEALLOCATE (row_dist_c, col_dist_c, sizes_m, sizes_n, sizes_k)

      ! Prepare test parameters
      IF (io_unit > 0) THEN
         WRITE (io_unit, '(A,3(1X,I6),1X,A,2(1X,I5),1X,A,2(1X,L1))') &
            "Testing with sizes", matrix_sizes(1:3), &
            "min/max block sizes", bmin, bmax, "transposed?", trs(1:2)
      END IF

      CALL run_api_tests(cart_group)

      CALL run_multiply_test(matrix_a, matrix_b, matrix_c, &
                             transa=trs(1), transb=trs(2), &
                             alpha=alpha, beta=beta, &
                             n_loops=n_loops, &
                             eps=eps, &
                             group=cart_group, &
                             io_unit=io_unit, &
                             always_checksum=always_checksum, &
                             retain_sparsity=retain_sparsity)

      CALL dbm_release(matrix_a)
      CALL dbm_release(matrix_b)
      CALL dbm_release(matrix_c)
      CALL cart_group%free()

      CALL timestop(handle)
   END SUBROUTINE dbm_run_tests

! **************************************************************************************************
!> \brief Unit tests for DBM distribution queries, dbm_is_created, dbm_copy, dbm_set, and dbm_add.
!> \param cart_group ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE run_api_tests(cart_group)
      TYPE(mp_cart_type), INTENT(IN)                     :: cart_group

      INTEGER :: blk_col, blk_row, group_handle, i, j, mynode, mypcol, myprow, nblks_iter, &
         nblks_local, ncols, npcols, nprows, nrows, numnodes, owner, pcol_group, prow_group
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: reserve_cols, reserve_rows
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_dist, col_dist_out, col_sizes, &
                                                            row_dist, row_dist_diff, row_dist_out, &
                                                            row_sizes
      INTEGER, DIMENSION(2)                              :: cart_dims
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: blk_in
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: blk_out
      TYPE(dbm_distribution_obj)                         :: dist_1, dist_2, dist_3, dist_owned
      TYPE(dbm_iterator)                                 :: iter
      TYPE(dbm_type)                                     :: mat_a, mat_b, mat_owned
      TYPE(mp_cart_type)                                 :: group_comm, temp_cart
      TYPE(mp_comm_type)                                 :: pcol_comm, prow_comm

      ALLOCATE (row_dist(4), col_dist(3), row_dist_diff(5), row_sizes(4), col_sizes(3))
      DO i = 1, 4
         row_dist(i) = MOD(i - 1, cart_group%num_pe_cart(1))
         row_sizes(i) = 2
      END DO
      DO j = 1, 3
         col_dist(j) = MOD(j - 1, cart_group%num_pe_cart(2))
         col_sizes(j) = 3
      END DO
      DO i = 1, 5
         row_dist_diff(i) = MOD(i - 1, cart_group%num_pe_cart(1))
      END DO

      CALL dbm_distribution_new(dist_1, cart_group, row_dist, col_dist)
      CALL dbm_distribution_new(dist_2, cart_group, row_dist, col_dist)
      CALL dbm_distribution_new(dist_3, cart_group, row_dist_diff, col_dist)

      ! Test dbm_distribution_is_equal
      CPASSERT(dbm_distribution_is_equal(dist_1, dist_1))
      CPASSERT(dbm_distribution_is_equal(dist_1, dist_2))
      CPASSERT(.NOT. dbm_distribution_is_equal(dist_1, dist_3))

      ! Test dbm_distribution_get
      CALL dbm_distribution_get(dist_1, row_dist=row_dist_out, col_dist=col_dist_out, &
                                nrows=nrows, ncols=ncols, group=group_handle, &
                                mynode=mynode, numnodes=numnodes, nprows=nprows, npcols=npcols, &
                                myprow=myprow, mypcol=mypcol, &
                                prow_group=prow_group, pcol_group=pcol_group)
      CPASSERT(nrows == 4 .AND. ncols == 3)
      CPASSERT(ALL(row_dist_out == row_dist) .AND. ALL(col_dist_out == col_dist))
      CALL group_comm%set_handle(group_handle, ndims=2)
      CPASSERT(group_comm%mepos == cart_group%mepos .AND. group_comm%num_pe == cart_group%num_pe)
      CPASSERT(ALL(group_comm%num_pe_cart == cart_group%num_pe_cart))
      CPASSERT(ALL(group_comm%mepos_cart == cart_group%mepos_cart))
      CPASSERT(mynode == cart_group%mepos .AND. numnodes == cart_group%num_pe)
      CPASSERT(nprows == cart_group%num_pe_cart(1) .AND. npcols == cart_group%num_pe_cart(2))
      CPASSERT(myprow == cart_group%mepos_cart(1) .AND. mypcol == cart_group%mepos_cart(2))
      CALL prow_comm%set_handle(prow_group)
      CALL pcol_comm%set_handle(pcol_group)
      CPASSERT(prow_comm%num_pe == npcols .AND. pcol_comm%num_pe == nprows)

      ! Test communicator ownership: distribution stays valid after source communicator is freed
      cart_dims = cart_group%num_pe_cart
      CALL temp_cart%create(cart_group, 2, cart_dims)
      CALL dbm_distribution_new(dist_owned, temp_cart, row_dist, col_dist)
      CALL temp_cart%free()
      CPASSERT(dbm_distribution_is_equal(dist_owned, dist_1))
      CALL dbm_create(mat_owned, "mat_owned", dist_owned, row_sizes, col_sizes)
      CPASSERT(dbm_checksum(mat_owned) == 0.0_dp)

      ! TODO: Temporary DBCSR migration workaround - test dbm_reserve_blocks and dbm_iterator
      ! outside an OpenMP parallel region. Remove once callers use OpenMP.
      CALL dbm_reserve_blocks(mat_owned, [INTEGER::], [INTEGER::])
      CPASSERT(dbm_get_num_blocks(mat_owned) == 0)
      nblks_local = 0
      DO i = 1, 4
         DO j = 1, 3
            CALL dbm_get_stored_coordinates(mat_owned, i, j, owner)
            IF (owner == mynode) nblks_local = nblks_local + 1
         END DO
      END DO
      ALLOCATE (reserve_rows(nblks_local), reserve_cols(nblks_local))
      nblks_local = 0
      DO i = 1, 4
         DO j = 1, 3
            CALL dbm_get_stored_coordinates(mat_owned, i, j, owner)
            IF (owner == mynode) THEN
               nblks_local = nblks_local + 1
               reserve_rows(nblks_local) = i
               reserve_cols(nblks_local) = j
            END IF
         END DO
      END DO
      CALL dbm_reserve_blocks(mat_owned, reserve_rows, reserve_cols)
      CPASSERT(dbm_get_num_blocks(mat_owned) == nblks_local)
      CALL dbm_set(mat_owned, 5.0_dp)
      CALL dbm_iterator_start(iter, mat_owned)
      CPASSERT(dbm_iterator_num_blocks(iter) == nblks_local)
      nblks_iter = 0
      DO WHILE (dbm_iterator_blocks_left(iter))
         CALL dbm_iterator_next_block(iter, blk_row, blk_col, blk_out)
         CPASSERT(ASSOCIATED(blk_out))
         CPASSERT(ALL(ABS(blk_out - 5.0_dp) < 1.0E-14_dp))
         nblks_iter = nblks_iter + 1
      END DO
      CALL dbm_iterator_stop(iter)
      CPASSERT(nblks_iter == nblks_local)
      CALL dbm_release(mat_owned)
      CALL dbm_distribution_release(dist_owned)
      DEALLOCATE (reserve_rows, reserve_cols)

      ! Test dbm_is_created
      CPASSERT(.NOT. dbm_is_created(mat_a))
      CALL dbm_create(mat_a, "mat_a", dist_1, row_sizes, col_sizes)
      CALL dbm_create(mat_b, "mat_b", dist_2, row_sizes, col_sizes)
      CPASSERT(dbm_is_created(mat_a) .AND. dbm_is_created(mat_b))

      ALLOCATE (blk_in(2, 3))
      blk_in(:, :) = 1.0_dp
      DO i = 1, 4
         DO j = 1, 3
            CALL dbm_get_stored_coordinates(mat_a, i, j, owner)
            IF (owner == mynode) CALL dbm_put_block(mat_a, i, j, blk_in)
         END DO
      END DO

      ! Test dbm_set
      CALL dbm_set(mat_a, 2.0_dp)
      CPASSERT(ABS(dbm_maxabs(mat_a) - 2.0_dp) < 1.0E-14_dp)

      ! Test dbm_copy with name and distinct equal distributions
      CALL dbm_copy(mat_b, mat_a, name="renamed_b")
      CPASSERT(TRIM(dbm_get_name(mat_b)) == "renamed_b")
      CPASSERT(ABS(dbm_maxabs(mat_b) - 2.0_dp) < 1.0E-14_dp)
      CALL dbm_copy(mat_b, mat_b, name="self_renamed")
      CPASSERT(TRIM(dbm_get_name(mat_b)) == "self_renamed")

      ! Test dbm_add with alpha, beta, aliasing, and beta=0
      CALL dbm_set(mat_b, 3.0_dp)
      CALL dbm_add(mat_a, mat_b, alpha=1.5_dp, beta=-0.5_dp)
      DO i = 1, 4
         DO j = 1, 3
            CALL dbm_get_stored_coordinates(mat_a, i, j, owner)
            IF (owner == mynode) THEN
               CALL dbm_get_block_p(mat_a, i, j, blk_out)
               CPASSERT(ASSOCIATED(blk_out))
               CPASSERT(ALL(ABS(blk_out - 1.5_dp) < 1.0E-14_dp))
            END IF
         END DO
      END DO
      CALL dbm_add(mat_a, mat_a, alpha=2.0_dp, beta=1.0_dp)
      CPASSERT(ABS(dbm_maxabs(mat_a) - 4.5_dp) < 1.0E-14_dp)
      CALL dbm_add(mat_a, mat_b, alpha=0.5_dp, beta=0.0_dp)
      CPASSERT(ABS(dbm_maxabs(mat_a) - 2.25_dp) < 1.0E-14_dp)
      CALL dbm_set(mat_a, 0.0_dp)
      CPASSERT(dbm_maxabs(mat_a) == 0.0_dp)

      CALL dbm_release(mat_a)
      CALL dbm_release(mat_b)
      CPASSERT(.NOT. dbm_is_created(mat_a))
      CALL dbm_distribution_release(dist_1)
      CALL dbm_distribution_release(dist_2)
      CALL dbm_distribution_release(dist_3)
      DEALLOCATE (blk_in, row_dist, col_dist, row_dist_diff, row_sizes, col_sizes)
   END SUBROUTINE run_api_tests

! **************************************************************************************************
!> \brief Runs the multiplication test.
!> \param matrix_a ...
!> \param matrix_b ...
!> \param matrix_c ...
!> \param transa ...
!> \param transb ...
!> \param alpha ...
!> \param beta ...
!> \param retain_sparsity ...
!> \param n_loops ...
!> \param eps ...
!> \param group ...
!> \param io_unit ...
!> \param always_checksum ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE run_multiply_test(matrix_a, matrix_b, matrix_c, transa, transb, alpha, beta, &
                                retain_sparsity, n_loops, eps, group, io_unit, always_checksum)
      TYPE(dbm_type), INTENT(IN)                         :: matrix_a, matrix_b
      TYPE(dbm_type), INTENT(INOUT)                      :: matrix_c
      LOGICAL, INTENT(IN)                                :: transa, transb
      REAL(KIND=dp), INTENT(IN)                          :: alpha, beta
      LOGICAL, INTENT(IN)                                :: retain_sparsity
      INTEGER, INTENT(IN)                                :: n_loops
      REAL(KIND=dp), INTENT(IN)                          :: eps
      CLASS(mp_comm_type), INTENT(IN)                    :: group
      INTEGER, INTENT(IN)                                :: io_unit
      LOGICAL, INTENT(IN)                                :: always_checksum

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'run_multiply_test'

      INTEGER                                            :: handle, loop_iter
      INTEGER(KIND=int_8)                                :: flop
      REAL(KIND=dp)                                      :: cs, duration, flops_all, time_start
      TYPE(dbm_type)                                     :: matrix_c_orig

      CALL timeset(routineN, handle)

      CALL dbm_create_from_template(matrix_c_orig, "Original Matrix C", matrix_c)
      CALL dbm_copy(matrix_c_orig, matrix_c)

      ASSOCIATE (numnodes => group%num_pe)
         DO loop_iter = 1, n_loops
            CALL group%sync()
            time_start = omp_get_wtime()
            IF (eps < -0.0_dp) THEN
               CALL dbm_multiply(transa, transb, alpha, matrix_a, matrix_b, beta, matrix_c, &
                                 retain_sparsity=retain_sparsity, flop=flop)
            ELSE
               CALL dbm_multiply(transa, transb, alpha, matrix_a, matrix_b, beta, matrix_c, &
                                 retain_sparsity=retain_sparsity, flop=flop, filter_eps=eps)
            END IF
            duration = omp_get_wtime() - time_start

            CALL group%max(duration)
            CALL group%sum(flop)
            duration = MAX(duration, EPSILON(duration))  ! avoid division by zero
            flops_all = REAL(flop, KIND=dp)/duration/numnodes/(1024*1024)
            IF (io_unit > 0) THEN
               WRITE (io_unit, '(A,I5,A,I5,A,F12.3,A,I9,A)') &
                  " loop ", loop_iter, " with ", numnodes, " MPI ranks: using ", &
                  duration, "s ", INT(flops_all), " Mflops/rank"
               CALL m_flush(io_unit)
            END IF

            IF (loop_iter == n_loops .OR. always_checksum) THEN
               cs = dbm_checksum(matrix_c)
               IF (io_unit > 0) THEN
                  WRITE (io_unit, *) "Final checksums", cs
               END IF
            END IF

            CALL dbm_copy(matrix_c, matrix_c_orig)
         END DO
      END ASSOCIATE

      CALL dbm_release(matrix_c_orig)
      CALL timestop(handle)
   END SUBROUTINE run_multiply_test

! **************************************************************************************************
!> \brief Fills give matrix with random blocks.
!> \param matrix ...
!> \param sparsity ...
!> \param group ...
! **************************************************************************************************
   SUBROUTINE fill_matrix(matrix, sparsity, group)
      TYPE(dbm_type), INTENT(INOUT)                      :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: sparsity
      CLASS(mp_comm_type), INTENT(IN)                    :: group

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fill_matrix'

      INTEGER                                            :: block_node, col, handle, ncol, nrow, row
      INTEGER(KIND=int_8)                                :: counter, ele, increment, nmax
      INTEGER, DIMENSION(4)                              :: iseed, jseed
      INTEGER, DIMENSION(:), POINTER                     :: col_block_sizes, row_block_sizes
      REAL(KIND=dp)                                      :: my_sparsity
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: block
      REAL(KIND=dp), DIMENSION(1)                        :: value

      CALL timeset(routineN, handle)

      ! Check that the counter was initialised (or has not overflowed)
      CPASSERT(randmat_counter /= 0)
      ! the counter goes into the seed. Every new call gives a new random matrix
      randmat_counter = randmat_counter + 1

      IF (sparsity > 1.0_dp) THEN
         my_sparsity = sparsity*1.0E-02_dp
      ELSE
         my_sparsity = sparsity
      END IF

      row_block_sizes => dbm_get_row_block_sizes(matrix)
      col_block_sizes => dbm_get_col_block_sizes(matrix)
      nrow = SIZE(row_block_sizes)
      ncol = SIZE(col_block_sizes)
      nmax = INT(nrow, KIND=int_8)*INT(ncol, KIND=int_8)
      ele = -1
      counter = 0
      jseed = generate_larnv_seed(7, 42, 3, 42, randmat_counter)

      ASSOCIATE (mynode => group%mepos)
         DO
            ! find the next block to add, this is given by a geometrically distributed variable
            ! we number the blocks of the matrix and jump to the next one
            CALL dlarnv(1, jseed, 1, value)
            IF (my_sparsity > 0) THEN
               increment = 1 + FLOOR(LOG(value(1))/LOG(my_sparsity), KIND=int_8)
            ELSE
               increment = 1
            END IF
            ele = ele + increment
            IF (ele >= nmax) EXIT
            counter = counter + 1
            row = INT(ele/ncol) + 1
            col = INT(MOD(ele, INT(ncol, KIND=KIND(ele)))) + 1

            ! Only deal with the local blocks.
            CALL dbm_get_stored_coordinates(matrix, row, col, block_node)
            IF (block_node == mynode) THEN
               ! fill based on a block based seed, makes this the same values in parallel
               iseed = generate_larnv_seed(row, nrow, col, ncol, randmat_counter)
               ALLOCATE (block(row_block_sizes(row), col_block_sizes(col)))
               CALL dlarnv(1, iseed, SIZE(block), block)
               CALL dbm_put_block(matrix, row, col, block)
               DEALLOCATE (block)
            END IF
         END DO
      END ASSOCIATE

      CALL timestop(handle)
   END SUBROUTINE fill_matrix

! **************************************************************************************************
!> \brief Assigns given elements to bins. Uses given element_sizes for load balancing.
!> \param bin_dist Distribution of elements to bins
!> \param nelements Number of elements
!> \param nbins Number of bins
!> \param element_sizes sizes of elements
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE generate_1d_dist(bin_dist, nelements, nbins, element_sizes)
      INTEGER, DIMENSION(:), INTENT(OUT), POINTER        :: bin_dist
      INTEGER, INTENT(IN)                                :: nelements, nbins
      INTEGER, DIMENSION(:), INTENT(IN)                  :: element_sizes

      INTEGER                                            :: bin, i
      INTEGER, DIMENSION(nbins)                          :: bin_counts

      CPASSERT(SIZE(element_sizes) == nelements)
      ALLOCATE (bin_dist(nelements))

      bin_counts(:) = [(0, bin=0, nbins - 1)]
      DO i = 1, nelements
         bin = MINLOC(bin_counts, dim=1) ! greedy algorithm
         bin_dist(i) = bin - 1
         bin_counts(bin) = bin_counts(bin) + element_sizes(i)
      END DO
   END SUBROUTINE generate_1d_dist

! **************************************************************************************************
!> \brief Generates a block_sizes by "randomly" selecting from size_mix.
!> \param block_sizes ...
!> \param size_sum ...
!> \param size_mix ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE generate_mixed_block_sizes(block_sizes, size_sum, size_mix)
      INTEGER, DIMENSION(:), INTENT(INOUT), POINTER      :: block_sizes
      INTEGER, INTENT(IN)                                :: size_sum
      INTEGER, DIMENSION(:), INTENT(IN)                  :: size_mix

      INTEGER                                            :: block_size, current_sum, ipass, nblocks, &
                                                            nsize_mix, selector
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: mixer

      CPASSERT(.NOT. ASSOCIATED(block_sizes))
      nsize_mix = SIZE(size_mix)/2
      ALLOCATE (mixer(3, nsize_mix))

      ! 1st pass to compute nblocks and allocate block_sizes, 2nd pass to fill block_sizes.
      DO ipass = 1, 2
         mixer(1, :) = size_mix(1:nsize_mix*2 - 1:2)
         mixer(2, :) = size_mix(2:nsize_mix*2:2)
         mixer(3, :) = 1
         selector = 1
         nblocks = 0
         current_sum = 0
         DO WHILE (current_sum < size_sum)
            nblocks = nblocks + 1
            block_size = MIN(mixer(2, selector), size_sum - current_sum)
            IF (ipass == 2) THEN
               block_sizes(nblocks) = block_size
            END IF
            current_sum = current_sum + block_size
            mixer(3, selector) = mixer(3, selector) + 1
            IF (mixer(3, selector) > mixer(1, selector)) THEN
               mixer(3, selector) = 1
               selector = MOD(selector, nsize_mix) + 1
            END IF
         END DO
         IF (ipass == 1) THEN
            ALLOCATE (block_sizes(nblocks))
         END IF
      END DO

      current_sum = SUM(block_sizes)
      CPASSERT(current_sum == size_sum)
   END SUBROUTINE generate_mixed_block_sizes

! **************************************************************************************************
!> \brief Generate a seed respecting the lapack constraints,
!>        - values between 0..4095 (2**12-1)
!>        - iseed(4) odd
!>        also try to avoid iseed that are zero.
!>        Have but with a unique 2D mapping (irow,icol), and a 'mini-seed' ival
!>
!> \param irow 1..nrow
!> \param nrow ...
!> \param icol 1..ncol
!> \param ncol ...
!> \param ival mini-seed
!> \return a lapack compatible seed
!> \author Patrick Seewald
! **************************************************************************************************
   FUNCTION generate_larnv_seed(irow, nrow, icol, ncol, ival) RESULT(iseed)

      INTEGER, INTENT(IN)                                :: irow, nrow, icol, ncol, ival
      INTEGER                                            :: iseed(4)

      INTEGER(KIND=int_8)                                :: map

      map = ((irow - 1 + icol*INT(nrow, int_8))*(1 + MODULO(ival, 2**16)))*2 + 1 + 0*ncol ! ncol used
      iseed(4) = INT(MODULO(map, 2_int_8**12)); map = map/2_int_8**12 ! keep odd
      iseed(3) = INT(MODULO(IEOR(map, 3541_int_8), 2_int_8**12)); map = map/2_int_8**12
      iseed(2) = INT(MODULO(IEOR(map, 1153_int_8), 2_int_8**12)); map = map/2_int_8**12
      iseed(1) = INT(MODULO(IEOR(map, 2029_int_8), 2_int_8**12)); map = map/2_int_8**12
   END FUNCTION generate_larnv_seed

END MODULE dbm_tests
