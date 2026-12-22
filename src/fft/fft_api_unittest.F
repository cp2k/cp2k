!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: BSD-3-Clause                                                          !
!--------------------------------------------------------------------------------------------------!
PROGRAM fft_api_unittest
   USE fft_api,                         ONLY: &
        FFT_LIBRARY_BACKEND_DEFAULT, FFT_LIBRARY_BACKEND_FFTW, FFT_LIBRARY_FFTW_MODE_ESTIMATE, &
        fft_1d_local, fft_1d_local_inplace, fft_2d_local, fft_2d_local_inplace, fft_3d_local, &
        fft_3d_local_inplace, fft_has_wisdom, fft_library_finalize, fft_library_init, &
        fft_register_1d_local, fft_register_1d_local_inplace, fft_register_2d_local, &
        fft_register_2d_local_inplace, fft_register_3d_local, fft_register_3d_local_inplace
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_world_finalize,&
                                              mp_world_init
   USE offload_api,                     ONLY: offload_get_device_count,&
                                              offload_set_chosen_device

   IMPLICIT NONE

   TYPE(mp_comm_type)                                  :: mp_comm
   INTEGER                                             :: errors, my_rank, status
   LOGICAL                                             :: has_wisdom

   CALL mp_world_init(mp_comm)
   my_rank = mp_comm%mepos
   IF (offload_get_device_count() > 0) THEN
      CALL offload_set_chosen_device(MOD(my_rank, offload_get_device_count()))
   END IF

   CALL fft_library_init(FFT_LIBRARY_BACKEND_DEFAULT, FFT_LIBRARY_FFTW_MODE_ESTIMATE, &
                         .TRUE., "", status)
   IF (status /= 0) ERROR STOP "FFT library initialization failed"

   errors = 0
   errors = errors + test_1d_c2c(15, 13, .TRUE., .TRUE.)
   errors = errors + test_1d_c2c(9, 11, .TRUE., .FALSE.)
   errors = errors + test_1d_c2c(10, 14, .FALSE., .TRUE.)
   errors = errors + test_1d_c2c(14, 13, .FALSE., .FALSE.)

   errors = errors + test_1d_c2c_inplace(15, 13, .TRUE.)
   errors = errors + test_1d_c2c_inplace(14, 13, .FALSE.)

   errors = errors + test_2d_c2c([10, 10], 10, .TRUE., .TRUE.)
   errors = errors + test_2d_c2c([8, 9], 10, .TRUE., .FALSE.)
   errors = errors + test_2d_c2c([7, 10], 11, .FALSE., .TRUE.)
   errors = errors + test_2d_c2c([6, 7], 10, .FALSE., .FALSE.)

   errors = errors + test_2d_c2c_inplace([8, 9], 10, .TRUE.)
   errors = errors + test_2d_c2c_inplace([7, 10], 11, .FALSE.)

   errors = errors + test_3d_c2c([8, 8, 8], .FALSE., .FALSE.)
   errors = errors + test_3d_c2c([7, 5, 3], .TRUE., .TRUE.)

   errors = errors + test_3d_c2c_inplace([8, 8, 8], .FALSE.)
   errors = errors + test_3d_c2c_inplace([7, 5, 3], .TRUE.)

   has_wisdom = fft_has_wisdom()
   CALL fft_library_finalize("")
   IF (has_wisdom) THEN
      errors = errors + test_mpi_wisdom_merge()
   ELSE IF (my_rank == 0) THEN
      WRITE (*, '(A)') "FFTW wisdom test skipped: the FFT backend in use cannot export FFTW wisdom"
   END IF
   CALL mp_world_finalize()

   IF (my_rank == 0) THEN
      IF (errors == 0) THEN
         WRITE (*, '(A)') "All Fortran FFT-API tests have passed :-)"
      ELSE
         WRITE (*, '(A,I0)') "Fortran FFT-API tests failed: ", errors
      END IF
   END IF
   IF (errors /= 0) ERROR STOP

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param fft_size ...
!> \param number_of_ffts ...
!> \param transpose_in ...
!> \param transpose_out ...
!> \return ...
! **************************************************************************************************
   INTEGER FUNCTION test_1d_c2c(fft_size, number_of_ffts, transpose_in, transpose_out)
      INTEGER, INTENT(IN)                                :: fft_size, number_of_ffts
      LOGICAL, INTENT(IN)                                :: transpose_in, transpose_out

      COMPLEX(KIND=dp), ALLOCATABLE                      :: input(:), output(:), reference(:)
      INTEGER                                            :: i, ld_in, ld_out
      REAL(KIND=dp)                                      :: max_error

      ld_in = MERGE(number_of_ffts, fft_size, transpose_in)
      ld_out = MERGE(number_of_ffts, fft_size, transpose_out)
      ALLOCATE (input(fft_size*number_of_ffts), output(fft_size*number_of_ffts), &
                reference(fft_size*number_of_ffts))
      DO i = 1, SIZE(input)
         input(i) = CMPLX(SIN(0.1_dp*i), COS(0.07_dp*i), KIND=dp)
      END DO
      reference(:) = input(:)

      CALL fft_register_1d_local(.TRUE., fft_size, number_of_ffts, transpose_in, transpose_out, &
                                 ld_in, ld_out, input, output)
      CALL fft_1d_local(.TRUE., fft_size, number_of_ffts, transpose_in, transpose_out, &
                        ld_in, ld_out, input, output)
      CALL fft_register_1d_local(.FALSE., fft_size, number_of_ffts, transpose_out, transpose_in, &
                                 ld_out, ld_in, output, input)
      CALL fft_1d_local(.FALSE., fft_size, number_of_ffts, transpose_out, transpose_in, &
                        ld_out, ld_in, output, input)

      max_error = MAXVAL(ABS(input - REAL(fft_size, KIND=dp)*reference))
      test_1d_c2c = 0
      IF (max_error > 1.0E-8_dp) THEN
         IF (my_rank == 0) WRITE (*, '(A,F12.3,A,2I4,2L2)') &
            "1D C2C roundtrip error ", max_error, " size/batch ", fft_size, number_of_ffts, &
            transpose_in, transpose_out
         test_1d_c2c = 1
      END IF
      DEALLOCATE (input, output, reference)
   END FUNCTION test_1d_c2c

! **************************************************************************************************
!> \brief ...
!> \param fft_size ...
!> \param number_of_ffts ...
!> \param transpose ...
!> \return ...
! **************************************************************************************************
   INTEGER FUNCTION test_1d_c2c_inplace(fft_size, number_of_ffts, transpose)
      INTEGER, INTENT(IN)                                :: fft_size, number_of_ffts
      LOGICAL, INTENT(IN)                                :: transpose

      COMPLEX(KIND=dp), ALLOCATABLE                      :: grid(:), reference(:)
      INTEGER                                            :: i, ld
      REAL(KIND=dp)                                      :: max_error

      ld = MERGE(number_of_ffts, fft_size, transpose)
      ALLOCATE (grid(fft_size*number_of_ffts), reference(fft_size*number_of_ffts))
      DO i = 1, SIZE(grid)
         grid(i) = CMPLX(SIN(0.11_dp*i), COS(0.05_dp*i), KIND=dp)
      END DO
      reference(:) = grid(:)
      CALL fft_register_1d_local_inplace(.TRUE., fft_size, number_of_ffts, transpose, ld, grid)
      CALL fft_1d_local_inplace(.TRUE., fft_size, number_of_ffts, transpose, ld, grid)
      CALL fft_register_1d_local_inplace(.FALSE., fft_size, number_of_ffts, transpose, ld, grid)
      CALL fft_1d_local_inplace(.FALSE., fft_size, number_of_ffts, transpose, ld, grid)

      max_error = MAXVAL(ABS(grid - REAL(fft_size, KIND=dp)*reference))
      test_1d_c2c_inplace = 0
      IF (max_error > 1.0E-8_dp) THEN
         IF (my_rank == 0) WRITE (*, '(A,F12.3,A,2I4,L2)') &
            "1D C2C inplace roundtrip error ", max_error, " size/batch ", fft_size, &
            number_of_ffts, transpose
         test_1d_c2c_inplace = 1
      END IF
      DEALLOCATE (grid, reference)
   END FUNCTION test_1d_c2c_inplace

! **************************************************************************************************
!> \brief ...
!> \param fft_size ...
!> \param number_of_ffts ...
!> \param transpose_in ...
!> \param transpose_out ...
!> \return ...
! **************************************************************************************************
   INTEGER FUNCTION test_2d_c2c(fft_size, number_of_ffts, transpose_in, transpose_out)
      INTEGER, DIMENSION(2), INTENT(IN)                  :: fft_size
      INTEGER, INTENT(IN)                                :: number_of_ffts
      LOGICAL, INTENT(IN)                                :: transpose_in, transpose_out

      COMPLEX(KIND=dp), ALLOCATABLE                      :: input(:), output(:), reference(:)
      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: max_error

      ALLOCATE (input(PRODUCT(fft_size)*number_of_ffts), &
                output(PRODUCT(fft_size)*number_of_ffts), &
                reference(PRODUCT(fft_size)*number_of_ffts))
      DO i = 1, SIZE(input)
         input(i) = CMPLX(SIN(0.09_dp*i), COS(0.04_dp*i), KIND=dp)
      END DO
      reference(:) = input(:)

      CALL fft_register_2d_local(.TRUE., fft_size, number_of_ffts, transpose_in, transpose_out, &
                                 input, output)
      CALL fft_2d_local(.TRUE., fft_size, number_of_ffts, transpose_in, transpose_out, input, output)
      CALL fft_register_2d_local(.FALSE., fft_size, number_of_ffts, transpose_out, transpose_in, &
                                 output, input)
      CALL fft_2d_local(.FALSE., fft_size, number_of_ffts, transpose_out, transpose_in, output, input)

      max_error = MAXVAL(ABS(input - REAL(PRODUCT(fft_size), KIND=dp)*reference))
      test_2d_c2c = 0
      IF (max_error > 1.0E-8_dp) THEN
         IF (my_rank == 0) WRITE (*, '(A,F12.3,A,3I4,2L2)') &
            "2D C2C roundtrip error ", max_error, " size/batch ", fft_size, number_of_ffts, &
            transpose_in, transpose_out
         test_2d_c2c = 1
      END IF
      DEALLOCATE (input, output, reference)
   END FUNCTION test_2d_c2c

! **************************************************************************************************
!> \brief ...
!> \param fft_size ...
!> \param number_of_ffts ...
!> \param transpose ...
!> \return ...
! **************************************************************************************************
   INTEGER FUNCTION test_2d_c2c_inplace(fft_size, number_of_ffts, transpose)
      INTEGER, DIMENSION(2), INTENT(IN)                  :: fft_size
      INTEGER, INTENT(IN)                                :: number_of_ffts
      LOGICAL, INTENT(IN)                                :: transpose

      COMPLEX(KIND=dp), ALLOCATABLE                      :: grid(:), reference(:)
      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: max_error

      ALLOCATE (grid(PRODUCT(fft_size)*number_of_ffts), &
                reference(PRODUCT(fft_size)*number_of_ffts))
      DO i = 1, SIZE(grid)
         grid(i) = CMPLX(SIN(0.08_dp*i), COS(0.03_dp*i), KIND=dp)
      END DO
      reference(:) = grid(:)
      CALL fft_register_2d_local_inplace(.TRUE., fft_size, number_of_ffts, transpose, grid)
      CALL fft_2d_local_inplace(.TRUE., fft_size, number_of_ffts, transpose, grid)
      CALL fft_register_2d_local_inplace(.FALSE., fft_size, number_of_ffts, transpose, grid)
      CALL fft_2d_local_inplace(.FALSE., fft_size, number_of_ffts, transpose, grid)

      max_error = MAXVAL(ABS(grid - REAL(PRODUCT(fft_size), KIND=dp)*reference))
      test_2d_c2c_inplace = 0
      IF (max_error > 1.0E-8_dp) THEN
         IF (my_rank == 0) WRITE (*, '(A,F12.3,A,3I4,L2)') &
            "2D C2C inplace roundtrip error ", max_error, " size/batch ", fft_size, &
            number_of_ffts, transpose
         test_2d_c2c_inplace = 1
      END IF
      DEALLOCATE (grid, reference)
   END FUNCTION test_2d_c2c_inplace

! **************************************************************************************************
!> \brief ...
!> \param fft_size ...
!> \param transpose_in ...
!> \param transpose_out ...
!> \return ...
! **************************************************************************************************
   INTEGER FUNCTION test_3d_c2c(fft_size, transpose_in, transpose_out)
      INTEGER, DIMENSION(3), INTENT(IN)                  :: fft_size
      LOGICAL, INTENT(IN)                                :: transpose_in, transpose_out

      COMPLEX(KIND=dp), ALLOCATABLE                      :: input(:), output(:), reference(:)
      INTEGER                                            :: i, number_of_ffts
      REAL(KIND=dp)                                      :: max_error

      number_of_ffts = PRODUCT(fft_size)
      ALLOCATE (input(PRODUCT(fft_size)*number_of_ffts), &
                output(PRODUCT(fft_size)*number_of_ffts), &
                reference(PRODUCT(fft_size)*number_of_ffts))
      DO i = 1, SIZE(input)
         input(i) = CMPLX(SIN(0.07_dp*i), COS(0.02_dp*i), KIND=dp)
      END DO
      reference(:) = input(:)

      CALL fft_register_3d_local(.TRUE., fft_size, number_of_ffts, transpose_in, transpose_out, &
                                 input, output)
      CALL fft_3d_local(.TRUE., fft_size, number_of_ffts, transpose_in, transpose_out, input, output)
      CALL fft_register_3d_local(.FALSE., fft_size, number_of_ffts, transpose_out, transpose_in, &
                                 output, input)
      CALL fft_3d_local(.FALSE., fft_size, number_of_ffts, transpose_out, transpose_in, output, input)

      max_error = MAXVAL(ABS(input - REAL(PRODUCT(fft_size), KIND=dp)*reference))
      test_3d_c2c = 0
      IF (max_error > 1.0E-8_dp) THEN
         IF (my_rank == 0) WRITE (*, '(A,F12.3,A,4I4,2L2)') &
            "3D C2C roundtrip error ", max_error, " size/batch ", fft_size, number_of_ffts, &
            transpose_in, transpose_out
         test_3d_c2c = 1
      END IF
      DEALLOCATE (input, output, reference)
   END FUNCTION test_3d_c2c

! **************************************************************************************************
!> \brief ...
!> \param fft_size ...
!> \param transpose ...
!> \return ...
! **************************************************************************************************
   INTEGER FUNCTION test_3d_c2c_inplace(fft_size, transpose)
      INTEGER, DIMENSION(3), INTENT(IN)                  :: fft_size
      LOGICAL, INTENT(IN)                                :: transpose

      COMPLEX(KIND=dp), ALLOCATABLE                      :: grid(:), reference(:)
      INTEGER                                            :: i, number_of_ffts
      REAL(KIND=dp)                                      :: max_error

      number_of_ffts = PRODUCT(fft_size)
      ALLOCATE (grid(PRODUCT(fft_size)*number_of_ffts), &
                reference(PRODUCT(fft_size)*number_of_ffts))
      DO i = 1, SIZE(grid)
         grid(i) = CMPLX(SIN(0.06_dp*i), COS(0.015_dp*i), KIND=dp)
      END DO
      reference(:) = grid(:)
      CALL fft_register_3d_local_inplace(.TRUE., fft_size, number_of_ffts, transpose, grid)
      CALL fft_3d_local_inplace(.TRUE., fft_size, number_of_ffts, transpose, grid)
      CALL fft_register_3d_local_inplace(.FALSE., fft_size, number_of_ffts, transpose, grid)
      CALL fft_3d_local_inplace(.FALSE., fft_size, number_of_ffts, transpose, grid)

      max_error = MAXVAL(ABS(grid - REAL(PRODUCT(fft_size), KIND=dp)*reference))
      test_3d_c2c_inplace = 0
      IF (max_error > 1.0E-8_dp) THEN
         IF (my_rank == 0) WRITE (*, '(A,F12.3,A,4I4,L2)') &
            "3D C2C inplace roundtrip error ", max_error, " size/batch ", fft_size, &
            number_of_ffts, transpose
         test_3d_c2c_inplace = 1
      END IF
      DEALLOCATE (grid, reference)
   END FUNCTION test_3d_c2c_inplace

! **************************************************************************************************
!> \brief Run a single local 3D C2C FFT to populate FFTW wisdom.
!> \param fft_size Dimensions of the 3D FFT grid.
! **************************************************************************************************
   SUBROUTINE run_3d_c2c_for_wisdom(fft_size)
      INTEGER, DIMENSION(3), INTENT(IN)                  :: fft_size

      COMPLEX(KIND=dp), ALLOCATABLE                      :: input(:), output(:)
      INTEGER                                            :: i, n_elem

      n_elem = PRODUCT(fft_size)
      ALLOCATE (input(n_elem), output(n_elem))
      DO i = 1, n_elem
         input(i) = CMPLX(SIN(0.05_dp*i), COS(0.03_dp*i), KIND=dp)
      END DO
      CALL fft_3d_local(.TRUE., fft_size, 1, .FALSE., .FALSE., input, output)
      DEALLOCATE (input, output)
   END SUBROUTINE run_3d_c2c_for_wisdom

! **************************************************************************************************
!> \brief Read all non-empty trimmed lines from an ASCII wisdom file.
!> \param filename Path to the wisdom file.
!> \param lines Allocatable array receiving trimmed non-empty lines.
!> \param nlines Number of lines read.
! **************************************************************************************************
   SUBROUTINE read_wisdom_lines(filename, lines, nlines)
      CHARACTER(LEN=*), INTENT(IN)                       :: filename
      CHARACTER(LEN=512), ALLOCATABLE, INTENT(OUT)       :: lines(:)
      INTEGER, INTENT(OUT)                               :: nlines

      CHARACTER(LEN=512)                                 :: line_buf
      INTEGER                                            :: idx, ios, unit_nr
      LOGICAL                                            :: file_exists

      nlines = 0
      INQUIRE (FILE=filename, EXIST=file_exists)
      IF (.NOT. file_exists) THEN
         ALLOCATE (lines(0))
         RETURN
      END IF

      OPEN (NEWUNIT=unit_nr, FILE=filename, STATUS="OLD", ACTION="READ", IOSTAT=ios)
      IF (ios /= 0) THEN
         ALLOCATE (lines(0))
         RETURN
      END IF

      DO
         READ (unit_nr, '(A)', IOSTAT=ios) line_buf
         IF (ios /= 0) EXIT
         IF (LEN_TRIM(line_buf) > 0) nlines = nlines + 1
      END DO

      ALLOCATE (lines(nlines))
      REWIND (unit_nr)
      idx = 0
      DO
         READ (unit_nr, '(A)', IOSTAT=ios) line_buf
         IF (ios /= 0) EXIT
         IF (LEN_TRIM(line_buf) > 0) THEN
            idx = idx + 1
            lines(idx) = TRIM(line_buf)
         END IF
      END DO
      CLOSE (unit_nr)
   END SUBROUTINE read_wisdom_lines

! **************************************************************************************************
!> \brief Delete a temporary wisdom file if it exists.
!> \param filename Path to the file to remove.
! **************************************************************************************************
   SUBROUTINE delete_if_exists(filename)
      CHARACTER(LEN=*), INTENT(IN)                       :: filename

      INTEGER                                            :: ios, unit_nr
      LOGICAL                                            :: file_exists

      INQUIRE (FILE=filename, EXIST=file_exists)
      IF (.NOT. file_exists) RETURN
      OPEN (NEWUNIT=unit_nr, FILE=filename, STATUS="OLD", IOSTAT=ios)
      IF (ios == 0) CLOSE (unit_nr, STATUS="DELETE")
   END SUBROUTINE delete_if_exists

! **************************************************************************************************
!> \brief Test that finalizing with MPI wisdom merges wisdom across all ranks.
!> \return Number of errors encountered (0 on success).
! **************************************************************************************************
   INTEGER FUNCTION test_mpi_wisdom_merge()
      CHARACTER(LEN=*), PARAMETER :: file_merged = "fft_api_test_wisdom_merged.dat", &
         file_r0 = "fft_api_test_wisdom_r0.dat", file_r1 = "fft_api_test_wisdom_r1.dat"
      INTEGER, DIMENSION(3), PARAMETER                   :: dims_r0 = [11, 13, 17], &
                                                            dims_r1 = [15, 19, 23]

      CHARACTER(LEN=512), ALLOCATABLE                    :: lines_merged(:), lines_r0(:), lines_r1(:)
      INTEGER                                            :: err, i, init_status, j, n0, n1, n_merged
      LOGICAL                                            :: differs, found
      TYPE(mp_comm_type)                                 :: comm_self

      err = 0
      CALL comm_self%from_split(mp_comm, mp_comm%mepos)

      ! Phase 1: rank 0 reference wisdom for [11, 13, 17]
      CALL fft_library_init(FFT_LIBRARY_BACKEND_FFTW, FFT_LIBRARY_FFTW_MODE_ESTIMATE, &
                            .TRUE., "", init_status)
      IF (init_status /= 0) err = err + 1
      IF (my_rank == 0) CALL run_3d_c2c_for_wisdom(dims_r0)
      IF (my_rank == 0) THEN
         CALL fft_library_finalize(file_r0, mpi_comm=comm_self)
      ELSE
         CALL fft_library_finalize("")
      END IF
      CALL mp_comm%sync()

      ! Phase 2: rank 1 reference wisdom for [15, 19, 23]
      IF (mp_comm%num_pe >= 2) THEN
         CALL fft_library_init(FFT_LIBRARY_BACKEND_FFTW, FFT_LIBRARY_FFTW_MODE_ESTIMATE, &
                               .TRUE., "", init_status)
         IF (init_status /= 0) err = err + 1
         IF (my_rank == 1) CALL run_3d_c2c_for_wisdom(dims_r1)
         IF (my_rank == 1) THEN
            CALL fft_library_finalize(file_r1, mpi_comm=comm_self)
         ELSE
            CALL fft_library_finalize("")
         END IF
         CALL mp_comm%sync()
      END IF

      ! Phase 3: merged export across all ranks in mp_comm
      CALL fft_library_init(FFT_LIBRARY_BACKEND_FFTW, FFT_LIBRARY_FFTW_MODE_ESTIMATE, &
                            .TRUE., "", init_status)
      IF (init_status /= 0) err = err + 1
      IF (my_rank == 0) CALL run_3d_c2c_for_wisdom(dims_r0)
      IF (mp_comm%num_pe >= 2 .AND. my_rank == 1) CALL run_3d_c2c_for_wisdom(dims_r1)
      CALL fft_library_finalize(file_merged, mpi_comm=mp_comm)
      CALL mp_comm%sync()

      ! Phase 4: rank 0 checks merged ASCII wisdom contains lines from rank 0 and rank 1
      IF (my_rank == 0) THEN
         CALL read_wisdom_lines(file_r0, lines_r0, n0)
         CALL read_wisdom_lines(file_merged, lines_merged, n_merged)
         IF (n0 <= 0 .OR. n_merged <= 0) THEN
            WRITE (*, '(A,2I6)') "Empty FFTW wisdom file(s): ", n0, n_merged
            err = err + 1
         END IF
         DO i = 1, n0
            found = .FALSE.
            DO j = 1, n_merged
               IF (TRIM(lines_r0(i)) == TRIM(lines_merged(j))) THEN
                  found = .TRUE.
                  EXIT
               END IF
            END DO
            IF (.NOT. found) THEN
               WRITE (*, '(A,A)') "Missing rank-0 wisdom line: ", TRIM(lines_r0(i))
               err = err + 1
            END IF
         END DO

         IF (mp_comm%num_pe >= 2) THEN
            CALL read_wisdom_lines(file_r1, lines_r1, n1)
            IF (n1 <= 0) THEN
               WRITE (*, '(A,I6)') "Empty rank-1 FFTW wisdom file: ", n1
               err = err + 1
            END IF
            differs = .FALSE.
            DO i = 1, n1
               found = .FALSE.
               DO j = 1, n0
                  IF (TRIM(lines_r1(i)) == TRIM(lines_r0(j))) THEN
                     found = .TRUE.
                     EXIT
                  END IF
               END DO
               IF (.NOT. found) THEN
                  differs = .TRUE.
                  EXIT
               END IF
            END DO
            IF (.NOT. differs) THEN
               WRITE (*, '(A)') "Rank-1 wisdom does not differ from rank-0 wisdom"
               err = err + 1
            END IF
            DO i = 1, n1
               found = .FALSE.
               DO j = 1, n_merged
                  IF (TRIM(lines_r1(i)) == TRIM(lines_merged(j))) THEN
                     found = .TRUE.
                     EXIT
                  END IF
               END DO
               IF (.NOT. found) THEN
                  WRITE (*, '(A,A)') "Missing rank-1 wisdom line: ", TRIM(lines_r1(i))
                  err = err + 1
               END IF
            END DO
         END IF
      END IF
      CALL mp_comm%bcast(err, 0)

      ! Phase 5: re-import merged wisdom on all ranks and clean up
      CALL fft_library_init(FFT_LIBRARY_BACKEND_FFTW, FFT_LIBRARY_FFTW_MODE_ESTIMATE, &
                            .TRUE., file_merged, init_status)
      IF (init_status /= 0) err = err + 1
      CALL fft_library_finalize("")
      CALL mp_comm%sync()
      IF (my_rank == 0) THEN
         CALL delete_if_exists(file_r0)
         IF (mp_comm%num_pe >= 2) CALL delete_if_exists(file_r1)
         CALL delete_if_exists(file_merged)
      END IF
      CALL mp_comm%sync()
      CALL comm_self%free()

      test_mpi_wisdom_merge = err
   END FUNCTION test_mpi_wisdom_merge

END PROGRAM fft_api_unittest
