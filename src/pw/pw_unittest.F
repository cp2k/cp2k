!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM pw_unittest
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE fft_api,                         ONLY: FFT_LIBRARY_BACKEND_DEFAULT,&
                                              FFT_LIBRARY_FFTW_MODE_ESTIMATE
   USE fft_tools,                       ONLY: finalize_fft,&
                                              init_fft
   USE kinds,                           ONLY: dp
   USE libcp2k,                         ONLY: cp2k_finalize,&
                                              cp2k_init
   USE mathconstants,                   ONLY: fourpi,&
                                              pi
   USE message_passing,                 ONLY: mp_comm_self,&
                                              mp_comm_type,&
                                              mp_comm_world,&
                                              mp_para_env_type
   USE mt_util,                         ONLY: slab_kernel_strain
   USE offload_api,                     ONLY: offload_get_device_count,&
                                              offload_set_chosen_device
   USE pw_copy_all,                     ONLY: pw_copy_match
   USE pw_grid_types,                   ONLY: FULLSPACE,&
                                              HALFSPACE,&
                                              pw_grid_type
   USE pw_grids,                        ONLY: pw_grid_create,&
                                              pw_grid_map_global_point,&
                                              pw_grid_release
   USE pw_methods,                      ONLY: do_accurate_sum,&
                                              do_standard_sum,&
                                              pw_integral_a2b,&
                                              pw_integral_ab,&
                                              pw_real_fourier_aliases,&
                                              pw_transfer
   USE pw_poisson_methods,              ONLY: pw_poisson_rebuild,&
                                              pw_poisson_set,&
                                              pw_poisson_solve
   USE pw_poisson_types,                ONLY: pw_poisson_analytic,&
                                              pw_poisson_mt,&
                                              pw_poisson_type
   USE pw_pool_types,                   ONLY: pw_pool_create
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_c3d_rs_type,&
                                              pw_r1d_gs_type,&
                                              pw_r3d_rs_type
   USE realspace_grid_cube,             ONLY: cube_to_pw,&
                                              cube_values_format
   USE rs_methods,                      ONLY: sanitize_xtnt_1d

   IMPLICIT NONE

   INTEGER                                            :: mode
   REAL(dp)                                           :: max_error
   TYPE(cp_logger_type), POINTER                      :: logger
   TYPE(mp_para_env_type), POINTER                     :: para_env

   CALL cp2k_init()
   logger => cp_get_default_logger()
   para_env => logger%para_env
   CALL check_cube_values()
   DO mode = 0, 8
      CALL check_copy(mode)
   END DO
   CALL check_grid_mapping()
   max_error = 0.0_dp
   CALL check_real_fourier_aliases()
   CALL check_real_fft(mp_comm_self)
   CALL check_real_fft(para_env)
   CALL check_pw_integral_and_poisson()
   CALL check_pw_products()
   CALL check_mt2d_kernel()
   CALL check_slab_kernels_of_poisson_solvers()
   CALL check_sanitize_xtnt_1d()
   PRINT '(A,ES16.7)', 'PW integral and slab kernel maximum scaled error: ', max_error
   CALL cp2k_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Compare real transforms with the complex FFT, including non-Hermitian inputs.
!> \param comm ...
! **************************************************************************************************
   SUBROUTINE check_real_fft(comm)
      CLASS(mp_comm_type), INTENT(IN)                    :: comm

      INTEGER                                            :: i, span, status
      REAL(dp)                                           :: cell(3, 3)
      TYPE(pw_c1d_gs_type)                               :: coefficients, reference
      TYPE(pw_c3d_rs_type)                               :: complex_grid
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: real_grid

      IF (offload_get_device_count() > 0) CALL offload_set_chosen_device(MOD(para_env%mepos, offload_get_device_count()))
      CALL init_fft(FFT_LIBRARY_BACKEND_DEFAULT, alltoall=.FALSE., pool_limit=4, wisdom_file="", &
                    plan_style=FFT_LIBRARY_FFTW_MODE_ESTIMATE, status=status)
      IF (status /= 0) ERROR STOP "FFT library initialization failed"
      cell = 0.0_dp
      DO i = 1, 3
         cell(i, i) = 6.0_dp
      END DO
      NULLIFY (grid)
      DO span = FULLSPACE, HALFSPACE, -1
         CALL pw_grid_create(grid, comm, cell, grid_span=span, npts=[6, 8, 4], &
                             odd=span == HALFSPACE, fft_usage=.TRUE.)
         CALL coefficients%create(grid)
         CALL reference%create(grid)
         CALL real_grid%create(grid)
         CALL complex_grid%create(grid)
         DO i = 1, SIZE(coefficients%array)
            coefficients%array(i) = CMPLX(i, -1, dp)/SIZE(coefficients%array)
         END DO
         CALL pw_transfer(coefficients, complex_grid)
         CALL pw_transfer(coefficients, real_grid)
         IF (.NOT. ALL(ABS(real_grid%array - REAL(complex_grid%array, dp)) < 1.e-11_dp)) ERROR STOP "Inverse real FFT"
         complex_grid%array = CMPLX(real_grid%array, 0.0_dp, dp)
         CALL pw_transfer(complex_grid, reference)
         CALL pw_transfer(real_grid, coefficients)
         IF (.NOT. ALL(ABS(coefficients%array - reference%array) < 1.e-11_dp)) ERROR STOP "Forward real FFT"
         CALL complex_grid%release()
         CALL real_grid%release()
         CALL reference%release()
         CALL coefficients%release()
         CALL pw_grid_release(grid)
      END DO
#if (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP)) && !defined(__NO_OFFLOAD_FFT)
      cell(1, 2) = 0.75_dp
      cell(3, 1) = -0.5_dp
      CALL check_pw_derivatives(cell, [6, 8, 4], .FALSE.)
      CALL check_pw_derivatives(cell, [5, 7, 9], .TRUE.)
#endif
      CALL finalize_fft("")
   END SUBROUTINE check_real_fft

#if (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP)) && !defined(__NO_OFFLOAD_FFT)
! **************************************************************************************************
!> \brief Compare fused derivatives with explicit multiplication by iG on a skew cell.
!> \param cell ...
!> \param npts ...
!> \param odd ...
! **************************************************************************************************
   SUBROUTINE check_pw_derivatives(cell, npts, odd)
      USE fft_gpu, ONLY: fft_gpu_pw_derivatives
      USE mathconstants, ONLY: gaussi
      REAL(dp), INTENT(IN)                               :: cell(3, 3)
      INTEGER, INTENT(IN)                                :: npts(3)
      LOGICAL, INTENT(IN)                                :: odd

      INTEGER                                            :: d, i
      TYPE(pw_c1d_gs_type)                               :: div, rho, tmp
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: fields(3), reference

      NULLIFY (grid)
      CALL pw_grid_create(grid, mp_comm_self, cell, grid_span=FULLSPACE, npts=npts, odd=odd, fft_usage=.TRUE.)
      CALL rho%create(grid)
      CALL div%create(grid)
      CALL tmp%create(grid)
      CALL reference%create(grid)
      DO d = 1, 3
         CALL fields(d)%create(grid)
      END DO
      DO i = 1, SIZE(rho%array)
         rho%array(i) = CMPLX(SIN(REAL(i, dp)), COS(REAL(3*i, dp)), dp)/SIZE(rho%array)
      END DO
      IF (.NOT. fft_gpu_pw_derivatives(rho, fields, .FALSE.)) ERROR STOP "Missing GPU gradient"
      div%array = 0.0_dp
      DO d = 1, 3
         tmp%array = gaussi*(rho%array*grid%g(d, :))
         CALL pw_transfer(tmp, reference)
         IF (.NOT. ALL(ABS(reference%array - fields(d)%array) < 1.e-11_dp)) ERROR STOP "GPU gradient"
         CALL pw_transfer(fields(d), tmp)
         div%array = div%array + gaussi*(tmp%array*grid%g(d, :))
      END DO
      CALL pw_transfer(div, reference)
      IF (.NOT. fft_gpu_pw_derivatives(tmp, fields, .TRUE.)) ERROR STOP "Missing GPU divergence"
      IF (.NOT. ALL(ABS(reference%array - fields(1)%array) < 1.e-11_dp)) ERROR STOP "GPU divergence"
      DO d = 1, 3
         CALL fields(d)%release()
      END DO
      CALL reference%release()
      CALL tmp%release()
      CALL div%release()
      CALL rho%release()
      CALL pw_grid_release(grid)
   END SUBROUTINE check_pw_derivatives
#endif

! **************************************************************************************************
!> \brief Preserve independent reflection symmetry on even real-grid Fourier boundaries.
! **************************************************************************************************
   SUBROUTINE check_real_fourier_aliases()
      COMPLEX(dp)                                        :: phase
      INTEGER                                            :: alias, axis, ig, nalias
      LOGICAL                                            :: boundary(3)
      REAL(dp)                                           :: cell(3, 3), point(3), vectors(3, 8)
      TYPE(mp_comm_type)                                 :: comm
      TYPE(pw_grid_type), POINTER                        :: grid

      CALL comm%set_handle(mp_comm_world%get_handle())
      cell = 0.0_dp
      DO axis = 1, 3
         cell(axis, axis) = 6.0_dp
      END DO
      NULLIFY (grid)
      CALL pw_grid_create(grid, comm, cell, grid_span=FULLSPACE, npts=[6, 6, 6], odd=.FALSE., fft_usage=.FALSE.)
      point = MATMUL(grid%dh, REAL([1, 2, -1], dp))
      DO ig = 1, SIZE(grid%g, 2)
         CALL pw_real_fourier_aliases(grid, ig, vectors, nalias)
         boundary = ABS(grid%g_hat(:, ig)) == 3
         IF (nalias /= 2**COUNT(boundary)) ERROR STOP "Missing real Fourier boundary aliases."
         phase = 0.0_dp
         DO alias = 1, nalias
            phase = phase + EXP(CMPLX(0.0_dp, DOT_PRODUCT(vectors(:, alias), point), dp))/REAL(nalias, dp)
         END DO
         IF (ABS(phase - EXP(CMPLX(0.0_dp, DOT_PRODUCT(grid%g(:, ig), point), dp))) > 3.e-14_dp) THEN
            ERROR STOP "Fourier boundary aliases changed the native grid phase."
         END IF
         IF (boundary(1) .AND. boundary(2)) THEN
            IF (ABS(SUM(vectors(1, :nalias)*vectors(2, :nalias))/REAL(nalias, dp)) > 3.e-14_dp) THEN
               ERROR STOP "A mixed odd kernel survived independent Nyquist reflection."
            END IF
         END IF
      END DO
      CALL pw_grid_release(grid)
   END SUBROUTINE check_real_fourier_aliases

! **************************************************************************************************
!> \brief Check cube precision and read data with variable field widths and line wrapping.
! **************************************************************************************************
   SUBROUTINE check_cube_values()
      CHARACTER(LEN=*), PARAMETER :: fixture = "pw_unittest_free_format.cube"
      INTEGER, PARAMETER                                 :: n = 5

      INTEGER                                            :: first, i, j, unit_nr
      REAL(KIND=dp)                                      :: cell(3, 3), reference(n**3)
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: pw

      reference = [(REAL(i, dp), i=1, SIZE(reference))]
      reference(:2) = [-3.33004E-101_dp, -1.32487E-103_dp]
      IF (para_env%is_source()) THEN
         CALL open_file(fixture, unit_nr, file_status="REPLACE", file_action="WRITE")
         WRITE (unit_nr, '(A)') "pw_unittest", "", "0 0 0 0", "5 1 0 0", "5 0 1 0", "5 0 0 1"
         WRITE (unit_nr, cube_values_format) reference(:2)
         WRITE (unit_nr, '(A)') ""
         WRITE (unit_nr, '(A,*(I0,A1))') "3.0D0 ", (i, ACHAR(9), i=4, SIZE(reference))
         CALL close_file(unit_nr)
      END IF
      CALL para_env%sync()

      NULLIFY (grid)
      cell = 0.0_dp
      DO i = 1, 3
         cell(i, i) = REAL(n, dp)
      END DO
      CALL pw_grid_create(grid, para_env, cell, npts=[n, n, n], fft_usage=.FALSE.)
      CALL pw%create(grid)
      CALL cube_to_pw(pw, fixture, 1.0_dp, para_env%num_pe > 1, silent=.TRUE.)
      DO i = grid%bounds_local(1, 1), grid%bounds_local(2, 1)
         DO j = grid%bounds_local(1, 2), grid%bounds_local(2, 2)
            first = ((i - grid%bounds(1, 1))*n + j - grid%bounds(1, 2))*n + 1
            IF (.NOT. ALL(ABS(pw%array(i, j, :)/reference(first:first + n - 1) - 1.0_dp) <= 4*EPSILON(1.0_dp))) THEN
               ERROR STOP "Incorrect cube values."
            END IF
         END DO
      END DO
      CALL pw%release()
      CALL pw_grid_release(grid)
      IF (para_env%is_source()) THEN
         CALL open_file(fixture, unit_nr, file_status="OLD")
         CALL close_file(unit_nr, file_status="DELETE")
      END IF
   END SUBROUTINE check_cube_values

! **************************************************************************************************
!> \brief Compare identical, permuted, redistributed, partial and empty PW grids.
!> \param mode Layout variant; mode two changes only one rank's ordering.
!> \author Thomas D. Kuehne (tkuehne@cp2k.org)
! **************************************************************************************************
   SUBROUTINE check_copy(mode)
      INTEGER, INTENT(IN)                                :: mode

      COMPLEX(dp), PARAMETER :: untouched = (-999.0_dp, 17.0_dp)

      COMPLEX(dp)                                        :: expected
      INTEGER                                            :: dimensions(1), i, j, nsource, ntarget, &
                                                            owner, rank
      TYPE(pw_c1d_gs_type)                               :: destination, source
      TYPE(pw_grid_type), TARGET                         :: source_grid, target_grid

      rank = para_env%mepos
      nsource = 7
      IF (mode == 6 .OR. (mode >= 7 .AND. rank == 0)) nsource = 0
      owner = rank
      IF (mode == 3 .OR. mode == 8) owner = MOD(rank + 1, para_env%num_pe)
      ntarget = nsource
      IF (mode == 4) ntarget = nsource - 1
      IF (mode == 5) ntarget = nsource + 1
      IF (mode == 8) ntarget = MERGE(0, 7, owner == 0)
      ALLOCATE (source_grid%g_hat(3, nsource), target_grid%g_hat(3, ntarget))
      ALLOCATE (source%array(nsource), destination%array(ntarget))
      source%pw_grid => source_grid
      destination%pw_grid => target_grid
      dimensions = [para_env%num_pe]
      CALL source_grid%para%group%create(para_env, 1, dimensions)
      target_grid%para%group = source_grid%para%group
      source_grid%ngpts_cut_local = nsource
      target_grid%ngpts_cut_local = ntarget
      DO i = 1, nsource
         source_grid%g_hat(:, i) = [i, rank, 0]
         source%array(i) = CMPLX(i + 11*rank, -i - 3*rank, dp)
      END DO
      DO i = 1, ntarget
         j = i
         IF (mode == 1 .OR. (mode == 2 .AND. rank == 0)) j = ntarget + 1 - i
         target_grid%g_hat(:, i) = [j, owner, 0]
      END DO
      destination%array(:) = untouched
      CALL pw_copy_match(source, destination)
      DO i = 1, ntarget
         j = target_grid%g_hat(1, i)
         expected = CMPLX(j + 11*owner, -j - 3*owner, dp)
         IF (mode == 5 .AND. j > nsource) expected = untouched
         IF (ABS(destination%array(i) - expected) > 1.e-14_dp) ERROR STOP 'Incorrect PW copy'
      END DO
      DEALLOCATE (source%array, destination%array)
      CALL source_grid%para%group%free()
   END SUBROUTINE check_copy

! **************************************************************************************************
!> \brief Verify the global-to-local PW grid point mapping is a bijection onto local grid points.
! **************************************************************************************************
   SUBROUTINE check_grid_mapping()
      INTEGER                                            :: i, mypcol, myprow, npcols, nprows
      INTEGER, DIMENSION(2, 3)                           :: custom_bounds
      REAL(dp)                                           :: cell(3, 3)
      TYPE(mp_comm_type)                                 :: comm
      TYPE(pw_grid_type), POINTER                        :: grid, grid_custom

      CALL comm%set_handle(mp_comm_world%get_handle())
      cell = 0.0_dp
      DO i = 1, 3
         cell(i, i) = 6.0_dp
      END DO

      NULLIFY (grid)
      CALL pw_grid_create(grid, comm, cell, grid_span=FULLSPACE, npts=[6, 7, 5], odd=.TRUE., &
                          fft_usage=.FALSE.)
      CALL check_mapping(grid)

      ! Repeat with an explicit, non-get_limit product distribution to exercise
      ! bounds_local layouts that the default get_limit split would not produce.
      nprows = grid%para%group%num_pe_cart(1)
      npcols = grid%para%group%num_pe_cart(2)
      myprow = grid%para%group%mepos_cart(1)
      mypcol = grid%para%group%mepos_cart(2)
      custom_bounds = grid%bounds
      custom_bounds(:, 1) = custom_limit(grid%npts(1), nprows, myprow) + grid%bounds(1, 1) - 1
      custom_bounds(:, 2) = custom_limit(grid%npts(2), npcols, mypcol) + grid%bounds(1, 2) - 1

      NULLIFY (grid_custom)
      CALL pw_grid_create(grid_custom, comm, cell, grid_span=FULLSPACE, npts=[6, 7, 5], odd=.TRUE., &
                          fft_usage=.FALSE., bounds_local=custom_bounds)
      CALL check_mapping(grid_custom)

      CALL pw_grid_release(grid)
      CALL pw_grid_release(grid_custom)
   END SUBROUTINE check_grid_mapping

! **************************************************************************************************
!> \brief Partition 1..n into nparts contiguous ranges, giving the extra points to
!>        the last parts (different from get_limit) to build a non-default bounds_local.
!> \param n ...
!> \param nparts ...
!> \param part ...
!> \return ...
! **************************************************************************************************
   FUNCTION custom_limit(n, nparts, part) RESULT(lim)
      INTEGER, INTENT(IN)                                :: n, nparts, part
      INTEGER, DIMENSION(2)                              :: lim

      INTEGER                                            :: base, extra

      base = n/nparts
      extra = MOD(n, nparts)
      lim(1) = part*base + MAX(0, part - (nparts - extra)) + 1
      lim(2) = (part + 1)*base + MAX(0, part + 1 - (nparts - extra))
   END FUNCTION custom_limit

! **************************************************************************************************
!> \brief Verify pw_grid_map_global_point is a bijection onto the local grid points of grid.
!> \param grid ...
! **************************************************************************************************
   SUBROUTINE check_mapping(grid)
      TYPE(pw_grid_type), POINTER                        :: grid

      INTEGER                                            :: count, i, i_loc, j, j_loc, k, k_loc, &
                                                            local_index, nlocal, nx, nxy, ny, &
                                                            owner, rank, rem
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: seen
      INTEGER, DIMENSION(2, 3)                           :: bo

      rank = para_env%mepos
      bo = grid%bounds_local
      nx = bo(2, 1) - bo(1, 1) + 1
      ny = bo(2, 2) - bo(1, 2) + 1
      nlocal = grid%ngpts_local
      ALLOCATE (seen(nlocal))
      seen = 0
      count = 0
      nxy = nx*ny
      DO k = grid%bounds(1, 3), grid%bounds(2, 3)
         DO j = grid%bounds(1, 2), grid%bounds(2, 2)
            DO i = grid%bounds(1, 1), grid%bounds(2, 1)
               CALL pw_grid_map_global_point(grid, i, j, k, owner, local_index)
               IF (owner /= rank) CYCLE
               IF (local_index < 1 .OR. local_index > nlocal) THEN
                  ERROR STOP 'pw_grid_map_global_point: local index out of range'
               END IF
               seen(local_index) = seen(local_index) + 1
               count = count + 1
               rem = local_index - 1
               k_loc = rem/nxy
               rem = MOD(rem, nxy)
               j_loc = rem/nx
               i_loc = MOD(rem, nx)
               IF (bo(1, 1) + i_loc /= i .OR. bo(1, 2) + j_loc /= j .OR. &
                   bo(1, 3) + k_loc /= k) THEN
                  ERROR STOP 'pw_grid_map_global_point: reconstructed point mismatch'
               END IF
            END DO
         END DO
      END DO
      IF (count /= nlocal) ERROR STOP 'pw_grid_map_global_point: wrong local point count'
      IF (ANY(seen /= 1)) ERROR STOP 'pw_grid_map_global_point: local index is not a bijection'
      DEALLOCATE (seen)
   END SUBROUTINE check_mapping

! **************************************************************************************************
!> \brief Check PW multiplicity and volume normalization, and auxiliary-density Poisson routes.
! **************************************************************************************************
   SUBROUTINE check_pw_integral_and_poisson()
      REAL(dp), PARAMETER :: step = 5.e-4_dp, &
         strain_steps(4) = [step, -step, 2.0_dp*step, -2.0_dp*step]

      COMPLEX(dp)                                        :: a_mode, b_mode
      INTEGER                                            :: axis, ig, sign_step, span, sumtype, test
      REAL(dp) :: cell(3, 3), derivative, energy, energy_dv, energy_v, energy_v_dv, expected, &
         expected_real, kernel, reference, shifted_g(3), strain_energy(4), stress(3, 3), &
         stress_dv(3, 3), stress_only(3, 3), stress_v(3, 3), stress_v_dv(3, 3)
      TYPE(mp_comm_type)                                 :: comm
      TYPE(pw_c1d_gs_type)                               :: a, b, gradient(3), gradient_v_dv(3), &
                                                            potential, potential_v_dv
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_poisson_type)                              :: poisson
      TYPE(pw_r1d_gs_type)                               :: a_real, b_real

      CALL comm%set_handle(mp_comm_world%get_handle())
      ! Nonunit volume and an appreciable truncation factor exp(-pi).
      cell = 0.0_dp
      DO axis = 1, 3
         cell(axis, axis) = 7.0_dp**(1.0_dp/3.0_dp)
      END DO
      a_mode = CMPLX(0.4_dp, -0.2_dp, dp)
      b_mode = CMPLX(-0.7_dp, 0.9_dp, dp)
      NULLIFY (grid)
      DO span = FULLSPACE, HALFSPACE, -1
         ! Reciprocal inputs and outputs need no FFT. The production grid still
         ! supplies the distributed G0 ownership and half/full-space mappings.
         CALL pw_grid_create(grid, comm, cell, grid_span=span, npts=[5, 5, 5], odd=.TRUE., fft_usage=.FALSE.)
         CALL a%create(grid)
         CALL b%create(grid)
         CALL a_real%create(grid)
         CALL b_real%create(grid)
         CALL potential%create(grid)
         CALL potential_v_dv%create(grid)
         DO axis = 1, 3
            CALL gradient(axis)%create(grid)
            CALL gradient_v_dv(axis)%create(grid)
         END DO
         ALLOCATE (poisson%pw_pools(1))
         CALL pw_pool_create(poisson%pw_pools(1)%pool, grid)
         poisson%pw_level = 1
         poisson%parameters%solver = pw_poisson_mt
         poisson%parameters%periodic = [1, 1, 0]
         poisson%parameters%mt_alpha = 1.0_dp
         CALL pw_poisson_set(poisson, cell_hmat=cell, use_level=1)
         DO test = 1, 2
            ! Constant G0 only and G0 plus a Hermitian mode pair.
            a%array = 0.0_dp
            b%array = 0.0_dp
            expected = 0.0_dp
            expected_real = 0.0_dp
            reference = 0.0_dp
            IF (grid%have_g0) THEN
               a%array(1) = 2.0_dp
               b%array(1) = 3.0_dp
            END IF
            expected = 6.0_dp
            expected_real = 6.0_dp
            reference = 6.0_dp*mt2d_kernel_reference([0.0_dp, 0.0_dp, 0.0_dp], 3, cell(3, 3))
            IF (test /= 1) THEN
               DO ig = 1, grid%ngpts_cut_local
                  IF (ANY(grid%g_hat(2:3, ig) /= 0)) CYCLE
                  IF (grid%g_hat(1, ig) == 1) THEN
                     a%array(ig) = a_mode
                     b%array(ig) = b_mode
                  ELSE IF (grid%g_hat(1, ig) == -1) THEN
                     a%array(ig) = CONJG(a_mode)
                     b%array(ig) = CONJG(b_mode)
                  END IF
               END DO
               expected = expected + 2.0_dp*REAL(CONJG(a_mode)*b_mode, dp)
               expected_real = expected_real + 2.0_dp*REAL(a_mode, dp)*REAL(b_mode, dp)
               kernel = mt2d_kernel_reference([2.0_dp*pi/cell(1, 1), 0.0_dp, 0.0_dp], 3, cell(3, 3))
               reference = reference + 2.0_dp*REAL(CONJG(a_mode)*b_mode, dp)*kernel
            END IF
            a_real%array = REAL(a%array, dp)
            b_real%array = REAL(b%array, dp)
            ! G0 must have weight one, the mode pair weight two, and both must
            ! receive V=7 for an integral. just_sum retains the unscaled oracle.
            DO sumtype = do_accurate_sum, do_standard_sum
               CALL check_error(pw_integral_ab(a, b, sumtype=sumtype), 7.0_dp*expected, 3.e-14_dp)
               CALL check_error(pw_integral_ab(a, b, sumtype=sumtype, just_sum=.TRUE.), expected, 3.e-14_dp)
               CALL check_error(pw_integral_ab(a_real, b_real, sumtype=sumtype), 7.0_dp*expected_real, 3.e-14_dp)
               CALL check_error(pw_integral_ab(a_real, b_real, sumtype=sumtype, just_sum=.TRUE.), &
                                expected_real, 3.e-14_dp)
               CALL check_error(pw_integral_ab(a, b_real, sumtype=sumtype), 7.0_dp*expected_real, 3.e-14_dp)
               CALL check_error(pw_integral_ab(a_real, b, sumtype=sumtype), 7.0_dp*expected_real, 3.e-14_dp)
            END DO
            CALL pw_poisson_solve(poisson, a, energy, h_stress=stress, aux_density=b)
            CALL pw_poisson_solve(poisson, a, energy_dv, dvhartree=gradient, h_stress=stress_dv, aux_density=b)
            CALL pw_poisson_solve(poisson, a, energy_v, potential, h_stress=stress_v, aux_density=b)
            CALL pw_poisson_solve(poisson, a, energy_v_dv, potential_v_dv, dvhartree=gradient_v_dv, &
                                  h_stress=stress_v_dv, aux_density=b)
            CALL pw_poisson_solve(poisson, a, h_stress=stress_only, aux_density=b)
            CALL check_error(energy, 0.5_dp*7.0_dp*reference, 3.e-13_dp)
            CALL check_error(energy_dv, energy, 3.e-13_dp)
            CALL check_error(energy_v, energy, 3.e-13_dp)
            CALL check_error(energy_v_dv, energy, 3.e-13_dp)
            CALL check_error(MAXVAL(ABS(stress_dv - stress)), 0.0_dp, 3.e-11_dp)
            CALL check_error(MAXVAL(ABS(stress_v - stress)), 0.0_dp, 3.e-11_dp)
            CALL check_error(MAXVAL(ABS(stress_v_dv - stress)), 0.0_dp, 3.e-11_dp)
            CALL check_error(MAXVAL(ABS(stress_only - stress)), 0.0_dp, 3.e-11_dp)
            IF (test == 2) THEN
               ! Fixed Fourier charges Q=V*rho give E(epsilon)=V/2/(1+epsilon)
               ! times the strained kernel sum. This absolute production-virial
               ! oracle includes both G0/volume and the nonzero-mode kernel term.
               DO sign_step = 1, 4
                  shifted_g = [2.0_dp*pi/cell(1, 1)/(1.0_dp + strain_steps(sign_step)), 0.0_dp, 0.0_dp]
                  reference = 6.0_dp*mt2d_kernel_reference([0.0_dp, 0.0_dp, 0.0_dp], 3, cell(3, 3)) &
                              + 2.0_dp*REAL(CONJG(a_mode)*b_mode, dp)*mt2d_kernel_reference(shifted_g, 3, cell(3, 3))
                  strain_energy(sign_step) = 0.5_dp*7.0_dp*reference/(1.0_dp + strain_steps(sign_step))
               END DO
               derivative = (8.0_dp*(strain_energy(1) - strain_energy(2)) &
                             - strain_energy(3) + strain_energy(4))/(12.0_dp*step)
               CALL check_error(stress(1, 1) + derivative, 0.0_dp, 3.e-9_dp)
            END IF
            DO ig = 1, grid%ngpts_cut_local
               kernel = mt2d_kernel_reference(grid%g(:, ig), 3, cell(3, 3))
               CALL check_error(ABS(potential%array(ig) - kernel*a%array(ig)), 0.0_dp, 3.e-13_dp)
               CALL check_error(ABS(potential_v_dv%array(ig) - kernel*a%array(ig)), 0.0_dp, 3.e-13_dp)
               DO axis = 1, 3
                  CALL check_error(ABS(gradient(axis)%array(ig) &
                                       - CMPLX(0.0_dp, grid%g(axis, ig), dp)*kernel*a%array(ig)), 0.0_dp, 3.e-13_dp)
                  CALL check_error(ABS(gradient_v_dv(axis)%array(ig) &
                                       - CMPLX(0.0_dp, grid%g(axis, ig), dp)*kernel*a%array(ig)), 0.0_dp, 3.e-13_dp)
               END DO
            END DO
         END DO
         CALL poisson%release()
         CALL a%release()
         CALL b%release()
         CALL a_real%release()
         CALL b_real%release()
         CALL potential%release()
         CALL potential_v_dv%release()
         DO axis = 1, 3
            CALL gradient(axis)%release()
            CALL gradient_v_dv(axis)%release()
         END DO
         CALL pw_grid_release(grid)
      END DO
   END SUBROUTINE check_pw_integral_and_poisson

! **************************************************************************************************
!> \brief Check both products across many blocks and a partially filled last block.
! **************************************************************************************************
   SUBROUTINE check_pw_products()
      INTEGER, PARAMETER                                 :: n = 33

      INTEGER                                            :: axis
      REAL(dp)                                           :: cell(3, 3), expected
      TYPE(mp_comm_type)                                 :: comm
      TYPE(pw_c1d_gs_type)                               :: a, b
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r1d_gs_type)                               :: r

      CALL comm%set_handle(mp_comm_world%get_handle())
      cell = 0.0_dp
      DO axis = 1, 3
         cell(axis, axis) = 2.0_dp*pi
      END DO
      NULLIFY (grid)
      CALL pw_grid_create(grid, comm, cell, grid_span=FULLSPACE, npts=[n, n, n], odd=.TRUE., fft_usage=.FALSE.)
      CALL a%create(grid)
      CALL b%create(grid)
      CALL r%create(grid)
      a%array = CMPLX(1.0_dp, 2.0_dp, dp)
      b%array = CMPLX(-1.0_dp, 3.0_dp, dp)
      r%array = 5.0_dp
      ! G is an integer triplet. Its mean squared length over the cube is (n**2 - 1)/4.
      expected = 5.0_dp*n**3*(2.0_dp*pi)**3
      CALL check_error(pw_integral_ab(a, b), expected, 3.e-14_dp)
      CALL check_error(pw_integral_a2b(a, b), expected*(n**2 - 1)/4, 3.e-14_dp)
      CALL check_error(pw_integral_a2b(r, b), -expected*(n**2 - 1)/4, 3.e-14_dp)
      CALL r%release()
      CALL a%release()
      CALL b%release()
      CALL pw_grid_release(grid)
   END SUBROUTINE check_pw_products

! **************************************************************************************************
!> \brief Compare the MT2D kernel and in-plane virial with independent strained-cell energies.
! **************************************************************************************************
   SUBROUTINE check_mt2d_kernel()
      REAL(dp), PARAMETER :: step = 3.e-4_dp, shifts(4) = [step, -step, 2.0_dp*step, -2.0_dp*step]

      INTEGER                                            :: alpha, beta, ip, iz, jp, miller(3), &
                                                            mode, modes(3, 5), sign_step
      REAL(dp)                                           :: derivative, g(3), h_inv(3, 3), &
                                                            lengths(3), shifted_g(3), &
                                                            shifted_kernel(4), strain(3, 3)

      ! Rotate the Cartesian vacuum axis, with a shear within the periodic plane.
      DO iz = 1, 3
         ip = MOD(iz, 3) + 1
         jp = MOD(iz + 1, 3) + 1
         lengths = [9.0_dp, 13.0_dp, 17.0_dp]
         h_inv = 0.0_dp
         DO alpha = 1, 3
            h_inv(alpha, alpha) = 1.0_dp/lengths(alpha)
         END DO
         h_inv(ip, jp) = -1.4_dp/(lengths(ip)*lengths(jp))
         modes = 0
         ! G=0, both odd and even normal-only modes, and several modes with
         ! appreciable exponential truncation reject the periodic K**2 formula.
         modes(iz, 2:3) = [1, 2]
         modes(ip, 4) = 1
         modes(:, 5) = [1, 2, 1]
         DO mode = 1, SIZE(modes, 2)
            miller = modes(:, mode)
            g = 2.0_dp*pi*MATMUL(TRANSPOSE(h_inv), REAL(miller, dp))
            CALL slab_kernel_strain(g, iz, lengths(iz), mt2d_kernel_reference(g, iz, lengths(iz)), strain)
            CALL check_error(MAXVAL(ABS(strain(iz, :))), 0.0_dp, 0.0_dp)
            CALL check_error(MAXVAL(ABS(strain(:, iz))), 0.0_dp, 0.0_dp)
            IF (mode <= 3) CALL check_error(MAXVAL(ABS(strain)), 0.0_dp, 0.0_dp)
            DO alpha = 1, 3
               IF (alpha == iz) CYCLE
               DO beta = 1, 3
                  IF (beta == iz) CYCLE
                  DO sign_step = 1, 4
                     ! g'=(I+epsilon_ab)^(-T) g, evaluated independently of dK.
                     shifted_g = g
                     IF (alpha == beta) THEN
                        shifted_g(beta) = g(beta)/(1.0_dp + shifts(sign_step))
                     ELSE
                        shifted_g(beta) = g(beta) - shifts(sign_step)*g(alpha)
                     END IF
                     shifted_kernel(sign_step) = mt2d_kernel_reference(shifted_g, iz, lengths(iz))
                  END DO
                  derivative = (8.0_dp*(shifted_kernel(1) - shifted_kernel(2)) &
                                - shifted_kernel(3) + shifted_kernel(4))/(12.0_dp*step)
                  CALL check_error(strain(alpha, beta), derivative, 3.e-9_dp)
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE check_mt2d_kernel

! **************************************************************************************************
!> \brief Compare the Coulomb kernels of a slab in the Poisson solvers MT and ANALYTIC with the
!>        reference for every G /= 0, with the slab normal along x, y and z. For G normal to the slab,
!>        a rounding error in the in-plane length of G shows up here.
! **************************************************************************************************
   SUBROUTINE check_slab_kernels_of_poisson_solvers()
      INTEGER, PARAMETER :: solvers(2) = [pw_poisson_mt, pw_poisson_analytic]
      REAL(dp), PARAMETER :: lengths(3) = [1.7_dp, 2.3_dp, 1.9_dp]

      INTEGER                                            :: axis, i_solver, ig, iz
      REAL(dp)                                           :: cell(3, 3), kernel
      TYPE(mp_comm_type)                                 :: comm
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_poisson_type)                              :: poisson

      CALL comm%set_handle(mp_comm_world%get_handle())
      cell = 0.0_dp
      DO axis = 1, 3
         cell(axis, axis) = lengths(axis)
      END DO
      NULLIFY (grid)
      CALL pw_grid_create(grid, comm, cell, grid_span=FULLSPACE, npts=[9, 9, 9], odd=.TRUE., fft_usage=.FALSE.)
      DO i_solver = 1, SIZE(solvers)
         DO iz = 1, 3
            ALLOCATE (poisson%pw_pools(1))
            CALL pw_pool_create(poisson%pw_pools(1)%pool, grid)
            poisson%pw_level = 1
            poisson%parameters%solver = solvers(i_solver)
            poisson%parameters%periodic = 1
            poisson%parameters%periodic(iz) = 0
            poisson%parameters%mt_alpha = 1.0_dp
            CALL pw_poisson_set(poisson, cell_hmat=cell, use_level=1)
            CALL pw_poisson_rebuild(poisson)
            DO ig = grid%first_gne0, grid%ngpts_cut_local
               kernel = mt2d_kernel_reference(grid%g(:, ig), iz, lengths(iz))
               CALL check_error(ABS(poisson%green_fft%influence_fn%array(ig) - kernel), 0.0_dp, 3.e-13_dp)
            END DO
            CALL poisson%release()
         END DO
      END DO
      CALL pw_grid_release(grid)
   END SUBROUTINE check_slab_kernels_of_poisson_solvers

! **************************************************************************************************
!> \brief Evaluate the original MT2D influence kernel independently of its strain derivative.
!> \param g ...
!> \param iz ...
!> \param slab_size ...
!> \return ...
! **************************************************************************************************
   FUNCTION mt2d_kernel_reference(g, iz, slab_size) RESULT(kernel)
      REAL(dp), INTENT(IN)                               :: g(3)
      INTEGER, INTENT(IN)                                :: iz
      REAL(dp), INTENT(IN)                               :: slab_size
      REAL(dp)                                           :: kernel

      REAL(dp)                                           :: g2, g_parallel(3), radius

      g2 = SUM(g**2)
      IF (g2 == 0.0_dp) THEN
         kernel = pi*slab_size**2/2.0_dp
      ELSE
         g_parallel = g
         g_parallel(iz) = 0.0_dp
         radius = slab_size/2.0_dp
         kernel = fourpi/g2 - fourpi/g2*COS(g(iz)*radius)*EXP(-NORM2(g_parallel)*radius)
      END IF
   END FUNCTION mt2d_kernel_reference

! **************************************************************************************************
!> \brief Require the scaled error to be finite and within the supplied tolerance.
!> \param value ...
!> \param reference ...
!> \param tolerance ...
! **************************************************************************************************
   SUBROUTINE check_error(value, reference, tolerance)
      REAL(dp), INTENT(IN)                               :: value, reference, tolerance

      REAL(dp)                                           :: error

      error = ABS(value - reference)/MAX(1.0_dp, ABS(reference))
      max_error = MAX(max_error, error)
      IF (.NOT. (error <= tolerance)) THEN
         PRINT *, 'Coulomb check: value, reference, error, tolerance:', value, reference, error, tolerance
         ERROR STOP 'PW integral or MT2D kernel check failed'
      END IF
   END SUBROUTINE check_error

! **************************************************************************************************
!> \brief Check 1D cell-bound extent sanitization and clamping at 1-ULP and outside boundaries.
! **************************************************************************************************
   SUBROUTINE check_sanitize_xtnt_1d()
      LOGICAL                                            :: forb_lb, forb_ub
      REAL(dp)                                           :: lb, ub, ulp

      ulp = EPSILON(1.0_dp)

      ! Within 100*EPSILON tolerance: accepted and clamped into [0.0, 15.0]
      lb = -2.0_dp*ulp
      ub = 15.0_dp*(1.0_dp + 2.0_dp*ulp)
      CALL sanitize_xtnt_1d(0.0_dp, 15.0_dp, lb, ub, forb_lb, forb_ub)
      IF (forb_lb .OR. forb_ub .OR. lb /= 0.0_dp .OR. ub /= 15.0_dp) THEN
         ERROR STOP 'sanitize_xtnt_1d failed 1-ULP clamping check'
      END IF

      ! Strictly interior extents pass through unchanged
      lb = 1.25_dp
      ub = 12.75_dp
      CALL sanitize_xtnt_1d(0.0_dp, 15.0_dp, lb, ub, forb_lb, forb_ub)
      IF (forb_lb .OR. forb_ub .OR. lb /= 1.25_dp .OR. ub /= 12.75_dp) THEN
         ERROR STOP 'sanitize_xtnt_1d altered interior extents'
      END IF

      ! Genuinely out-of-bounds extents still trigger rejection
      lb = -1.0E-6_dp
      ub = 15.0_dp + 1.0E-6_dp
      CALL sanitize_xtnt_1d(0.0_dp, 15.0_dp, lb, ub, forb_lb, forb_ub)
      IF (.NOT. forb_lb .OR. .NOT. forb_ub) THEN
         ERROR STOP 'sanitize_xtnt_1d failed to reject out-of-bounds extents'
      END IF

      ! Non-zero cell bounds containing negative coordinates: [-5.0, 12.0]
      lb = -5.0_dp - 2.0_dp*12.0_dp*ulp
      ub = 12.0_dp + 2.0_dp*12.0_dp*ulp
      CALL sanitize_xtnt_1d(-5.0_dp, 12.0_dp, lb, ub, forb_lb, forb_ub)
      IF (forb_lb .OR. forb_ub .OR. lb /= -5.0_dp .OR. ub /= 12.0_dp) THEN
         ERROR STOP 'sanitize_xtnt_1d failed 1-ULP clamping check on negative cell bounds'
      END IF

      lb = -2.5_dp
      ub = 7.25_dp
      CALL sanitize_xtnt_1d(-5.0_dp, 12.0_dp, lb, ub, forb_lb, forb_ub)
      IF (forb_lb .OR. forb_ub .OR. lb /= -2.5_dp .OR. ub /= 7.25_dp) THEN
         ERROR STOP 'sanitize_xtnt_1d altered interior extents on negative cell bounds'
      END IF

      lb = -5.0_dp - 1.0E-6_dp
      ub = 12.0_dp + 1.0E-6_dp
      CALL sanitize_xtnt_1d(-5.0_dp, 12.0_dp, lb, ub, forb_lb, forb_ub)
      IF (.NOT. forb_lb .OR. .NOT. forb_ub) THEN
         ERROR STOP 'sanitize_xtnt_1d failed to reject out-of-bounds extents on negative cell bounds'
      END IF
   END SUBROUTINE check_sanitize_xtnt_1d

END PROGRAM pw_unittest
