!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM ri_rs_dlp_gpu_unittest
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE libcp2k,                         ONLY: cp2k_finalize,&
                                              cp2k_init
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_comm_world
   USE orbital_pointers,                ONLY: init_orbital_pointers
   USE ri_rs_dlp_gpu,                   ONLY: &
        compute_cube, dlp_budget, dlp_gpu_type, finish_derivatives, finish_fit, finish_worker, &
        integrate_block, prepare_derivatives, prepare_fit, queue_potential, register_atom, &
        start_worker
   USE ri_rs_kp_types,                  ONLY: ao_image_type,&
                                              grid_blocks_type,&
                                              quadrature_block_values_type,&
                                              radial_interpolation_type

   IMPLICIT NONE
   REAL(dp) :: reference(1, 1, 2), mixed(1, 1, 2)
   INTEGER :: accepted, sharing, i
   REAL(dp), ALLOCATABLE :: large(:, :, :)
   INTEGER(int_8) :: bytes
   REAL(dp) :: cpu_force(3, 3), mixed_force(3, 3)

   CALL cp2k_init()
   bytes = dlp_budget(mp_comm_world, sharing)
   WRITE (*, '(A,I0,A,I0)') 'Ranks sharing the device: ', sharing, ', budget in bytes: ', bytes
   CALL init_orbital_pointers(1)
   CALL integrate(0_int_8, reference, accepted)
   IF (accepted /= 0) ERROR STOP "An empty budget must disable offload"
   ! One row, point and block need 40 bytes plus 16 bytes per cached image.
   CALL integrate(128_int_8 + 56_int_8, mixed, accepted)
   IF (sharing > 0 .AND. accepted /= 2) ERROR STOP "Expected one GPU image per block"
   IF (.NOT. ALL(ABS(mixed - reference) <= 0.0_dp)) ERROR STOP "Incorrect mixed quadrature"
   ! Cross the CUDA/HIP gridDim.y limit in a single flush.
   IF (sharing > 0) THEN
      ALLOCATE (large(1, 1, 65536))
      CALL integrate(16777216_int_8, large, accepted)
      IF (accepted /= 2*SIZE(large)) ERROR STOP "Incomplete image batch"
      IF (.NOT. ALL(ABS(large(1, 1, :) - [(3.0_dp*REAL(i, dp), i=1, SIZE(large))]) <= 0.0_dp)) ERROR STOP "Split image batch"
      DEALLOCATE (large)
   END IF
   CALL derivatives(0_int_8, cpu_force, accepted)
   IF (accepted /= 0) ERROR STOP "Zero budget must use the host"
   CALL derivatives(131072_int_8, mixed_force, accepted)
   IF (sharing > 0 .AND. accepted /= 1) ERROR STOP "Expected a mixed derivative calculation"
   IF (.NOT. ALL(ABS(cpu_force - mixed_force) <= 1.0e-12_dp)) ERROR STOP "Incorrect mixed derivatives"
   CALL sparse_derivatives(0_int_8, .FALSE.)
   IF (sharing > 0) CALL sparse_derivatives(131072_int_8, .TRUE.)
   CALL cp2k_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Accumulate two blocks with the same cached potential and different fields.
!> \param budget Available device memory in bytes.
!> \param integral Integral of each image.
!> \param queued Total number of images handled by the device.
! **************************************************************************************************
   SUBROUTINE integrate(budget, integral, queued)
      INTEGER(int_8), INTENT(IN)                         :: budget
      REAL(dp), INTENT(OUT)                              :: integral(:, :, :)
      INTEGER, INTENT(OUT)                               :: queued

      INTEGER                                            :: i, j
      INTEGER, TARGET                                    :: point(1)
      REAL(dp)                                           :: field(1, 1)
      TYPE(ao_image_type)                                :: images(0)
      TYPE(dlp_gpu_type)                                 :: ao, batch
      TYPE(grid_blocks_type), TARGET                     :: blocks
      TYPE(quadrature_block_values_type), TARGET         :: cache, empty

      blocks%nblocks = 1
      ALLOCATE (blocks%first(2), blocks%indices(1))
      blocks%first(:) = [1, 2]
      blocks%indices(:) = [1]
      cache%n_slots = SIZE(integral, 3)
      ALLOCATE (cache%values(1, 1, cache%n_slots), cache%point_bound(1, cache%n_slots))
      cache%values(1, 1, :) = [(REAL(i, dp), i=1, cache%n_slots)]
      cache%point_bound = 3.0_dp
      point = 1
      integral = 0.0_dp
      queued = 0
      CALL prepare_fit(batch, ao, blocks, images, cache, empty, point, integral, 1, 1, 0.0_dp, 1.0_dp, &
                       MAX(128_int_8, budget/2), budget)
      IF (queue_potential(batch, 0, 1, 1, point, point, 1)) ERROR STOP "Invalid slot"
      DO j = 1, 2
         field = REAL(j, dp)
         DO i = 1, cache%n_slots
            IF (queue_potential(batch, i, i, 1, point, point, 2 - j)) THEN
               queued = queued + 1
            ELSE
               integral(1, 1, i) = integral(1, 1, i) + field(1, 1)*cache%values(1, 1, i)
            END IF
         END DO
         CALL integrate_block(batch, field, field)
      END DO
      CALL finish_fit(batch, integral)
   END SUBROUTINE integrate

! **************************************************************************************************
!> \brief Check device, low-budget and untabulated derivatives. Only the first worker fits.
!>        At x=1, phi=1/2, dphi/dx=-log(2). The constant RI table gives U=2B.
!> \param budget Bytes available to the first worker.
!> \param terms Summed forces at the AO centre, RI centre and interpolation point.
!> \param handled Number of cubes completed on the device.
! **************************************************************************************************
   SUBROUTINE derivatives(budget, terms, handled)
      INTEGER(int_8), INTENT(IN)                         :: budget
      REAL(dp), INTENT(OUT)                              :: terms(3, 3)
      INTEGER, INTENT(OUT)                               :: handled

      INTEGER                                            :: i, rows(1, 1)
      INTEGER(int_8)                                     :: budgets(5)
      LOGICAL                                            :: gpu
      REAL(dp)                                           :: expected(3, 3), force(3, 3), &
                                                            origin(3, 1), point(3, 1), u
      REAL(dp), TARGET                                   :: ao(1), b(1), grad(3, 1)
      TYPE(dlp_gpu_type)                                 :: coeff, worker
      TYPE(gto_basis_set_type)                           :: basis
      TYPE(radial_interpolation_type), TARGET            :: aux

      basis%nset = 1
      basis%nsgf = 1
      ALLOCATE (basis%nshell(1), basis%npgf(1), basis%lmax(1), basis%l(1, 1), &
                basis%first_sgf(1, 1), basis%last_sgf(1, 1), basis%zet(1, 1), basis%sphi(1, 1))
      basis%nshell = 1
      basis%npgf = 1
      basis%lmax = 0
      basis%l = 0
      basis%first_sgf = 1
      basis%last_sgf = 1
      basis%zet = LOG(2.0_dp)
      basis%sphi = 1.0_dp
      ALLOCATE (aux%short_abscissae(0:1), aux%short_moments(0:6, 0:1, 1, 1), aux%coefficients(1, 1))
      aux%short_abscissae(:) = [0.0_dp, 16.0_dp]
      aux%short_moments = 0.0_dp
      aux%short_moments(0, :, 1, 1) = 2.0_dp
      aux%coefficients = 1.0_dp
      ao = 2.0_dp
      grad(:, 1) = [0.25_dp, 0.0_dp, 0.0_dp]
      origin = 0.0_dp
      point(:, 1) = [1.0_dp, 0.0_dp, 0.0_dp]
      rows = 0
      terms = 0.0_dp
      handled = 0
      ! The middle budgets fail before upload, during upload and during worker allocation.
      budgets(:) = [budget, 1_int_8, 64_int_8, 1024_int_8, budget]
      DO i = 1, SIZE(budgets)
         IF (i == SIZE(budgets)) DEALLOCATE (aux%short_moments, aux%short_abscissae)
         b = REAL(i + 2, dp)
         CALL prepare_derivatives(coeff, budgets(i), 1, 1, 512, 2, &
                                  2.0_dp, 0.0_dp, ao, grad, b)
         CALL register_atom(coeff, basis, basis, aux, 2.0_dp, 2.0_dp, 0.0_dp, 1, 1, origin, rows, origin, rows)
         CALL start_worker(worker, coeff, gpu)
         IF (compute_cube(worker, 3.0_dp*point, 3.0_dp*point(:, 1), 0.0_dp)) ERROR STOP "Empty AO image"
         IF (.NOT. compute_cube(worker, point, point(:, 1), 0.0_dp)) ERROR STOP "Missing AO image"
         CALL finish_worker(worker, force)
         IF (gpu) handled = handled + 1
         u = 2.0_dp*b(1)
         IF (i == SIZE(budgets)) u = b(1)*(pi/LOG(2.0_dp))**1.5_dp*ERF(SQRT(LOG(2.0_dp)))
         expected = 0.0_dp
         expected(1, 2) = -4.0_dp*LOG(2.0_dp)*u
         expected(1, 3) = 0.25_dp*u
         expected(1, 1) = -SUM(expected(1, 2:3))
         IF (.NOT. ALL(ABS(force - expected) <= 1.0e-12_dp)) ERROR STOP "Incorrect analytic force"
         CALL finish_derivatives(coeff)
         terms = terms + force
      END DO
      DEALLOCATE (basis%nshell, basis%npgf, basis%lmax, basis%l, basis%first_sgf, basis%last_sgf, basis%zet, basis%sphi)
   END SUBROUTINE derivatives

! **************************************************************************************************
!> \brief Two contracted s functions on sparse rows. Check the tabulated origin, near and far
!>        screened Coulomb potentials against the error function, then the exact screening boundary.
!> \param budget Device memory in bytes.
!> \param offload Expected execution backend.
! **************************************************************************************************
   SUBROUTINE sparse_derivatives(budget, offload)
      INTEGER(int_8), INTENT(IN)                         :: budget
      LOGICAL, INTENT(IN)                                :: offload

      REAL(dp), PARAMETER                                :: alpha = LOG(2.0_dp), &
                                                            cutoff(2) = [0.0_dp, 1.0_dp]

      INTEGER                                            :: ao_rows(3, 2), i, j, ri_rows(3, 3)
      LOGICAL                                            :: gpu
      REAL(dp)                                           :: ao_centers(3, 2), expected(3, 8), &
                                                            force(3, 8), moment(3), point(3, 1), &
                                                            ri_centers(3, 3), u
      REAL(dp), TARGET                                   :: ao(6), b(3), grad(3, 6)
      TYPE(dlp_gpu_type)                                 :: coeff, worker
      TYPE(gto_basis_set_type)                           :: basis, ri
      TYPE(radial_interpolation_type), TARGET            :: aux

      basis%nset = 1
      basis%nsgf = 2
      ALLOCATE (basis%nshell(1), basis%npgf(1), basis%lmax(1), basis%l(2, 1), &
                basis%first_sgf(2, 1), basis%last_sgf(2, 1), basis%zet(3, 1), basis%sphi(3, 2))
      basis%nshell = 2
      basis%npgf = 3
      basis%lmax = 0
      basis%l = 0
      basis%first_sgf(:, 1) = [1, 2]
      basis%last_sgf(:, 1) = [1, 2]
      basis%zet(:, 1) = [alpha, 2.0_dp*alpha, alpha]
      basis%sphi(:, 1) = [1.0_dp, 0.5_dp, 0.5_dp]
      basis%sphi(:, 2) = [1.0_dp, -1.0_dp, 0.0_dp]
      ri%nset = 1
      ALLOCATE (ri%nshell(1), ri%npgf(1), ri%lmax(1), ri%l(1, 1), ri%zet(1, 1))
      ri%nshell = 1
      ri%npgf = 1
      ri%lmax = 0
      ri%l = 0
      ri%zet = 1.0_dp
      aux%attenuation = 1.0_dp
      ALLOCATE (aux%short_abscissae(0:1), aux%short_moments(0:6, 0:1, 1, 1), aux%coefficients(1, 1))
      aux%short_abscissae(:) = [0.0_dp, 0.25_dp]
      aux%short_moments = 0.0_dp
      aux%short_moments(0, 0, 1, 1) = 2.0_dp*pi*(1.0_dp - SQRT(0.5_dp))
      aux%coefficients = 1.0_dp
      point(:, 1) = [1.0_dp, 0.0_dp, 0.0_dp]
      ao_centers = 0.0_dp
      ri_centers = 0.0_dp
      ri_centers(1, :) = [1.0_dp, 0.0_dp, -2.0_dp]
      ao_rows(:, 1) = -1
      ao_rows(:, 2) = [4, -1, 0]
      ao = [0.5_dp, -1.0_dp, 7.0_dp, 9.0_dp, 1.0_dp, 0.5_dp]
      grad = 0.0_dp
      grad(2, 5) = 1.0_dp
      grad(3, 2) = -1.0_dp
      b = [0.5_dp, 9.0_dp, 1.0_dp]
      DO j = 1, 3
         ri_rows(:, j) = [2, -1, 0]
      END DO
      moment(1) = aux%short_moments(0, 0, 1, 1)
      moment(2) = pi**1.5_dp*(ERF(1.0_dp) - ERF(SQRT(0.5_dp)))
      moment(3) = pi**1.5_dp*(ERF(3.0_dp) - ERF(3.0_dp*SQRT(0.5_dp)))/3.0_dp
      DO i = 1, SIZE(cutoff)
         CALL prepare_derivatives(coeff, budget, 1, 3, 4, 5, 1.0_dp, cutoff(i), ao, grad, b)
         CALL register_atom(coeff, basis, ri, aux, 1.0_dp, 1.0_dp, 0.25_dp, 1, 1, &
                            ao_centers, ao_rows, ri_centers, ri_rows)
         CALL start_worker(worker, coeff, gpu)
         IF (gpu .NEQV. offload) ERROR STOP "Unexpected sparse derivative backend"
         IF (.NOT. compute_cube(worker, point, point(:, 1), 0.0_dp)) ERROR STOP "AO cutoff boundary"
         CALL finish_worker(worker, force)
         CALL finish_derivatives(coeff)
         ! At x=1 the orbitals are (7/8, 1/4), derivatives (-2 alpha, 0).
         ! Rows 1 and 3 give fields 1 and 3/16. Equality at the threshold is excluded.
         expected = 0.0_dp
         IF (i == 1) THEN
            u = SUM(moment)
            expected(1, 3:5) = -alpha*(2.0_dp + 0.5_dp*0.1875_dp)*moment
            expected(2, 6) = 0.875_dp*u
            expected(3, 8) = -0.25_dp*0.1875_dp*0.5_dp*u
            expected(:, 2) = -SUM(expected(:, 3:8), DIM=2)
         END IF
         IF (.NOT. ALL(ABS(force - expected) <= 1.0e-12_dp)) ERROR STOP "Incorrect sparse derivative"
      END DO
      DEALLOCATE (basis%nshell, basis%npgf, basis%lmax, basis%l, basis%first_sgf, basis%last_sgf, basis%zet, basis%sphi)
      DEALLOCATE (ri%nshell, ri%npgf, ri%lmax, ri%l, ri%zet)
   END SUBROUTINE sparse_derivatives

END PROGRAM ri_rs_dlp_gpu_unittest
