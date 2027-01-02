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
      IF (.NOT. ALL(ABS(large(1, 1, :) - [(3.0_dp*REAL(i, dp), i=1, SIZE(large))]) <= 0.0_dp)) THEN
         ERROR STOP "Split image batch"
      END IF
   END IF
   CALL derivatives(0_int_8, cpu_force, accepted)
   IF (accepted /= 0) ERROR STOP "No derivative worker should fit"
   CALL derivatives(64_int_8, mixed_force, accepted)
   IF (accepted /= 0) ERROR STOP "Incomplete basis upload"
   CALL derivatives(1024_int_8, mixed_force, accepted)
   IF (accepted /= 0) ERROR STOP "Insufficient panel memory"
   CALL derivatives(131072_int_8, mixed_force, accepted)
   IF (sharing > 0 .AND. accepted /= 1) ERROR STOP "Expected a mixed derivative calculation"
   IF (.NOT. ALL(ABS(cpu_force - mixed_force) <= 1.0e-12_dp)) ERROR STOP "Incorrect mixed derivatives"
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
!> \brief Two independent cubes share one small budget. Only the first worker fits.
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
      REAL(dp)                                           :: ao(1), b(1), force(3, 3), grad(3, 1), &
                                                            origin(3, 1), point(3, 1), u
      TYPE(dlp_gpu_type)                                 :: coeff, worker
      TYPE(gto_basis_set_type)                           :: basis
      TYPE(radial_interpolation_type)                    :: aux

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
      DO i = 1, 2
         b = REAL(i + 2, dp)
         CALL prepare_derivatives(coeff, MERGE(budget, 1_int_8, i == 1), 1, 1, 512, 2, &
                                  2.0_dp, 0.0_dp, ao, grad, b)
         IF (coeff%active()) THEN
            CALL register_atom(coeff, basis, basis, aux, 2.0_dp, 2.0_dp, 0.0_dp, 1, 1, origin, rows, origin, rows)
         END IF
         CALL start_worker(worker, coeff)
         force = 0.0_dp
         IF (worker%active()) THEN
            IF (compute_cube(worker, coeff, 3.0_dp*point, 3.0_dp*point(:, 1), 0.0_dp)) ERROR STOP "Empty AO image"
            IF (.NOT. compute_cube(worker, coeff, point, point(:, 1), 0.0_dp)) ERROR STOP "Missing AO image"
            CALL finish_worker(worker, force)
            handled = handled + 1
         ELSE
            u = 2.0_dp*b(1)
            force(1, 2) = -4.0_dp*LOG(2.0_dp)*u
            force(1, 3) = 0.25_dp*u
            force(1, 1) = -SUM(force(1, 2:3))
         END IF
         CALL finish_derivatives(coeff)
         terms = terms + force
      END DO
      IF (handled > 0) CALL test_masks(budget, basis, aux)
      DEALLOCATE (basis%nshell, basis%npgf, basis%lmax, basis%l, basis%first_sgf, basis%last_sgf, basis%zet, basis%sphi)
   END SUBROUTINE derivatives

! **************************************************************************************************
!> \brief Two atoms with no active RI images or 17 identical potentials each.
!> \param budget Available device memory in bytes.
!> \param basis One s function with exponent log(2).
!> \param aux Constant potential of two.
! **************************************************************************************************
   SUBROUTINE test_masks(budget, basis, aux)
      INTEGER(int_8), INTENT(IN)                         :: budget
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      TYPE(radial_interpolation_type), INTENT(IN)        :: aux

      INTEGER                                            :: ao_rows(2, 1), atom, i, n_active, &
                                                            rows(2, 18)
      REAL(dp)                                           :: centers(3, 18), expected(3, 40), &
                                                            grad(3, 2), points(3, 2), terms(3, 40)
      TYPE(dlp_gpu_type)                                 :: coeff, worker

      centers = 0.0_dp
      grad = 0.25_dp
      points = 0.0_dp
      points(1, 2) = 1.0_dp
      DO n_active = 0, 17, 17
         rows(1, :) = 0
         rows(2, :) = 1
         rows(:, 2) = -1
         IF (n_active == 0) rows = -1
         CALL prepare_derivatives(coeff, budget, 1, 2, 2, 38, 2.0_dp, 1.0_dp, [2.0_dp, 1.0_dp], grad, [3.0_dp, 5.0_dp])
         DO atom = 1, 2
            ao_rows(:, 1) = MERGE([0, 1], [-1, -1], atom == 1)
            CALL register_atom(coeff, basis, basis, aux, 1.0_dp, 1.0_dp, LOG(8.0_dp), atom, 2, &
                               centers(:, :1), ao_rows, centers, rows)
         END DO
         CALL start_worker(worker, coeff)
         IF (.NOT. worker%active()) ERROR STOP "Missing masked panel"
         DO i = 1, 2
            IF (.NOT. compute_cube(worker, coeff, points, [0.5_dp, 0.0_dp, 0.0_dp], 0.5_dp)) ERROR STOP "Missing field"
         END DO
         CALL finish_worker(worker, terms)
         CALL finish_derivatives(coeff)
         ! Only atom one supplies AOs. Row maxima are 4 and 1. Row two equals
         ! the threshold and x=1 has bound 4/8. At x=0 each potential gives
         ! K = 2*2*2*3 in row one. Accumulate both atoms over two cubes.
         expected = 0.0_dp
         expected(:, 39) = 2*2*n_active*0.25_dp*24
         expected(:, 1) = -expected(:, 39)
         IF (.NOT. ALL(ABS(terms - expected) <= 1.0e-12_dp)) ERROR STOP "Incorrect masked panel"
      END DO
   END SUBROUTINE test_masks

END PROGRAM ri_rs_dlp_gpu_unittest
