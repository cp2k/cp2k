!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Accepted and trial complete complex densities in the native Bloch variational space.
!>        No inverse transformation to a finite real-space image set is used for mixing.
! **************************************************************************************************
MODULE qs_kpoint_density_state
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_transpose
   USE cp_cfm_diag,                     ONLY: cp_cfm_diag_workspace_type,&
                                              cp_cfm_heevd_local,&
                                              cp_cfm_local_workspace_prepare
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_type
   USE cp_fm_diag,                      ONLY: local_gvd_fits
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: uspp_method_inverse,&
                                              uspp_method_inverse_1c
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: kpoint_env_type,&
                                              kpoint_type
   USE qs_charge_mixing,                ONLY: broyden_vector_mixing
   USE qs_density_mixing_types,         ONLY: mixing_storage_type
   USE qs_kpoint_operators,             ONLY: kpoint_slot_s
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: kpoint_density_state_active
   PUBLIC :: kpoint_density_state_initialize, kpoint_density_state_capture
   PUBLIC :: kpoint_density_state_accept, kpoint_density_state_delta, kpoint_density_state_restore
   PUBLIC :: kpoint_density_state_write, kpoint_density_state_read
   PUBLIC :: kpoint_density_state_mulliken
   PUBLIC :: kpoint_density_metric_transport, kpoint_density_state_broyden
CONTAINS

! **************************************************************************************************
!> \brief Test explicit complete Bloch density storage; null Gamma pointers are safe.
!> \param kpoints ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION kpoint_density_state_active(kpoints) RESULT(active)
      TYPE(kpoint_type), POINTER                         :: kpoints

      active = .FALSE.
      IF (ASSOCIATED(kpoints)) active = ALLOCATED(kpoints%native_density)
   END FUNCTION kpoint_density_state_active

! **************************************************************************************************
!> \brief Explicitly attach group-local accepted/trial density storage to a native Bloch state.
!> \param kpoints ...
!> \param representation Identity of the orbital representation stored in restart files.
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_initialize(kpoints, representation)
      TYPE(kpoint_type), INTENT(INOUT)                   :: kpoints
      INTEGER, INTENT(IN)                                :: representation

      INTEGER                                            :: ik, nspin, spin

      CPASSERT(.NOT. ALLOCATED(kpoints%native_density))
      nspin = SIZE(kpoints%kp_env(1)%mos)
      ALLOCATE (kpoints%native_density(SIZE(kpoints%kp_env), nspin), &
                kpoints%native_trial(SIZE(kpoints%kp_env), nspin))
      DO spin = 1, nspin
         DO ik = 1, SIZE(kpoints%kp_env)
            CALL cp_cfm_create(kpoints%native_density(ik, spin), &
                               kpoints%kp_env(ik)%density_struct)
            CALL cp_cfm_create(kpoints%native_trial(ik, spin), &
                               kpoints%kp_env(ik)%density_struct)
            kpoints%native_density(ik, spin)%local_data = CMPLX(0.0_dp, 0.0_dp, dp)
            kpoints%native_trial(ik, spin)%local_data = CMPLX(0.0_dp, 0.0_dp, dp)
         END DO
      END DO
      kpoints%native_trial_valid = .FALSE.
      ! A representation-specific generalized solve seeds P(k) in the physical metric.
      kpoints%native_density_seeded = .FALSE.
      kpoints%native_density_representation = representation
   END SUBROUTINE kpoint_density_state_initialize

! **************************************************************************************************
!> \brief Write complete complex densities and their physical metrics to a k-point restart.
!>        Each owning group contributes once. Storage is independent of the MPI grouping and
!>        does not project the density onto a finite set of real-space images.
!> \param kpoints ...
!> \param unit Restart unit on the world source, nonpositive on other ranks.
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_write(kpoints, unit)
      TYPE(kpoint_type), INTENT(IN)                      :: kpoints
      INTEGER, INTENT(IN)                                :: unit

      COMPLEX(dp), ALLOCATABLE                           :: matrix(:, :)
      INTEGER                                            :: ik, local, n, nspin, spin
      LOGICAL                                            :: owns

      CPASSERT(kpoints%native_density_seeded)
      CPASSERT(ALLOCATED(kpoints%native_density))
      n = kpoints%native_density(1, 1)%matrix_struct%nrow_global
      nspin = SIZE(kpoints%native_density, 2)
      ALLOCATE (matrix(n, n))
      IF (unit > 0) THEN
         WRITE (unit) kpoints%nkp, nspin, n, kpoints%native_density_representation
         WRITE (unit) kpoints%xkp(1:3, :), kpoints%wkp
      END IF
      DO ik = 1, kpoints%nkp
         local = ik - kpoints%kp_range(1) + 1
         owns = ik >= kpoints%kp_range(1) .AND. ik <= kpoints%kp_range(2)
         matrix = CMPLX(0.0_dp, 0.0_dp, dp)
         IF (owns) THEN
            CALL cp_cfm_get_submatrix(kpoints%native_operators(kpoint_slot_s)%matrices(local, 1), matrix)
            IF (.NOT. kpoints%para_env_kp%is_source()) matrix = CMPLX(0.0_dp, 0.0_dp, dp)
         END IF
         CALL kpoints%para_env%sum(matrix)
         IF (unit > 0) WRITE (unit) matrix
         DO spin = 1, nspin
            matrix = CMPLX(0.0_dp, 0.0_dp, dp)
            IF (owns) THEN
               CALL cp_cfm_get_submatrix(kpoints%native_density(local, spin), matrix)
               IF (.NOT. kpoints%para_env_kp%is_source()) matrix = CMPLX(0.0_dp, 0.0_dp, dp)
            END IF
            CALL kpoints%para_env%sum(matrix)
            IF (unit > 0) WRITE (unit) matrix
         END DO
      END DO
      DEALLOCATE (matrix)
   END SUBROUTINE kpoint_density_state_write

! **************************************************************************************************
!> \brief Restore complete Bloch densities, preserving occupations in the current physical metric.
!>        A = (M_new^-1 M_old)^1/2 gives P_new = A P_old A^H. This congruence preserves
!>        positivity, occupation eigenvalues, charge and common metric symmetries.
!>        The two inverse methods share reconstructed Gaussian orbital variables and can
!>        use this transport. Direct soft-orbital densities require a separate transformation.
!> \param kpoints ...
!> \param unit Restart unit on the world source, nonpositive on other ranks.
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_read(kpoints, unit)
      TYPE(kpoint_type), INTENT(INOUT)                   :: kpoints
      INTEGER, INTENT(IN)                                :: unit

      COMPLEX(dp), ALLOCATABLE                           :: density(:, :), metric(:, :), &
                                                            previous_metric(:, :), transform(:, :)
      INTEGER                                            :: ik, info, ios, local, n, nao, nk, nspin, &
                                                            representation, spin
      LOGICAL                                            :: compatible_representation, owns
      REAL(dp)                                           :: charge, tolerance
      REAL(dp), ALLOCATABLE                              :: coordinates(:, :), weights(:)

      CPASSERT(ALLOCATED(kpoints%native_density))
      n = kpoints%native_density(1, 1)%matrix_struct%nrow_global
      IF (unit > 0) THEN
         READ (unit, IOSTAT=ios) nk, nspin, nao, representation
         IF (ios /= 0) CPABORT("Incomplete native k-point restart header")
      END IF
      CALL kpoints%para_env%bcast(nk)
      CALL kpoints%para_env%bcast(nspin)
      CALL kpoints%para_env%bcast(nao)
      CALL kpoints%para_env%bcast(representation)
      compatible_representation = representation == kpoints%native_density_representation
      IF (ANY(representation == [uspp_method_inverse, uspp_method_inverse_1c])) THEN
         compatible_representation = &
            ANY(kpoints%native_density_representation == [uspp_method_inverse, uspp_method_inverse_1c])
      END IF
      IF (nk /= kpoints%nkp .OR. nspin /= SIZE(kpoints%native_density, 2) .OR. nao /= n .OR. &
          .NOT. compatible_representation) THEN
         CPABORT("Native k-point restart mesh, spin, basis or representation mismatch")
      END IF
      ALLOCATE (coordinates(3, nk), weights(nk))
      IF (unit > 0) THEN
         READ (unit, IOSTAT=ios) coordinates, weights
         IF (ios /= 0) CPABORT("Incomplete native k-point restart mesh")
      END IF
      CALL kpoints%para_env%bcast(coordinates)
      CALL kpoints%para_env%bcast(weights)
      IF (MAXVAL(ABS(coordinates - kpoints%xkp(1:3, :))) > 1.0E-12_dp .OR. &
          MAXVAL(ABS(weights - kpoints%wkp)) > 1.0E-12_dp) THEN
         CPABORT("Native k-point restart has different coordinates or weights")
      END IF
      DEALLOCATE (coordinates, weights)
      ALLOCATE (density(n, n), metric(n, n), previous_metric(n, n))
      DO ik = 1, nk
         local = ik - kpoints%kp_range(1) + 1
         owns = ik >= kpoints%kp_range(1) .AND. ik <= kpoints%kp_range(2)
         IF (unit > 0) THEN
            READ (unit, IOSTAT=ios) previous_metric
            IF (ios /= 0) CPABORT("Incomplete native k-point restart metric")
         END IF
         CALL kpoints%para_env%bcast(previous_metric)
         IF (owns) THEN
            CALL cp_cfm_get_submatrix(kpoints%native_operators(kpoint_slot_s)%matrices(local, 1), metric)
            tolerance = 1.0E-10_dp*MAX(1.0_dp, MAXVAL(ABS(previous_metric)))
            IF (MAXVAL(ABS(previous_metric - CONJG(TRANSPOSE(previous_metric)))) > tolerance) THEN
               CPABORT("Non-Hermitian native k-point restart metric")
            END IF
            CALL kpoint_density_metric_transport(previous_metric, metric, transform, info)
            IF (info /= 0) CPABORT("Invalid native k-point restart metric transport")
         END IF
         DO spin = 1, nspin
            IF (unit > 0) THEN
               READ (unit, IOSTAT=ios) density
               IF (ios /= 0) CPABORT("Incomplete native k-point restart density")
            END IF
            CALL kpoints%para_env%bcast(density)
            IF (owns) THEN
               IF (.NOT. ALL(ieee_is_finite(REAL(density, dp))) .OR. .NOT. ALL(ieee_is_finite(AIMAG(density)))) THEN
                  CPABORT("Nonfinite native k-point restart density")
               END IF
               tolerance = 1.0E-10_dp*MAX(1.0_dp, MAXVAL(ABS(density)))
               IF (MAXVAL(ABS(density - CONJG(TRANSPOSE(density)))) > tolerance) THEN
                  CPABORT("Non-Hermitian native k-point restart density")
               END IF
               charge = REAL(SUM(density*CONJG(previous_metric)), dp)
               density(:, :) = MATMUL(transform, MATMUL(density, CONJG(TRANSPOSE(transform))))
               IF (ABS(SUM(density*CONJG(metric)) - charge) > 1.0E-9_dp*MAX(1.0_dp, ABS(charge))) THEN
                  CPABORT("Native k-point restart charge normalization failed")
               END IF
               CALL cp_cfm_set_submatrix(kpoints%native_density(local, spin), density)
            END IF
         END DO
         IF (ALLOCATED(transform)) DEALLOCATE (transform)
      END DO
      DEALLOCATE (density, metric, previous_metric)
      kpoints%native_density_seeded = .TRUE.
      kpoints%native_restart_pending = .TRUE.
      kpoints%native_trial_valid = .FALSE.
      CALL kpoint_density_state_restore(kpoints)
   END SUBROUTINE kpoint_density_state_read

! **************************************************************************************************
!> \brief Positive relative square root A, with A^H M_new A = M_old.
!>        As a function of M_new^-1 M_old it commutes with every common metric symmetry,
!>        including nonunitary AO actions. A Cholesky-to-Cholesky map need not do so.
!> \param previous_metric Hermitian positive previous charge metric M_old
!> \param metric Hermitian positive current charge metric M_new
!> \param transform Principal square root of M_new^-1 M_old
!> \param info Zero on success, nonzero for invalid input or failed factorization
! **************************************************************************************************
   SUBROUTINE kpoint_density_metric_transport(previous_metric, metric, transform, info)
      COMPLEX(dp), INTENT(IN)                            :: previous_metric(:, :), metric(:, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: transform(:, :)
      INTEGER, INTENT(OUT)                               :: info

      COMPLEX(dp), ALLOCATABLE                           :: relative(:, :), upper(:, :)
      INTEGER                                            :: n
      REAL(dp), ALLOCATABLE                              :: values(:)

      n = SIZE(metric, 1)
      CPASSERT(n > 0 .AND. ALL(SHAPE(metric) == [n, n]))
      CPASSERT(ALL(SHAPE(previous_metric) == [n, n]))
      info = -1
      ! ZHEEVD and ZHEGVD have the same minimum real workspace for eigenvectors.
      IF (.NOT. local_gvd_fits(n, .TRUE.)) RETURN
      IF (.NOT. ALL(ieee_is_finite(REAL(metric, dp))) .OR. .NOT. ALL(ieee_is_finite(AIMAG(metric)))) RETURN
      IF (.NOT. ALL(ieee_is_finite(REAL(previous_metric, dp))) .OR. &
          .NOT. ALL(ieee_is_finite(AIMAG(previous_metric)))) RETURN
      IF (MAXVAL(ABS(metric - CONJG(TRANSPOSE(metric)))) > 1.e-10_dp*MAX(1.0_dp, MAXVAL(ABS(metric)))) RETURN
      IF (MAXVAL(ABS(previous_metric - CONJG(TRANSPOSE(previous_metric)))) > &
          1.e-10_dp*MAX(1.0_dp, MAXVAL(ABS(previous_metric)))) RETURN
      ALLOCATE (upper, SOURCE=metric)
      CALL zpotrf('U', n, upper, n, info)
      IF (info /= 0) RETURN
      ! M_new = R^H R. B = R^-H M_old R^-1 is Hermitian positive.
      ALLOCATE (relative, SOURCE=previous_metric)
      CALL ztrsm('L', 'U', 'C', 'N', n, n, CMPLX(1.0_dp, 0.0_dp, dp), upper, n, relative, n)
      CALL ztrsm('R', 'U', 'N', 'N', n, n, CMPLX(1.0_dp, 0.0_dp, dp), upper, n, relative, n)
      relative(:, :) = 0.5_dp*(relative + CONJG(TRANSPOSE(relative)))
      IF (.NOT. ALL(ieee_is_finite(REAL(relative, dp))) .OR. .NOT. ALL(ieee_is_finite(AIMAG(relative)))) THEN
         info = -1
         RETURN
      END IF
      BLOCK
         TYPE(cp_cfm_diag_workspace_type)                :: ws

         CALL cp_cfm_local_workspace_prepare(ws, n, relative)
         CALL cp_cfm_heevd_local(relative, info=info, ws=ws)
         IF (info /= 0) RETURN
         CALL MOVE_ALLOC(ws%evals, values)
      END BLOCK
      IF (.NOT. ALL(ieee_is_finite(values)) .OR. MINVAL(values) <= 0.0_dp) THEN
         info = n + 1
         RETURN
      END IF
      ALLOCATE (transform, SOURCE=MATMUL(relative*SPREAD(SQRT(values), 1, n), CONJG(TRANSPOSE(relative))))
      ! A = R^-1 sqrt(B) R. No inverse of either dense metric is formed.
      CALL ztrmm('R', 'U', 'N', 'N', n, n, CMPLX(1.0_dp, 0.0_dp, dp), upper, n, transform, n)
      CALL ztrsm('L', 'U', 'N', 'N', n, n, CMPLX(1.0_dp, 0.0_dp, dp), upper, n, transform, n)
      IF (.NOT. ALL(ieee_is_finite(REAL(transform, dp))) .OR. .NOT. ALL(ieee_is_finite(AIMAG(transform)))) info = -1
   END SUBROUTINE kpoint_density_metric_transport

! **************************************************************************************************
!> \brief Capture the newly diagonalized density while retaining the density that built H.
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_capture(kpoints)
      TYPE(kpoint_type), INTENT(INOUT)                   :: kpoints

      INTEGER                                            :: ik, spin
      TYPE(kpoint_env_type), POINTER                     :: kp

      CPASSERT(ALLOCATED(kpoints%native_density))
      DO spin = 1, SIZE(kpoints%native_trial, 2)
         DO ik = 1, SIZE(kpoints%native_trial, 1)
            kp => kpoints%kp_env(ik)
            IF (kpoints%use_real_wfn) THEN
               kpoints%native_trial(ik, spin)%local_data(:, :) = CMPLX(kp%pmat(spin)%local_data, 0.0_dp, dp)
            ELSE
               kpoints%native_trial(ik, spin)%local_data(:, :) = kp%cpmat(spin)%local_data
            END IF
         END DO
      END DO
      kpoints%native_trial_valid = .TRUE.
   END SUBROUTINE kpoint_density_state_capture

! **************************************************************************************************
!> \brief Maximum complex AO density change over positive-weight k points.
!> \param kpoints ...
!> \param delta ...
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_delta(kpoints, delta)
      TYPE(kpoint_type), INTENT(IN)                      :: kpoints
      REAL(dp), INTENT(OUT)                              :: delta

      INTEGER                                            :: ik, spin

      CPASSERT(kpoints%native_trial_valid)
      delta = 0.0_dp
      DO spin = 1, SIZE(kpoints%native_trial, 2)
         DO ik = 1, SIZE(kpoints%native_trial, 1)
            IF (kpoints%wkp(kpoints%kp_range(1) + ik - 1) == 0.0_dp) CYCLE
            delta = MAX(delta, MAXVAL(ABS(kpoints%native_trial(ik, spin)%local_data - &
                                          kpoints%native_density(ik, spin)%local_data)))
         END DO
      END DO
      CALL kpoints%para_env%max(delta)
   END SUBROUTINE kpoint_density_state_delta

! **************************************************************************************************
!> \brief Mix active densities and take the latest trial at each zero-weight point.
!> \param kpoints ...
!> \param alpha ...
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_accept(kpoints, alpha)
      TYPE(kpoint_type), INTENT(INOUT)                   :: kpoints
      REAL(dp), INTENT(IN)                               :: alpha

      INTEGER                                            :: ik, spin

      CPASSERT(kpoints%native_trial_valid)
      CPASSERT(alpha >= 0.0_dp .AND. alpha <= 1.0_dp)
      DO spin = 1, SIZE(kpoints%native_trial, 2)
         DO ik = 1, SIZE(kpoints%native_trial, 1)
            IF (alpha == 1.0_dp .OR. kpoints%wkp(kpoints%kp_range(1) + ik - 1) == 0.0_dp) THEN
               kpoints%native_density(ik, spin)%local_data(:, :) = kpoints%native_trial(ik, spin)%local_data
            ELSE
               kpoints%native_density(ik, spin)%local_data(:, :) = &
                  (1.0_dp - alpha)*kpoints%native_density(ik, spin)%local_data + &
                  alpha*kpoints%native_trial(ik, spin)%local_data
            END IF
         END DO
      END DO
      CALL kpoint_density_state_restore(kpoints)
   END SUBROUTINE kpoint_density_state_accept

! **************************************************************************************************
!> \brief Mix complete group-local Bloch matrices with the real k-weighted Frobenius product.
!>        Spin pairs are represented by orthonormal charge/magnetization combinations.
!>        The raw trial is retained for convergence and unmixed finalization. Zero-weight
!>        points take their trial value and do not enter the history scalar product.
!> \param kpoints Accepted and trial densities on their actual matrix and k-point owners.
!> \param mixing_store Broyden parameters, including independent magnetization damping.
!> \param mixing_method Standard or modified Broyden.
!> \param iteration Native SCF iteration.
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_broyden(kpoints, mixing_store, mixing_method, iteration)
      TYPE(kpoint_type), INTENT(INOUT)                   :: kpoints
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      INTEGER, INTENT(IN)                                :: mixing_method, iteration

      COMPLEX(dp), ALLOCATABLE                           :: input(:), trial(:)
      INTEGER                                            :: first, ik, last, n, nlocal, nspin, spin
      REAL(dp)                                           :: factor, sign_spin
      REAL(dp), ALLOCATABLE                              :: alpha(:)
      TYPE(cp_cfm_type)                                  :: adjoint

      CPASSERT(kpoints%native_trial_valid)
      nspin = SIZE(kpoints%native_density, 2)
      CPASSERT(nspin == 1 .OR. nspin == 2)
      nlocal = 0
      DO ik = 1, SIZE(kpoints%native_density, 1)
         nlocal = nlocal + nspin*SIZE(kpoints%native_density(ik, 1)%local_data)
      END DO
      ALLOCATE (input(nlocal), trial(nlocal), alpha(nlocal))
      first = 1
      DO ik = 1, SIZE(kpoints%native_density, 1)
         factor = SQRT(kpoints%wkp(kpoints%kp_range(1) + ik - 1))
         IF (nspin == 2) factor = factor/SQRT(2.0_dp)
         n = SIZE(kpoints%native_density(ik, 1)%local_data)
         DO spin = 1, nspin
            last = first + n - 1
            input(first:last) = factor*RESHAPE(kpoints%native_density(ik, 1)%local_data, [n])
            trial(first:last) = factor*RESHAPE(kpoints%native_trial(ik, 1)%local_data, [n])
            IF (nspin == 2) THEN
               sign_spin = REAL(3 - 2*spin, dp)
               input(first:last) = input(first:last) + &
                                   factor*sign_spin*RESHAPE(kpoints%native_density(ik, 2)%local_data, [n])
               trial(first:last) = trial(first:last) + &
                                   factor*sign_spin*RESHAPE(kpoints%native_trial(ik, 2)%local_data, [n])
            END IF
            alpha(first:last) = mixing_store%alpha
            IF (spin == 2 .AND. mixing_store%alpha_mag >= 0.0_dp) alpha(first:last) = mixing_store%alpha_mag
            first = last + 1
         END DO
      END DO
      CALL broyden_vector_mixing(mixing_method, mixing_store, input, trial, kpoints%para_env, iteration, alpha)
      first = 1
      DO ik = 1, SIZE(kpoints%native_density, 1)
         factor = SQRT(kpoints%wkp(kpoints%kp_range(1) + ik - 1))
         n = SIZE(kpoints%native_density(ik, 1)%local_data)
         last = first + n - 1
         DO spin = 1, nspin
            IF (factor == 0.0_dp) THEN
               kpoints%native_density(ik, spin)%local_data(:, :) = kpoints%native_trial(ik, spin)%local_data
            ELSE IF (nspin == 1) THEN
               kpoints%native_density(ik, spin)%local_data(:, :) = &
                  RESHAPE(trial(first:last)/factor, SHAPE(kpoints%native_density(ik, spin)%local_data))
            ELSE
               sign_spin = REAL(3 - 2*spin, dp)
               kpoints%native_density(ik, spin)%local_data(:, :) = &
                  RESHAPE((trial(first:last) + sign_spin*trial(first + n:last + n))/(SQRT(2.0_dp)*factor), &
                          SHAPE(kpoints%native_density(ik, spin)%local_data))
            END IF
            IF (factor /= 0.0_dp) THEN
               ! The real Broyden coefficients preserve Hermiticity in exact arithmetic.
               ! Remove accumulated roundoff before this density is used in the next iteration.
               ASSOCIATE (density => kpoints%native_density(ik, spin))
                  CALL cp_cfm_create(adjoint, density%matrix_struct)
                  CALL cp_cfm_transpose(density, 'C', adjoint)
                  density%local_data(:, :) = 0.5_dp*(density%local_data + adjoint%local_data)
                  CALL cp_cfm_release(adjoint)
               END ASSOCIATE
            END IF
         END DO
         first = first + nspin*n
      END DO
      CALL kpoint_density_state_restore(kpoints)
   END SUBROUTINE kpoint_density_state_broyden

! **************************************************************************************************
!> \brief Restore the accepted P(k) used by the next native commutator/DIIS evaluation.
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_restore(kpoints)
      TYPE(kpoint_type), INTENT(INOUT)                   :: kpoints

      INTEGER                                            :: ik, spin
      TYPE(kpoint_env_type), POINTER                     :: kp

      CPASSERT(ALLOCATED(kpoints%native_density))
      DO spin = 1, SIZE(kpoints%native_density, 2)
         DO ik = 1, SIZE(kpoints%native_density, 1)
            kp => kpoints%kp_env(ik)
            IF (kpoints%use_real_wfn) THEN
               kp%pmat(spin)%local_data(:, :) = REAL(kpoints%native_density(ik, spin)%local_data, dp)
            ELSE
               kp%cpmat(spin)%local_data(:, :) = kpoints%native_density(ik, spin)%local_data
            END IF
         END DO
      END DO
   END SUBROUTINE kpoint_density_state_restore

! **************************************************************************************************
!> \brief Mulliken populations from the accepted complex density and its registered charge metric.
!>        Each group source contributes its actual k-point weights once. The caller sums world ranks.
!> \param kpoints ...
!> \param populations Partial orbital populations, overwritten.
! **************************************************************************************************
   SUBROUTINE kpoint_density_state_mulliken(kpoints, populations)
      TYPE(kpoint_type), INTENT(IN)                      :: kpoints
      REAL(dp), INTENT(OUT)                              :: populations(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: density(:, :), metric(:, :)
      INTEGER                                            :: ik, local, n, spin

      CPASSERT(ALLOCATED(kpoints%native_density))
      CPASSERT(ALLOCATED(kpoints%native_operators(kpoint_slot_s)%matrices))
      n = SIZE(populations, 1)
      CPASSERT(SIZE(populations, 2) == SIZE(kpoints%native_density, 2))
      ALLOCATE (density(n, n), metric(n, n))
      populations = 0.0_dp
      DO local = 1, SIZE(kpoints%native_density, 1)
         ik = kpoints%kp_range(1) + local - 1
         CALL cp_cfm_get_submatrix(kpoints%native_operators(kpoint_slot_s)%matrices(local, 1), metric)
         DO spin = 1, SIZE(populations, 2)
            CALL cp_cfm_get_submatrix(kpoints%native_density(local, spin), density)
            IF (kpoints%para_env_kp%is_source()) THEN
               populations(:, spin) = populations(:, spin) + &
                                      kpoints%wkp(ik)*SUM(REAL(density*CONJG(metric), dp), DIM=2)
            END IF
         END DO
      END DO
   END SUBROUTINE kpoint_density_state_mulliken
END MODULE qs_kpoint_density_state
