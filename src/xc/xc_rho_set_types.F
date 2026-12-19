!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief contains the structure
!> \par History
!>      11.2003 created [fawzi]
!> \author fawzi
! **************************************************************************************************
MODULE xc_rho_set_types
   USE cp_array_utils,                  ONLY: cp_3d_r_cp_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: high_print_level
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: twopi
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_copy,&
                                              pw_transfer,&
                                              pw_zero
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_spline_utils,                 ONLY: pw_nn_smear_r,&
                                              pw_spline_scale_deriv
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE xc_input_constants,              ONLY: xc_deriv_pw,&
                                              xc_deriv_spline2,&
                                              xc_deriv_spline3,&
                                              xc_rho_no_smooth
   USE xc_rho_cflags_types,             ONLY: xc_rho_cflags_equal,&
                                              xc_rho_cflags_setall,&
                                              xc_rho_cflags_type
   USE xc_util,                         ONLY: xc_pw_gradient,&
                                              xc_pw_laplace,&
                                              xc_pw_smooth
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .FALSE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'xc_rho_set_types'

   PUBLIC :: xc_rho_set_type
   PUBLIC :: xc_rho_set_create, xc_rho_set_release, &
             xc_rho_set_update, xc_rho_set_get, xc_rho_set_recover_pw

! **************************************************************************************************
!> \brief represent a density, with all the representation and data needed
!>      to perform a functional evaluation
!> \param local_bounds the part of the 3d array on which the functional is
!>        computed
!> \param owns which components are owned by this structure (and should
!>        be deallocated
!> \param has which components are present and up to date
!> \param rho the density
!> \param drho the gradient of the density (x,y and z direction)
!> \param norm_drho the norm of the gradient of the density
!> \param rhoa , rhob: spin alpha and beta parts of the density in the LSD case
!> \param drhoa , drhob: gradient of the spin alpha and beta parts of the density
!>        in the LSD case (x,y and z direction)
!> \param norm_drhoa , norm_drhob: norm of the gradient of rhoa and rhob
!> \param rho_ 1_3: rho^(1.0_dp/3.0_dp)
!> \param rhoa_ 1_3, rhob_1_3: rhoa^(1.0_dp/3.0_dp), rhob^(1.0_dp/3.0_dp)
!> \param tau the kinetic (KohnSham) part of rho
!> \param tau_a the kinetic (KohnSham) part of rhoa
!> \param tau_b the kinetic (KohnSham) part of rhob
!> \param grid_points_without_gradient local grid indices (3 x number of points) of the points where the gradients
!>        are set to zero, see zero_gradient_where_density_vanishes_at_nucleus
!> \note
!>      the use of 3d arrays is the result of trying to use only basic
!>      types (to be generic and independent from the method), and
!>      avoiding copies using the actual structure.
!>      only the part defined by local bounds is guaranteed to be present,
!>      and it is the only meaningful part.
!> \par History
!>      11.2003 created [fawzi & thomas]
!>      12.2008 added laplace parts [mguidon]
!> \author fawzi & thomas
! **************************************************************************************************
   TYPE xc_rho_set_type
      INTEGER, DIMENSION(2, 3) :: local_bounds = -1
      REAL(KIND=dp) :: rho_cutoff = EPSILON(0.0_dp), drho_cutoff = EPSILON(0.0_dp), tau_cutoff = EPSILON(0.0_dp)
      TYPE(xc_rho_cflags_type) :: owns = xc_rho_cflags_type(), has = xc_rho_cflags_type()
      ! for spin restricted systems
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: rho => NULL()
      TYPE(cp_3d_r_cp_type), DIMENSION(3)         :: drho = cp_3d_r_cp_type()
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: norm_drho => NULL()
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: rho_1_3 => NULL()
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: tau => NULL()
      ! for UNrestricted systems
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: rhoa => NULL(), rhob => NULL()
      TYPE(cp_3d_r_cp_type), DIMENSION(3)         :: drhoa = cp_3d_r_cp_type(), &
                                                     drhob = cp_3d_r_cp_type()
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: norm_drhoa => NULL(), norm_drhob => NULL()
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: rhoa_1_3 => NULL(), rhob_1_3 => NULL()
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: tau_a => NULL(), tau_b => NULL()
      REAL(KIND=dp), DIMENSION(:, :, :), CONTIGUOUS, POINTER :: laplace_rho => NULL(), laplace_rhoa => NULL(), &
                                                                laplace_rhob => NULL()
      INTEGER, DIMENSION(:, :), ALLOCATABLE      :: grid_points_without_gradient
   END TYPE xc_rho_set_type

CONTAINS

! **************************************************************************************************
!> \brief allocates and does (minimal) initialization of a rho_set
!> \param rho_set the structure to allocate
!> \param local_bounds ...
!> \param rho_cutoff ...
!> \param drho_cutoff ...
!> \param tau_cutoff ...
! **************************************************************************************************
   SUBROUTINE xc_rho_set_create(rho_set, local_bounds, rho_cutoff, drho_cutoff, &
                                tau_cutoff)
      TYPE(xc_rho_set_type), INTENT(INOUT)               :: rho_set
      INTEGER, DIMENSION(2, 3), INTENT(IN)               :: local_bounds
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: rho_cutoff, drho_cutoff, tau_cutoff

      IF (PRESENT(rho_cutoff)) rho_set%rho_cutoff = rho_cutoff
      IF (PRESENT(drho_cutoff)) rho_set%drho_cutoff = drho_cutoff
      IF (PRESENT(tau_cutoff)) rho_set%tau_cutoff = tau_cutoff
      rho_set%local_bounds = local_bounds
      CALL xc_rho_cflags_setall(rho_set%owns, .TRUE.)
      CALL xc_rho_cflags_setall(rho_set%has, .FALSE.)
   END SUBROUTINE xc_rho_set_create

! **************************************************************************************************
!> \brief releases the given rho_set
!> \param rho_set the structure to release
!> \param pw_pool the plae where to give back the arrays
! **************************************************************************************************
   SUBROUTINE xc_rho_set_release(rho_set, pw_pool)
      TYPE(xc_rho_set_type), INTENT(INOUT)               :: rho_set
      TYPE(pw_pool_type), OPTIONAL, POINTER              :: pw_pool

      INTEGER                                            :: i

      IF (PRESENT(pw_pool)) THEN
         IF (ASSOCIATED(pw_pool)) THEN
            CALL xc_rho_set_clean(rho_set, pw_pool)
         ELSE
            CPABORT("pw_pool must be associated")
         END IF
      END IF

      rho_set%local_bounds(1, :) = -HUGE(0) ! we want to crash...
      rho_set%local_bounds(1, :) = HUGE(0)
      IF (rho_set%owns%rho .AND. ASSOCIATED(rho_set%rho)) THEN
         DEALLOCATE (rho_set%rho)
      ELSE
         NULLIFY (rho_set%rho)
      END IF
      IF (rho_set%owns%rho_spin) THEN
         IF (ASSOCIATED(rho_set%rhoa)) THEN
            DEALLOCATE (rho_set%rhoa)
         END IF
         IF (ASSOCIATED(rho_set%rhob)) THEN
            DEALLOCATE (rho_set%rhob)
         END IF
      ELSE
         NULLIFY (rho_set%rhoa, rho_set%rhob)
      END IF
      IF (rho_set%owns%rho_1_3 .AND. ASSOCIATED(rho_set%rho_1_3)) THEN
         DEALLOCATE (rho_set%rho_1_3)
      ELSE
         NULLIFY (rho_set%rho_1_3)
      END IF
      IF (rho_set%owns%rho_spin_1_3) THEN
         IF (ASSOCIATED(rho_set%rhoa_1_3)) THEN
            DEALLOCATE (rho_set%rhoa_1_3)
         END IF
         IF (ASSOCIATED(rho_set%rhob_1_3)) THEN
            DEALLOCATE (rho_set%rhob_1_3)
         END IF
      ELSE
         NULLIFY (rho_set%rhoa_1_3, rho_set%rhob_1_3)
      END IF
      IF (rho_set%owns%drho) THEN
         DO i = 1, 3
            IF (ASSOCIATED(rho_set%drho(i)%array)) THEN
               DEALLOCATE (rho_set%drho(i)%array)
            END IF
         END DO
      ELSE
         DO i = 1, 3
            NULLIFY (rho_set%drho(i)%array)
         END DO
      END IF
      IF (rho_set%owns%drho_spin) THEN
         DO i = 1, 3
            IF (ASSOCIATED(rho_set%drhoa(i)%array)) THEN
               DEALLOCATE (rho_set%drhoa(i)%array)
            END IF
            IF (ASSOCIATED(rho_set%drhob(i)%array)) THEN
               DEALLOCATE (rho_set%drhob(i)%array)
            END IF
         END DO
      ELSE
         DO i = 1, 3
            NULLIFY (rho_set%drhoa(i)%array, rho_set%drhob(i)%array)
         END DO
      END IF
      IF (rho_set%owns%laplace_rho .AND. ASSOCIATED(rho_set%laplace_rho)) THEN
         DEALLOCATE (rho_set%laplace_rho)
      ELSE
         NULLIFY (rho_set%laplace_rho)
      END IF

      IF (rho_set%owns%norm_drho .AND. ASSOCIATED(rho_set%norm_drho)) THEN
         DEALLOCATE (rho_set%norm_drho)
      ELSE
         NULLIFY (rho_set%norm_drho)
      END IF
      IF (rho_set%owns%laplace_rho_spin) THEN
         IF (ASSOCIATED(rho_set%laplace_rhoa)) THEN
            DEALLOCATE (rho_set%laplace_rhoa)
         END IF
         IF (ASSOCIATED(rho_set%laplace_rhob)) THEN
            DEALLOCATE (rho_set%laplace_rhob)
         END IF
      ELSE
         NULLIFY (rho_set%laplace_rhoa, rho_set%laplace_rhob)
      END IF

      IF (rho_set%owns%norm_drho_spin) THEN
         IF (ASSOCIATED(rho_set%norm_drhoa)) THEN
            DEALLOCATE (rho_set%norm_drhoa)
         END IF
         IF (ASSOCIATED(rho_set%norm_drhob)) THEN
            DEALLOCATE (rho_set%norm_drhob)
         END IF
      ELSE
         NULLIFY (rho_set%norm_drhoa, rho_set%norm_drhob)
      END IF
      IF (rho_set%owns%tau .AND. ASSOCIATED(rho_set%tau)) THEN
         DEALLOCATE (rho_set%tau)
      ELSE
         NULLIFY (rho_set%tau)
      END IF
      IF (rho_set%owns%tau_spin) THEN
         IF (ASSOCIATED(rho_set%tau_a)) THEN
            DEALLOCATE (rho_set%tau_a)
         END IF
         IF (ASSOCIATED(rho_set%tau_b)) THEN
            DEALLOCATE (rho_set%tau_b)
         END IF
      ELSE
         NULLIFY (rho_set%tau_a, rho_set%tau_b)
      END IF
      IF (ALLOCATED(rho_set%grid_points_without_gradient)) DEALLOCATE (rho_set%grid_points_without_gradient)
   END SUBROUTINE xc_rho_set_release

! **************************************************************************************************
!> \brief returns the various attributes of rho_set
!> \param rho_set the object you want info about
!> \param can_return_null if true the object returned can be null,
!>        if false (the default) it stops with an error if a requested
!>        component is not associated
!> \param rho ...
!> \param drho ...
!> \param norm_drho ...
!> \param rhoa ...
!> \param rhob ...
!> \param norm_drhoa ...
!> \param norm_drhob ...
!> \param rho_1_3 ...
!> \param rhoa_1_3 ...
!> \param rhob_1_3 ...
!> \param laplace_rho ...
!> \param laplace_rhoa ...
!> \param laplace_rhob ...
!> \param drhoa ...
!> \param drhob ...
!> \param rho_cutoff ...
!> \param drho_cutoff ...
!> \param tau_cutoff ...
!> \param tau ...
!> \param tau_a ...
!> \param tau_b ...
!> \param local_bounds ...
! **************************************************************************************************
   SUBROUTINE xc_rho_set_get(rho_set, can_return_null, rho, drho, norm_drho, &
                             rhoa, rhob, norm_drhoa, norm_drhob, rho_1_3, rhoa_1_3, &
                             rhob_1_3, laplace_rho, laplace_rhoa, laplace_rhob, drhoa, drhob, rho_cutoff, &
                             drho_cutoff, tau_cutoff, tau, tau_a, tau_b, local_bounds)
      TYPE(xc_rho_set_type), INTENT(IN)                  :: rho_set
      LOGICAL, INTENT(IN), OPTIONAL                      :: can_return_null
      REAL(KIND=dp), DIMENSION(:, :, :), OPTIONAL, &
         POINTER                                         :: rho
      TYPE(cp_3d_r_cp_type), DIMENSION(3), OPTIONAL      :: drho
      REAL(KIND=dp), DIMENSION(:, :, :), OPTIONAL, &
         POINTER                                         :: norm_drho, rhoa, rhob, norm_drhoa, &
                                                            norm_drhob, rho_1_3, rhoa_1_3, &
                                                            rhob_1_3, laplace_rho, laplace_rhoa, &
                                                            laplace_rhob
      TYPE(cp_3d_r_cp_type), DIMENSION(3), OPTIONAL      :: drhoa, drhob
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: rho_cutoff, drho_cutoff, tau_cutoff
      REAL(KIND=dp), DIMENSION(:, :, :), OPTIONAL, &
         POINTER                                         :: tau, tau_a, tau_b
      INTEGER, DIMENSION(2, 3), INTENT(OUT), OPTIONAL    :: local_bounds

      INTEGER                                            :: i
      LOGICAL                                            :: my_can_return_null

      my_can_return_null = .FALSE.
      IF (PRESENT(can_return_null)) my_can_return_null = can_return_null

      IF (PRESENT(rho)) THEN
         rho => rho_set%rho
         CPASSERT(my_can_return_null .OR. ASSOCIATED(rho))
      END IF
      IF (PRESENT(drho)) THEN
         DO i = 1, 3
            drho(i)%array => rho_set%drho(i)%array
            CPASSERT(my_can_return_null .OR. ASSOCIATED(rho_set%drho(i)%array))
         END DO
      END IF
      IF (PRESENT(norm_drho)) THEN
         norm_drho => rho_set%norm_drho
         CPASSERT(my_can_return_null .OR. ASSOCIATED(norm_drho))
      END IF
      IF (PRESENT(laplace_rho)) THEN
         laplace_rho => rho_set%laplace_rho
         CPASSERT(my_can_return_null .OR. ASSOCIATED(laplace_rho))
      END IF
      IF (PRESENT(rhoa)) THEN
         rhoa => rho_set%rhoa
         CPASSERT(my_can_return_null .OR. ASSOCIATED(rhoa))
      END IF
      IF (PRESENT(rhob)) THEN
         rhob => rho_set%rhob
         CPASSERT(my_can_return_null .OR. ASSOCIATED(rhob))
      END IF
      IF (PRESENT(drhoa)) THEN
         DO i = 1, 3
            drhoa(i)%array => rho_set%drhoa(i)%array
            CPASSERT(my_can_return_null .OR. ASSOCIATED(rho_set%drhoa(i)%array))
         END DO
      END IF
      IF (PRESENT(drhob)) THEN
         DO i = 1, 3
            drhob(i)%array => rho_set%drhob(i)%array
            CPASSERT(my_can_return_null .OR. ASSOCIATED(rho_set%drhob(i)%array))
         END DO
      END IF
      IF (PRESENT(laplace_rhoa)) THEN
         laplace_rhoa => rho_set%laplace_rhoa
         CPASSERT(my_can_return_null .OR. ASSOCIATED(laplace_rhoa))
      END IF
      IF (PRESENT(laplace_rhob)) THEN
         laplace_rhob => rho_set%laplace_rhob
         CPASSERT(my_can_return_null .OR. ASSOCIATED(laplace_rhob))
      END IF
      IF (PRESENT(norm_drhoa)) THEN
         norm_drhoa => rho_set%norm_drhoa
         CPASSERT(my_can_return_null .OR. ASSOCIATED(norm_drhoa))
      END IF
      IF (PRESENT(norm_drhob)) THEN
         norm_drhob => rho_set%norm_drhob
         CPASSERT(my_can_return_null .OR. ASSOCIATED(norm_drhob))
      END IF
      IF (PRESENT(rho_1_3)) THEN
         rho_1_3 => rho_set%rho_1_3
         CPASSERT(my_can_return_null .OR. ASSOCIATED(rho_1_3))
      END IF
      IF (PRESENT(rhoa_1_3)) THEN
         rhoa_1_3 => rho_set%rhoa_1_3
         CPASSERT(my_can_return_null .OR. ASSOCIATED(rhoa_1_3))
      END IF
      IF (PRESENT(rhob_1_3)) THEN
         rhob_1_3 => rho_set%rhob_1_3
         CPASSERT(my_can_return_null .OR. ASSOCIATED(rhob_1_3))
      END IF
      IF (PRESENT(tau)) THEN
         tau => rho_set%tau
         CPASSERT(my_can_return_null .OR. ASSOCIATED(tau))
      END IF
      IF (PRESENT(tau_a)) THEN
         tau_a => rho_set%tau_a
         CPASSERT(my_can_return_null .OR. ASSOCIATED(tau_a))
      END IF
      IF (PRESENT(tau_b)) THEN
         tau_b => rho_set%tau_b
         CPASSERT(my_can_return_null .OR. ASSOCIATED(tau_b))
      END IF
      IF (PRESENT(rho_cutoff)) rho_cutoff = rho_set%rho_cutoff
      IF (PRESENT(drho_cutoff)) drho_cutoff = rho_set%drho_cutoff
      IF (PRESENT(tau_cutoff)) tau_cutoff = rho_set%tau_cutoff
      IF (PRESENT(local_bounds)) local_bounds = rho_set%local_bounds
   END SUBROUTINE xc_rho_set_get

   #:mute
      #:def recover(variable)
         #! Determine component of the actual data
         #:set var_long_pw = (variable+"(i)" if variable.startswith("drho") else variable)
         #:set var_long_rho = (variable+"(i)%array" if variable.startswith("drho") else variable)
         #! Determine the flag name
         #! Remove spin states and potential underscore
         #:set is_1_3 = variable.endswith("_1_3")
         #:set var_base = variable.strip("_13")
         #:set is_spin = var_base.endswith("a") or var_base.endswith("b")
         #:set var_base = var_base.strip("ab_")
         #:set var_cflags = (var_base if not is_spin else var_base+"_spin")
         #:set var_cflags = (var_cflags if not is_1_3 else var_cflags+"_1_3")
         IF (PRESENT(${variable}$)) THEN
            #:if variable.startswith("drho")
            DO i = 1, 3
               #:else
               NULLIFY (${var_long_pw}$)
               ALLOCATE (${var_long_pw}$)
               #:endif
               CALL xc_rho_set_recover_pw_low(${var_long_pw}$, rho_set%${var_long_rho}$, pw_grid, pw_pool#{if variable =="drho"}#, rho_set%drhoa(i)%array, rho_set%drhob(i)%array#{endif}#)
               #:if not variable.startswith("drho")
                  NULLIFY (rho_set%${var_long_rho}$)
               #:else
                  END DO
               #:endif
               owns_data = #{if variable =="drho"}#.TRUE.#{else}#rho_set%owns%${var_cflags}$#{endif}#
            END IF
            #:enddef
         #:endmute

! **************************************************************************************************
!> \brief Shifts association of the requested array to a pw grid
!>        Requires that the corresponding component of rho_set is associated
!>        If owns_data returns TRUE, the caller has to allocate the data later
!>        It is allowed to task for only one component per call.
!>        In case of drho, the array is allocated if not internally available and calculated from drhoa and drhob.
!> \param rho_set the object you want info about
!> \param pw_grid ...
!> \param pw_pool ...
!> \param owns_data ...
!> \param rho ...
!> \param drho ...
!> \param norm_drho ...
!> \param rhoa ...
!> \param rhob ...
!> \param norm_drhoa ...
!> \param norm_drhob ...
!> \param rho_1_3 ...
!> \param rhoa_1_3 ...
!> \param rhob_1_3 ...
!> \param laplace_rho ...
!> \param laplace_rhoa ...
!> \param laplace_rhob ...
!> \param drhoa ...
!> \param drhob ...
!> \param tau ...
!> \param tau_a ...
!> \param tau_b ...
! **************************************************************************************************
         SUBROUTINE xc_rho_set_recover_pw(rho_set, pw_grid, pw_pool, owns_data, rho, drho, norm_drho, &
                                          rhoa, rhob, norm_drhoa, norm_drhob, rho_1_3, rhoa_1_3, &
                                          rhob_1_3, laplace_rho, laplace_rhoa, laplace_rhob, drhoa, drhob, &
                                          tau, tau_a, tau_b)
            TYPE(xc_rho_set_type)                              :: rho_set
            TYPE(pw_r3d_rs_type), DIMENSION(3), OPTIONAL, INTENT(OUT) :: drho, drhoa, drhob
            TYPE(pw_r3d_rs_type), OPTIONAL, POINTER                   :: rho, norm_drho, rhoa, rhob, norm_drhoa, &
                                                                         norm_drhob, rho_1_3, rhoa_1_3, &
                                                                         rhob_1_3, laplace_rho, laplace_rhoa, &
                                                                         laplace_rhob, tau, tau_a, tau_b
            TYPE(pw_grid_type), POINTER, INTENT(IN)            :: pw_grid
            TYPE(pw_pool_type), POINTER, INTENT(IN)            :: pw_pool
            LOGICAL, INTENT(OUT)                               :: owns_data

            INTEGER                                            :: i

            #:for variable in ["rho", "drho", "norm_drho", "rhoa", "rhob", "norm_drhoa", "norm_drhob", "rho_1_3", "rhoa_1_3", "rhob_1_3", "laplace_rho", "laplace_rhoa", "laplace_rhob", "drhoa", "drhob", "tau", "tau_a", "tau_b"]
               $:recover(variable)
            #:endfor

         END SUBROUTINE xc_rho_set_recover_pw

         SUBROUTINE xc_rho_set_recover_pw_low(rho_pw, rho, pw_grid, pw_pool, rhoa, rhob)
            TYPE(pw_r3d_rs_type), INTENT(OUT)                  :: rho_pw
            REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
               POINTER                                         :: rho
            TYPE(pw_grid_type), INTENT(IN), POINTER            :: pw_grid
            TYPE(pw_pool_type), INTENT(IN), POINTER            :: pw_pool
            REAL(KIND=dp), DIMENSION(:, :, :), OPTIONAL, &
               POINTER                                         :: rhoa, rhob

            IF (ASSOCIATED(rho)) THEN
               CALL rho_pw%create(pw_grid=pw_grid, array_ptr=rho)
               NULLIFY (rho)
            ELSE IF (PRESENT(rhoa) .AND. PRESENT(rhob)) THEN
               CALL pw_pool%create_pw(rho_pw)
!$OMP PARALLEL WORKSHARE DEFAULT(NONE) SHARED(rho_pw,rhoa,rhob)
               rho_pw%array(:, :, :) = rhoa(:, :, :) + rhob(:, :, :)
!$OMP END PARALLEL WORKSHARE
            ELSE
               CALL cp_abort(__LOCATION__, "Either component or its spin parts (if applicable) "// &
                             "have to be associated in rho_set!")
            END IF

         END SUBROUTINE xc_rho_set_recover_pw_low

! **************************************************************************************************
!> \brief cleans (releases) most of the data stored in the rho_set giving back
!>      what it can to the pw_pool
!> \param rho_set the rho_set to be cleaned
!> \param pw_pool place to give back 3d arrays,...
!> \author Fawzi Mohamed
! **************************************************************************************************
         SUBROUTINE xc_rho_set_clean(rho_set, pw_pool)
            TYPE(xc_rho_set_type), INTENT(INOUT)               :: rho_set
            TYPE(pw_pool_type), POINTER                        :: pw_pool

            INTEGER                                            :: idir

            IF (rho_set%owns%rho) THEN
               CALL pw_pool%give_back_cr3d(rho_set%rho)
            ELSE
               NULLIFY (rho_set%rho)
            END IF
            IF (rho_set%owns%rho_1_3) THEN
               CALL pw_pool%give_back_cr3d(rho_set%rho_1_3)
            ELSE
               NULLIFY (rho_set%rho_1_3)
            END IF
            IF (rho_set%owns%drho) THEN
               DO idir = 1, 3
                  CALL pw_pool%give_back_cr3d(rho_set%drho(idir)%array)
               END DO
            ELSE
               DO idir = 1, 3
                  NULLIFY (rho_set%drho(idir)%array)
               END DO
            END IF
            IF (rho_set%owns%norm_drho) THEN
               CALL pw_pool%give_back_cr3d(rho_set%norm_drho)
            ELSE
               NULLIFY (rho_set%norm_drho)
            END IF
            IF (rho_set%owns%laplace_rho) THEN
               CALL pw_pool%give_back_cr3d(rho_set%laplace_rho)
            ELSE
               NULLIFY (rho_set%laplace_rho)
            END IF
            IF (rho_set%owns%tau) THEN
               CALL pw_pool%give_back_cr3d(rho_set%tau)
            ELSE
               NULLIFY (rho_set%tau)
            END IF
            IF (rho_set%owns%rho_spin) THEN
               CALL pw_pool%give_back_cr3d(rho_set%rhoa)
               CALL pw_pool%give_back_cr3d(rho_set%rhob)
            ELSE
               NULLIFY (rho_set%rhoa, rho_set%rhob)
            END IF
            IF (rho_set%owns%rho_spin_1_3) THEN
               CALL pw_pool%give_back_cr3d(rho_set%rhoa_1_3)
               CALL pw_pool%give_back_cr3d(rho_set%rhob_1_3)
            ELSE
               NULLIFY (rho_set%rhoa_1_3, rho_set%rhob_1_3)
            END IF
            IF (rho_set%owns%drho_spin) THEN
               DO idir = 1, 3
                  CALL pw_pool%give_back_cr3d(rho_set%drhoa(idir)%array)
                  CALL pw_pool%give_back_cr3d(rho_set%drhob(idir)%array)
               END DO
            ELSE
               DO idir = 1, 3
                  NULLIFY (rho_set%drhoa(idir)%array, rho_set%drhob(idir)%array)
               END DO
            END IF
            IF (rho_set%owns%laplace_rho_spin) THEN
               CALL pw_pool%give_back_cr3d(rho_set%laplace_rhoa)
               CALL pw_pool%give_back_cr3d(rho_set%laplace_rhob)
            ELSE
               NULLIFY (rho_set%laplace_rhoa, rho_set%laplace_rhob)
            END IF
            IF (rho_set%owns%norm_drho_spin) THEN
               CALL pw_pool%give_back_cr3d(rho_set%norm_drhoa)
               CALL pw_pool%give_back_cr3d(rho_set%norm_drhob)
            ELSE
               NULLIFY (rho_set%norm_drhoa, rho_set%norm_drhob)
            END IF
            IF (rho_set%owns%tau_spin) THEN
               CALL pw_pool%give_back_cr3d(rho_set%tau_a)
               CALL pw_pool%give_back_cr3d(rho_set%tau_b)
            ELSE
               NULLIFY (rho_set%tau_a, rho_set%tau_b)
            END IF

            CALL xc_rho_cflags_setall(rho_set%has, .FALSE.)
            CALL xc_rho_cflags_setall(rho_set%owns, .FALSE.)

         END SUBROUTINE xc_rho_set_clean

! **************************************************************************************************
!> \brief updates the given rho set with the density given by
!>      rho_r (and rho_g). The rho set will contain the components specified
!>      in needs
!> \param rho_set the rho_set to update
!> \param rho_r the new density (in r space)
!> \param rho_g the new density (in g space, needed for some
!>        derivatives)
!> \param tau ...
!> \param needs the components of rho that are needed
!> \param xc_deriv_method_id ...
!> \param xc_rho_smooth_id ...
!> \param pw_pool pool for the allocation of pw and array
!> \param spinflip ...
!> \param ground_state_rho_set present for a response density: its gradient is set to zero at the same grid points
!>        as the gradient of this ground-state density
! **************************************************************************************************
         SUBROUTINE xc_rho_set_update(rho_set, rho_r, rho_g, tau, needs, &
                                      xc_deriv_method_id, xc_rho_smooth_id, pw_pool, spinflip, &
                                      ground_state_rho_set)
            TYPE(xc_rho_set_type), INTENT(INOUT)               :: rho_set
            TYPE(pw_r3d_rs_type), DIMENSION(:), INTENT(IN)     :: rho_r
            TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
            TYPE(pw_r3d_rs_type), DIMENSION(:), INTENT(IN), &
               POINTER                                         :: tau
            TYPE(xc_rho_cflags_type), INTENT(IN)               :: needs
            INTEGER, INTENT(IN)                                :: xc_deriv_method_id, &
                                                                  xc_rho_smooth_id
            TYPE(pw_pool_type), POINTER                        :: pw_pool
            LOGICAL, OPTIONAL                                  :: spinflip
            TYPE(xc_rho_set_type), INTENT(IN), OPTIONAL        :: ground_state_rho_set

            REAL(KIND=dp), PARAMETER                           :: f13 = (1.0_dp/3.0_dp)

            INTEGER                                            :: i, idir, ispin, j, k, nspins
            LOGICAL                                            :: do_sf, gradient_f, my_rho_g_local, &
                                                                  needs_laplace, needs_rho_g
            REAL(KIND=dp)                                      :: rho_cutoff
            TYPE(pw_c1d_gs_type)                               :: my_rho_g, tmp_g
            TYPE(pw_r3d_rs_type), DIMENSION(2)                 :: laplace_rho_r, my_rho_r
            TYPE(pw_r3d_rs_type), DIMENSION(3, 2)              :: drho_r

            do_sf = .FALSE.
            IF (PRESENT(spinflip)) do_sf = spinflip

            IF (ANY(rho_set%local_bounds /= pw_pool%pw_grid%bounds_local)) THEN
               CPABORT("pw_pool cr3d have different size than expected")
            END IF
            nspins = SIZE(rho_r)
            rho_set%local_bounds = rho_r(1)%pw_grid%bounds_local
            rho_cutoff = 0.5_dp*rho_set%rho_cutoff

            my_rho_g_local = .FALSE.
            ! some checks
            SELECT CASE (nspins)
            CASE (1)
               IF (.NOT. do_sf) THEN
                  CPASSERT(.NOT. needs%rho_spin)
                  CPASSERT(.NOT. needs%drho_spin)
                  CPASSERT(.NOT. needs%norm_drho_spin)
                  CPASSERT(.NOT. needs%rho_spin_1_3)
                  CPASSERT(.NOT. needs%tau_spin)
                  CPASSERT(.NOT. needs%laplace_rho_spin)
               ELSE
                  CPASSERT(.NOT. needs%rho)
                  CPASSERT(.NOT. needs%drho)
                  CPASSERT(.NOT. needs%rho_1_3)
                  CPASSERT(.NOT. needs%tau)
                  CPASSERT(.NOT. needs%laplace_rho)
               END IF
            CASE (2)
               CPASSERT(.NOT. needs%rho)
               CPASSERT(.NOT. needs%drho)
               CPASSERT(.NOT. needs%rho_1_3)
               CPASSERT(.NOT. needs%tau)
               CPASSERT(.NOT. needs%laplace_rho)
            CASE default
               CPABORT("Unknown number of spin states")
            END SELECT

            CALL xc_rho_set_clean(rho_set, pw_pool=pw_pool)

            needs_laplace = (needs%laplace_rho .OR. needs%laplace_rho_spin)
            gradient_f = (needs%drho_spin .OR. needs%norm_drho_spin .OR. &
                          needs%drho .OR. needs%norm_drho .OR. &
                          needs_laplace)
            needs_rho_g = ((xc_deriv_method_id == xc_deriv_spline3 .OR. &
                            xc_deriv_method_id == xc_deriv_spline2 .OR. &
                            xc_deriv_method_id == xc_deriv_pw)) .AND. (gradient_f .OR. needs_laplace)
            IF ((gradient_f .AND. needs_laplace) .AND. &
                (xc_deriv_method_id /= xc_deriv_pw)) THEN
               CALL cp_abort(__LOCATION__, &
                             "MGGA functionals that require the Laplacian are "// &
                             "only compatible with 'XC_DERIV PW' and 'XC_SMOOTH_RHO NONE'")
            END IF

            IF (needs_rho_g) THEN
               CALL pw_pool%create_pw(tmp_g)
            END IF
            DO ispin = 1, nspins
               CALL pw_pool%create_pw(my_rho_r(ispin))
               ! introduce a smoothing kernel on the density
               IF (xc_rho_smooth_id == xc_rho_no_smooth) THEN
                  IF (needs_rho_g) THEN
                     IF (ASSOCIATED(rho_g)) THEN
                        my_rho_g_local = .FALSE.
                        my_rho_g = rho_g(ispin)
                     END IF
                  END IF

                  CALL pw_copy(rho_r(ispin), my_rho_r(ispin))
               ELSE
                  CALL xc_pw_smooth(rho_r(ispin), my_rho_r(ispin), xc_rho_smooth_id)
               END IF

               IF (gradient_f) THEN ! calculate the grad of rho
                  ! normally when you need the gradient you need the whole gradient
                  ! (for the partial integration)
                  ! deriv rho
                  DO idir = 1, 3
                     CALL pw_pool%create_pw(drho_r(idir, ispin))
                  END DO
                  IF (needs_rho_g) THEN
                     IF (.NOT. ASSOCIATED(my_rho_g%pw_grid)) THEN
                        my_rho_g_local = .TRUE.
                        CALL pw_pool%create_pw(my_rho_g)
                        CALL pw_transfer(my_rho_r(ispin), my_rho_g)
                     END IF
                     IF (.NOT. my_rho_g_local .AND. (xc_deriv_method_id == xc_deriv_spline2 .OR. &
                                                     xc_deriv_method_id == xc_deriv_spline3)) THEN
                        CALL pw_pool%create_pw(my_rho_g)
                        my_rho_g_local = .TRUE.
                        CALL pw_copy(rho_g(ispin), my_rho_g)
                     END IF
                  END IF
                  IF (needs%laplace_rho .OR. needs%laplace_rho_spin) THEN
                     CALL pw_pool%create_pw(laplace_rho_r(ispin))
                     CALL xc_pw_laplace(my_rho_g, pw_pool, xc_deriv_method_id, laplace_rho_r(ispin), tmp_g=tmp_g)
                  END IF
                  CALL xc_pw_gradient(my_rho_r(ispin), my_rho_g, tmp_g, drho_r(:, ispin), xc_deriv_method_id)

                  IF (needs_rho_g) THEN
                     IF (my_rho_g_local) THEN
                        my_rho_g_local = .FALSE.
                        CALL pw_pool%give_back_pw(my_rho_g)
                     END IF
                  END IF

                  IF (xc_deriv_method_id /= xc_deriv_pw) THEN
                     CALL pw_spline_scale_deriv(drho_r(:, ispin))
                  END IF

               END IF

            END DO

            IF (ASSOCIATED(tmp_g%pw_grid)) THEN
               CALL pw_pool%give_back_pw(tmp_g)
            END IF

            ! not for functionals with kinetic energy density or Laplacian, whose gradient terms the rule would cut
            IF (gradient_f .AND. .NOT. (needs%tau .OR. needs%tau_spin .OR. needs_laplace)) THEN
               CALL zero_gradient_where_density_vanishes_at_nucleus(rho_set, my_rho_r(1:nspins), drho_r(:, 1:nspins), &
                                                                    pw_pool, ground_state_rho_set)
            END IF

            SELECT CASE (nspins)
            CASE (1)
               IF (.NOT. do_sf) THEN
                  IF (needs%rho_1_3) THEN
                     CALL pw_pool%create_cr3d(rho_set%rho_1_3)
!$OMP                PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,my_rho_r)
                     DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                        DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                           DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                              rho_set%rho_1_3(i, j, k) = MAX(my_rho_r(1)%array(i, j, k), 0.0_dp)**f13
                           END DO
                        END DO
                     END DO
                     rho_set%owns%rho_1_3 = .TRUE.
                     rho_set%has%rho_1_3 = .TRUE.
                  END IF
                  IF (needs%rho) THEN
                     rho_set%rho => my_rho_r(1)%array
                     NULLIFY (my_rho_r(1)%array)
                     rho_set%owns%rho = .TRUE.
                     rho_set%has%rho = .TRUE.
                  END IF
                  IF (needs%norm_drho) THEN
                     CALL pw_pool%create_cr3d(rho_set%norm_drho)
!$OMP              PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,drho_r)
                     DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                        DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                           DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                              rho_set%norm_drho(i, j, k) = SQRT( &
                                                           drho_r(1, 1)%array(i, j, k)**2 + &
                                                           drho_r(2, 1)%array(i, j, k)**2 + &
                                                           drho_r(3, 1)%array(i, j, k)**2)
                           END DO
                        END DO
                     END DO
                     rho_set%owns%norm_drho = .TRUE.
                     rho_set%has%norm_drho = .TRUE.
                  END IF
                  IF (needs%laplace_rho) THEN
                     rho_set%laplace_rho => laplace_rho_r(1)%array
                     NULLIFY (laplace_rho_r(1)%array)
                     rho_set%owns%laplace_rho = .TRUE.
                     rho_set%has%laplace_rho = .TRUE.
                  END IF

                  IF (needs%drho) THEN
                     DO idir = 1, 3
                        rho_set%drho(idir)%array => drho_r(idir, 1)%array
                        NULLIFY (drho_r(idir, 1)%array)
                     END DO
                     rho_set%owns%drho = .TRUE.
                     rho_set%has%drho = .TRUE.
                  END IF
               ELSE
                  IF (needs%norm_drho) THEN
                     CALL pw_pool%create_cr3d(rho_set%norm_drho)
!$OMP              PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,drho_r)
                     DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                        DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                           DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                              rho_set%norm_drho(i, j, k) = SQRT( &
                                                           drho_r(1, 1)%array(i, j, k)**2 + &
                                                           drho_r(2, 1)%array(i, j, k)**2 + &
                                                           drho_r(3, 1)%array(i, j, k)**2)
                           END DO
                        END DO
                     END DO
                     rho_set%owns%norm_drho = .TRUE.
                     rho_set%has%norm_drho = .TRUE.
                  END IF
                  IF (needs%rho_spin) THEN

                     rho_set%rhoa => my_rho_r(1)%array
                     NULLIFY (my_rho_r(1)%array)

                     rho_set%owns%rho_spin = .TRUE.
                     rho_set%has%rho_spin = .TRUE.
                  END IF
                  IF (needs%norm_drho_spin) THEN
                     CALL pw_pool%create_cr3d(rho_set%norm_drhoa)
!$OMP              PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,drho_r)
                     DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                        DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                           DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                              rho_set%norm_drhoa(i, j, k) = SQRT( &
                                                            drho_r(1, 1)%array(i, j, k)**2 + &
                                                            drho_r(2, 1)%array(i, j, k)**2 + &
                                                            drho_r(3, 1)%array(i, j, k)**2)
                           END DO
                        END DO
                     END DO
                     rho_set%owns%norm_drho_spin = .TRUE.
                     rho_set%has%norm_drho_spin = .TRUE.
                  END IF
                  IF (needs%laplace_rho_spin) THEN
                     rho_set%laplace_rhoa => laplace_rho_r(1)%array
                     NULLIFY (laplace_rho_r(1)%array)

                     rho_set%owns%laplace_rho_spin = .TRUE.
                     rho_set%has%laplace_rho_spin = .TRUE.
                  END IF
                  IF (needs%drho_spin) THEN
                     DO idir = 1, 3
                        rho_set%drhoa(idir)%array => drho_r(idir, 1)%array
                        NULLIFY (drho_r(idir, 1)%array)
                     END DO
                     rho_set%owns%drho_spin = .TRUE.
                     rho_set%has%drho_spin = .TRUE.
                  END IF
               END IF
            CASE (2)
               IF (needs%rho_spin_1_3) THEN
                  CALL pw_pool%create_cr3d(rho_set%rhoa_1_3)
                  !assume that the bounds are the same?
!$OMP           PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,my_rho_r)
                  DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                     DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                        DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                           rho_set%rhoa_1_3(i, j, k) = MAX(my_rho_r(1)%array(i, j, k), 0.0_dp)**f13
                        END DO
                     END DO
                  END DO
                  CALL pw_pool%create_cr3d(rho_set%rhob_1_3)
                  !assume that the bounds are the same?
!$OMP           PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,my_rho_r)
                  DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                     DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                        DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                           rho_set%rhob_1_3(i, j, k) = MAX(my_rho_r(2)%array(i, j, k), 0.0_dp)**f13
                        END DO
                     END DO
                  END DO
                  rho_set%owns%rho_spin_1_3 = .TRUE.
                  rho_set%has%rho_spin_1_3 = .TRUE.
               END IF
               IF (needs%norm_drho) THEN

                  CALL pw_pool%create_cr3d(rho_set%norm_drho)
!$OMP           PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,drho_r)
                  DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                     DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                        DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                           rho_set%norm_drho(i, j, k) = SQRT( &
                                                        (drho_r(1, 1)%array(i, j, k) + drho_r(1, 2)%array(i, j, k))**2 + &
                                                        (drho_r(2, 1)%array(i, j, k) + drho_r(2, 2)%array(i, j, k))**2 + &
                                                        (drho_r(3, 1)%array(i, j, k) + drho_r(3, 2)%array(i, j, k))**2)
                        END DO
                     END DO
                  END DO

                  rho_set%owns%norm_drho = .TRUE.
                  rho_set%has%norm_drho = .TRUE.
               END IF
               IF (needs%rho_spin) THEN

                  rho_set%rhoa => my_rho_r(1)%array
                  NULLIFY (my_rho_r(1)%array)

                  rho_set%rhob => my_rho_r(2)%array
                  NULLIFY (my_rho_r(2)%array)

                  rho_set%owns%rho_spin = .TRUE.
                  rho_set%has%rho_spin = .TRUE.
               END IF
               IF (needs%norm_drho_spin) THEN

                  CALL pw_pool%create_cr3d(rho_set%norm_drhoa)
!$OMP           PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,drho_r)
                  DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                     DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                        DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                           rho_set%norm_drhoa(i, j, k) = SQRT( &
                                                         drho_r(1, 1)%array(i, j, k)**2 + &
                                                         drho_r(2, 1)%array(i, j, k)**2 + &
                                                         drho_r(3, 1)%array(i, j, k)**2)
                        END DO
                     END DO
                  END DO

                  CALL pw_pool%create_cr3d(rho_set%norm_drhob)
                  rho_set%owns%norm_drho_spin = .TRUE.
!$OMP           PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,k) SHARED(rho_set,drho_r)
                  DO k = rho_set%local_bounds(1, 3), rho_set%local_bounds(2, 3)
                     DO j = rho_set%local_bounds(1, 2), rho_set%local_bounds(2, 2)
                        DO i = rho_set%local_bounds(1, 1), rho_set%local_bounds(2, 1)
                           rho_set%norm_drhob(i, j, k) = SQRT( &
                                                         drho_r(1, 2)%array(i, j, k)**2 + &
                                                         drho_r(2, 2)%array(i, j, k)**2 + &
                                                         drho_r(3, 2)%array(i, j, k)**2)
                        END DO
                     END DO
                  END DO

                  rho_set%owns%norm_drho_spin = .TRUE.
                  rho_set%has%norm_drho_spin = .TRUE.
               END IF
               IF (needs%laplace_rho_spin) THEN
                  rho_set%laplace_rhoa => laplace_rho_r(1)%array
                  NULLIFY (laplace_rho_r(1)%array)

                  rho_set%laplace_rhob => laplace_rho_r(2)%array
                  NULLIFY (laplace_rho_r(2)%array)

                  rho_set%owns%laplace_rho_spin = .TRUE.
                  rho_set%has%laplace_rho_spin = .TRUE.
               END IF
               IF (needs%drho_spin) THEN
                  DO idir = 1, 3
                     rho_set%drhoa(idir)%array => drho_r(idir, 1)%array
                     NULLIFY (drho_r(idir, 1)%array)
                     rho_set%drhob(idir)%array => drho_r(idir, 2)%array
                     NULLIFY (drho_r(idir, 2)%array)
                  END DO
                  rho_set%owns%drho_spin = .TRUE.
                  rho_set%has%drho_spin = .TRUE.
               END IF
            END SELECT
            ! post cleanup
            DO ispin = 1, nspins
               IF (needs%laplace_rho .OR. needs%laplace_rho_spin) THEN
                  CALL pw_pool%give_back_pw(laplace_rho_r(ispin))
               END IF
               DO idir = 1, 3
                  CALL pw_pool%give_back_pw(drho_r(idir, ispin))
               END DO
            END DO
            DO ispin = 1, nspins
               CALL pw_pool%give_back_pw(my_rho_r(ispin))
            END DO

            ! tau part
            IF (needs%tau .OR. needs%tau_spin) THEN
               CPASSERT(ASSOCIATED(tau))
               DO ispin = 1, nspins
                  CPASSERT(ASSOCIATED(tau(ispin)%array))
               END DO
            END IF
            IF (needs%tau) THEN
               rho_set%tau => tau(1)%array
               rho_set%owns%tau = .FALSE.
               rho_set%has%tau = .TRUE.
            END IF
            IF (needs%tau_spin) THEN
               rho_set%tau_a => tau(1)%array
               rho_set%tau_b => tau(2)%array
               rho_set%owns%tau_spin = .FALSE.
               rho_set%has%tau_spin = .TRUE.
            END IF

            CPASSERT(xc_rho_cflags_equal(rho_set%has, needs))

         END SUBROUTINE xc_rho_set_update

! **************************************************************************************************
!> \brief Sets the density gradient of all spins to zero at grid points where the density nearly vanishes while the
!>        neighbouring grid points carry density: the total density is above the density cutoff and below 1 % of the
!>        mean density of the six nearest grid neighbours, and that mean is above 1e-3 (the 1e-3 excludes the
!>        plane-wave ringing in the density tails). This is the case for a nucleus on a grid point with GTH
!>        pseudopotentials, where the valence density of e.g. O, Na or Fe has a minimum with rho ~ 0 and
!>        |grad rho| ~ 0. In the GGA potential, grad rho is multiplied by a factor that diverges for rho -> 0 (PBE
!>        exchange and correlation: proportional to rho^(-4/3)), so numerical noise in grad rho at this grid point
!>        gives a large potential and the SCF converges poorly. The functional is evaluated without gradient at
!>        these points, in energy and potential alike. A response density gets its gradient set to zero at the
!>        points of the ground-state density, as the derivative of this functional requires.
!> \param rho_set the points are stored here (ground-state density) or copied here (response density)
!> \param rho_r densities of all spins
!> \param drho_r gradients of all spins, set to zero at these points
!> \param pw_pool ...
!> \param ground_state_rho_set present for a response density: the ground-state density with its points
! **************************************************************************************************
         SUBROUTINE zero_gradient_where_density_vanishes_at_nucleus(rho_set, rho_r, drho_r, pw_pool, ground_state_rho_set)
            TYPE(xc_rho_set_type), INTENT(INOUT)               :: rho_set
            TYPE(pw_r3d_rs_type), DIMENSION(:), INTENT(IN)     :: rho_r
            TYPE(pw_r3d_rs_type), DIMENSION(:, :), &
               INTENT(INOUT)                                   :: drho_r
            TYPE(pw_pool_type), POINTER                        :: pw_pool
            TYPE(xc_rho_set_type), INTENT(IN), OPTIONAL        :: ground_state_rho_set

            REAL(KIND=dp), PARAMETER :: maximum_fraction_of_neighbour_density = 1.0E-2_dp, &
                                        minimum_neighbour_density = 1.0E-3_dp

            INTEGER                                            :: i, idir, ig, ip, ispin, j, k, &
                                                                  number_of_points, pass, unit_nr
            TYPE(cp_logger_type), POINTER                      :: logger
            TYPE(pw_c1d_gs_type)                               :: rho_total_g
            TYPE(pw_r3d_rs_type)                               :: rho_neighbours, rho_total

            IF (ALLOCATED(rho_set%grid_points_without_gradient)) DEALLOCATE (rho_set%grid_points_without_gradient)
            IF (PRESENT(ground_state_rho_set)) THEN
               CPASSERT(ALLOCATED(ground_state_rho_set%grid_points_without_gradient))
               CPASSERT(ALL(ground_state_rho_set%local_bounds == rho_set%local_bounds))
               ALLOCATE (rho_set%grid_points_without_gradient(3, SIZE(ground_state_rho_set%grid_points_without_gradient, 2)))
               rho_set%grid_points_without_gradient(:, :) = ground_state_rho_set%grid_points_without_gradient(:, :)
            ELSE
               CALL pw_pool%create_pw(rho_total)
               CALL pw_pool%create_pw(rho_neighbours)
               CALL pw_copy(rho_r(1), rho_total)
               DO ispin = 2, SIZE(rho_r)
                  CALL pw_axpy(rho_r(ispin), rho_total)
               END DO
               IF (ALL(rho_total%pw_grid%bounds_local(:, 2:3) == rho_total%pw_grid%bounds(:, 2:3))) THEN
                  ! every MPI rank holds complete yz planes (default distribution): mean over the six nearest grid
                  ! neighbours in real space
                  CALL pw_zero(rho_neighbours)
                  CALL pw_nn_smear_r(rho_total, rho_neighbours, [0.0_dp, 1.0_dp/6.0_dp, 0.0_dp, 0.0_dp])
               ELSE
                  ! grid distributed along x and y (more MPI ranks than grid planes): same mean in reciprocal space
                  CALL pw_pool%create_pw(rho_total_g)
                  CALL pw_transfer(rho_total, rho_total_g)
                  ! mean over the six nearest grid neighbours (shift theorem): rho(G) times the mean of cos(2 pi m_d / N_d),
                  ! m_d the Miller index of G along grid direction d, N_d the number of grid points along d
                  DO ig = 1, SIZE(rho_total_g%array)
                     rho_total_g%array(ig) = rho_total_g%array(ig)* &
                                             SUM(COS(twopi*REAL(rho_total_g%pw_grid%g_hat(:, ig), KIND=dp)/ &
                                                     REAL(rho_total_g%pw_grid%npts, KIND=dp)))/3.0_dp
                  END DO
                  CALL pw_transfer(rho_total_g, rho_neighbours)
                  CALL pw_pool%give_back_pw(rho_total_g)
               END IF

               ! first pass: number of points, second pass: their local grid indices
               DO pass = 1, 2
                  ip = 0
                  DO k = LBOUND(rho_total%array, 3), UBOUND(rho_total%array, 3)
                     DO j = LBOUND(rho_total%array, 2), UBOUND(rho_total%array, 2)
                        DO i = LBOUND(rho_total%array, 1), UBOUND(rho_total%array, 1)
                           IF (rho_total%array(i, j, k) > rho_set%rho_cutoff .AND. &
                               rho_neighbours%array(i, j, k) > minimum_neighbour_density .AND. &
                               rho_total%array(i, j, k) < maximum_fraction_of_neighbour_density*rho_neighbours%array(i, j, k)) THEN
                              ip = ip + 1
                              IF (pass == 2) rho_set%grid_points_without_gradient(:, ip) = [i, j, k]
                           END IF
                        END DO
                     END DO
                  END DO
                  IF (pass == 1) ALLOCATE (rho_set%grid_points_without_gradient(3, ip))
               END DO

               CALL pw_pool%give_back_pw(rho_total)
               CALL pw_pool%give_back_pw(rho_neighbours)

               logger => cp_get_default_logger()
               IF (logger%iter_info%print_level >= high_print_level) THEN
                  number_of_points = SIZE(rho_set%grid_points_without_gradient, 2)
                  CALL pw_pool%pw_grid%para%group%sum(number_of_points)
                  unit_nr = cp_logger_get_default_io_unit(logger)
                  IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T71,I10)') &
                     "XC| Grid points with rho ~ 0 at a nucleus, gradient set to zero", number_of_points
               END IF
            END IF

            DO ip = 1, SIZE(rho_set%grid_points_without_gradient, 2)
               i = rho_set%grid_points_without_gradient(1, ip)
               j = rho_set%grid_points_without_gradient(2, ip)
               k = rho_set%grid_points_without_gradient(3, ip)
               DO ispin = 1, SIZE(drho_r, 2)
                  DO idir = 1, 3
                     drho_r(idir, ispin)%array(i, j, k) = 0.0_dp
                  END DO
               END DO
            END DO

         END SUBROUTINE zero_gradient_where_density_vanishes_at_nucleus

      END MODULE xc_rho_set_types
