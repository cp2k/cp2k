!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
MODULE mt_util
   USE bibliography,                    ONLY: Martyna1999,&
                                              cite_reference
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE mathconstants,                   ONLY: fourpi,&
                                              oorootpi,&
                                              pi
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_transfer,&
                                              pw_zero
   USE pw_pool_types,                   ONLY: pw_pool_create,&
                                              pw_pool_release,&
                                              pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE
   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .TRUE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'mt_util'

   INTEGER, PARAMETER, PUBLIC               :: MT2D = 1101, &
                                               MT1D = 1102, &
                                               MT0D = 1103

   PUBLIC :: MTin_create_screen_fn, slab_kernel_strain
CONTAINS

! **************************************************************************************************
!> \brief In-plane strain derivative of the Coulomb kernel of a slab (PSOLVER ANALYTIC or MT):
!>
!>        K(G) = 4 pi/G**2 (1 - q)
!>
!>        with q = (-1)**n_z exp(-G_parallel L/2) for ANALYTIC (n_z: Miller index) and
!>             q = cos(G_z L/2) exp(-G_parallel L/2) for MT, z: direction normal to the slab.
!>        Both are the same if the nonperiodic cell vector is parallel to z.
!>        In-plane strain changes neither n_z, G_z nor L:
!>
!>        dK/dstrain_ab = 4 pi/G**2 G_a G_b (2 (1 - q)/G**2 - q L/(2 G_parallel))
!>
!> \param g Reciprocal vector.
!> \param special_dimension Cartesian direction normal to the slab.
!> \param slab_size Cell thickness L in the nonperiodic direction, fixed for in-plane strain.
!> \param kernel Coulomb kernel K(G) of the Poisson solver.
!> \param strain dK/dstrain_ab, zero for the direction normal to the slab.
! **************************************************************************************************
   SUBROUTINE slab_kernel_strain(g, special_dimension, slab_size, kernel, strain)
      REAL(KIND=dp), INTENT(IN)                          :: g(3)
      INTEGER, INTENT(IN)                                :: special_dimension
      REAL(KIND=dp), INTENT(IN)                          :: slab_size, kernel
      REAL(KIND=dp), INTENT(OUT)                         :: strain(3, 3)

      INTEGER                                            :: alpha, beta
      REAL(KIND=dp)                                      :: g2, k, parallel(3), q

      CPASSERT(special_dimension >= 1 .AND. special_dimension <= 3)
      CPASSERT(slab_size > 0.0_dp)
      strain = 0.0_dp
      parallel = g
      parallel(special_dimension) = 0.0_dp
      k = NORM2(parallel)
      ! For k=0 (also G=0) the reciprocal vector is unchanged by every in-plane strain.
      IF (k == 0.0_dp) RETURN
      g2 = SUM(g**2)
      q = 1.0_dp - kernel*g2/fourpi
      DO alpha = 1, 3
         IF (alpha == special_dimension) CYCLE
         DO beta = alpha, 3
            IF (beta == special_dimension) CYCLE
            strain(alpha, beta) = g(alpha)*g(beta)/g2*(2.0_dp*kernel - fourpi*q*slab_size/(2.0_dp*k))
            strain(beta, alpha) = strain(alpha, beta)
         END DO
      END DO
   END SUBROUTINE slab_kernel_strain

! **************************************************************************************************
!> \brief Initialize the Martyna && Tuckerman Poisson Solver
!> \param screen_function ...
!> \param pw_pool ...
!> \param method ...
!> \param alpha ...
!> \param special_dimension ...
!> \param slab_size ...
!> \param super_ref_pw_grid ...
!> \author Teodoro Laino (16.06.2004)
! **************************************************************************************************
   SUBROUTINE MTin_create_screen_fn(screen_function, pw_pool, method, alpha, &
                                    special_dimension, slab_size, super_ref_pw_grid)
      TYPE(pw_c1d_gs_type), POINTER                      :: screen_function
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      INTEGER, INTENT(IN)                                :: method
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      INTEGER, INTENT(IN)                                :: special_dimension
      REAL(KIND=dp), INTENT(IN)                          :: slab_size
      TYPE(pw_grid_type), POINTER                        :: super_ref_pw_grid

      CHARACTER(LEN=*), PARAMETER :: routineN = 'MTin_create_screen_fn'

      INTEGER                                            :: handle, ig, ix, iy, iz
      REAL(KIND=dp)                                      :: alpha2, g2, g3d, gxy, gz, zlength
      TYPE(pw_c1d_gs_type), POINTER                      :: Vlocg
      TYPE(pw_pool_type), POINTER                        :: pw_pool_aux
      TYPE(pw_r3d_rs_type), POINTER                      :: Vloc

      CALL timeset(routineN, handle)
      NULLIFY (Vloc, Vlocg, pw_pool_aux)
      !
      ! For Martyna-Tuckerman we set up an auxiliary pw_pool at an higher cutoff
      !
      CALL cite_reference(Martyna1999)
      IF (ASSOCIATED(super_ref_pw_grid)) THEN
         CALL pw_pool_create(pw_pool_aux, pw_grid=super_ref_pw_grid)
      END IF
      NULLIFY (screen_function)
      ALLOCATE (screen_function)
      CALL pw_pool%create_pw(screen_function)
      CALL pw_zero(screen_function)
      SELECT CASE (method)
      CASE (MT0D)
         NULLIFY (Vloc, Vlocg)
         ALLOCATE (Vloc, Vlocg)
         IF (ASSOCIATED(pw_pool_aux)) THEN
            CALL pw_pool_aux%create_pw(Vloc)
            CALL pw_pool_aux%create_pw(Vlocg)
         ELSE
            CALL pw_pool%create_pw(Vloc)
            CALL pw_pool%create_pw(Vlocg)
         END IF
         CALL mt0din(Vloc, alpha)
         CALL pw_transfer(Vloc, Vlocg)
         CALL pw_axpy(Vlocg, screen_function)
         IF (ASSOCIATED(pw_pool_aux)) THEN
            CALL pw_pool_aux%give_back_pw(Vloc)
            CALL pw_pool_aux%give_back_pw(Vlocg)
         ELSE
            CALL pw_pool%give_back_pw(Vloc)
            CALL pw_pool%give_back_pw(Vlocg)
         END IF
         DEALLOCATE (Vloc, Vlocg)
         !
         ! Get rid of the analytical FT of the erf(a*r)/r
         !
         alpha2 = alpha*alpha
!$OMP PARALLEL DO IF(screen_function%pw_grid%ngpts_cut_local >= 8192) DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(screen_function,alpha2) PRIVATE(g2,g3d)
         DO ig = screen_function%pw_grid%first_gne0, screen_function%pw_grid%ngpts_cut_local
            g2 = screen_function%pw_grid%gsq(ig)
            g3d = fourpi/g2
            screen_function%array(ig) = screen_function%array(ig) - g3d*EXP(-g2/(4.0E0_dp*alpha2))
         END DO
!$OMP END PARALLEL DO
         IF (screen_function%pw_grid%have_g0) THEN
            screen_function%array(1) = screen_function%array(1) + fourpi/(4.0E0_dp*alpha2)
         END IF
      CASE (MT2D)
         iz = special_dimension ! iz is the direction with NO PBC
         ix = MOD(iz, 3) + 1
         iy = MOD(iz + 1, 3) + 1
         zlength = slab_size ! zlength is the thickness of the cell
!$OMP PARALLEL DO IF(screen_function%pw_grid%ngpts_cut_local >= 8192) DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(screen_function,ix,iy,iz,zlength) PRIVATE(gz,g2,gxy,g3d)
         DO ig = screen_function%pw_grid%first_gne0, screen_function%pw_grid%ngpts_cut_local
            gz = screen_function%pw_grid%g(iz, ig)
            g2 = screen_function%pw_grid%gsq(ig)
            ! not SQRT(g2 - gz*gz): with fused multiply-add, this is not exactly 0 for G normal to the slab
            gxy = SQRT(screen_function%pw_grid%g(ix, ig)**2 + screen_function%pw_grid%g(iy, ig)**2)
            g3d = fourpi/g2
            screen_function%array(ig) = -g3d*COS(gz*zlength/2.0_dp)*EXP(-gxy*zlength/2.0_dp)
         END DO
!$OMP END PARALLEL DO
         IF (screen_function%pw_grid%have_g0) screen_function%array(1) = pi*zlength*zlength/2.0_dp
      CASE (MT1D)
         iz = special_dimension ! iz is the direction with PBC
         CALL mt1din(screen_function)
         CPABORT("MT1D unimplemented")
      END SELECT
      CALL pw_pool_release(pw_pool_aux)
      CALL timestop(handle)
   END SUBROUTINE MTin_create_screen_fn

! **************************************************************************************************
!> \brief Calculates the Tuckerman Green's function in reciprocal space
!>      according the scheme published on:
!>      Martyna and Tuckerman, J. Chem. Phys. Vol. 110, No. 6, 2810-2821
!> \param Vloc ...
!> \param alpha ...
!> \author Teodoro Laino (09.03.2005)
! **************************************************************************************************
   SUBROUTINE mt0din(Vloc, alpha)
      TYPE(pw_r3d_rs_type), POINTER                      :: Vloc
      REAL(KIND=dp), INTENT(IN)                          :: alpha

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'mt0din'

      INTEGER                                            :: handle, i, j, k
      INTEGER, DIMENSION(:), POINTER                     :: glb
      INTEGER, DIMENSION(:, :), POINTER                  :: bo
      REAL(KIND=dp)                                      :: dx, dy, dz, fact, omega, r, r2, x, y, &
                                                            y2, z, z2
      REAL(KIND=dp), DIMENSION(3)                        :: box, box2
      TYPE(pw_grid_type), POINTER                        :: grid

      CALL timeset(routineN, handle)

      grid => Vloc%pw_grid
      bo => grid%bounds_local
      glb => grid%bounds(1, :)
      Vloc%array = 0.0_dp
      box = REAL(grid%npts, KIND=dp)*grid%dr
      box2 = box/2.0_dp
      omega = PRODUCT(box)
      fact = omega
      dx = grid%dr(1)
      dy = grid%dr(2)
      dz = grid%dr(3)
!$OMP PARALLEL DO IF(SIZE(Vloc%array,KIND=int_8) >= 8192) DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(Vloc,bo,glb,dx,dy,dz,box,box2,alpha,fact) PRIVATE(j,i,x,y,z,y2,z2,r,r2)
      DO k = bo(1, 3), bo(2, 3)
         z = REAL(k - glb(3), dp)*dz; IF (z > box2(3)) z = box(3) - z
         z2 = z*z
         DO j = bo(1, 2), bo(2, 2)
            y = REAL(j - glb(2), dp)*dy; IF (y > box2(2)) y = box(2) - y
            y2 = y*y
            DO i = bo(1, 1), bo(2, 1)
               x = REAL(i - glb(1), dp)*dx; IF (x > box2(1)) x = box(1) - x
               r2 = x*x + y2 + z2
               r = SQRT(r2)
               IF (r > 1.0E-10_dp) THEN
                  Vloc%array(i, j, k) = erf(alpha*r)/r*fact
               ELSE
                  Vloc%array(i, j, k) = 2.0_dp*alpha*oorootpi*fact
               END IF
            END DO
         END DO
      END DO
!$OMP END PARALLEL DO
      CALL timestop(handle)
   END SUBROUTINE Mt0din

! **************************************************************************************************
!> \brief Calculates the Tuckerman Green's function in reciprocal space
!>      according the scheme published on:
!>      Martyna and Tuckerman, J. Chem. Phys. Vol. 121, No. 23, 11949
!> \param screen_function ...
!> \author Teodoro Laino (11.2005)
! **************************************************************************************************
   SUBROUTINE mt1din(screen_function)
      TYPE(pw_c1d_gs_type), POINTER                      :: screen_function

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'mt1din'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: dx, dy, dz, omega
      REAL(KIND=dp), DIMENSION(3)                        :: box, box2
      TYPE(pw_grid_type), POINTER                        :: grid

      CALL timeset(routineN, handle)
      grid => screen_function%pw_grid
      box = REAL(grid%npts, KIND=dp)*grid%dr
      box2 = box/2.0_dp
      omega = PRODUCT(box)
      dx = grid%dr(1)
      dy = grid%dr(2)
      dz = grid%dr(3)

      CALL timestop(handle)
   END SUBROUTINE mt1din

END MODULE mt_util
