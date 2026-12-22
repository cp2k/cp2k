!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \par History
!>      none
! **************************************************************************************************
MODULE constraint_3x3

   USE constraint_fxd,                  ONLY: solve_multiplier_equations
   USE constraint_util,                 ONLY: check_distance
   USE kinds,                           ONLY: dp
   USE molecule_kind_types,             ONLY: g3x3_constraint_type,&
                                              get_molecule_kind,&
                                              molecule_kind_type
   USE molecule_types,                  ONLY: get_molecule,&
                                              global_constraint_type,&
                                              local_g3x3_constraint_type,&
                                              molecule_type
   USE particle_types,                  ONLY: particle_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE
   PUBLIC :: shake_3x3_int, &
             rattle_3x3_int, &
             shake_roll_3x3_int, &
             rattle_roll_3x3_int, &
             shake_3x3_ext, &
             rattle_3x3_ext, &
             shake_roll_3x3_ext, &
             rattle_roll_3x3_ext, &
             check_3x3

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'constraint_3x3'

CONTAINS

! **************************************************************************************************
!> \brief Evaluate the position or velocity residuals of the constraints
!> \param g3x3_list ...
!> \param first_atom ...
!> \param particle_set ...
!> \param imass ...
!> \param max_sigma ...
!> \param pos ...
!> \param vel ...
!> \param veps ...
! **************************************************************************************************
   SUBROUTINE check_3x3(g3x3_list, first_atom, particle_set, imass, max_sigma, pos, vel, veps)
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      INTEGER, INTENT(IN)                                :: first_atom
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: pos(:, :), vel(:, :), veps(:, :)

      INTEGER                                            :: atoms(3), iconst

      DO iconst = 1, SIZE(g3x3_list)
         IF (g3x3_list(iconst)%restraint%active) CYCLE
         atoms = first_atom - 1 + [g3x3_list(iconst)%a, g3x3_list(iconst)%b, g3x3_list(iconst)%c]
         CALL check_distance(atoms(1), atoms(2), g3x3_list(iconst)%dab, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
         CALL check_distance(atoms(1), atoms(3), g3x3_list(iconst)%dac, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
         CALL check_distance(atoms(2), atoms(3), g3x3_list(iconst)%dbc, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
      END DO
   END SUBROUTINE check_3x3

! **************************************************************************************************
!> \brief ...
!> \param molecule ...
!> \param pos ...
!> \param vel ...
!> \param dt ...
!> \param ishake ...
!> \param imass ...
!> \param max_sigma ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE shake_3x3_int(molecule, pos, vel, dt, ishake, &
                            imass, max_sigma)

      TYPE(molecule_type), POINTER                       :: molecule
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: first_atom, ng3x3
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind

      molecule_kind => molecule%molecule_kind
      CALL get_molecule_kind(molecule_kind, ng3x3=ng3x3, g3x3_list=g3x3_list)
      CALL get_molecule(molecule, first_atom=first_atom, lg3x3=lg3x3)
      ! Real Shake
      CALL shake_3x3_low(g3x3_list, lg3x3, first_atom, ng3x3, &
                         pos, vel, dt, ishake, imass, max_sigma)

   END SUBROUTINE shake_3x3_int

! **************************************************************************************************
!> \brief ...
!> \param molecule ...
!> \param pos ...
!> \param vel ...
!> \param r_shake ...
!> \param v_shake ...
!> \param dt ...
!> \param ishake ...
!> \param imass ...
!> \param max_sigma ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE shake_roll_3x3_int(molecule, pos, vel, r_shake, &
                                 v_shake, dt, ishake, imass, max_sigma)

      TYPE(molecule_type), POINTER                       :: molecule
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_shake, v_shake
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: first_atom, ng3x3
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind

      molecule_kind => molecule%molecule_kind
      CALL get_molecule_kind(molecule_kind, ng3x3=ng3x3, g3x3_list=g3x3_list)
      CALL get_molecule(molecule, first_atom=first_atom, lg3x3=lg3x3)
      ! Real Shake
      CALL shake_roll_3x3_low(g3x3_list, lg3x3, first_atom, ng3x3, &
                              pos, vel, r_shake, v_shake, dt, ishake, imass, max_sigma)

   END SUBROUTINE shake_roll_3x3_int

! **************************************************************************************************
!> \brief ...
!> \param molecule ...
!> \param particle_set ...
!> \param vel ...
!> \param r_rattle ...
!> \param dt ...
!> \param irattle ...
!> \param veps ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_roll_3x3_int(molecule, particle_set, vel, r_rattle, dt, irattle, veps, imass)

      TYPE(molecule_type), POINTER                       :: molecule
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_rattle
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: veps, imass

      INTEGER                                            :: first_atom
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind

      molecule_kind => molecule%molecule_kind
      CALL get_molecule_kind(molecule_kind, g3x3_list=g3x3_list)
      CALL get_molecule(molecule, first_atom=first_atom, lg3x3=lg3x3)
      ! Real Rattle
      CALL rattle_roll_3x3_low(g3x3_list, lg3x3, first_atom, &
                               particle_set, vel, r_rattle, dt, irattle, veps, imass)

   END SUBROUTINE rattle_roll_3x3_int

! **************************************************************************************************
!> \brief ...
!> \param molecule ...
!> \param particle_set ...
!> \param vel ...
!> \param dt ...
!> \param irattle ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_3x3_int(molecule, particle_set, vel, dt, irattle, imass)

      TYPE(molecule_type), POINTER                       :: molecule
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass

      INTEGER                                            :: first_atom
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind

      molecule_kind => molecule%molecule_kind
      CALL get_molecule_kind(molecule_kind, g3x3_list=g3x3_list)
      CALL get_molecule(molecule, first_atom=first_atom, lg3x3=lg3x3)
      ! Real Rattle
      CALL rattle_3x3_low(g3x3_list, lg3x3, first_atom, &
                          particle_set, vel, dt, irattle, imass)

   END SUBROUTINE rattle_3x3_int

! **************************************************************************************************
!> \brief ...
!> \param gci ...
!> \param pos ...
!> \param vel ...
!> \param dt ...
!> \param ishake ...
!> \param imass ...
!> \param max_sigma ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE shake_3x3_ext(gci, pos, vel, dt, ishake, &
                            imass, max_sigma)

      TYPE(global_constraint_type), POINTER              :: gci
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: first_atom, ng3x3
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)

      first_atom = 1
      ng3x3 = gci%ng3x3
      g3x3_list => gci%g3x3_list
      lg3x3 => gci%lg3x3
      ! Real Shake
      CALL shake_3x3_low(g3x3_list, lg3x3, first_atom, ng3x3, &
                         pos, vel, dt, ishake, imass, max_sigma)

   END SUBROUTINE shake_3x3_ext

! **************************************************************************************************
!> \brief ...
!> \param gci ...
!> \param pos ...
!> \param vel ...
!> \param r_shake ...
!> \param v_shake ...
!> \param dt ...
!> \param ishake ...
!> \param imass ...
!> \param max_sigma ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE shake_roll_3x3_ext(gci, pos, vel, r_shake, &
                                 v_shake, dt, ishake, imass, max_sigma)

      TYPE(global_constraint_type), POINTER              :: gci
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_shake, v_shake
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: first_atom, ng3x3
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)

      first_atom = 1
      ng3x3 = gci%ng3x3
      g3x3_list => gci%g3x3_list
      lg3x3 => gci%lg3x3
      ! Real Shake
      CALL shake_roll_3x3_low(g3x3_list, lg3x3, first_atom, ng3x3, &
                              pos, vel, r_shake, v_shake, dt, ishake, imass, max_sigma)

   END SUBROUTINE shake_roll_3x3_ext

! **************************************************************************************************
!> \brief ...
!> \param gci ...
!> \param particle_set ...
!> \param vel ...
!> \param r_rattle ...
!> \param dt ...
!> \param irattle ...
!> \param veps ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_roll_3x3_ext(gci, particle_set, vel, r_rattle, dt, irattle, veps, imass)

      TYPE(global_constraint_type), POINTER              :: gci
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_rattle
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: veps, imass

      INTEGER                                            :: first_atom
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)

      first_atom = 1
      g3x3_list => gci%g3x3_list
      lg3x3 => gci%lg3x3
      ! Real Rattle
      CALL rattle_roll_3x3_low(g3x3_list, lg3x3, first_atom, &
                               particle_set, vel, r_rattle, dt, irattle, veps, imass)

   END SUBROUTINE rattle_roll_3x3_ext

! **************************************************************************************************
!> \brief ...
!> \param gci ...
!> \param particle_set ...
!> \param vel ...
!> \param dt ...
!> \param irattle ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_3x3_ext(gci, particle_set, vel, dt, irattle, imass)

      TYPE(global_constraint_type), POINTER              :: gci
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass

      INTEGER                                            :: first_atom
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)

      first_atom = 1
      g3x3_list => gci%g3x3_list
      lg3x3 => gci%lg3x3
      ! Real Rattle
      CALL rattle_3x3_low(g3x3_list, lg3x3, first_atom, &
                          particle_set, vel, dt, irattle, imass)

   END SUBROUTINE rattle_3x3_ext

! **************************************************************************************************
!> \brief ...
!> \param g3x3_list ...
!> \param lg3x3 ...
!> \param first_atom ...
!> \param ng3x3 ...
!> \param pos ...
!> \param vel ...
!> \param dt ...
!> \param ishake ...
!> \param imass ...
!> \param max_sigma ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE shake_3x3_low(g3x3_list, lg3x3, first_atom, ng3x3, &
                            pos, vel, dt, ishake, imass, max_sigma)

      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)
      INTEGER, INTENT(IN)                                :: first_atom, ng3x3
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: iconst, index_a, index_b, index_c
      REAL(KIND=dp)                                      :: dtby2, dtsqby2, idtsq, sigma
      REAL(KIND=dp), DIMENSION(3)                        :: fc1, fc2, fc3, imass1, imass2, imass3, &
                                                            r0_12, r0_13, r0_23, r1, r12, r13, r2, &
                                                            r23, r3, v1, v2, v3, vec
      REAL(KIND=dp), DIMENSION(3, 1)                     :: bvec
      REAL(KIND=dp), DIMENSION(3, 3)                     :: amat

      dtsqby2 = dt*dt*.5_dp
      idtsq = 1.0_dp/dt/dt
      dtby2 = dt*.5_dp
      DO iconst = 1, ng3x3
         IF (g3x3_list(iconst)%restraint%active) CYCLE
         index_a = g3x3_list(iconst)%a + first_atom - 1
         index_b = g3x3_list(iconst)%b + first_atom - 1
         index_c = g3x3_list(iconst)%c + first_atom - 1
         imass1(:) = imass(:, index_a)
         imass2(:) = imass(:, index_b)
         imass3(:) = imass(:, index_c)
         IF (ishake == 1) THEN
            lg3x3(iconst)%lambda_old = 0.0_dp
            lg3x3(iconst)%fa = -2.0_dp*(lg3x3(iconst)%ra_old - &
                                        lg3x3(iconst)%rb_old)
            lg3x3(iconst)%fb = -2.0_dp*(lg3x3(iconst)%ra_old - &
                                        lg3x3(iconst)%rc_old)
            lg3x3(iconst)%fc = -2.0_dp*(lg3x3(iconst)%rb_old - &
                                        lg3x3(iconst)%rc_old)
         END IF
         ! Positions without the constraint forces applied so far (other constraints can move the atoms between two iterations)
         fc1 = lg3x3(iconst)%lambda_old(1)*lg3x3(iconst)%fa + &
               lg3x3(iconst)%lambda_old(2)*lg3x3(iconst)%fb
         fc2 = -lg3x3(iconst)%lambda_old(1)*lg3x3(iconst)%fa + &
               lg3x3(iconst)%lambda_old(3)*lg3x3(iconst)%fc
         fc3 = -lg3x3(iconst)%lambda_old(2)*lg3x3(iconst)%fb - &
               lg3x3(iconst)%lambda_old(3)*lg3x3(iconst)%fc
         r1(:) = pos(:, index_a) - imass1*dtsqby2*fc1
         r2(:) = pos(:, index_b) - imass2*dtsqby2*fc2
         r3(:) = pos(:, index_c) - imass3*dtsqby2*fc3
         r0_12(:) = r1 - r2
         r0_13(:) = r1 - r3
         r0_23(:) = r2 - r3
         ! construct matrix
         amat(1, 1) = DOT_PRODUCT((imass1 + imass2)*r0_12, lg3x3(iconst)%fa)
         amat(1, 2) = DOT_PRODUCT(imass1*r0_12, lg3x3(iconst)%fb)
         amat(1, 3) = -DOT_PRODUCT(imass2*r0_12, lg3x3(iconst)%fc)
         amat(2, 1) = DOT_PRODUCT(imass1*r0_13, lg3x3(iconst)%fa)
         amat(2, 2) = DOT_PRODUCT((imass1 + imass3)*r0_13, lg3x3(iconst)%fb)
         amat(2, 3) = DOT_PRODUCT(imass3*r0_13, lg3x3(iconst)%fc)
         amat(3, 1) = -DOT_PRODUCT(imass2*r0_23, lg3x3(iconst)%fa)
         amat(3, 2) = DOT_PRODUCT(imass3*r0_23, lg3x3(iconst)%fb)
         amat(3, 3) = DOT_PRODUCT((imass3 + imass2)*r0_23, lg3x3(iconst)%fc)
         ! Iterate until convergence
         vec = lg3x3(iconst)%lambda(1)*lg3x3(iconst)%fa*(imass1 + imass2) + &
               lg3x3(iconst)%lambda(2)*imass1*lg3x3(iconst)%fb - &
               lg3x3(iconst)%lambda(3)*imass2*lg3x3(iconst)%fc
         bvec(1, 1) = g3x3_list(iconst)%dab*g3x3_list(iconst)%dab &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_12, r0_12)
         vec = lg3x3(iconst)%lambda(1)*lg3x3(iconst)%fa*imass1 + &
               lg3x3(iconst)%lambda(2)*(imass1 + imass3)*lg3x3(iconst)%fb + &
               lg3x3(iconst)%lambda(3)*imass3*lg3x3(iconst)%fc
         bvec(2, 1) = g3x3_list(iconst)%dac*g3x3_list(iconst)%dac &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_13, r0_13)
         vec = -lg3x3(iconst)%lambda(1)*lg3x3(iconst)%fa*imass2 + &
               lg3x3(iconst)%lambda(2)*imass3*lg3x3(iconst)%fb + &
               lg3x3(iconst)%lambda(3)*(imass2 + imass3)*lg3x3(iconst)%fc
         bvec(3, 1) = g3x3_list(iconst)%dbc*g3x3_list(iconst)%dbc &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_23, r0_23)
         bvec = bvec*idtsq
         ! get lambda
         CALL solve_multiplier_equations(amat, bvec, atom_fixed=MINVAL([imass1, imass2, imass3]) == 0.0_dp)
         lg3x3(iconst)%lambda(:) = bvec(:, 1)
         lg3x3(iconst)%del_lambda(:) = lg3x3(iconst)%lambda(:) - &
                                       lg3x3(iconst)%lambda_old(:)
         lg3x3(iconst)%lambda_old(:) = lg3x3(iconst)%lambda(:)
         fc1 = lg3x3(iconst)%del_lambda(1)*lg3x3(iconst)%fa + &
               lg3x3(iconst)%del_lambda(2)*lg3x3(iconst)%fb
         fc2 = -lg3x3(iconst)%del_lambda(1)*lg3x3(iconst)%fa + &
               lg3x3(iconst)%del_lambda(3)*lg3x3(iconst)%fc
         fc3 = -lg3x3(iconst)%del_lambda(2)*lg3x3(iconst)%fb - &
               lg3x3(iconst)%del_lambda(3)*lg3x3(iconst)%fc
         r1(:) = pos(:, index_a) + imass1*dtsqby2*fc1(:)
         r2(:) = pos(:, index_b) + imass2*dtsqby2*fc2(:)
         r3(:) = pos(:, index_c) + imass3*dtsqby2*fc3(:)
         v1(:) = vel(:, index_a) + imass1*dtby2*fc1(:)
         v2(:) = vel(:, index_b) + imass2*dtby2*fc2(:)
         v3(:) = vel(:, index_c) + imass3*dtby2*fc3(:)
         r12 = r1 - r2
         r13 = r1 - r3
         r23 = r2 - r3

         ! compute the tolerance (the distance between two fixed atoms cannot be changed):
         sigma = DOT_PRODUCT(r12, r12) - g3x3_list(iconst)%dab* &
                 g3x3_list(iconst)%dab
         IF (ANY(imass1 + imass2 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r13, r13) - g3x3_list(iconst)%dac* &
                 g3x3_list(iconst)%dac
         IF (ANY(imass1 + imass3 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r23, r23) - g3x3_list(iconst)%dbc* &
                 g3x3_list(iconst)%dbc
         IF (ANY(imass2 + imass3 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         ! update positions with full multiplier
         pos(:, index_a) = r1(:)
         pos(:, index_b) = r2(:)
         pos(:, index_c) = r3(:)

         ! update velocites with full multiplier
         vel(:, index_a) = v1(:)
         vel(:, index_b) = v2(:)
         vel(:, index_c) = v3(:)
      END DO

   END SUBROUTINE shake_3x3_low

! **************************************************************************************************
!> \brief ...
!> \param g3x3_list ...
!> \param lg3x3 ...
!> \param first_atom ...
!> \param ng3x3 ...
!> \param pos ...
!> \param vel ...
!> \param r_shake ...
!> \param v_shake ...
!> \param dt ...
!> \param ishake ...
!> \param imass ...
!> \param max_sigma ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE shake_roll_3x3_low(g3x3_list, lg3x3, first_atom, ng3x3, &
                                 pos, vel, r_shake, v_shake, dt, ishake, imass, max_sigma)

      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)
      INTEGER, INTENT(IN)                                :: first_atom, ng3x3
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_shake, v_shake
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: iconst, index_a, index_b, index_c
      REAL(KIND=dp)                                      :: dtby2, dtsqby2, idtsq, sigma
      REAL(KIND=dp), DIMENSION(3)                        :: f_roll1, f_roll2, f_roll3, fc1, fc2, &
                                                            fc3, imass1, imass2, imass3, r0_12, &
                                                            r0_13, r0_23, r1, r12, r13, r2, r23, &
                                                            r3, v1, v2, v3, vec
      REAL(KIND=dp), DIMENSION(3, 1)                     :: bvec
      REAL(KIND=dp), DIMENSION(3, 3)                     :: amat

      dtsqby2 = dt*dt*.5_dp
      idtsq = 1.0_dp/dt/dt
      dtby2 = dt*.5_dp
      DO iconst = 1, ng3x3
         IF (g3x3_list(iconst)%restraint%active) CYCLE
         index_a = g3x3_list(iconst)%a + first_atom - 1
         index_b = g3x3_list(iconst)%b + first_atom - 1
         index_c = g3x3_list(iconst)%c + first_atom - 1
         imass1(:) = imass(:, index_a)
         imass2(:) = imass(:, index_b)
         imass3(:) = imass(:, index_c)
         IF (ishake == 1) THEN
            lg3x3(iconst)%lambda_old = 0.0_dp
            lg3x3(iconst)%fa = -2.0_dp*(lg3x3(iconst)%ra_old - &
                                        lg3x3(iconst)%rb_old)
            lg3x3(iconst)%fb = -2.0_dp*(lg3x3(iconst)%ra_old - &
                                        lg3x3(iconst)%rc_old)
            lg3x3(iconst)%fc = -2.0_dp*(lg3x3(iconst)%rb_old - &
                                        lg3x3(iconst)%rc_old)
         END IF
         ! rotate fconst:
         f_roll1 = MATMUL(r_shake, lg3x3(iconst)%fa)
         f_roll2 = MATMUL(r_shake, lg3x3(iconst)%fb)
         f_roll3 = MATMUL(r_shake, lg3x3(iconst)%fc)

         ! Positions without the constraint forces applied so far (other constraints can move the atoms between two iterations)
         fc1 = lg3x3(iconst)%lambda_old(1)*lg3x3(iconst)%fa + &
               lg3x3(iconst)%lambda_old(2)*lg3x3(iconst)%fb
         fc2 = -lg3x3(iconst)%lambda_old(1)*lg3x3(iconst)%fa + &
               lg3x3(iconst)%lambda_old(3)*lg3x3(iconst)%fc
         fc3 = -lg3x3(iconst)%lambda_old(2)*lg3x3(iconst)%fb - &
               lg3x3(iconst)%lambda_old(3)*lg3x3(iconst)%fc
         r1(:) = pos(:, index_a) - imass1*dtsqby2*MATMUL(r_shake, fc1)
         r2(:) = pos(:, index_b) - imass2*dtsqby2*MATMUL(r_shake, fc2)
         r3(:) = pos(:, index_c) - imass3*dtsqby2*MATMUL(r_shake, fc3)
         r0_12(:) = r1 - r2
         r0_13(:) = r1 - r3
         r0_23(:) = r2 - r3
         ! construct matrix
         amat(1, 1) = DOT_PRODUCT((imass1 + imass2)*r0_12, f_roll1)
         amat(1, 2) = DOT_PRODUCT(imass1*r0_12, f_roll2)
         amat(1, 3) = -DOT_PRODUCT(imass2*r0_12, f_roll3)
         amat(2, 1) = DOT_PRODUCT(imass1*r0_13, f_roll1)
         amat(2, 2) = DOT_PRODUCT((imass1 + imass3)*r0_13, f_roll2)
         amat(2, 3) = DOT_PRODUCT(imass3*r0_13, f_roll3)
         amat(3, 1) = -DOT_PRODUCT(imass2*r0_23, f_roll1)
         amat(3, 2) = DOT_PRODUCT(imass3*r0_23, f_roll2)
         amat(3, 3) = DOT_PRODUCT((imass3 + imass2)*r0_23, f_roll3)
         ! Iterate until convergence
         vec = lg3x3(iconst)%lambda(1)*f_roll1*(imass1 + imass2) + &
               lg3x3(iconst)%lambda(2)*imass1*f_roll2 - &
               lg3x3(iconst)%lambda(3)*imass2*f_roll3
         bvec(1, 1) = g3x3_list(iconst)%dab*g3x3_list(iconst)%dab &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_12, r0_12)
         vec = lg3x3(iconst)%lambda(1)*f_roll1*imass1 + &
               lg3x3(iconst)%lambda(2)*(imass1 + imass3)*f_roll2 + &
               lg3x3(iconst)%lambda(3)*imass3*f_roll3
         bvec(2, 1) = g3x3_list(iconst)%dac*g3x3_list(iconst)%dac &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_13, r0_13)
         vec = -lg3x3(iconst)%lambda(1)*f_roll1*imass2 + &
               lg3x3(iconst)%lambda(2)*imass3*f_roll2 + &
               lg3x3(iconst)%lambda(3)*(imass2 + imass3)*f_roll3
         bvec(3, 1) = g3x3_list(iconst)%dbc*g3x3_list(iconst)%dbc &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_23, r0_23)
         bvec = bvec*idtsq

         ! get lambda
         CALL solve_multiplier_equations(amat, bvec, atom_fixed=MINVAL([imass1, imass2, imass3]) == 0.0_dp)
         lg3x3(iconst)%lambda(:) = bvec(:, 1)
         lg3x3(iconst)%del_lambda(:) = lg3x3(iconst)%lambda(:) - &
                                       lg3x3(iconst)%lambda_old(:)
         lg3x3(iconst)%lambda_old(:) = lg3x3(iconst)%lambda(:)

         fc1 = lg3x3(iconst)%del_lambda(1)*lg3x3(iconst)%fa + &
               lg3x3(iconst)%del_lambda(2)*lg3x3(iconst)%fb
         fc2 = -lg3x3(iconst)%del_lambda(1)*lg3x3(iconst)%fa + &
               lg3x3(iconst)%del_lambda(3)*lg3x3(iconst)%fc
         fc3 = -lg3x3(iconst)%del_lambda(2)*lg3x3(iconst)%fb - &
               lg3x3(iconst)%del_lambda(3)*lg3x3(iconst)%fc
         r1(:) = pos(:, index_a) + imass1*dtsqby2*MATMUL(r_shake, fc1)
         r2(:) = pos(:, index_b) + imass2*dtsqby2*MATMUL(r_shake, fc2)
         r3(:) = pos(:, index_c) + imass3*dtsqby2*MATMUL(r_shake, fc3)
         v1(:) = vel(:, index_a) + imass1*dtby2*MATMUL(v_shake, fc1)
         v2(:) = vel(:, index_b) + imass2*dtby2*MATMUL(v_shake, fc2)
         v3(:) = vel(:, index_c) + imass3*dtby2*MATMUL(v_shake, fc3)
         r12 = r1 - r2
         r13 = r1 - r3
         r23 = r2 - r3

         ! compute the tolerance (the distance between two fixed atoms cannot be changed):
         sigma = DOT_PRODUCT(r12, r12) - g3x3_list(iconst)%dab* &
                 g3x3_list(iconst)%dab
         IF (ANY(imass1 + imass2 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r13, r13) - g3x3_list(iconst)%dac* &
                 g3x3_list(iconst)%dac
         IF (ANY(imass1 + imass3 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r23, r23) - g3x3_list(iconst)%dbc* &
                 g3x3_list(iconst)%dbc
         IF (ANY(imass2 + imass3 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))

         ! update positions with full multiplier
         pos(:, index_a) = r1(:)
         pos(:, index_b) = r2(:)
         pos(:, index_c) = r3(:)

         ! update velocites with full multiplier
         vel(:, index_a) = v1(:)
         vel(:, index_b) = v2(:)
         vel(:, index_c) = v3(:)
      END DO
   END SUBROUTINE shake_roll_3x3_low

! **************************************************************************************************
!> \brief ...
!> \param g3x3_list ...
!> \param lg3x3 ...
!> \param first_atom ...
!> \param particle_set ...
!> \param vel ...
!> \param r_rattle ...
!> \param dt ...
!> \param irattle ...
!> \param veps ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_roll_3x3_low(g3x3_list, lg3x3, first_atom, &
                                  particle_set, vel, r_rattle, dt, irattle, veps, imass)
      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)
      INTEGER, INTENT(IN)                                :: first_atom
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_rattle
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: veps, imass

      INTEGER                                            :: iconst, index_a, index_b, index_c
      REAL(KIND=dp)                                      :: dtby2, idt
      REAL(KIND=dp), DIMENSION(3)                        :: f_roll1, f_roll2, f_roll3, fc1, fc2, &
                                                            fc3, imass1, imass2, imass3, lambda, &
                                                            r12, r13, r23, v12, v13, v23
      REAL(KIND=dp), DIMENSION(3, 1)                     :: bvec
      REAL(KIND=dp), DIMENSION(3, 3)                     :: amat

      idt = 1.0_dp/dt
      dtby2 = dt*.5_dp
      DO iconst = 1, SIZE(g3x3_list)
         IF (g3x3_list(iconst)%restraint%active) CYCLE
         index_a = g3x3_list(iconst)%a + first_atom - 1
         index_b = g3x3_list(iconst)%b + first_atom - 1
         index_c = g3x3_list(iconst)%c + first_atom - 1
         v12(:) = vel(:, index_a) - vel(:, index_b)
         v13(:) = vel(:, index_a) - vel(:, index_c)
         v23(:) = vel(:, index_b) - vel(:, index_c)
         r12(:) = particle_set(index_a)%r(:) - particle_set(index_b)%r(:)
         r13(:) = particle_set(index_a)%r(:) - particle_set(index_c)%r(:)
         r23(:) = particle_set(index_b)%r(:) - particle_set(index_c)%r(:)
         imass1(:) = imass(:, index_a)
         imass2(:) = imass(:, index_b)
         imass3(:) = imass(:, index_c)
         lg3x3(iconst)%fa = -2.0_dp*r12
         lg3x3(iconst)%fb = -2.0_dp*r13
         lg3x3(iconst)%fc = -2.0_dp*r23
         ! roll the fc
         f_roll1 = MATMUL(r_rattle, lg3x3(iconst)%fa)
         f_roll2 = MATMUL(r_rattle, lg3x3(iconst)%fb)
         f_roll3 = MATMUL(r_rattle, lg3x3(iconst)%fc)

         ! construct matrix
         amat(1, 1) = DOT_PRODUCT((imass1 + imass2)*r12, f_roll1)
         amat(1, 2) = DOT_PRODUCT(imass1*r12, f_roll2)
         amat(1, 3) = -DOT_PRODUCT(imass2*r12, f_roll3)
         amat(2, 1) = DOT_PRODUCT(imass1*r13, f_roll1)
         amat(2, 2) = DOT_PRODUCT((imass1 + imass3)*r13, f_roll2)
         amat(2, 3) = DOT_PRODUCT(imass3*r13, f_roll3)
         amat(3, 1) = -DOT_PRODUCT(imass2*r23, f_roll1)
         amat(3, 2) = DOT_PRODUCT(imass3*r23, f_roll2)
         amat(3, 3) = DOT_PRODUCT((imass2 + imass3)*r23, f_roll3)

         ! construct solution vector
         bvec(1, 1) = DOT_PRODUCT(r12, v12 + MATMUL(veps, r12))
         bvec(2, 1) = DOT_PRODUCT(r13, v13 + MATMUL(veps, r13))
         bvec(3, 1) = DOT_PRODUCT(r23, v23 + MATMUL(veps, r23))
         bvec = -bvec*2.0_dp*idt

         ! get lambda
         CALL solve_multiplier_equations(amat, bvec, atom_fixed=MINVAL([imass1, imass2, imass3]) == 0.0_dp)
         lambda(:) = bvec(:, 1)
         IF (irattle == 1) lg3x3(iconst)%lambda(:) = 0.0_dp
         lg3x3(iconst)%lambda(:) = lg3x3(iconst)%lambda(:) + lambda

         fc1 = lambda(1)*f_roll1 + &
               lambda(2)*f_roll2
         fc2 = -lambda(1)*f_roll1 + &
               lambda(3)*f_roll3
         fc3 = -lambda(2)*f_roll2 - &
               lambda(3)*f_roll3
         vel(:, index_a) = vel(:, index_a) + imass1*dtby2*fc1(:)
         vel(:, index_b) = vel(:, index_b) + imass2*dtby2*fc2(:)
         vel(:, index_c) = vel(:, index_c) + imass3*dtby2*fc3(:)
      END DO
   END SUBROUTINE rattle_roll_3x3_low

! **************************************************************************************************
!> \brief ...
!> \param g3x3_list ...
!> \param lg3x3 ...
!> \param first_atom ...
!> \param particle_set ...
!> \param vel ...
!> \param dt ...
!> \param irattle ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_3x3_low(g3x3_list, lg3x3, first_atom, &
                             particle_set, vel, dt, irattle, imass)

      TYPE(g3x3_constraint_type), POINTER                :: g3x3_list(:)
      TYPE(local_g3x3_constraint_type), POINTER          :: lg3x3(:)
      INTEGER, INTENT(IN)                                :: first_atom
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass

      INTEGER                                            :: iconst, index_a, index_b, index_c
      REAL(KIND=dp)                                      :: dtby2, idt
      REAL(KIND=dp), DIMENSION(3)                        :: fc1, fc2, fc3, imass1, imass2, imass3, &
                                                            lambda, r12, r13, r23, v12, v13, v23
      REAL(KIND=dp), DIMENSION(3, 1)                     :: bvec
      REAL(KIND=dp), DIMENSION(3, 3)                     :: amat

      idt = 1.0_dp/dt
      dtby2 = dt*.5_dp
      DO iconst = 1, SIZE(g3x3_list)
         IF (g3x3_list(iconst)%restraint%active) CYCLE
         index_a = g3x3_list(iconst)%a + first_atom - 1
         index_b = g3x3_list(iconst)%b + first_atom - 1
         index_c = g3x3_list(iconst)%c + first_atom - 1
         v12(:) = vel(:, index_a) - vel(:, index_b)
         v13(:) = vel(:, index_a) - vel(:, index_c)
         v23(:) = vel(:, index_b) - vel(:, index_c)
         r12(:) = particle_set(index_a)%r(:) - particle_set(index_b)%r(:)
         r13(:) = particle_set(index_a)%r(:) - particle_set(index_c)%r(:)
         r23(:) = particle_set(index_b)%r(:) - particle_set(index_c)%r(:)
         imass1(:) = imass(:, index_a)
         imass2(:) = imass(:, index_b)
         imass3(:) = imass(:, index_c)
         lg3x3(iconst)%fa = -2.0_dp*r12
         lg3x3(iconst)%fb = -2.0_dp*r13
         lg3x3(iconst)%fc = -2.0_dp*r23
         ! construct matrix
         amat(1, 1) = DOT_PRODUCT((imass1 + imass2)*r12, lg3x3(iconst)%fa)
         amat(1, 2) = DOT_PRODUCT(imass1*r12, lg3x3(iconst)%fb)
         amat(1, 3) = -DOT_PRODUCT(imass2*r12, lg3x3(iconst)%fc)
         amat(2, 1) = DOT_PRODUCT(imass1*r13, lg3x3(iconst)%fa)
         amat(2, 2) = DOT_PRODUCT((imass1 + imass3)*r13, lg3x3(iconst)%fb)
         amat(2, 3) = DOT_PRODUCT(imass3*r13, lg3x3(iconst)%fc)
         amat(3, 1) = -DOT_PRODUCT(imass2*r23, lg3x3(iconst)%fa)
         amat(3, 2) = DOT_PRODUCT(imass3*r23, lg3x3(iconst)%fb)
         amat(3, 3) = DOT_PRODUCT((imass2 + imass3)*r23, lg3x3(iconst)%fc)

         ! construct solution vector
         bvec(1, 1) = DOT_PRODUCT(r12, v12)
         bvec(2, 1) = DOT_PRODUCT(r13, v13)
         bvec(3, 1) = DOT_PRODUCT(r23, v23)
         bvec = -bvec*2.0_dp*idt

         ! get lambda
         CALL solve_multiplier_equations(amat, bvec, atom_fixed=MINVAL([imass1, imass2, imass3]) == 0.0_dp)
         lambda(:) = bvec(:, 1)
         IF (irattle == 1) lg3x3(iconst)%lambda(:) = 0.0_dp
         lg3x3(iconst)%lambda(:) = lg3x3(iconst)%lambda(:) + lambda

         fc1 = lambda(1)*lg3x3(iconst)%fa + &
               lambda(2)*lg3x3(iconst)%fb
         fc2 = -lambda(1)*lg3x3(iconst)%fa + &
               lambda(3)*lg3x3(iconst)%fc
         fc3 = -lambda(2)*lg3x3(iconst)%fb - &
               lambda(3)*lg3x3(iconst)%fc
         vel(:, index_a) = vel(:, index_a) + imass1*dtby2*fc1(:)
         vel(:, index_b) = vel(:, index_b) + imass2*dtby2*fc2(:)
         vel(:, index_c) = vel(:, index_c) + imass3*dtby2*fc3(:)
      END DO
   END SUBROUTINE rattle_3x3_low

END MODULE constraint_3x3
