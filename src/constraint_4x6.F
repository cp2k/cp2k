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
MODULE constraint_4x6

   USE constraint_fxd,                  ONLY: solve_multiplier_equations
   USE constraint_util,                 ONLY: check_distance
   USE kinds,                           ONLY: dp
   USE molecule_kind_types,             ONLY: g4x6_constraint_type,&
                                              get_molecule_kind,&
                                              molecule_kind_type
   USE molecule_types,                  ONLY: get_molecule,&
                                              global_constraint_type,&
                                              local_g4x6_constraint_type,&
                                              molecule_type
   USE particle_types,                  ONLY: particle_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE
   PUBLIC :: shake_4x6_int, &
             rattle_4x6_int, &
             shake_roll_4x6_int, &
             rattle_roll_4x6_int, &
             shake_4x6_ext, &
             rattle_4x6_ext, &
             shake_roll_4x6_ext, &
             rattle_roll_4x6_ext, &
             check_4x6

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'constraint_4x6'

CONTAINS

! **************************************************************************************************
!> \brief Evaluate the position or velocity residuals of the constraints
!> \param g4x6_list ...
!> \param first_atom ...
!> \param particle_set ...
!> \param imass ...
!> \param max_sigma ...
!> \param pos ...
!> \param vel ...
!> \param veps ...
! **************************************************************************************************
   SUBROUTINE check_4x6(g4x6_list, first_atom, particle_set, imass, max_sigma, pos, vel, veps)
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      INTEGER, INTENT(IN)                                :: first_atom
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: pos(:, :), vel(:, :), veps(:, :)

      INTEGER                                            :: atoms(4), iconst

      DO iconst = 1, SIZE(g4x6_list)
         IF (g4x6_list(iconst)%restraint%active) CYCLE
         atoms = first_atom - 1 + [g4x6_list(iconst)%a, g4x6_list(iconst)%b, g4x6_list(iconst)%c, g4x6_list(iconst)%d]
         CALL check_distance(atoms(1), atoms(2), g4x6_list(iconst)%dab, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
         CALL check_distance(atoms(1), atoms(3), g4x6_list(iconst)%dac, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
         CALL check_distance(atoms(1), atoms(4), g4x6_list(iconst)%dad, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
         CALL check_distance(atoms(2), atoms(3), g4x6_list(iconst)%dbc, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
         CALL check_distance(atoms(2), atoms(4), g4x6_list(iconst)%dbd, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
         CALL check_distance(atoms(3), atoms(4), g4x6_list(iconst)%dcd, &
                             particle_set, imass, max_sigma, pos=pos, vel=vel, veps=veps)
      END DO
   END SUBROUTINE check_4x6

! **************************************************************************************************
!> \brief Intramolecular shake_4x6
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
   SUBROUTINE shake_4x6_int(molecule, pos, vel, dt, ishake, &
                            imass, max_sigma)
      TYPE(molecule_type), POINTER                       :: molecule
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: first_atom, ng4x6
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind

      molecule_kind => molecule%molecule_kind
      CALL get_molecule_kind(molecule_kind, ng4x6=ng4x6, g4x6_list=g4x6_list)
      CALL get_molecule(molecule, first_atom=first_atom, lg4x6=lg4x6)
      ! Real Shake
      CALL shake_4x6_low(g4x6_list, lg4x6, ng4x6, first_atom, &
                         pos, vel, dt, ishake, imass, max_sigma)

   END SUBROUTINE shake_4x6_int

! **************************************************************************************************
!> \brief Intramolecular shake_4x6_roll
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
   SUBROUTINE shake_roll_4x6_int(molecule, pos, vel, r_shake, &
                                 v_shake, dt, ishake, imass, max_sigma)
      TYPE(molecule_type), POINTER                       :: molecule
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_shake, v_shake
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: first_atom, ng4x6
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind

      molecule_kind => molecule%molecule_kind
      CALL get_molecule_kind(molecule_kind, ng4x6=ng4x6, g4x6_list=g4x6_list)
      CALL get_molecule(molecule, first_atom=first_atom, lg4x6=lg4x6)
      ! Real Shake
      CALL shake_roll_4x6_low(g4x6_list, lg4x6, ng4x6, first_atom, &
                              pos, vel, r_shake, v_shake, dt, ishake, imass, max_sigma)

   END SUBROUTINE shake_roll_4x6_int

! **************************************************************************************************
!> \brief Intramolecular rattle_4x6
!> \param molecule ...
!> \param particle_set ...
!> \param vel ...
!> \param dt ...
!> \param irattle ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_4x6_int(molecule, particle_set, vel, dt, irattle, imass)
      TYPE(molecule_type), POINTER                       :: molecule
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass

      INTEGER                                            :: first_atom, ng4x6
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind

      molecule_kind => molecule%molecule_kind
      CALL get_molecule_kind(molecule_kind, ng4x6=ng4x6, g4x6_list=g4x6_list)
      CALL get_molecule(molecule, first_atom=first_atom, lg4x6=lg4x6)
      ! Real Rattle
      CALL rattle_4x6_low(g4x6_list, lg4x6, first_atom, &
                          particle_set, vel, dt, irattle, imass)

   END SUBROUTINE rattle_4x6_int

! **************************************************************************************************
!> \brief Intramolecular rattle_4x6_roll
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
   SUBROUTINE rattle_roll_4x6_int(molecule, particle_set, vel, r_rattle, dt, irattle, veps, imass)
      TYPE(molecule_type), POINTER                       :: molecule
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_rattle
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: veps, imass

      INTEGER                                            :: first_atom, ng4x6
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind

      molecule_kind => molecule%molecule_kind
      CALL get_molecule_kind(molecule_kind, ng4x6=ng4x6, g4x6_list=g4x6_list)
      CALL get_molecule(molecule, first_atom=first_atom, lg4x6=lg4x6)
      ! Real Rattle
      CALL rattle_roll_4x6_low(g4x6_list, lg4x6, first_atom, &
                               particle_set, vel, r_rattle, dt, irattle, veps, imass)

   END SUBROUTINE rattle_roll_4x6_int

! **************************************************************************************************
!> \brief Intramolecular shake_4x6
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
   SUBROUTINE shake_4x6_ext(gci, pos, vel, dt, ishake, &
                            imass, max_sigma)

      TYPE(global_constraint_type), POINTER              :: gci
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: first_atom, ng4x6
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)

      first_atom = 1
      ng4x6 = gci%ng4x6
      g4x6_list => gci%g4x6_list
      lg4x6 => gci%lg4x6
      ! Real Shake
      CALL shake_4x6_low(g4x6_list, lg4x6, ng4x6, first_atom, &
                         pos, vel, dt, ishake, imass, max_sigma)

   END SUBROUTINE shake_4x6_ext

! **************************************************************************************************
!> \brief Intramolecular shake_4x6_roll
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
   SUBROUTINE shake_roll_4x6_ext(gci, pos, vel, r_shake, &
                                 v_shake, dt, ishake, imass, max_sigma)

      TYPE(global_constraint_type), POINTER              :: gci
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_shake, v_shake
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: first_atom, ng4x6
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)

      first_atom = 1
      ng4x6 = gci%ng4x6
      g4x6_list => gci%g4x6_list
      lg4x6 => gci%lg4x6
      ! Real Shake
      CALL shake_roll_4x6_low(g4x6_list, lg4x6, ng4x6, first_atom, &
                              pos, vel, r_shake, v_shake, dt, ishake, imass, max_sigma)

   END SUBROUTINE shake_roll_4x6_ext

! **************************************************************************************************
!> \brief Intramolecular rattle_4x6
!> \param gci ...
!> \param particle_set ...
!> \param vel ...
!> \param dt ...
!> \param irattle ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_4x6_ext(gci, particle_set, vel, dt, irattle, imass)

      TYPE(global_constraint_type), POINTER              :: gci
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass

      INTEGER                                            :: first_atom, ng4x6
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)

      first_atom = 1
      ng4x6 = gci%ng4x6
      g4x6_list => gci%g4x6_list
      lg4x6 => gci%lg4x6
      ! Real Rattle
      CALL rattle_4x6_low(g4x6_list, lg4x6, first_atom, &
                          particle_set, vel, dt, irattle, imass)

   END SUBROUTINE rattle_4x6_ext

! **************************************************************************************************
!> \brief Intramolecular rattle_4x6_roll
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
   SUBROUTINE rattle_roll_4x6_ext(gci, particle_set, vel, r_rattle, dt, irattle, veps, imass)

      TYPE(global_constraint_type), POINTER              :: gci
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_rattle
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: veps, imass

      INTEGER                                            :: first_atom, ng4x6
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)

      first_atom = 1
      ng4x6 = gci%ng4x6
      g4x6_list => gci%g4x6_list
      lg4x6 => gci%lg4x6
      ! Real Rattle
      CALL rattle_roll_4x6_low(g4x6_list, lg4x6, first_atom, &
                               particle_set, vel, r_rattle, dt, irattle, veps, imass)

   END SUBROUTINE rattle_roll_4x6_ext

! **************************************************************************************************
!> \brief ...
!> \param g4x6_list ...
!> \param lg4x6 ...
!> \param ng4x6 ...
!> \param first_atom ...
!> \param pos ...
!> \param vel ...
!> \param dt ...
!> \param ishake ...
!> \param imass ...
!> \param max_sigma ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE shake_4x6_low(g4x6_list, lg4x6, ng4x6, first_atom, &
                            pos, vel, dt, ishake, imass, max_sigma)
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)
      INTEGER, INTENT(IN)                                :: ng4x6, first_atom
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: iconst, index_a, index_b, index_c, &
                                                            index_d
      REAL(KIND=dp)                                      :: dtby2, dtsqby2, idtsq, sigma
      REAL(KIND=dp), DIMENSION(3) :: fc1, fc2, fc3, fc4, imass1, imass2, imass3, imass4, r0_12, &
         r0_13, r0_14, r0_23, r0_24, r0_34, r1, r12, r13, r14, r2, r23, r24, r3, r34, r4, v1, v2, &
         v3, v4, vec
      REAL(KIND=dp), DIMENSION(6, 1)                     :: bvec
      REAL(KIND=dp), DIMENSION(6, 6)                     :: amat

      dtsqby2 = dt*dt*.5_dp
      idtsq = 1.0_dp/dt/dt
      dtby2 = dt*.5_dp
      DO iconst = 1, ng4x6
         IF (g4x6_list(iconst)%restraint%active) CYCLE
         index_a = g4x6_list(iconst)%a + first_atom - 1
         index_b = g4x6_list(iconst)%b + first_atom - 1
         index_c = g4x6_list(iconst)%c + first_atom - 1
         index_d = g4x6_list(iconst)%d + first_atom - 1
         imass1(:) = imass(:, index_a)
         imass2(:) = imass(:, index_b)
         imass3(:) = imass(:, index_c)
         imass4(:) = imass(:, index_d)
         IF (ishake == 1) THEN
            lg4x6(iconst)%lambda_old = 0.0_dp
            lg4x6(iconst)%fa = -2.0_dp*(lg4x6(iconst)%ra_old - &
                                        lg4x6(iconst)%rb_old)
            lg4x6(iconst)%fb = -2.0_dp*(lg4x6(iconst)%ra_old - &
                                        lg4x6(iconst)%rc_old)
            lg4x6(iconst)%fc = -2.0_dp*(lg4x6(iconst)%ra_old - &
                                        lg4x6(iconst)%rd_old)
            lg4x6(iconst)%fd = -2.0_dp*(lg4x6(iconst)%rb_old - &
                                        lg4x6(iconst)%rc_old)
            lg4x6(iconst)%fe = -2.0_dp*(lg4x6(iconst)%rb_old - &
                                        lg4x6(iconst)%rd_old)
            lg4x6(iconst)%ff = -2.0_dp*(lg4x6(iconst)%rc_old - &
                                        lg4x6(iconst)%rd_old)
         END IF
         ! Positions without the constraint forces applied so far (other constraints can move the atoms between two iterations)
         fc1 = lg4x6(iconst)%lambda_old(1)*lg4x6(iconst)%fa + &
               lg4x6(iconst)%lambda_old(2)*lg4x6(iconst)%fb + &
               lg4x6(iconst)%lambda_old(3)*lg4x6(iconst)%fc
         fc2 = -lg4x6(iconst)%lambda_old(1)*lg4x6(iconst)%fa + &
               lg4x6(iconst)%lambda_old(4)*lg4x6(iconst)%fd + &
               lg4x6(iconst)%lambda_old(5)*lg4x6(iconst)%fe
         fc3 = -lg4x6(iconst)%lambda_old(2)*lg4x6(iconst)%fb - &
               lg4x6(iconst)%lambda_old(4)*lg4x6(iconst)%fd + &
               lg4x6(iconst)%lambda_old(6)*lg4x6(iconst)%ff
         fc4 = -lg4x6(iconst)%lambda_old(3)*lg4x6(iconst)%fc - &
               lg4x6(iconst)%lambda_old(5)*lg4x6(iconst)%fe - &
               lg4x6(iconst)%lambda_old(6)*lg4x6(iconst)%ff
         r1(:) = pos(:, index_a) - imass1*dtsqby2*fc1
         r2(:) = pos(:, index_b) - imass2*dtsqby2*fc2
         r3(:) = pos(:, index_c) - imass3*dtsqby2*fc3
         r4(:) = pos(:, index_d) - imass4*dtsqby2*fc4
         r0_12(:) = r1 - r2
         r0_13(:) = r1 - r3
         r0_14(:) = r1 - r4
         r0_23(:) = r2 - r3
         r0_24(:) = r2 - r4
         r0_34(:) = r3 - r4
         ! construct matrix
         amat(1, 1) = DOT_PRODUCT((imass1 + imass2)*r0_12, lg4x6(iconst)%fa)
         amat(1, 2) = DOT_PRODUCT(imass1*r0_12, lg4x6(iconst)%fb)
         amat(1, 3) = DOT_PRODUCT(imass1*r0_12, lg4x6(iconst)%fc)
         amat(1, 4) = -DOT_PRODUCT(imass2*r0_12, lg4x6(iconst)%fd)
         amat(1, 5) = -DOT_PRODUCT(imass2*r0_12, lg4x6(iconst)%fe)
         amat(1, 6) = 0.0_dp

         amat(2, 1) = DOT_PRODUCT(imass1*r0_13, lg4x6(iconst)%fa)
         amat(2, 2) = DOT_PRODUCT((imass1 + imass3)*r0_13, lg4x6(iconst)%fb)
         amat(2, 3) = DOT_PRODUCT(imass1*r0_13, lg4x6(iconst)%fc)
         amat(2, 4) = DOT_PRODUCT(imass3*r0_13, lg4x6(iconst)%fd)
         amat(2, 5) = 0.0_dp
         amat(2, 6) = -DOT_PRODUCT(imass3*r0_13, lg4x6(iconst)%ff)

         amat(3, 1) = DOT_PRODUCT(imass1*r0_14, lg4x6(iconst)%fa)
         amat(3, 2) = DOT_PRODUCT(imass1*r0_14, lg4x6(iconst)%fb)
         amat(3, 3) = DOT_PRODUCT((imass1 + imass4)*r0_14, lg4x6(iconst)%fc)
         amat(3, 4) = 0.0_dp
         amat(3, 5) = DOT_PRODUCT(imass4*r0_14, lg4x6(iconst)%fe)
         amat(3, 6) = DOT_PRODUCT(imass4*r0_14, lg4x6(iconst)%ff)

         amat(4, 1) = -DOT_PRODUCT(imass2*r0_23, lg4x6(iconst)%fa)
         amat(4, 2) = DOT_PRODUCT(imass3*r0_23, lg4x6(iconst)%fb)
         amat(4, 3) = 0.0_dp
         amat(4, 4) = DOT_PRODUCT((imass3 + imass2)*r0_23, lg4x6(iconst)%fd)
         amat(4, 5) = DOT_PRODUCT(imass2*r0_23, lg4x6(iconst)%fe)
         amat(4, 6) = -DOT_PRODUCT(imass3*r0_23, lg4x6(iconst)%ff)

         amat(5, 1) = -DOT_PRODUCT(imass2*r0_24, lg4x6(iconst)%fa)
         amat(5, 2) = 0.0_dp
         amat(5, 3) = DOT_PRODUCT(imass4*r0_24, lg4x6(iconst)%fc)
         amat(5, 4) = DOT_PRODUCT(imass2*r0_24, lg4x6(iconst)%fd)
         amat(5, 5) = DOT_PRODUCT((imass4 + imass2)*r0_24, lg4x6(iconst)%fe)
         amat(5, 6) = DOT_PRODUCT(imass4*r0_24, lg4x6(iconst)%ff)

         amat(6, 1) = 0.0_dp
         amat(6, 2) = -DOT_PRODUCT(imass3*r0_34, lg4x6(iconst)%fb)
         amat(6, 3) = DOT_PRODUCT(imass4*r0_34, lg4x6(iconst)%fc)
         amat(6, 4) = -DOT_PRODUCT(imass3*r0_34, lg4x6(iconst)%fd)
         amat(6, 5) = DOT_PRODUCT(imass4*r0_34, lg4x6(iconst)%fe)
         amat(6, 6) = DOT_PRODUCT((imass3 + imass4)*r0_34, lg4x6(iconst)%ff)

         ! Iterate until convergence:
         vec = lg4x6(iconst)%lambda(1)*lg4x6(iconst)%fa*(imass1 + imass2) + &
               lg4x6(iconst)%lambda(2)*imass1*lg4x6(iconst)%fb + &
               lg4x6(iconst)%lambda(3)*imass1*lg4x6(iconst)%fc - &
               lg4x6(iconst)%lambda(4)*imass2*lg4x6(iconst)%fd - &
               lg4x6(iconst)%lambda(5)*imass2*lg4x6(iconst)%fe
         bvec(1, 1) = g4x6_list(iconst)%dab*g4x6_list(iconst)%dab &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_12, r0_12)
         vec = lg4x6(iconst)%lambda(2)*lg4x6(iconst)%fb*(imass1 + imass3) + &
               lg4x6(iconst)%lambda(1)*imass1*lg4x6(iconst)%fa + &
               lg4x6(iconst)%lambda(3)*imass1*lg4x6(iconst)%fc + &
               lg4x6(iconst)%lambda(4)*imass3*lg4x6(iconst)%fd - &
               lg4x6(iconst)%lambda(6)*imass3*lg4x6(iconst)%ff
         bvec(2, 1) = g4x6_list(iconst)%dac*g4x6_list(iconst)%dac &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_13, r0_13)
         vec = lg4x6(iconst)%lambda(3)*lg4x6(iconst)%fc*(imass1 + imass4) + &
               lg4x6(iconst)%lambda(1)*imass1*lg4x6(iconst)%fa + &
               lg4x6(iconst)%lambda(2)*imass1*lg4x6(iconst)%fb + &
               lg4x6(iconst)%lambda(5)*imass4*lg4x6(iconst)%fe + &
               lg4x6(iconst)%lambda(6)*imass4*lg4x6(iconst)%ff
         bvec(3, 1) = g4x6_list(iconst)%dad*g4x6_list(iconst)%dad &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_14, r0_14)
         vec = lg4x6(iconst)%lambda(4)*lg4x6(iconst)%fd*(imass2 + imass3) - &
               lg4x6(iconst)%lambda(1)*imass2*lg4x6(iconst)%fa + &
               lg4x6(iconst)%lambda(2)*imass3*lg4x6(iconst)%fb + &
               lg4x6(iconst)%lambda(5)*imass2*lg4x6(iconst)%fe - &
               lg4x6(iconst)%lambda(6)*imass3*lg4x6(iconst)%ff
         bvec(4, 1) = g4x6_list(iconst)%dbc*g4x6_list(iconst)%dbc &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_23, r0_23)
         vec = lg4x6(iconst)%lambda(5)*lg4x6(iconst)%fe*(imass2 + imass4) - &
               lg4x6(iconst)%lambda(1)*imass2*lg4x6(iconst)%fa + &
               lg4x6(iconst)%lambda(3)*imass4*lg4x6(iconst)%fc + &
               lg4x6(iconst)%lambda(4)*imass2*lg4x6(iconst)%fd + &
               lg4x6(iconst)%lambda(6)*imass4*lg4x6(iconst)%ff
         bvec(5, 1) = g4x6_list(iconst)%dbd*g4x6_list(iconst)%dbd &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_24, r0_24)
         vec = lg4x6(iconst)%lambda(6)*lg4x6(iconst)%ff*(imass3 + imass4) - &
               lg4x6(iconst)%lambda(2)*imass3*lg4x6(iconst)%fb + &
               lg4x6(iconst)%lambda(3)*imass4*lg4x6(iconst)%fc - &
               lg4x6(iconst)%lambda(4)*imass3*lg4x6(iconst)%fd + &
               lg4x6(iconst)%lambda(5)*imass4*lg4x6(iconst)%fe
         bvec(6, 1) = g4x6_list(iconst)%dcd*g4x6_list(iconst)%dcd &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_34, r0_34)
         bvec = bvec*idtsq

         ! get lambda
         CALL solve_multiplier_equations(amat, bvec, atom_fixed=MINVAL([imass1, imass2, imass3, imass4]) == 0.0_dp)
         lg4x6(iconst)%lambda(:) = bvec(:, 1)
         lg4x6(iconst)%del_lambda(:) = lg4x6(iconst)%lambda(:) - &
                                       lg4x6(iconst)%lambda_old(:)
         lg4x6(iconst)%lambda_old(:) = lg4x6(iconst)%lambda(:)

         fc1 = lg4x6(iconst)%del_lambda(1)*lg4x6(iconst)%fa + &
               lg4x6(iconst)%del_lambda(2)*lg4x6(iconst)%fb + &
               lg4x6(iconst)%del_lambda(3)*lg4x6(iconst)%fc
         fc2 = -lg4x6(iconst)%del_lambda(1)*lg4x6(iconst)%fa + &
               lg4x6(iconst)%del_lambda(4)*lg4x6(iconst)%fd + &
               lg4x6(iconst)%del_lambda(5)*lg4x6(iconst)%fe
         fc3 = -lg4x6(iconst)%del_lambda(2)*lg4x6(iconst)%fb - &
               lg4x6(iconst)%del_lambda(4)*lg4x6(iconst)%fd + &
               lg4x6(iconst)%del_lambda(6)*lg4x6(iconst)%ff
         fc4 = -lg4x6(iconst)%del_lambda(3)*lg4x6(iconst)%fc - &
               lg4x6(iconst)%del_lambda(5)*lg4x6(iconst)%fe - &
               lg4x6(iconst)%del_lambda(6)*lg4x6(iconst)%ff
         r1(:) = pos(:, index_a) + imass1*dtsqby2*fc1(:)
         r2(:) = pos(:, index_b) + imass2*dtsqby2*fc2(:)
         r3(:) = pos(:, index_c) + imass3*dtsqby2*fc3(:)
         r4(:) = pos(:, index_d) + imass4*dtsqby2*fc4(:)
         v1(:) = vel(:, index_a) + imass1*dtby2*fc1(:)
         v2(:) = vel(:, index_b) + imass2*dtby2*fc2(:)
         v3(:) = vel(:, index_c) + imass3*dtby2*fc3(:)
         v4(:) = vel(:, index_d) + imass4*dtby2*fc4(:)
         r12 = r1 - r2
         r13 = r1 - r3
         r14 = r1 - r4
         r23 = r2 - r3
         r24 = r2 - r4
         r34 = r3 - r4
         ! compute the tolerance (the distance between two fixed atoms cannot be changed):
         sigma = DOT_PRODUCT(r12, r12) - g4x6_list(iconst)%dab* &
                 g4x6_list(iconst)%dab
         IF (ANY(imass1 + imass2 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r13, r13) - g4x6_list(iconst)%dac* &
                 g4x6_list(iconst)%dac
         IF (ANY(imass1 + imass3 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r14, r14) - g4x6_list(iconst)%dad* &
                 g4x6_list(iconst)%dad
         IF (ANY(imass1 + imass4 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r23, r23) - g4x6_list(iconst)%dbc* &
                 g4x6_list(iconst)%dbc
         IF (ANY(imass2 + imass3 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r24, r24) - g4x6_list(iconst)%dbd* &
                 g4x6_list(iconst)%dbd
         IF (ANY(imass2 + imass4 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r34, r34) - g4x6_list(iconst)%dcd* &
                 g4x6_list(iconst)%dcd
         IF (ANY(imass3 + imass4 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))

         ! update positions with full multiplier
         pos(:, index_a) = r1(:)
         pos(:, index_b) = r2(:)
         pos(:, index_c) = r3(:)
         pos(:, index_d) = r4(:)

         ! update velocites with full multiplier
         vel(:, index_a) = v1(:)
         vel(:, index_b) = v2(:)
         vel(:, index_c) = v3(:)
         vel(:, index_d) = v4(:)
      END DO
   END SUBROUTINE shake_4x6_low

! **************************************************************************************************
!> \brief ...
!> \param g4x6_list ...
!> \param lg4x6 ...
!> \param ng4x6 ...
!> \param first_atom ...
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
   SUBROUTINE shake_roll_4x6_low(g4x6_list, lg4x6, ng4x6, first_atom, &
                                 pos, vel, r_shake, v_shake, dt, ishake, imass, max_sigma)
      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)
      INTEGER, INTENT(IN)                                :: ng4x6, first_atom
      REAL(KIND=dp), INTENT(INOUT)                       :: pos(:, :), vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_shake, v_shake
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: ishake
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass
      REAL(KIND=dp), INTENT(INOUT)                       :: max_sigma

      INTEGER                                            :: iconst, index_a, index_b, index_c, &
                                                            index_d
      REAL(KIND=dp)                                      :: dtby2, dtsqby2, idtsq, sigma
      REAL(KIND=dp), DIMENSION(3) :: f_roll1, f_roll2, f_roll3, f_roll4, f_roll5, f_roll6, fc1, &
         fc2, fc3, fc4, imass1, imass2, imass3, imass4, r0_12, r0_13, r0_14, r0_23, r0_24, r0_34, &
         r1, r12, r13, r14, r2, r23, r24, r3, r34, r4, v1, v2, v3, v4, vec
      REAL(KIND=dp), DIMENSION(6, 1)                     :: bvec
      REAL(KIND=dp), DIMENSION(6, 6)                     :: amat

      dtsqby2 = dt*dt*.5_dp
      idtsq = 1.0_dp/dt/dt
      dtby2 = dt*.5_dp
      DO iconst = 1, ng4x6
         IF (g4x6_list(iconst)%restraint%active) CYCLE
         index_a = g4x6_list(iconst)%a + first_atom - 1
         index_b = g4x6_list(iconst)%b + first_atom - 1
         index_c = g4x6_list(iconst)%c + first_atom - 1
         index_d = g4x6_list(iconst)%d + first_atom - 1
         imass1(:) = imass(:, index_a)
         imass2(:) = imass(:, index_b)
         imass3(:) = imass(:, index_c)
         imass4(:) = imass(:, index_d)
         IF (ishake == 1) THEN
            lg4x6(iconst)%lambda_old = 0.0_dp
            lg4x6(iconst)%fa = -2.0_dp*(lg4x6(iconst)%ra_old - &
                                        lg4x6(iconst)%rb_old)
            lg4x6(iconst)%fb = -2.0_dp*(lg4x6(iconst)%ra_old - &
                                        lg4x6(iconst)%rc_old)
            lg4x6(iconst)%fc = -2.0_dp*(lg4x6(iconst)%ra_old - &
                                        lg4x6(iconst)%rd_old)
            lg4x6(iconst)%fd = -2.0_dp*(lg4x6(iconst)%rb_old - &
                                        lg4x6(iconst)%rc_old)
            lg4x6(iconst)%fe = -2.0_dp*(lg4x6(iconst)%rb_old - &
                                        lg4x6(iconst)%rd_old)
            lg4x6(iconst)%ff = -2.0_dp*(lg4x6(iconst)%rc_old - &
                                        lg4x6(iconst)%rd_old)
         END IF
         ! rotate fconst:
         f_roll1 = MATMUL(r_shake, lg4x6(iconst)%fa)
         f_roll2 = MATMUL(r_shake, lg4x6(iconst)%fb)
         f_roll3 = MATMUL(r_shake, lg4x6(iconst)%fc)
         f_roll4 = MATMUL(r_shake, lg4x6(iconst)%fd)
         f_roll5 = MATMUL(r_shake, lg4x6(iconst)%fe)
         f_roll6 = MATMUL(r_shake, lg4x6(iconst)%ff)

         ! Positions without the constraint forces applied so far (other constraints can move the atoms between two iterations)
         fc1 = lg4x6(iconst)%lambda_old(1)*lg4x6(iconst)%fa + &
               lg4x6(iconst)%lambda_old(2)*lg4x6(iconst)%fb + &
               lg4x6(iconst)%lambda_old(3)*lg4x6(iconst)%fc
         fc2 = -lg4x6(iconst)%lambda_old(1)*lg4x6(iconst)%fa + &
               lg4x6(iconst)%lambda_old(4)*lg4x6(iconst)%fd + &
               lg4x6(iconst)%lambda_old(5)*lg4x6(iconst)%fe
         fc3 = -lg4x6(iconst)%lambda_old(2)*lg4x6(iconst)%fb - &
               lg4x6(iconst)%lambda_old(4)*lg4x6(iconst)%fd + &
               lg4x6(iconst)%lambda_old(6)*lg4x6(iconst)%ff
         fc4 = -lg4x6(iconst)%lambda_old(3)*lg4x6(iconst)%fc - &
               lg4x6(iconst)%lambda_old(5)*lg4x6(iconst)%fe - &
               lg4x6(iconst)%lambda_old(6)*lg4x6(iconst)%ff
         r1(:) = pos(:, index_a) - imass1*dtsqby2*MATMUL(r_shake, fc1)
         r2(:) = pos(:, index_b) - imass2*dtsqby2*MATMUL(r_shake, fc2)
         r3(:) = pos(:, index_c) - imass3*dtsqby2*MATMUL(r_shake, fc3)
         r4(:) = pos(:, index_d) - imass4*dtsqby2*MATMUL(r_shake, fc4)
         r0_12(:) = r1 - r2
         r0_13(:) = r1 - r3
         r0_14(:) = r1 - r4
         r0_23(:) = r2 - r3
         r0_24(:) = r2 - r4
         r0_34(:) = r3 - r4
         ! construct matrix
         amat(1, 1) = DOT_PRODUCT((imass1 + imass2)*r0_12, f_roll1)
         amat(1, 2) = DOT_PRODUCT(imass1*r0_12, f_roll2)
         amat(1, 3) = DOT_PRODUCT(imass1*r0_12, f_roll3)
         amat(1, 4) = -DOT_PRODUCT(imass2*r0_12, f_roll4)
         amat(1, 5) = -DOT_PRODUCT(imass2*r0_12, f_roll5)
         amat(1, 6) = 0.0_dp

         amat(2, 1) = DOT_PRODUCT(imass1*r0_13, f_roll1)
         amat(2, 2) = DOT_PRODUCT((imass1 + imass3)*r0_13, f_roll2)
         amat(2, 3) = DOT_PRODUCT(imass1*r0_13, f_roll3)
         amat(2, 4) = DOT_PRODUCT(imass3*r0_13, f_roll4)
         amat(2, 5) = 0.0_dp
         amat(2, 6) = -DOT_PRODUCT(imass3*r0_13, f_roll6)

         amat(3, 1) = DOT_PRODUCT(imass1*r0_14, f_roll1)
         amat(3, 2) = DOT_PRODUCT(imass1*r0_14, f_roll2)
         amat(3, 3) = DOT_PRODUCT((imass1 + imass4)*r0_14, f_roll3)
         amat(3, 4) = 0.0_dp
         amat(3, 5) = DOT_PRODUCT(imass4*r0_14, f_roll5)
         amat(3, 6) = DOT_PRODUCT(imass4*r0_14, f_roll6)

         amat(4, 1) = -DOT_PRODUCT(imass2*r0_23, f_roll1)
         amat(4, 2) = DOT_PRODUCT(imass3*r0_23, f_roll2)
         amat(4, 3) = 0.0_dp
         amat(4, 4) = DOT_PRODUCT((imass3 + imass2)*r0_23, f_roll4)
         amat(4, 5) = DOT_PRODUCT(imass2*r0_23, f_roll5)
         amat(4, 6) = -DOT_PRODUCT(imass3*r0_23, f_roll6)

         amat(5, 1) = -DOT_PRODUCT(imass2*r0_24, f_roll1)
         amat(5, 2) = 0.0_dp
         amat(5, 3) = DOT_PRODUCT(imass4*r0_24, f_roll3)
         amat(5, 4) = DOT_PRODUCT(imass2*r0_24, f_roll4)
         amat(5, 5) = DOT_PRODUCT((imass4 + imass2)*r0_24, f_roll5)
         amat(5, 6) = DOT_PRODUCT(imass4*r0_24, f_roll6)

         amat(6, 1) = 0.0_dp
         amat(6, 2) = -DOT_PRODUCT(imass3*r0_34, f_roll2)
         amat(6, 3) = DOT_PRODUCT(imass4*r0_34, f_roll3)
         amat(6, 4) = -DOT_PRODUCT(imass3*r0_34, f_roll4)
         amat(6, 5) = DOT_PRODUCT(imass4*r0_34, f_roll5)
         amat(6, 6) = DOT_PRODUCT((imass3 + imass4)*r0_34, f_roll6)

         ! Iterate until convergence:
         vec = lg4x6(iconst)%lambda(1)*f_roll1*(imass1 + imass2) + &
               lg4x6(iconst)%lambda(2)*imass1*f_roll2 + &
               lg4x6(iconst)%lambda(3)*imass1*f_roll3 - &
               lg4x6(iconst)%lambda(4)*imass2*f_roll4 - &
               lg4x6(iconst)%lambda(5)*imass2*f_roll5
         bvec(1, 1) = g4x6_list(iconst)%dab*g4x6_list(iconst)%dab &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_12, r0_12)
         vec = lg4x6(iconst)%lambda(2)*f_roll2*(imass1 + imass3) + &
               lg4x6(iconst)%lambda(1)*imass1*f_roll1 + &
               lg4x6(iconst)%lambda(3)*imass1*f_roll3 + &
               lg4x6(iconst)%lambda(4)*imass3*f_roll4 - &
               lg4x6(iconst)%lambda(6)*imass3*f_roll6
         bvec(2, 1) = g4x6_list(iconst)%dac*g4x6_list(iconst)%dac &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_13, r0_13)
         vec = lg4x6(iconst)%lambda(3)*f_roll3*(imass1 + imass4) + &
               lg4x6(iconst)%lambda(1)*imass1*f_roll1 + &
               lg4x6(iconst)%lambda(2)*imass1*f_roll2 + &
               lg4x6(iconst)%lambda(5)*imass4*f_roll5 + &
               lg4x6(iconst)%lambda(6)*imass4*f_roll6
         bvec(3, 1) = g4x6_list(iconst)%dad*g4x6_list(iconst)%dad &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_14, r0_14)
         vec = lg4x6(iconst)%lambda(4)*f_roll4*(imass2 + imass3) - &
               lg4x6(iconst)%lambda(1)*imass2*f_roll1 + &
               lg4x6(iconst)%lambda(2)*imass3*f_roll2 + &
               lg4x6(iconst)%lambda(5)*imass2*f_roll5 - &
               lg4x6(iconst)%lambda(6)*imass3*f_roll6
         bvec(4, 1) = g4x6_list(iconst)%dbc*g4x6_list(iconst)%dbc &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_23, r0_23)
         vec = lg4x6(iconst)%lambda(5)*f_roll5*(imass2 + imass4) - &
               lg4x6(iconst)%lambda(1)*imass2*f_roll1 + &
               lg4x6(iconst)%lambda(3)*imass4*f_roll3 + &
               lg4x6(iconst)%lambda(4)*imass2*f_roll4 + &
               lg4x6(iconst)%lambda(6)*imass4*f_roll6
         bvec(5, 1) = g4x6_list(iconst)%dbd*g4x6_list(iconst)%dbd &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_24, r0_24)
         vec = lg4x6(iconst)%lambda(6)*f_roll6*(imass3 + imass4) - &
               lg4x6(iconst)%lambda(2)*imass3*f_roll2 + &
               lg4x6(iconst)%lambda(3)*imass4*f_roll3 - &
               lg4x6(iconst)%lambda(4)*imass3*f_roll4 + &
               lg4x6(iconst)%lambda(5)*imass4*f_roll5
         bvec(6, 1) = g4x6_list(iconst)%dcd*g4x6_list(iconst)%dcd &
                      - dtsqby2*dtsqby2*DOT_PRODUCT(vec, vec) - DOT_PRODUCT(r0_34, r0_34)
         bvec = bvec*idtsq

         ! get lambda
         CALL solve_multiplier_equations(amat, bvec, atom_fixed=MINVAL([imass1, imass2, imass3, imass4]) == 0.0_dp)
         lg4x6(iconst)%lambda(:) = bvec(:, 1)
         lg4x6(iconst)%del_lambda(:) = lg4x6(iconst)%lambda(:) - &
                                       lg4x6(iconst)%lambda_old(:)
         lg4x6(iconst)%lambda_old(:) = lg4x6(iconst)%lambda(:)

         fc1 = lg4x6(iconst)%del_lambda(1)*lg4x6(iconst)%fa + &
               lg4x6(iconst)%del_lambda(2)*lg4x6(iconst)%fb + &
               lg4x6(iconst)%del_lambda(3)*lg4x6(iconst)%fc
         fc2 = -lg4x6(iconst)%del_lambda(1)*lg4x6(iconst)%fa + &
               lg4x6(iconst)%del_lambda(4)*lg4x6(iconst)%fd + &
               lg4x6(iconst)%del_lambda(5)*lg4x6(iconst)%fe
         fc3 = -lg4x6(iconst)%del_lambda(2)*lg4x6(iconst)%fb - &
               lg4x6(iconst)%del_lambda(4)*lg4x6(iconst)%fd + &
               lg4x6(iconst)%del_lambda(6)*lg4x6(iconst)%ff
         fc4 = -lg4x6(iconst)%del_lambda(3)*lg4x6(iconst)%fc - &
               lg4x6(iconst)%del_lambda(5)*lg4x6(iconst)%fe - &
               lg4x6(iconst)%del_lambda(6)*lg4x6(iconst)%ff
         r1(:) = pos(:, index_a) + imass1*dtsqby2*MATMUL(r_shake, fc1)
         r2(:) = pos(:, index_b) + imass2*dtsqby2*MATMUL(r_shake, fc2)
         r3(:) = pos(:, index_c) + imass3*dtsqby2*MATMUL(r_shake, fc3)
         r4(:) = pos(:, index_d) + imass4*dtsqby2*MATMUL(r_shake, fc4)
         v1(:) = vel(:, index_a) + imass1*dtby2*MATMUL(v_shake, fc1)
         v2(:) = vel(:, index_b) + imass2*dtby2*MATMUL(v_shake, fc2)
         v3(:) = vel(:, index_c) + imass3*dtby2*MATMUL(v_shake, fc3)
         v4(:) = vel(:, index_d) + imass4*dtby2*MATMUL(v_shake, fc4)

         r12 = r1 - r2
         r13 = r1 - r3
         r23 = r2 - r3
         r14 = r1 - r4
         r24 = r2 - r4
         r34 = r3 - r4
         ! compute the tolerance (the distance between two fixed atoms cannot be changed):
         sigma = DOT_PRODUCT(r12, r12) - g4x6_list(iconst)%dab* &
                 g4x6_list(iconst)%dab
         IF (ANY(imass1 + imass2 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r13, r13) - g4x6_list(iconst)%dac* &
                 g4x6_list(iconst)%dac
         IF (ANY(imass1 + imass3 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r14, r14) - g4x6_list(iconst)%dad* &
                 g4x6_list(iconst)%dad
         IF (ANY(imass1 + imass4 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r23, r23) - g4x6_list(iconst)%dbc* &
                 g4x6_list(iconst)%dbc
         IF (ANY(imass2 + imass3 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r24, r24) - g4x6_list(iconst)%dbd* &
                 g4x6_list(iconst)%dbd
         IF (ANY(imass2 + imass4 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))
         sigma = DOT_PRODUCT(r34, r34) - g4x6_list(iconst)%dcd* &
                 g4x6_list(iconst)%dcd
         IF (ANY(imass3 + imass4 > 0.0_dp)) max_sigma = MAX(max_sigma, ABS(sigma))

         ! update positions with full multiplier
         pos(:, index_a) = r1(:)
         pos(:, index_b) = r2(:)
         pos(:, index_c) = r3(:)
         pos(:, index_d) = r4(:)

         ! update velocites with full multiplier
         vel(:, index_a) = v1(:)
         vel(:, index_b) = v2(:)
         vel(:, index_c) = v3(:)
         vel(:, index_d) = v4(:)
      END DO
   END SUBROUTINE shake_roll_4x6_low

! **************************************************************************************************
!> \brief ...
!> \param g4x6_list ...
!> \param lg4x6 ...
!> \param first_atom ...
!> \param particle_set ...
!> \param vel ...
!> \param dt ...
!> \param irattle ...
!> \param imass ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE rattle_4x6_low(g4x6_list, lg4x6, first_atom, &
                             particle_set, vel, dt, irattle, imass)

      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)
      INTEGER, INTENT(IN)                                :: first_atom
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: imass

      INTEGER                                            :: iconst, index_a, index_b, index_c, &
                                                            index_d
      REAL(KIND=dp)                                      :: dtby2, idt
      REAL(KIND=dp), DIMENSION(3)                        :: fc1, fc2, fc3, fc4, imass1, imass2, &
                                                            imass3, imass4, r12, r13, r14, r23, &
                                                            r24, r34, v12, v13, v14, v23, v24, v34
      REAL(KIND=dp), DIMENSION(6)                        :: lambda
      REAL(KIND=dp), DIMENSION(6, 1)                     :: bvec
      REAL(KIND=dp), DIMENSION(6, 6)                     :: amat

      idt = 1.0_dp/dt
      dtby2 = dt*.5_dp
      DO iconst = 1, SIZE(g4x6_list)
         IF (g4x6_list(iconst)%restraint%active) CYCLE
         index_a = g4x6_list(iconst)%a + first_atom - 1
         index_b = g4x6_list(iconst)%b + first_atom - 1
         index_c = g4x6_list(iconst)%c + first_atom - 1
         index_d = g4x6_list(iconst)%d + first_atom - 1
         v12(:) = vel(:, index_a) - vel(:, index_b)
         v13(:) = vel(:, index_a) - vel(:, index_c)
         v14(:) = vel(:, index_a) - vel(:, index_d)
         v23(:) = vel(:, index_b) - vel(:, index_c)
         v24(:) = vel(:, index_b) - vel(:, index_d)
         v34(:) = vel(:, index_c) - vel(:, index_d)

         r12(:) = particle_set(index_a)%r(:) - particle_set(index_b)%r(:)
         r13(:) = particle_set(index_a)%r(:) - particle_set(index_c)%r(:)
         r14(:) = particle_set(index_a)%r(:) - particle_set(index_d)%r(:)
         r23(:) = particle_set(index_b)%r(:) - particle_set(index_c)%r(:)
         r24(:) = particle_set(index_b)%r(:) - particle_set(index_d)%r(:)
         r34(:) = particle_set(index_c)%r(:) - particle_set(index_d)%r(:)
         imass1(:) = imass(:, index_a)
         imass2(:) = imass(:, index_b)
         imass3(:) = imass(:, index_c)
         imass4(:) = imass(:, index_d)
         lg4x6(iconst)%fa = -2.0_dp*r12
         lg4x6(iconst)%fb = -2.0_dp*r13
         lg4x6(iconst)%fc = -2.0_dp*r14
         lg4x6(iconst)%fd = -2.0_dp*r23
         lg4x6(iconst)%fe = -2.0_dp*r24
         lg4x6(iconst)%ff = -2.0_dp*r34
         ! construct matrix
         amat(1, 1) = DOT_PRODUCT((imass1 + imass2)*r12, lg4x6(iconst)%fa)
         amat(1, 2) = DOT_PRODUCT(imass1*r12, lg4x6(iconst)%fb)
         amat(1, 3) = DOT_PRODUCT(imass1*r12, lg4x6(iconst)%fc)
         amat(1, 4) = -DOT_PRODUCT(imass2*r12, lg4x6(iconst)%fd)
         amat(1, 5) = -DOT_PRODUCT(imass2*r12, lg4x6(iconst)%fe)
         amat(1, 6) = 0.0_dp

         amat(2, 1) = DOT_PRODUCT(imass1*r13, lg4x6(iconst)%fa)
         amat(2, 2) = DOT_PRODUCT((imass1 + imass3)*r13, lg4x6(iconst)%fb)
         amat(2, 3) = DOT_PRODUCT(imass1*r13, lg4x6(iconst)%fc)
         amat(2, 4) = DOT_PRODUCT(imass3*r13, lg4x6(iconst)%fd)
         amat(2, 5) = 0.0_dp
         amat(2, 6) = -DOT_PRODUCT(imass3*r13, lg4x6(iconst)%ff)

         amat(3, 1) = DOT_PRODUCT(imass1*r14, lg4x6(iconst)%fa)
         amat(3, 2) = DOT_PRODUCT(imass1*r14, lg4x6(iconst)%fb)
         amat(3, 3) = DOT_PRODUCT((imass1 + imass4)*r14, lg4x6(iconst)%fc)
         amat(3, 4) = 0.0_dp
         amat(3, 5) = DOT_PRODUCT(imass4*r14, lg4x6(iconst)%fe)
         amat(3, 6) = DOT_PRODUCT(imass4*r14, lg4x6(iconst)%ff)

         amat(4, 1) = -DOT_PRODUCT(imass2*r23, lg4x6(iconst)%fa)
         amat(4, 2) = DOT_PRODUCT(imass3*r23, lg4x6(iconst)%fb)
         amat(4, 3) = 0.0_dp
         amat(4, 4) = DOT_PRODUCT((imass3 + imass2)*r23, lg4x6(iconst)%fd)
         amat(4, 5) = DOT_PRODUCT(imass2*r23, lg4x6(iconst)%fe)
         amat(4, 6) = -DOT_PRODUCT(imass3*r23, lg4x6(iconst)%ff)

         amat(5, 1) = -DOT_PRODUCT(imass2*r24, lg4x6(iconst)%fa)
         amat(5, 2) = 0.0_dp
         amat(5, 3) = DOT_PRODUCT(imass4*r24, lg4x6(iconst)%fc)
         amat(5, 4) = DOT_PRODUCT(imass2*r24, lg4x6(iconst)%fd)
         amat(5, 5) = DOT_PRODUCT((imass4 + imass2)*r24, lg4x6(iconst)%fe)
         amat(5, 6) = DOT_PRODUCT(imass4*r24, lg4x6(iconst)%ff)

         amat(6, 1) = 0.0_dp
         amat(6, 2) = -DOT_PRODUCT(imass3*r34, lg4x6(iconst)%fb)
         amat(6, 3) = DOT_PRODUCT(imass4*r34, lg4x6(iconst)%fc)
         amat(6, 4) = -DOT_PRODUCT(imass3*r34, lg4x6(iconst)%fd)
         amat(6, 5) = DOT_PRODUCT(imass4*r34, lg4x6(iconst)%fe)
         amat(6, 6) = DOT_PRODUCT((imass3 + imass4)*r34, lg4x6(iconst)%ff)

         ! construct solution vector
         bvec(1, 1) = DOT_PRODUCT(r12, v12)
         bvec(2, 1) = DOT_PRODUCT(r13, v13)
         bvec(3, 1) = DOT_PRODUCT(r14, v14)
         bvec(4, 1) = DOT_PRODUCT(r23, v23)
         bvec(5, 1) = DOT_PRODUCT(r24, v24)
         bvec(6, 1) = DOT_PRODUCT(r34, v34)
         bvec = -bvec*2.0_dp*idt

         ! get lambda
         CALL solve_multiplier_equations(amat, bvec, atom_fixed=MINVAL([imass1, imass2, imass3, imass4]) == 0.0_dp)
         lambda(:) = bvec(:, 1)
         IF (irattle == 1) lg4x6(iconst)%lambda(:) = 0.0_dp
         lg4x6(iconst)%lambda(:) = lg4x6(iconst)%lambda(:) + lambda

         fc1 = lambda(1)*lg4x6(iconst)%fa + &
               lambda(2)*lg4x6(iconst)%fb + &
               lambda(3)*lg4x6(iconst)%fc
         fc2 = -lambda(1)*lg4x6(iconst)%fa + &
               lambda(4)*lg4x6(iconst)%fd + &
               lambda(5)*lg4x6(iconst)%fe
         fc3 = -lambda(2)*lg4x6(iconst)%fb - &
               lambda(4)*lg4x6(iconst)%fd + &
               lambda(6)*lg4x6(iconst)%ff
         fc4 = -lambda(3)*lg4x6(iconst)%fc - &
               lambda(5)*lg4x6(iconst)%fe - &
               lambda(6)*lg4x6(iconst)%ff
         vel(:, index_a) = vel(:, index_a) + imass1*dtby2*fc1(:)
         vel(:, index_b) = vel(:, index_b) + imass2*dtby2*fc2(:)
         vel(:, index_c) = vel(:, index_c) + imass3*dtby2*fc3(:)
         vel(:, index_d) = vel(:, index_d) + imass4*dtby2*fc4(:)
      END DO
   END SUBROUTINE rattle_4x6_low

! **************************************************************************************************
!> \brief ...
!> \param g4x6_list ...
!> \param lg4x6 ...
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
   SUBROUTINE rattle_roll_4x6_low(g4x6_list, lg4x6, first_atom, &
                                  particle_set, vel, r_rattle, dt, irattle, veps, imass)

      TYPE(g4x6_constraint_type), POINTER                :: g4x6_list(:)
      TYPE(local_g4x6_constraint_type), POINTER          :: lg4x6(:)
      INTEGER, INTENT(IN)                                :: first_atom
      TYPE(particle_type), POINTER                       :: particle_set(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vel(:, :)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r_rattle
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(IN)                                :: irattle
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: veps, imass

      INTEGER                                            :: iconst, index_a, index_b, index_c, &
                                                            index_d
      REAL(KIND=dp)                                      :: dtby2, idt
      REAL(KIND=dp), DIMENSION(3) :: f_roll1, f_roll2, f_roll3, f_roll4, f_roll5, f_roll6, fc1, &
         fc2, fc3, fc4, imass1, imass2, imass3, imass4, r12, r13, r14, r23, r24, r34, v12, v13, &
         v14, v23, v24, v34
      REAL(KIND=dp), DIMENSION(6)                        :: lambda
      REAL(KIND=dp), DIMENSION(6, 1)                     :: bvec
      REAL(KIND=dp), DIMENSION(6, 6)                     :: amat

      idt = 1.0_dp/dt
      dtby2 = dt*.5_dp
      DO iconst = 1, SIZE(g4x6_list)
         IF (g4x6_list(iconst)%restraint%active) CYCLE
         index_a = g4x6_list(iconst)%a + first_atom - 1
         index_b = g4x6_list(iconst)%b + first_atom - 1
         index_c = g4x6_list(iconst)%c + first_atom - 1
         index_d = g4x6_list(iconst)%d + first_atom - 1
         v12(:) = vel(:, index_a) - vel(:, index_b)
         v13(:) = vel(:, index_a) - vel(:, index_c)
         v14(:) = vel(:, index_a) - vel(:, index_d)
         v23(:) = vel(:, index_b) - vel(:, index_c)
         v24(:) = vel(:, index_b) - vel(:, index_d)
         v34(:) = vel(:, index_c) - vel(:, index_d)

         r12(:) = particle_set(index_a)%r(:) - particle_set(index_b)%r(:)
         r13(:) = particle_set(index_a)%r(:) - particle_set(index_c)%r(:)
         r14(:) = particle_set(index_a)%r(:) - particle_set(index_d)%r(:)
         r23(:) = particle_set(index_b)%r(:) - particle_set(index_c)%r(:)
         r24(:) = particle_set(index_b)%r(:) - particle_set(index_d)%r(:)
         r34(:) = particle_set(index_c)%r(:) - particle_set(index_d)%r(:)
         imass1(:) = imass(:, index_a)
         imass2(:) = imass(:, index_b)
         imass3(:) = imass(:, index_c)
         imass4(:) = imass(:, index_d)
         lg4x6(iconst)%fa = -2.0_dp*r12
         lg4x6(iconst)%fb = -2.0_dp*r13
         lg4x6(iconst)%fc = -2.0_dp*r14
         lg4x6(iconst)%fd = -2.0_dp*r23
         lg4x6(iconst)%fe = -2.0_dp*r24
         lg4x6(iconst)%ff = -2.0_dp*r34
         ! roll the fc
         f_roll1 = MATMUL(r_rattle, lg4x6(iconst)%fa)
         f_roll2 = MATMUL(r_rattle, lg4x6(iconst)%fb)
         f_roll3 = MATMUL(r_rattle, lg4x6(iconst)%fc)
         f_roll4 = MATMUL(r_rattle, lg4x6(iconst)%fd)
         f_roll5 = MATMUL(r_rattle, lg4x6(iconst)%fe)
         f_roll6 = MATMUL(r_rattle, lg4x6(iconst)%ff)
         ! construct matrix
         amat(1, 1) = DOT_PRODUCT((imass1 + imass2)*r12, f_roll1)
         amat(1, 2) = DOT_PRODUCT(imass1*r12, f_roll2)
         amat(1, 3) = DOT_PRODUCT(imass1*r12, f_roll3)
         amat(1, 4) = -DOT_PRODUCT(imass2*r12, f_roll4)
         amat(1, 5) = -DOT_PRODUCT(imass2*r12, f_roll5)
         amat(1, 6) = 0.0_dp

         amat(2, 1) = DOT_PRODUCT(imass1*r13, f_roll1)
         amat(2, 2) = DOT_PRODUCT((imass1 + imass3)*r13, f_roll2)
         amat(2, 3) = DOT_PRODUCT(imass1*r13, f_roll3)
         amat(2, 4) = DOT_PRODUCT(imass3*r13, f_roll4)
         amat(2, 5) = 0.0_dp
         amat(2, 6) = -DOT_PRODUCT(imass3*r13, f_roll6)

         amat(3, 1) = DOT_PRODUCT(imass1*r14, f_roll1)
         amat(3, 2) = DOT_PRODUCT(imass1*r14, f_roll2)
         amat(3, 3) = DOT_PRODUCT((imass1 + imass4)*r14, f_roll3)
         amat(3, 4) = 0.0_dp
         amat(3, 5) = DOT_PRODUCT(imass4*r14, f_roll5)
         amat(3, 6) = DOT_PRODUCT(imass4*r14, f_roll6)

         amat(4, 1) = -DOT_PRODUCT(imass2*r23, f_roll1)
         amat(4, 2) = DOT_PRODUCT(imass3*r23, f_roll2)
         amat(4, 3) = 0.0_dp
         amat(4, 4) = DOT_PRODUCT((imass3 + imass2)*r23, f_roll4)
         amat(4, 5) = DOT_PRODUCT(imass2*r23, f_roll5)
         amat(4, 6) = -DOT_PRODUCT(imass3*r23, f_roll6)

         amat(5, 1) = -DOT_PRODUCT(imass2*r24, f_roll1)
         amat(5, 2) = 0.0_dp
         amat(5, 3) = DOT_PRODUCT(imass4*r24, f_roll3)
         amat(5, 4) = DOT_PRODUCT(imass2*r24, f_roll4)
         amat(5, 5) = DOT_PRODUCT((imass4 + imass2)*r24, f_roll5)
         amat(5, 6) = DOT_PRODUCT(imass4*r24, f_roll6)

         amat(6, 1) = 0.0_dp
         amat(6, 2) = -DOT_PRODUCT(imass3*r34, f_roll2)
         amat(6, 3) = DOT_PRODUCT(imass4*r34, f_roll3)
         amat(6, 4) = -DOT_PRODUCT(imass3*r34, f_roll4)
         amat(6, 5) = DOT_PRODUCT(imass4*r34, f_roll5)
         amat(6, 6) = DOT_PRODUCT((imass3 + imass4)*r34, f_roll6)

         ! construct solution vector
         bvec(1, 1) = DOT_PRODUCT(r12, v12 + MATMUL(veps, r12))
         bvec(2, 1) = DOT_PRODUCT(r13, v13 + MATMUL(veps, r13))
         bvec(3, 1) = DOT_PRODUCT(r14, v14 + MATMUL(veps, r14))
         bvec(4, 1) = DOT_PRODUCT(r23, v23 + MATMUL(veps, r23))
         bvec(5, 1) = DOT_PRODUCT(r24, v24 + MATMUL(veps, r24))
         bvec(6, 1) = DOT_PRODUCT(r34, v34 + MATMUL(veps, r34))
         bvec = -bvec*2.0_dp*idt

         ! get lambda
         CALL solve_multiplier_equations(amat, bvec, atom_fixed=MINVAL([imass1, imass2, imass3, imass4]) == 0.0_dp)
         lambda(:) = bvec(:, 1)
         IF (irattle == 1) lg4x6(iconst)%lambda(:) = 0.0_dp
         lg4x6(iconst)%lambda(:) = lg4x6(iconst)%lambda(:) + lambda

         fc1 = lambda(1)*f_roll1 + &
               lambda(2)*f_roll2 + &
               lambda(3)*f_roll3
         fc2 = -lambda(1)*f_roll1 + &
               lambda(4)*f_roll4 + &
               lambda(5)*f_roll5
         fc3 = -lambda(2)*f_roll2 - &
               lambda(4)*f_roll4 + &
               lambda(6)*f_roll6
         fc4 = -lambda(3)*f_roll3 - &
               lambda(5)*f_roll5 - &
               lambda(6)*f_roll6
         vel(:, index_a) = vel(:, index_a) + imass1*dtby2*fc1(:)
         vel(:, index_b) = vel(:, index_b) + imass2*dtby2*fc2(:)
         vel(:, index_c) = vel(:, index_c) + imass3*dtby2*fc3(:)
         vel(:, index_d) = vel(:, index_d) + imass4*dtby2*fc4(:)
      END DO
   END SUBROUTINE rattle_roll_4x6_low

END MODULE constraint_4x6
