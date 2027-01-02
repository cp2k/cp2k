!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief K-points and crystal symmetry routines
!> \author jgh
! **************************************************************************************************
MODULE cryssym

   USE bibliography,                    ONLY: Togo2018,&
                                              Worlton1972,&
                                              cite_reference
   USE kinds,                           ONLY: dp
   USE kpsym,                           ONLY: group1s
   USE lebedev,                         ONLY: lebedev_preserves_average
   USE mathlib,                         ONLY: det_3x3,&
                                              inv_3x3
   USE spglib_f08,                      ONLY: spg_get_international,&
                                              spg_get_major_version,&
                                              spg_get_micro_version,&
                                              spg_get_minor_version,&
                                              spg_get_multiplicity,&
                                              spg_get_pointgroup,&
                                              spg_get_schoenflies,&
                                              spg_get_symmetry
   USE string_utilities,                ONLY: strip_control_codes
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: crys_sym_lattice_rotations
   PUBLIC :: csym_type, release_csym_type, print_crys_symmetry, print_kp_symmetry
   PUBLIC :: crys_sym_gen, kpoint_gen, kpoint_gen_general
   PUBLIC :: crys_sym_grid_compatible, crys_sym_grid_type
   PUBLIC :: full_grid_gen

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'cryssym'

   !> Uniform quadrature, reciprocal cutoff shape and optional tensor-product interpolation.
   TYPE crys_sym_grid_type
      INTEGER                                     :: npts(3) = 0
      LOGICAL                                     :: spherical = .FALSE.
      LOGICAL                                     :: tensor_interpolation = .FALSE.
   END TYPE crys_sym_grid_type

! **************************************************************************************************
!> \brief CSM type
!> \par   Content:
!>
! **************************************************************************************************
   TYPE csym_type
      LOGICAL                                     :: symlib = .FALSE.
      LOGICAL                                     :: fullgrid = .FALSE.
      LOGICAL                                     :: inversion_only = .FALSE.
      LOGICAL                                     :: cartesian_half_turns = .FALSE.
      LOGICAL                                     :: proper_rotations_only = .FALSE.
      TYPE(crys_sym_grid_type), ALLOCATABLE        :: integration_grids(:)
      REAL(dp), ALLOCATABLE                        :: angular_rotations(:, :, :)
      LOGICAL                                     :: spglib_reduction = .FALSE.
      LOGICAL                                     :: spglib_backend = .FALSE.
      LOGICAL                                     :: spglib_requested = .TRUE.
      INTEGER                                     :: plevel = 0
      INTEGER                                     :: punit = -1
      INTEGER                                     :: istriz = -1
      REAL(KIND=dp)                               :: delta = 1.0e-8_dp
      REAL(KIND=dp), DIMENSION(3, 3)              :: hmat = 0.0_dp
      ! KPOINTS
      REAL(KIND=dp), DIMENSION(3)                 :: wvk0 = 0.0_dp
      INTEGER, DIMENSION(3)                       :: mesh = 0
      INTEGER                                     :: nkpoint = 0
      INTEGER                                     :: nat = 0
      INTEGER, DIMENSION(:), ALLOCATABLE          :: atype
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: scoord
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: xkpoint
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE    :: wkpoint
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: kpmesh
      INTEGER, DIMENSION(:, :), ALLOCATABLE       :: kplink
      INTEGER, DIMENSION(:), ALLOCATABLE          :: kpop
      ! Spatial operations with and without time reversal on the actual shifted mesh.
      LOGICAL, ALLOCATABLE                        :: mesh_op(:, :)
      !SPGLIB
      CHARACTER(LEN=11)                           :: international_symbol = ""
      CHARACTER(LEN=6)                            :: pointgroup_symbol = ""
      CHARACTER(LEN=10)                           :: schoenflies = ""
      INTEGER                                     :: n_operations = 0
      INTEGER, DIMENSION(:, :, :), ALLOCATABLE    :: rotations
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: translations
      !K290
      REAL(KIND=dp), DIMENSION(:, :, :), ALLOCATABLE :: rt
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: vt
      INTEGER, ALLOCATABLE, DIMENSION(:, :)       :: f0
      INTEGER                                     :: nrtot = 0
      INTEGER, DIMENSION(:), ALLOCATABLE          :: ibrot
   END TYPE csym_type

CONTAINS

! **************************************************************************************************
!> \brief Identity or a proper half-turn about one of the Cartesian axes.
!> \param rotation Cartesian spatial action, independently of scalar time reversal.
!> \return Whether the action is a diagonal sign matrix with positive determinant.
! **************************************************************************************************
   PURE LOGICAL FUNCTION crys_sym_cartesian_halfturn(rotation) RESULT(allowed)
      REAL(dp), INTENT(IN)                               :: rotation(3, 3)

      INTEGER                                            :: i
      REAL(dp)                                           :: signs(3, 3)

      signs = 0.0_dp
      DO i = 1, 3
         signs(i, i) = SIGN(1.0_dp, rotation(i, i))
      END DO
      allowed = MAXVAL(ABS(rotation - signs)) <= 1.e-12_dp .AND. &
                signs(1, 1)*signs(2, 2)*signs(3, 3) > 0.0_dp
   END FUNCTION crys_sym_cartesian_halfturn

! **************************************************************************************************
!> \brief Whether a fractional Seitz operation preserves the real and reciprocal grids.
!>        Grid points are hmat*diag(1/npts)*j, modulo the lattice. Both the scaled
!>        rotation and translation must be integer in grid-index coordinates.
!>        In reciprocal space a physical rotation preserves a spherical cutoff.
!>        A Fourier box must also contain its rotated frequencies, including both
!>        physical signs of the even-grid boundary.
!>        A tensor-product interpolation stencil requires signed grid-axis permutations.
!> \param rotation Fractional direct-space rotation.
!> \param translation Fractional direct-space translation, modulo lattice vectors.
!> \param grids Active integration grids and their reciprocal cutoff shapes.
!> \return Whether the operation preserves all nodes, weights and reciprocal cutoff shapes.
! **************************************************************************************************
   PURE LOGICAL FUNCTION crys_sym_grid_compatible(rotation, translation, grids) RESULT(allowed)
      REAL(dp), INTENT(IN)                               :: rotation(3, 3), translation(3)
      TYPE(crys_sym_grid_type), INTENT(IN)               :: grids(:)

      REAL(dp), PARAMETER :: tolerance = 256.0_dp*EPSILON(1.0_dp)

      INTEGER                                            :: column, grid, npts(3), row
      REAL(dp)                                           :: extent(3), mapped(3, 3), shifted(3)

      allowed = .FALSE.
      DO grid = 1, SIZE(grids)
         npts = grids(grid)%npts
         IF (ANY(npts <= 0)) RETURN
         DO column = 1, 3
            DO row = 1, 3
               mapped(row, column) = REAL(npts(row), dp)*rotation(row, column)/REAL(npts(column), dp)
            END DO
         END DO
         IF (MAXVAL(ABS(mapped - ANINT(mapped))) > tolerance*MAX(1.0_dp, MAXVAL(ABS(mapped)))) RETURN
         IF (grids(grid)%tensor_interpolation) THEN
            IF (ANY(SUM(ABS(ANINT(mapped)), DIM=1) /= 1.0_dp)) RETURN
         END IF
         shifted = REAL(npts, dp)*(translation - ANINT(translation))
         IF (MAXVAL(ABS(shifted - ANINT(shifted))) > tolerance*REAL(MAXVAL(npts), dp)) RETURN
         IF (.NOT. grids(grid)%spherical) THEN
            extent = REAL(npts/2, dp)
            ! The largest absolute component of R^T G on the box is attained at a corner.
            IF (ANY(MATMUL(ABS(TRANSPOSE(rotation)), extent) > extent + tolerance*MAXVAL(extent))) RETURN
         END IF
      END DO
      allowed = .TRUE.
   END FUNCTION crys_sym_grid_compatible

! **************************************************************************************************
!> \brief Refine a candidate translation from the actual atoms before testing grid covariance.
!>        A symmetry backend can round translations within its geometric tolerance. Such a
!>        rounded operation must not acquire exact finite-grid symmetry by that rounding.
!> \param csym Original fractional coordinates and active integration grids
!> \param rotation Fractional direct-space rotation
!> \param translation Candidate translation, replaced by its atom-consistent value on success
!> \param permutation Candidate atom mapping
!> \param valid Whether the actual atoms and all integration grids share the operation
! **************************************************************************************************
   PURE SUBROUTINE refine_grid_operation(csym, rotation, translation, permutation, valid)
      TYPE(csym_type), INTENT(IN)                        :: csym
      REAL(dp), INTENT(IN)                               :: rotation(3, 3)
      REAL(dp), INTENT(INOUT)                            :: translation(3)
      INTEGER, INTENT(IN)                                :: permutation(:)
      LOGICAL, INTENT(OUT)                               :: valid

      INTEGER                                            :: atom
      REAL(dp)                                           :: actual(3), cartesian(3, 3), &
                                                            difference(3), rotated(3), tolerance

      valid = .FALSE.
      IF (csym%nat < 1 .OR. SIZE(permutation) /= csym%nat) RETURN
      IF (ANY(permutation < 1) .OR. ANY(permutation > csym%nat)) RETURN
      rotated = MATMUL(rotation, csym%scoord(:, 1))
      difference = rotated + translation - csym%scoord(:, permutation(1))
      actual = csym%scoord(:, permutation(1)) + ANINT(difference) - rotated
      IF (.NOT. crys_sym_grid_compatible(rotation, actual, csym%integration_grids)) RETURN
      ! The atom-centered XC and radial quadratures share the cubic symmetries of a Lebedev rule.
      cartesian = MATMUL(csym%hmat, MATMUL(rotation, inv_3x3(csym%hmat)))
      IF (MAXVAL(ABS(cartesian - ANINT(cartesian))) > 1.e-12_dp) RETURN
      IF (ALLOCATED(csym%angular_rotations)) THEN
         IF (.NOT. lebedev_preserves_average(cartesian, csym%angular_rotations)) RETURN
      END IF
      tolerance = 512.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(csym%scoord)))* &
                  MAX(1.0_dp, MAXVAL(ABS(rotation)))
      DO atom = 1, csym%nat
         difference = MATMUL(rotation, csym%scoord(:, atom)) + actual - csym%scoord(:, permutation(atom))
         IF (MAXVAL(ABS(difference - ANINT(difference))) > tolerance) RETURN
      END DO
      translation = actual
      valid = .TRUE.
   END SUBROUTINE refine_grid_operation

! **************************************************************************************************
!> \brief Release the CSYM type
!> \param csym  The CSYM type
! **************************************************************************************************
   SUBROUTINE release_csym_type(csym)
      TYPE(csym_type)                                    :: csym

      IF (ALLOCATED(csym%rotations)) THEN
         DEALLOCATE (csym%rotations)
      END IF
      IF (ALLOCATED(csym%translations)) THEN
         DEALLOCATE (csym%translations)
      END IF
      IF (ALLOCATED(csym%atype)) THEN
         DEALLOCATE (csym%atype)
      END IF
      IF (ALLOCATED(csym%scoord)) THEN
         DEALLOCATE (csym%scoord)
      END IF
      IF (ALLOCATED(csym%xkpoint)) THEN
         DEALLOCATE (csym%xkpoint)
      END IF
      IF (ALLOCATED(csym%wkpoint)) THEN
         DEALLOCATE (csym%wkpoint)
      END IF
      IF (ALLOCATED(csym%kpmesh)) THEN
         DEALLOCATE (csym%kpmesh)
      END IF
      IF (ALLOCATED(csym%kplink)) THEN
         DEALLOCATE (csym%kplink)
      END IF
      IF (ALLOCATED(csym%kpop)) THEN
         DEALLOCATE (csym%kpop)
      END IF
      IF (ALLOCATED(csym%mesh_op)) DEALLOCATE (csym%mesh_op)
      IF (ALLOCATED(csym%rt)) THEN
         DEALLOCATE (csym%rt)
      END IF
      IF (ALLOCATED(csym%vt)) THEN
         DEALLOCATE (csym%vt)
      END IF
      IF (ALLOCATED(csym%f0)) THEN
         DEALLOCATE (csym%f0)
      END IF
      IF (ALLOCATED(csym%ibrot)) THEN
         DEALLOCATE (csym%ibrot)
      END IF

      IF (ALLOCATED(csym%integration_grids)) DEALLOCATE (csym%integration_grids)
      IF (ALLOCATED(csym%angular_rotations)) DEALLOCATE (csym%angular_rotations)
   END SUBROUTINE release_csym_type

! **************************************************************************************************
!> \brief ...
!> \param csym ...
!> \param scoor ...
!> \param types ...
!> \param hmat ...
!> \param delta ...
!> \param iounit ...
!> \param use_spglib ...
! **************************************************************************************************
   SUBROUTINE crys_sym_gen(csym, scoor, types, hmat, delta, iounit, use_spglib)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: scoor
      INTEGER, DIMENSION(:), INTENT(IN)                  :: types
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: delta
      INTEGER, INTENT(IN), OPTIONAL                      :: iounit
      LOGICAL, INTENT(IN), OPTIONAL                      :: use_spglib

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'crys_sym_gen'

      INTEGER                                            :: handle, ierr, major, micro, minor, nat, &
                                                            nop, tra_mat(3, 3)
      LOGICAL                                            :: my_use_spglib, spglib

      CALL timeset(routineN, handle)

      !..total number of atoms
      nat = SIZE(scoor, 2)
      csym%nat = nat

      ! output unit
      IF (PRESENT(iounit)) THEN
         csym%punit = iounit
      ELSE
         csym%punit = -1
      END IF

      ! accuracy for symmetry
      IF (PRESENT(delta)) THEN
         csym%delta = delta
      ELSE
         csym%delta = 1.e-6_dp
      END IF

      !..set cell values
      csym%hmat = hmat

      ! atom types
      ALLOCATE (csym%atype(nat))
      csym%atype(1:nat) = types(1:nat)

      ! scaled coordinates
      ALLOCATE (csym%scoord(3, nat))
      csym%scoord(1:3, 1:nat) = scoor(1:3, 1:nat)

      csym%n_operations = 0

      !..try spglib
      my_use_spglib = .TRUE.
      IF (PRESENT(use_spglib)) my_use_spglib = use_spglib
      csym%spglib_requested = my_use_spglib
      IF (.NOT. my_use_spglib) THEN
         spglib = .FALSE.
      ELSE
         major = spg_get_major_version()
         minor = spg_get_minor_version()
         micro = spg_get_micro_version()
         IF (major == 0) THEN
            CALL cp_warn(__LOCATION__, "Symmetry library SPGLIB not available")
            spglib = .FALSE.
         ELSE
            spglib = .TRUE.
            CALL cite_reference(Togo2018)
            ierr = spg_get_international(csym%international_symbol, TRANSPOSE(hmat), scoor, types, nat, delta)
            IF (ierr == 0) THEN
               CALL cp_warn(__LOCATION__, "Symmetry Library SPGLIB failed")
               spglib = .FALSE.
            ELSE
               nop = spg_get_multiplicity(TRANSPOSE(hmat), scoor, types, nat, delta)
               ALLOCATE (csym%rotations(3, 3, nop), csym%translations(3, nop))
               csym%n_operations = nop
               ierr = spg_get_symmetry(csym%rotations, csym%translations, nop, &
                                       TRANSPOSE(hmat), scoor, types, nat, delta)
               ! Schoenflies Symbol
               csym%schoenflies = ' '
               ierr = spg_get_schoenflies(csym%schoenflies(1:7), TRANSPOSE(hmat), scoor, types, nat, delta)
               ! Point Group
               csym%pointgroup_symbol = ' '
               tra_mat = 0
               ierr = spg_get_pointgroup(csym%pointgroup_symbol, tra_mat, &
                                         csym%rotations, csym%n_operations)

               CALL strip_control_codes(csym%international_symbol)
               CALL strip_control_codes(csym%schoenflies)
               CALL strip_control_codes(csym%pointgroup_symbol)
            END IF
         END IF
      END IF
      csym%symlib = spglib

      CALL timestop(handle)

   END SUBROUTINE crys_sym_gen

! **************************************************************************************************
!> \brief ...
!> \param csym ...
!> \param nk ...
!> \param symm ...
!> \param shift ...
!> \param full_grid ...
!> \param gamma_centered ...
!> \param inversion_symmetry_only ...
!> \param use_spglib_reduction ...
!> \param use_spglib_backend ...
!> \param integration_grids Active uniform integration grids and reciprocal cutoff shapes.
!> \param angular_rotations Point group defining the atom-centered angular rule.
!> \param cartesian_half_turns Restrict spatial operations to the Cartesian proper half-turn group.
!> \param proper_rotations_only Exclude determinant-negative spatial operations.
! **************************************************************************************************
   SUBROUTINE kpoint_gen(csym, nk, symm, shift, full_grid, gamma_centered, &
                         inversion_symmetry_only, use_spglib_reduction, use_spglib_backend, &
                         integration_grids, angular_rotations, cartesian_half_turns, proper_rotations_only)
      TYPE(csym_type)                                    :: csym
      INTEGER, INTENT(IN)                                :: nk(3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: symm
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: shift(3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: full_grid, gamma_centered, &
                                                            inversion_symmetry_only, &
                                                            use_spglib_reduction, &
                                                            use_spglib_backend
      TYPE(crys_sym_grid_type), INTENT(IN), OPTIONAL     :: integration_grids(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: angular_rotations(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: cartesian_half_turns, &
                                                            proper_rotations_only

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'kpoint_gen'

      INTEGER                                            :: handle, i, ik, j, nkp, nkpts
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kpop, rep_to_red
      LOGICAL                                            :: fullmesh, gamma_mesh, inversion_only, &
                                                            spglib_backend, spglib_reduction
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wkp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: xkp

      CALL timeset(routineN, handle)

      IF (PRESENT(shift)) THEN
         csym%wvk0 = shift
      ELSE
         csym%wvk0 = 0.0_dp
      END IF

      csym%istriz = -1
      IF (PRESENT(symm)) THEN
         IF (symm) csym%istriz = 1
      END IF

      IF (PRESENT(full_grid)) THEN
         fullmesh = full_grid
      ELSE
         fullmesh = .FALSE.
      END IF
      csym%fullgrid = fullmesh

      IF (PRESENT(gamma_centered)) THEN
         gamma_mesh = gamma_centered
      ELSE
         gamma_mesh = .FALSE.
      END IF

      IF (PRESENT(inversion_symmetry_only)) THEN
         inversion_only = inversion_symmetry_only
      ELSE
         inversion_only = .FALSE.
      END IF
      csym%inversion_only = inversion_only
      csym%cartesian_half_turns = .FALSE.
      IF (PRESENT(cartesian_half_turns)) csym%cartesian_half_turns = cartesian_half_turns
      csym%proper_rotations_only = .FALSE.
      IF (PRESENT(proper_rotations_only)) csym%proper_rotations_only = proper_rotations_only
      IF (ALLOCATED(csym%integration_grids)) DEALLOCATE (csym%integration_grids)
      IF (PRESENT(integration_grids)) ALLOCATE (csym%integration_grids, SOURCE=integration_grids)
      IF (ALLOCATED(csym%angular_rotations)) DEALLOCATE (csym%angular_rotations)
      IF (PRESENT(angular_rotations)) THEN
         CPASSERT(PRESENT(integration_grids))
         ALLOCATE (csym%angular_rotations, SOURCE=angular_rotations)
      END IF

      IF (PRESENT(use_spglib_reduction)) THEN
         spglib_reduction = use_spglib_reduction
      ELSE
         spglib_reduction = .FALSE.
      END IF
      csym%spglib_reduction = spglib_reduction

      IF (PRESENT(use_spglib_backend)) THEN
         spglib_backend = use_spglib_backend
      ELSE
         spglib_backend = .FALSE.
      END IF
      csym%spglib_backend = spglib_backend

      IF (spglib_backend .AND. .NOT. spglib_reduction) THEN
         CALL cp_abort(__LOCATION__, &
                       "SYMMETRY_BACKEND SPGLIB requires SYMMETRY_REDUCTION_METHOD SPGLIB")
      END IF
      IF (csym%istriz == 1 .AND. .NOT. fullmesh .AND. .NOT. inversion_only .AND. &
          (spglib_backend .OR. spglib_reduction) .AND. .NOT. csym%symlib) THEN
         CALL cp_abort(__LOCATION__, &
                       "SPGLIB k-point symmetry was requested, but SPGLIB is not available")
      END IF

      csym%nkpoint = 0
      csym%mesh(1:3) = nk(1:3)
      IF (ALLOCATED(csym%mesh_op)) DEALLOCATE (csym%mesh_op)
      csym%nrtot = 0
      IF (ALLOCATED(csym%rt)) DEALLOCATE (csym%rt)
      IF (ALLOCATED(csym%vt)) DEALLOCATE (csym%vt)
      IF (ALLOCATED(csym%ibrot)) DEALLOCATE (csym%ibrot)
      IF (ALLOCATED(csym%f0)) DEALLOCATE (csym%f0)
      ALLOCATE (csym%rt(3, 3, 0), csym%vt(3, 0), csym%ibrot(0), csym%f0(csym%nat, 0))

      nkpts = nk(1)*nk(2)*nk(3)
      ALLOCATE (xkp(3, nkpts), wkp(nkpts), kpop(nkpts))
      ! kp: link
      ALLOCATE (csym%kplink(2, nkpts))
      csym%kplink = 0
      kpop = 0

      ! go through all the options
      IF (csym%symlib) THEN
         ! symmetry library is available
         IF (fullmesh) THEN
            ! full mesh requested
            CALL full_grid_gen(nk, xkp, wkp, shift, gamma_centered=gamma_mesh)
            IF (csym%istriz == 1) THEN
               ! use inversion symmetry
               CALL inversion_symm(xkp, wkp, csym%kplink(1, :), nk)
            ELSE
               ! full kpoint mesh is used
            END IF
         ELSE IF (csym%istriz /= 1 .OR. inversion_only) THEN
            ! use inversion symmetry
            CALL full_grid_gen(nk, xkp, wkp, shift, gamma_centered=gamma_mesh)
            CALL inversion_symm(xkp, wkp, csym%kplink(1, :), nk)
         ELSE
            ! use symmetry library to reduce k-points
            CALL full_grid_gen(nk, xkp, wkp, shift, gamma_centered=gamma_mesh)
            IF (spglib_backend) THEN
               CALL kp_symmetry_spglib(csym, xkp, wkp, kpop)
            ELSE
               CALL kp_symmetry(csym, xkp, wkp, kpop, use_spglib_reduction=spglib_reduction)
            END IF

         END IF
      ELSE
         ! no symmetry library is available
         CALL full_grid_gen(nk, xkp, wkp, shift, gamma_centered=gamma_mesh)
         IF (csym%istriz == 1 .AND. .NOT. fullmesh .AND. .NOT. inversion_only) THEN
            ! fall back to the K290 atom mapping when SPGLIB is not linked
            CALL kp_symmetry(csym, xkp, wkp, kpop, use_spglib_reduction=.FALSE.)
         ELSE IF (csym%istriz /= 1 .AND. fullmesh) THEN
            ! full kpoint mesh is used
            DO i = 1, nkpts
               csym%kplink(1, i) = i
            END DO
         ELSE
            ! use inversion symmetry
            CALL inversion_symm(xkp, wkp, csym%kplink(1, :), nk)
         END IF
      END IF
      ! count kpoints
      nkp = 0
      DO i = 1, nkpts
         IF (wkp(i) > 0.0_dp) nkp = nkp + 1
      END DO

      ! store reduced kpoint set
      csym%nkpoint = nkp
      ALLOCATE (csym%xkpoint(3, nkp), csym%wkpoint(nkp))
      ALLOCATE (rep_to_red(nkpts))
      rep_to_red(:) = 0
      j = 0
      DO ik = 1, nkpts
         IF (wkp(ik) > 0.0_dp) THEN
            j = j + 1
            csym%wkpoint(j) = wkp(ik)
            csym%xkpoint(1:3, j) = xkp(1:3, ik)
            rep_to_red(ik) = j
         END IF
      END DO
      CPASSERT(j == nkp)

      ! kp: mesh
      ALLOCATE (csym%kpmesh(3, nkpts))
      csym%kpmesh(1:3, 1:nkpts) = xkp(1:3, 1:nkpts)

      ! kp: link
      DO ik = 1, nkpts
         i = csym%kplink(1, ik)
         CPASSERT(i > 0 .AND. i <= nkpts)
         csym%kplink(2, ik) = rep_to_red(i)
         CPASSERT(csym%kplink(2, ik) > 0)
      END DO
      DEALLOCATE (rep_to_red)

      ! kp: operations
      ALLOCATE (csym%kpop(nkpts))
      IF (csym%nrtot > 0 .AND. csym%istriz == 1 .AND. .NOT. fullmesh .AND. &
          .NOT. inversion_only) THEN
         ! atomic symmetry operations possible
         csym%kpop(1:nkpts) = kpop(1:nkpts)
         DO ik = 1, nkpts
            CPASSERT(csym%kpop(ik) /= 0)
         END DO
      ELSE
         ! only time reversal symmetry
         DO ik = 1, nkpts
            IF (wkp(ik) > 0.0_dp) THEN
               csym%kpop(ik) = 1
            ELSE
               csym%kpop(ik) = 2
            END IF
         END DO
      END IF

      DEALLOCATE (xkp, wkp, kpop)

      CALL timestop(handle)

   END SUBROUTINE kpoint_gen

! **************************************************************************************************
!> \brief Reduce an explicitly supplied GENERAL k-point set.
!> \param csym ...
!> \param xkp_in explicit k-point coordinates in reciprocal lattice coordinates
!> \param wkp_in explicit k-point weights
!> \param symm ...
!> \param full_grid ...
!> \param inversion_symmetry_only ...
!> \param use_spglib_reduction ...
!> \param use_spglib_backend ...
!> \param integration_grids Active uniform integration grids and reciprocal cutoff shapes.
!> \param angular_rotations Point group defining the atom-centered angular rule.
!> \param cartesian_half_turns Restrict spatial operations to the Cartesian proper half-turn group.
!> \param proper_rotations_only Exclude determinant-negative spatial operations.
! **************************************************************************************************
   SUBROUTINE kpoint_gen_general(csym, xkp_in, wkp_in, symm, full_grid, &
                                 inversion_symmetry_only, use_spglib_reduction, use_spglib_backend, &
                                 integration_grids, angular_rotations, cartesian_half_turns, proper_rotations_only)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp_in
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: wkp_in
      LOGICAL, INTENT(IN), OPTIONAL                      :: symm, full_grid, &
                                                            inversion_symmetry_only, &
                                                            use_spglib_reduction, &
                                                            use_spglib_backend
      TYPE(crys_sym_grid_type), INTENT(IN), OPTIONAL     :: integration_grids(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: angular_rotations(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: cartesian_half_turns, &
                                                            proper_rotations_only

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_gen_general'

      INTEGER                                            :: handle, i, nfull
      LOGICAL                                            :: atomic_symmetry, fullmesh, &
                                                            inversion_only, spglib_backend, &
                                                            spglib_reduction
      REAL(KIND=dp)                                      :: weight_eps

      CALL timeset(routineN, handle)

      nfull = SIZE(wkp_in)
      CPASSERT(SIZE(xkp_in, 1) == 3)
      CPASSERT(SIZE(xkp_in, 2) == nfull)

      atomic_symmetry = .FALSE.
      IF (PRESENT(symm)) atomic_symmetry = symm
      csym%istriz = -1
      IF (atomic_symmetry) csym%istriz = 1
      fullmesh = .FALSE.
      IF (PRESENT(full_grid)) fullmesh = full_grid
      inversion_only = .FALSE.
      IF (PRESENT(inversion_symmetry_only)) inversion_only = inversion_symmetry_only
      spglib_reduction = .FALSE.
      IF (PRESENT(use_spglib_reduction)) spglib_reduction = use_spglib_reduction
      spglib_backend = .FALSE.
      IF (PRESENT(use_spglib_backend)) spglib_backend = use_spglib_backend

      csym%fullgrid = fullmesh
      csym%inversion_only = inversion_only
      csym%cartesian_half_turns = .FALSE.
      IF (PRESENT(cartesian_half_turns)) csym%cartesian_half_turns = cartesian_half_turns
      csym%proper_rotations_only = .FALSE.
      IF (PRESENT(proper_rotations_only)) csym%proper_rotations_only = proper_rotations_only
      IF (ALLOCATED(csym%integration_grids)) DEALLOCATE (csym%integration_grids)
      IF (PRESENT(integration_grids)) ALLOCATE (csym%integration_grids, SOURCE=integration_grids)
      IF (ALLOCATED(csym%angular_rotations)) DEALLOCATE (csym%angular_rotations)
      IF (PRESENT(angular_rotations)) THEN
         CPASSERT(PRESENT(integration_grids))
         ALLOCATE (csym%angular_rotations, SOURCE=angular_rotations)
      END IF
      csym%spglib_reduction = spglib_reduction
      csym%spglib_backend = spglib_backend
      csym%nkpoint = 0
      csym%mesh(1:3) = 0
      IF (ALLOCATED(csym%mesh_op)) DEALLOCATE (csym%mesh_op)
      csym%nrtot = 0
      IF (ALLOCATED(csym%rt)) DEALLOCATE (csym%rt)
      IF (ALLOCATED(csym%vt)) DEALLOCATE (csym%vt)
      IF (ALLOCATED(csym%ibrot)) DEALLOCATE (csym%ibrot)
      IF (ALLOCATED(csym%f0)) DEALLOCATE (csym%f0)
      ALLOCATE (csym%rt(3, 3, 0), csym%vt(3, 0), csym%ibrot(0), csym%f0(csym%nat, 0))
      IF (ALLOCATED(csym%xkpoint)) DEALLOCATE (csym%xkpoint)
      IF (ALLOCATED(csym%wkpoint)) DEALLOCATE (csym%wkpoint)
      IF (ALLOCATED(csym%kpmesh)) DEALLOCATE (csym%kpmesh)
      IF (ALLOCATED(csym%kplink)) DEALLOCATE (csym%kplink)
      IF (ALLOCATED(csym%kpop)) DEALLOCATE (csym%kpop)

      ALLOCATE (csym%kpmesh(3, nfull), csym%kplink(2, nfull), csym%kpop(nfull))
      csym%kpmesh(1:3, 1:nfull) = xkp_in(1:3, 1:nfull)
      csym%kplink = 0
      csym%kpop = 1

      IF (.NOT. atomic_symmetry .OR. fullmesh) THEN
         csym%nkpoint = nfull
         ALLOCATE (csym%xkpoint(3, nfull), csym%wkpoint(nfull))
         csym%xkpoint(1:3, 1:nfull) = xkp_in(1:3, 1:nfull)
         csym%wkpoint(1:nfull) = wkp_in(1:nfull)
         DO i = 1, nfull
            csym%kplink(1:2, i) = i
         END DO
      ELSE IF (inversion_only) THEN
         CALL reduce_general_inversion(csym, xkp_in, wkp_in)
      ELSE
         weight_eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
         IF (ANY(ABS(wkp_in(1:nfull) - wkp_in(1)) > weight_eps)) THEN
            CALL cp_abort(__LOCATION__, &
                          "KPOINTS%SYMMETRY with SCHEME GENERAL requires equal explicit weights.")
         END IF
         IF (spglib_backend) THEN
            IF (.NOT. csym%symlib) THEN
               CALL cp_abort(__LOCATION__, &
                             "SCHEME GENERAL with SYMMETRY_BACKEND SPGLIB requires SPGLIB.")
            END IF
            CALL reduce_general_spglib(csym, xkp_in)
         ELSE IF (spglib_reduction) THEN
            IF (.NOT. csym%symlib) THEN
               CALL cp_abort(__LOCATION__, &
                             "SCHEME GENERAL with SYMMETRY_REDUCTION_METHOD SPGLIB requires SPGLIB.")
            END IF
            CALL setup_k290_operations(csym)
            CALL reduce_general_spglib_k290(csym, xkp_in)
         ELSE
            CALL setup_k290_operations(csym)
            CALL reduce_general_k290(csym, xkp_in)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE kpoint_gen_general

! **************************************************************************************************
!> \brief ...
!> \param csym ...
!> \param xkp ...
!> \param wkp ...
!> \param kpop ...
!> \param use_spglib_reduction ...
! **************************************************************************************************
   SUBROUTINE kp_symmetry(csym, xkp, wkp, kpop, use_spglib_reduction)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :)                     :: xkp
      REAL(KIND=dp), DIMENSION(:)                        :: wkp
      INTEGER, DIMENSION(:)                              :: kpop
      LOGICAL, INTENT(IN), OPTIONAL                      :: use_spglib_reduction

      INTEGER                                            :: i, nc, noperations, nrot
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: srot
      INTEGER, DIMENSION(48)                             :: ib
      LOGICAL                                            :: spglib_reduction
      REAL(KIND=dp)                                      :: alat
      REAL(KIND=dp), DIMENSION(3)                        :: a1, a2, a3, b1, b2, b3
      REAL(KIND=dp), DIMENSION(3, 3, 48)                 :: r

      IF (PRESENT(use_spglib_reduction)) THEN
         spglib_reduction = use_spglib_reduction
      ELSE
         spglib_reduction = .FALSE.
      END IF

      CALL detect_k290_symmetry(csym, a1, a2, a3, b1, b2, b3, alat, nc, ib, r)
      IF (spglib_reduction) CALL cite_reference(Togo2018)

      ! Compare K290 coverage with the selected spatial subgroup, retaining the existing fallback.
      noperations = csym%n_operations
      IF (csym%proper_rotations_only) THEN
         noperations = 0
         DO i = 1, csym%n_operations
            IF (det_3x3(REAL(csym%rotations(:, :, i), dp)) > 0.0_dp) noperations = noperations + 1
         END DO
      END IF
      IF (noperations > nc .AND. .NOT. spglib_reduction .AND. .NOT. csym%cartesian_half_turns) THEN
         ALLOCATE (srot(3, 3, csym%n_operations))
         CALL setup_spglib_operations(csym, srot, nrot)
         CALL reduce_spglib_kpoint_mesh(csym, xkp, wkp, kpop, srot, nrot)
         DEALLOCATE (srot)
      ELSE IF (spglib_reduction) THEN
         ALLOCATE (srot(3, 3, csym%n_operations))
         CALL setup_spglib_reduction_rotations(csym, srot, nrot)
         CALL reduce_spglib_kpoint_mesh_k290(csym, xkp, wkp, kpop, srot, nrot, &
                                             a1, a2, a3, b1, b2, b3, alat)
         DEALLOCATE (srot)
      ELSE
         CALL reduce_kpoint_mesh(csym, xkp, wkp, kpop, nc, ib, r, a1, a2, a3, b1, b2, b3, alat)
      END IF

   END SUBROUTINE kp_symmetry

! **************************************************************************************************
!> \brief Reduce a CP2K Monkhorst-Pack mesh using SPGLIB symmetry operations
!> \param csym ...
!> \param xkp ...
!> \param wkp ...
!> \param kpop ...
! **************************************************************************************************
   SUBROUTINE kp_symmetry_spglib(csym, xkp, wkp, kpop)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :)                     :: xkp
      REAL(KIND=dp), DIMENSION(:)                        :: wkp
      INTEGER, DIMENSION(:)                              :: kpop

      INTEGER                                            :: iou, nrot
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: srot

      iou = csym%punit
      IF (iou > 0) THEN
         WRITE (iou, '(/,(T2,A79))') &
            "*******************************************************************************", &
            "**                     Special K-Point Generation by SPGLIB                 **", &
            "*******************************************************************************"
      END IF
      CALL cite_reference(Togo2018)

      ALLOCATE (srot(3, 3, csym%n_operations))
      CALL setup_spglib_operations(csym, srot, nrot)
      CALL reduce_spglib_kpoint_mesh(csym, xkp, wkp, kpop, srot, nrot)
      DEALLOCATE (srot)

      IF (iou > 0) THEN
         WRITE (iou, '((T2,A79))') &
            "*******************************************************************************", &
            "**                              Finished SPGLIB                             **", &
            "*******************************************************************************"
      END IF

   END SUBROUTINE kp_symmetry_spglib

! **************************************************************************************************
!> \brief Store K290 atomic symmetry operations.
!> \param csym ...
! **************************************************************************************************
   SUBROUTINE setup_k290_operations(csym)
      TYPE(csym_type)                                    :: csym

      INTEGER                                            :: nc
      INTEGER, DIMENSION(48)                             :: ib
      REAL(KIND=dp)                                      :: alat
      REAL(KIND=dp), DIMENSION(3)                        :: a1, a2, a3, b1, b2, b3
      REAL(KIND=dp), DIMENSION(3, 3, 48)                 :: r

      CALL detect_k290_symmetry(csym, a1, a2, a3, b1, b2, b3, alat, nc, ib, r)

   END SUBROUTINE setup_k290_operations

! **************************************************************************************************
!> \brief Detect and store atomic symmetry operations with the K290/Worlton routines.
!> \param csym crystal symmetry data
!> \param a1 first lattice vector
!> \param a2 second lattice vector
!> \param a3 third lattice vector
!> \param b1 first reciprocal lattice vector
!> \param b2 second reciprocal lattice vector
!> \param b3 third reciprocal lattice vector
!> \param alat lattice scaling used by K290
!> \param nc number of detected operations
!> \param ib indices of the detected rotations
!> \param r K290 rotation matrices
! **************************************************************************************************
   SUBROUTINE detect_k290_symmetry(csym, a1, a2, a3, b1, b2, b3, alat, nc, ib, r)
      TYPE(csym_type), INTENT(INOUT)                     :: csym
      REAL(KIND=dp), DIMENSION(3), INTENT(OUT)           :: a1, a2, a3, b1, b2, b3
      REAL(KIND=dp), INTENT(OUT)                         :: alat
      INTEGER, INTENT(OUT)                               :: nc
      INTEGER, DIMENSION(48), INTENT(OUT)                :: ib
      REAL(KIND=dp), DIMENSION(3, 3, 48), INTENT(OUT)    :: r

      INTEGER                                            :: i, ihc, ihg, indpg, iou, isy, li, nat, &
                                                            ntvec
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: isc, retained, selected_ibrot, ty
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: f0, selected_f0
      LOGICAL                                            :: grid_valid, retained_mask(48)
      REAL(dp)                                           :: h_inv(3, 3), rfrac(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: selected_rt(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: rx, selected_vt, tvec, xkapa
      REAL(KIND=dp), DIMENSION(3)                        :: origin
      REAL(KIND=dp), DIMENSION(3, 48)                    :: vt

      iou = csym%punit
      nat = csym%nat
      CALL setup_k290_lattice(csym, a1, a2, a3, b1, b2, b3, alat)

      ALLOCATE (xkapa(3, nat), rx(3, nat), tvec(3, nat), ty(nat), isc(nat), f0(49, nat))
      ty(1:nat) = csym%atype(1:nat)
      DO i = 1, nat
         xkapa(1:3, i) = MATMUL(csym%hmat, csym%scoord(1:3, i))
      END DO

      IF (iou > 0) THEN
         WRITE (iou, '(/,(T2,A79))') &
            "*******************************************************************************", &
            "**                     Crystal Symmetry Analysis by K290                    **", &
            "*******************************************************************************"
      END IF
      CALL cite_reference(Worlton1972)

      CALL GROUP1s(iou, a1, a2, a3, nat, ty, xkapa, b1, b2, b3, &
                   ihg, ihc, isy, li, nc, indpg, ib, ntvec, &
                   vt, f0, r, tvec, origin, rx, isc, csym%delta)

      IF (iou > 0) THEN
         WRITE (iou, '((T2,A79))') &
            "*******************************************************************************", &
            "**                              Finished K290                                **", &
            "*******************************************************************************"
      END IF

      csym%nrtot = nc
      IF (ALLOCATED(csym%rt)) DEALLOCATE (csym%rt)
      IF (ALLOCATED(csym%vt)) DEALLOCATE (csym%vt)
      IF (ALLOCATED(csym%ibrot)) DEALLOCATE (csym%ibrot)
      IF (ALLOCATED(csym%f0)) DEALLOCATE (csym%f0)
      ALLOCATE (csym%rt(3, 3, nc), csym%vt(3, nc), csym%ibrot(nc), csym%f0(nat, nc))
      csym%vt(1:3, 1:nc) = vt(1:3, 1:nc)
      DO i = 1, nc
         csym%rt(1:3, 1:3, i) = r(1:3, 1:3, ib(i))
         csym%f0(1:nat, i) = f0(i, 1:nat)
      END DO
      csym%ibrot(1:nc) = ib(1:nc)

      IF (csym%cartesian_half_turns .OR. csym%proper_rotations_only .OR. ALLOCATED(csym%integration_grids)) THEN
         retained_mask = .TRUE.
         h_inv = inv_3x3(csym%hmat)
         DO i = 1, nc
            IF (csym%cartesian_half_turns) retained_mask(i) = crys_sym_cartesian_halfturn(csym%rt(:, :, i))
            IF (csym%proper_rotations_only) retained_mask(i) = retained_mask(i) .AND. det_3x3(csym%rt(:, :, i)) > 0.0_dp
            IF (ALLOCATED(csym%integration_grids)) THEN
               rfrac = MATMUL(h_inv, MATMUL(csym%rt(:, :, i), csym%hmat))
               CALL refine_grid_operation(csym, rfrac, csym%vt(:, i), csym%f0(:, i), grid_valid)
               retained_mask(i) = retained_mask(i) .AND. grid_valid
            END IF
         END DO
         ALLOCATE (retained, SOURCE=PACK([(i, i=1, nc)], retained_mask(:nc)))
         CPASSERT(SIZE(retained) > 0)
         ALLOCATE (selected_rt(3, 3, SIZE(retained)), selected_vt(3, SIZE(retained)))
         ALLOCATE (selected_f0(nat, SIZE(retained)), selected_ibrot(SIZE(retained)))
         selected_rt(:, :, :) = csym%rt(:, :, retained)
         selected_vt(:, :) = csym%vt(:, retained)
         selected_f0(:, :) = csym%f0(:, retained)
         selected_ibrot(:) = csym%ibrot(retained)
         CALL MOVE_ALLOC(selected_rt, csym%rt)
         CALL MOVE_ALLOC(selected_vt, csym%vt)
         CALL MOVE_ALLOC(selected_f0, csym%f0)
         CALL MOVE_ALLOC(selected_ibrot, csym%ibrot)
         nc = SIZE(retained)
         csym%nrtot = nc
         ib(:nc) = csym%ibrot
      END IF

      DEALLOCATE (xkapa, rx, tvec, ty, isc, f0)

   END SUBROUTINE detect_k290_symmetry

! **************************************************************************************************
!> \brief Return K290 lattice vectors and reciprocal vectors.
!> \param csym ...
!> \param a1 first lattice vector
!> \param a2 second lattice vector
!> \param a3 third lattice vector
!> \param b1 first reciprocal lattice vector
!> \param b2 second reciprocal lattice vector
!> \param b3 third reciprocal lattice vector
!> \param alat lattice scaling used by K290
! **************************************************************************************************
   SUBROUTINE setup_k290_lattice(csym, a1, a2, a3, b1, b2, b3, alat)
      TYPE(csym_type), INTENT(IN)                        :: csym
      REAL(KIND=dp), DIMENSION(3), INTENT(OUT)           :: a1, a2, a3, b1, b2, b3
      REAL(KIND=dp), INTENT(OUT)                         :: alat

      REAL(KIND=dp)                                      :: volum

      a1(1:3) = csym%hmat(1:3, 1)
      a2(1:3) = csym%hmat(1:3, 2)
      a3(1:3) = csym%hmat(1:3, 3)
      alat = SQRT(SUM(a1**2))
      volum = a1(1)*a2(2)*a3(3) + a2(1)*a3(2)*a1(3) + &
              a3(1)*a1(2)*a2(3) - a1(3)*a2(2)*a3(1) - &
              a2(3)*a3(2)*a1(1) - a3(3)*a1(2)*a2(1)
      volum = ABS(volum)
      b1(1) = (a2(2)*a3(3) - a2(3)*a3(2))/volum
      b1(2) = (a2(3)*a3(1) - a2(1)*a3(3))/volum
      b1(3) = (a2(1)*a3(2) - a2(2)*a3(1))/volum
      b2(1) = (a3(2)*a1(3) - a3(3)*a1(2))/volum
      b2(2) = (a3(3)*a1(1) - a3(1)*a1(3))/volum
      b2(3) = (a3(1)*a1(2) - a3(2)*a1(1))/volum
      b3(1) = (a1(2)*a2(3) - a1(3)*a2(2))/volum
      b3(2) = (a1(3)*a2(1) - a1(1)*a2(3))/volum
      b3(3) = (a1(1)*a2(2) - a1(2)*a2(1))/volum

   END SUBROUTINE setup_k290_lattice

! **************************************************************************************************
!> \brief Store usable SPGLIB space-group operations for k-point symmetry
!> \param csym ...
!> \param srot integer rotations in fractional coordinates
!> \param nrot number of stored rotations
! **************************************************************************************************
   SUBROUTINE setup_spglib_operations(csym, srot, nrot)
      TYPE(csym_type)                                    :: csym
      INTEGER, DIMENSION(:, :, :), INTENT(OUT)           :: srot
      INTEGER, INTENT(OUT)                               :: nrot

      INTEGER                                            :: iop, jop, pass
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: perm
      INTEGER, DIMENSION(3, 3)                           :: eye, frot, irot
      LOGICAL                                            :: duplicate, identity, valid, &
                                                            zero_translation
      REAL(dp)                                           :: translation(3)
      REAL(KIND=dp)                                      :: eps
      REAL(KIND=dp), DIMENSION(3, 3)                     :: h_inv, rfrac

      CPASSERT(csym%symlib)

      srot = 0
      csym%nrtot = 0
      IF (ALLOCATED(csym%rt)) DEALLOCATE (csym%rt)
      IF (ALLOCATED(csym%vt)) DEALLOCATE (csym%vt)
      IF (ALLOCATED(csym%ibrot)) DEALLOCATE (csym%ibrot)
      IF (ALLOCATED(csym%f0)) DEALLOCATE (csym%f0)
      ALLOCATE (csym%rt(3, 3, csym%n_operations), csym%vt(3, csym%n_operations))
      ALLOCATE (csym%ibrot(csym%n_operations), csym%f0(csym%nat, csym%n_operations))
      csym%rt = 0.0_dp
      csym%vt = 0.0_dp
      csym%ibrot = 0
      csym%f0 = 0

      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      h_inv = inv_3x3(csym%hmat)
      ALLOCATE (perm(csym%nat))

      eye = 0
      eye(1, 1) = 1
      eye(2, 2) = 1
      eye(3, 3) = 1

      nrot = 0
      ! Operation 1 is used as the untransformed representative k-point.
      ! Prefer integer translations before fractional alternatives with the same rotation.
      DO pass = 1, 4
         DO iop = 1, csym%n_operations
            irot(1:3, 1:3) = csym%rotations(1:3, 1:3, iop)
            frot(1:3, 1:3) = TRANSPOSE(irot(1:3, 1:3))
            translation = csym%translations(:, iop)
            CALL spglib_atom_permutation(csym, frot, translation, perm, valid)
            IF (.NOT. valid) CYCLE
            IF (ALLOCATED(csym%integration_grids)) THEN
               CALL refine_grid_operation(csym, REAL(frot, dp), translation, perm, valid)
               IF (.NOT. valid) CYCLE
            END IF
            IF (csym%cartesian_half_turns) THEN
               IF (.NOT. crys_sym_cartesian_halfturn(MATMUL(csym%hmat, MATMUL(REAL(frot, dp), h_inv)))) CYCLE
            END IF
            IF (csym%proper_rotations_only) THEN
               IF (det_3x3(REAL(frot, dp)) < 0.0_dp) CYCLE
            END IF
            identity = ALL(frot == eye)
            zero_translation = ALL(ABS(csym%translations(1:3, iop) - &
                                       ANINT(csym%translations(1:3, iop))) <= eps)
            IF (pass == 1 .AND. (.NOT. identity .OR. .NOT. zero_translation)) CYCLE
            IF (pass == 2 .AND. (identity .OR. .NOT. zero_translation)) CYCLE
            IF (pass == 3 .AND. (.NOT. identity .OR. zero_translation)) CYCLE
            IF (pass == 4 .AND. (identity .OR. zero_translation)) CYCLE

            duplicate = .FALSE.
            DO jop = 1, nrot
               IF (ALL(frot == srot(:, :, jop))) THEN
                  duplicate = .TRUE.
                  EXIT
               END IF
            END DO
            IF (duplicate) CYCLE

            nrot = nrot + 1

            srot(1:3, 1:3, nrot) = frot(1:3, 1:3)
            rfrac(1:3, 1:3) = REAL(frot(1:3, 1:3), KIND=dp)
            csym%rt(1:3, 1:3, nrot) = MATMUL(csym%hmat, MATMUL(rfrac, h_inv))
            csym%vt(1:3, nrot) = translation
            csym%ibrot(nrot) = nrot
            csym%f0(1:csym%nat, nrot) = perm(1:csym%nat)
         END DO
      END DO

      DEALLOCATE (perm)
      csym%nrtot = nrot
      IF (nrot == 0) CALL cp_abort(__LOCATION__, "SPGLIB did not return usable symmetry operations")

   END SUBROUTINE setup_spglib_operations

! **************************************************************************************************
!> \brief Store unique SPGLIB rotations for K290-backend diagnostic reduction
!> \param csym ...
!> \param srot integer rotations in fractional coordinates
!> \param nrot number of stored rotations
! **************************************************************************************************
   SUBROUTINE setup_spglib_reduction_rotations(csym, srot, nrot)
      TYPE(csym_type)                                    :: csym
      INTEGER, DIMENSION(:, :, :), INTENT(OUT)           :: srot
      INTEGER, INTENT(OUT)                               :: nrot

      INTEGER                                            :: iop, jop, pass
      INTEGER, ALLOCATABLE                               :: perm(:)
      INTEGER, DIMENSION(3, 3)                           :: eye, frot, irot
      LOGICAL                                            :: duplicate, identity, valid
      REAL(dp)                                           :: h_inv(3, 3), translation(3)

      CPASSERT(csym%symlib)

      h_inv = inv_3x3(csym%hmat)
      srot = 0
      eye = 0
      eye(1, 1) = 1
      eye(2, 2) = 1
      eye(3, 3) = 1

      nrot = 0
      IF (ALLOCATED(csym%integration_grids)) ALLOCATE (perm(csym%nat))
      ! Keep the identity first, matching the representative k-point operation.
      DO pass = 1, 2
         DO iop = 1, csym%n_operations
            irot(1:3, 1:3) = csym%rotations(1:3, 1:3, iop)
            frot(1:3, 1:3) = TRANSPOSE(irot(1:3, 1:3))
            IF (ALLOCATED(csym%integration_grids)) THEN
               translation = csym%translations(:, iop)
               CALL spglib_atom_permutation(csym, frot, translation, perm, valid)
               IF (.NOT. valid) CYCLE
               CALL refine_grid_operation(csym, REAL(frot, dp), translation, perm, valid)
               IF (.NOT. valid) CYCLE
            END IF
            IF (csym%cartesian_half_turns) THEN
               IF (.NOT. crys_sym_cartesian_halfturn(MATMUL(csym%hmat, MATMUL(REAL(frot, dp), h_inv)))) CYCLE
            END IF
            IF (csym%proper_rotations_only) THEN
               IF (det_3x3(REAL(frot, dp)) < 0.0_dp) CYCLE
            END IF
            identity = ALL(frot == eye)
            IF (pass == 1 .AND. .NOT. identity) CYCLE
            IF (pass == 2 .AND. identity) CYCLE

            duplicate = .FALSE.
            DO jop = 1, nrot
               IF (ALL(frot == srot(:, :, jop))) THEN
                  duplicate = .TRUE.
                  EXIT
               END IF
            END DO
            IF (duplicate) CYCLE

            nrot = nrot + 1
            srot(1:3, 1:3, nrot) = frot(1:3, 1:3)
         END DO
      END DO

      IF (nrot == 0) CALL cp_abort(__LOCATION__, "SPGLIB did not return usable symmetry rotations")

   END SUBROUTINE setup_spglib_reduction_rotations

! **************************************************************************************************
!> \brief Determine the atom permutation generated by a SPGLIB space-group operation
!> \param csym ...
!> \param rot integer rotation in fractional coordinates
!> \param trans fractional translation
!> \param perm atom permutation
!> \param valid whether all atoms were mapped
! **************************************************************************************************
   SUBROUTINE spglib_atom_permutation(csym, rot, trans, perm, valid)
      TYPE(csym_type)                                    :: csym
      INTEGER, DIMENSION(3, 3), INTENT(IN)               :: rot
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: trans
      INTEGER, DIMENSION(:), INTENT(OUT)                 :: perm
      LOGICAL, INTENT(OUT)                               :: valid

      INTEGER                                            :: i, j, nat
      LOGICAL                                            :: found
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: used
      REAL(KIND=dp)                                      :: eps
      REAL(KIND=dp), DIMENSION(3)                        :: diff, spos
      REAL(KIND=dp), DIMENSION(3, 3)                     :: rfrac

      nat = csym%nat
      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      rfrac(1:3, 1:3) = REAL(rot(1:3, 1:3), KIND=dp)
      ALLOCATE (used(nat))
      used = .FALSE.
      perm = 0
      valid = .TRUE.

      DO i = 1, nat
         spos(1:3) = MATMUL(rfrac(1:3, 1:3), csym%scoord(1:3, i)) + trans(1:3)
         found = .FALSE.
         DO j = 1, nat
            IF (used(j)) CYCLE
            IF (csym%atype(i) /= csym%atype(j)) CYCLE
            diff(1:3) = spos(1:3) - csym%scoord(1:3, j)
            diff(1:3) = diff(1:3) - ANINT(diff(1:3))
            IF (ALL(ABS(diff(1:3)) < eps)) THEN
               perm(i) = j
               used(j) = .TRUE.
               found = .TRUE.
               EXIT
            END IF
         END DO
         IF (.NOT. found) THEN
            valid = .FALSE.
            EXIT
         END IF
      END DO

      DEALLOCATE (used)

   END SUBROUTINE spglib_atom_permutation

! **************************************************************************************************
!> \brief Reduce a k-point mesh with SPGLIB direct-space operations
!> \param csym ...
!> \param xkp full k-point mesh in reciprocal lattice coordinates
!> \param wkp reduced k-point weights
!> \param kpop symmetry operation mapping the representative k-point to a mesh point
!> \param srot integer rotations in fractional coordinates
!> \param nrot number of stored rotations
! **************************************************************************************************
   SUBROUTINE reduce_spglib_kpoint_mesh(csym, xkp, wkp, kpop, srot, nrot)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp
      REAL(KIND=dp), DIMENSION(:)                        :: wkp
      INTEGER, DIMENSION(:)                              :: kpop
      INTEGER, DIMENSION(:, :, :), INTENT(IN)            :: srot
      INTEGER, INTENT(IN)                                :: nrot

      INTEGER                                            :: i, iop, isign, j, kr, nkpts
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kscore, op_score
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: krot
      REAL(KIND=dp)                                      :: eps
      REAL(KIND=dp), DIMENSION(3)                        :: rr

      CALL prepare_mesh_operations(csym, xkp(:, 1))
      nkpts = SIZE(wkp)
      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      ALLOCATE (kscore(nkpts), op_score(nrot), krot(3, 3, nrot))

      DO iop = 1, nrot
         kr = csym%ibrot(iop)
         krot(1:3, 1:3, iop) = reciprocal_rotation(srot(1:3, 1:3, kr))
         op_score(iop) = spglib_operation_score(csym, iop, srot(1:3, 1:3, kr))
      END DO

      wkp = 0.0_dp
      kpop = 0
      csym%kplink(1, :) = 0
      kscore = HUGE(0)

      DO i = 1, nkpts
         IF (csym%kplink(1, i) /= 0) CYCLE

         csym%kplink(1, i) = i
         wkp(i) = 1.0_dp
         kpop(i) = 1
         kscore(i) = 0

         DO iop = 1, nrot
            DO isign = 1, 2
               IF (.NOT. csym%mesh_op(isign, iop)) CYCLE
               rr(1:3) = MATMUL(REAL(krot(1:3, 1:3, iop), KIND=dp), xkp(1:3, i))
               kr = csym%ibrot(iop)
               IF (isign == 2) THEN
                  rr(1:3) = -rr(1:3)
                  kr = -kr
               END IF

               j = regular_kpoint_index(rr, xkp(1:3, 1), csym%mesh, eps)
               IF (j == 0) CYCLE
               IF (csym%kplink(1, j) == 0) THEN
                  csym%kplink(1, j) = i
                  wkp(i) = wkp(i) + 1.0_dp
                  kpop(j) = kr
                  kscore(j) = op_score(iop)
               ELSE
                  CPASSERT(csym%kplink(1, j) == i)
                  IF (op_score(iop) < kscore(j)) THEN
                     kpop(j) = kr
                     kscore(j) = op_score(iop)
                  END IF
               END IF
            END DO
         END DO
      END DO

      DO i = 1, nkpts
         CPASSERT(csym%kplink(1, i) /= 0)
         CPASSERT(kpop(i) /= 0)
      END DO
      DEALLOCATE (kscore, op_score, krot)

   END SUBROUTINE reduce_spglib_kpoint_mesh

! **************************************************************************************************
!> \brief Reduce an explicit k-point set by inversion/time-reversal.
!> \param csym ...
!> \param xkp_full explicit k-point coordinates
!> \param wkp_full explicit k-point weights
! **************************************************************************************************
   SUBROUTINE reduce_general_inversion(csym, xkp_full, wkp_full)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp_full
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: wkp_full

      INTEGER                                            :: i, j, nfull, nred
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: rep
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: used
      REAL(KIND=dp)                                      :: eps
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wred
      REAL(KIND=dp), DIMENSION(3)                        :: diff

      nfull = SIZE(wkp_full)
      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      ALLOCATE (rep(nfull), used(nfull), wred(nfull))
      used = .FALSE.
      rep = 0
      wred = 0.0_dp
      nred = 0

      DO i = 1, nfull
         IF (used(i)) CYCLE
         nred = nred + 1
         rep(nred) = i
         used(i) = .TRUE.
         csym%kplink(1, i) = i
         csym%kpop(i) = 1
         wred(nred) = wkp_full(i)
         DO j = i + 1, nfull
            IF (used(j)) CYCLE
            diff(1:3) = xkp_full(1:3, j) + xkp_full(1:3, i)
            diff(1:3) = diff(1:3) - ANINT(diff(1:3))
            IF (ALL(ABS(diff(1:3)) < eps)) THEN
               IF (ABS(wkp_full(j) - wkp_full(i)) > eps) THEN
                  CALL cp_abort(__LOCATION__, &
                                "KPOINTS%INVERSION_SYMMETRY_ONLY with SCHEME GENERAL requires "// &
                                "equal weights for inversion-related k-points.")
               END IF
               used(j) = .TRUE.
               csym%kplink(1, j) = i
               csym%kpop(j) = -1
               wred(nred) = wred(nred) + wkp_full(j)
            END IF
         END DO
      END DO

      csym%nkpoint = nred
      ALLOCATE (csym%xkpoint(3, nred), csym%wkpoint(nred))
      DO i = 1, nred
         csym%xkpoint(1:3, i) = xkp_full(1:3, rep(i))
         csym%wkpoint(i) = wred(i)
      END DO
      DO i = 1, nfull
         DO j = 1, nred
            IF (csym%kplink(1, i) == rep(j)) THEN
               csym%kplink(2, i) = j
               EXIT
            END IF
         END DO
      END DO

      DEALLOCATE (rep, used, wred)

   END SUBROUTINE reduce_general_inversion

! **************************************************************************************************
!> \brief Reduce an explicit k-point set with K290 symmetry operations.
!> \param csym ...
!> \param xkp_full explicit k-point coordinates
! **************************************************************************************************
   SUBROUTINE reduce_general_k290(csym, xkp_full)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp_full

      INTEGER                                            :: i, ibsign, iop, j, kr, nfull, nred
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: rep
      LOGICAL                                            :: found
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: used
      REAL(KIND=dp)                                      :: alat, eps
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wred
      REAL(KIND=dp), DIMENSION(3)                        :: a1, a2, a3, b1, b2, b3, diff, rr, wcart

      nfull = SIZE(xkp_full, 2)
      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      CALL setup_k290_lattice(csym, a1, a2, a3, b1, b2, b3, alat)

      ALLOCATE (rep(nfull), used(nfull), wred(nfull))
      used = .FALSE.
      rep = 0
      wred = 0.0_dp
      nred = 0

      DO i = 1, nfull
         IF (used(i)) CYCLE
         nred = nred + 1
         rep(nred) = i
         used(i) = .TRUE.
         csym%kplink(1, i) = i
         csym%kpop(i) = 1
         wred(nred) = 1.0_dp

         DO iop = 1, csym%nrtot
            DO ibsign = 1, 2
               kr = csym%ibrot(iop)
               wcart(1:3) = alat*(xkp_full(1, i)*b1(1:3) + &
                                  xkp_full(2, i)*b2(1:3) + &
                                  xkp_full(3, i)*b3(1:3))
               wcart(1:3) = kp_apply_operation(wcart(1:3), csym%rt(1:3, 1:3, iop))
               IF (ibsign == 2) THEN
                  wcart(1:3) = -wcart(1:3)
                  kr = -kr
               END IF
               rr(1) = DOT_PRODUCT(a1(1:3), wcart(1:3))/alat
               rr(2) = DOT_PRODUCT(a2(1:3), wcart(1:3))/alat
               rr(3) = DOT_PRODUCT(a3(1:3), wcart(1:3))/alat

               found = .FALSE.
               DO j = 1, nfull
                  diff(1:3) = xkp_full(1:3, j) - rr(1:3)
                  diff(1:3) = diff(1:3) - ANINT(diff(1:3))
                  IF (ALL(ABS(diff(1:3)) < eps)) THEN
                     found = .TRUE.
                     IF (.NOT. used(j)) THEN
                        used(j) = .TRUE.
                        csym%kplink(1, j) = i
                        csym%kpop(j) = kr
                        wred(nred) = wred(nred) + 1.0_dp
                     ELSE
                        CPASSERT(csym%kplink(1, j) == i)
                     END IF
                     EXIT
                  END IF
               END DO
               IF (.NOT. found) THEN
                  CALL cp_abort(__LOCATION__, &
                                "KPOINTS%SYMMETRY with SCHEME GENERAL requires the explicit k-point set "// &
                                "to be closed under the K290 symmetry operations.")
               END IF
            END DO
         END DO
      END DO

      CALL store_general_reduction(csym, xkp_full, rep, wred, nred)

      DEALLOCATE (rep, used, wred)

   END SUBROUTINE reduce_general_k290

! **************************************************************************************************
!> \brief Reduce an explicit k-point set with SPGLIB symmetry operations.
!> \param csym ...
!> \param xkp_full explicit k-point coordinates
! **************************************************************************************************
   SUBROUTINE reduce_general_spglib(csym, xkp_full)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp_full

      INTEGER                                            :: i, iop, isign, j, kr, nfull, nred, nrot
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: rep
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: srot
      INTEGER, DIMENSION(3, 3)                           :: krot
      LOGICAL                                            :: found
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: used
      REAL(KIND=dp)                                      :: eps
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wred
      REAL(KIND=dp), DIMENSION(3)                        :: diff, rr

      nfull = SIZE(xkp_full, 2)
      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      ALLOCATE (srot(3, 3, csym%n_operations))
      CALL setup_spglib_operations(csym, srot, nrot)

      ALLOCATE (rep(nfull), used(nfull), wred(nfull))
      used = .FALSE.
      rep = 0
      wred = 0.0_dp
      nred = 0

      DO i = 1, nfull
         IF (used(i)) CYCLE
         nred = nred + 1
         rep(nred) = i
         used(i) = .TRUE.
         csym%kplink(1, i) = i
         csym%kpop(i) = 1
         wred(nred) = 1.0_dp

         DO iop = 1, nrot
            kr = csym%ibrot(iop)
            krot = reciprocal_rotation(srot(:, :, kr))
            DO isign = 1, 2
               rr(1:3) = MATMUL(REAL(krot(1:3, 1:3), KIND=dp), xkp_full(1:3, i))
               IF (isign == 2) THEN
                  rr(1:3) = -rr(1:3)
                  kr = -csym%ibrot(iop)
               ELSE
                  kr = csym%ibrot(iop)
               END IF

               found = .FALSE.
               DO j = 1, nfull
                  diff(1:3) = xkp_full(1:3, j) - rr(1:3)
                  diff(1:3) = diff(1:3) - ANINT(diff(1:3))
                  IF (ALL(ABS(diff(1:3)) < eps)) THEN
                     found = .TRUE.
                     IF (.NOT. used(j)) THEN
                        used(j) = .TRUE.
                        csym%kplink(1, j) = i
                        csym%kpop(j) = kr
                        wred(nred) = wred(nred) + 1.0_dp
                     ELSE
                        CPASSERT(csym%kplink(1, j) == i)
                     END IF
                     EXIT
                  END IF
               END DO
               IF (.NOT. found) THEN
                  CALL cp_abort(__LOCATION__, &
                                "KPOINTS%SYMMETRY with SCHEME GENERAL requires the explicit k-point set "// &
                                "to be closed under the requested symmetry operations.")
               END IF
            END DO
         END DO
      END DO

      CALL store_general_reduction(csym, xkp_full, rep, wred, nred)

      DEALLOCATE (rep, srot, used, wred)

   END SUBROUTINE reduce_general_spglib

! **************************************************************************************************
!> \brief Reduce an explicit k-point set with SPGLIB rotations and K290 operations.
!> \param csym ...
!> \param xkp_full explicit k-point coordinates
! **************************************************************************************************
   SUBROUTINE reduce_general_spglib_k290(csym, xkp_full)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp_full

      INTEGER                                            :: i, iop, isign, j, k290_op, nfull, nred, &
                                                            nrot, nskipped
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: rep
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: srot
      INTEGER, DIMENSION(3, 3)                           :: krot
      LOGICAL                                            :: found, valid
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: used
      REAL(KIND=dp)                                      :: alat, eps
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wred
      REAL(KIND=dp), DIMENSION(3)                        :: a1, a2, a3, b1, b2, b3, diff, rr

      nfull = SIZE(xkp_full, 2)
      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      CALL setup_k290_lattice(csym, a1, a2, a3, b1, b2, b3, alat)
      ALLOCATE (srot(3, 3, csym%n_operations))
      CALL setup_spglib_reduction_rotations(csym, srot, nrot)

      ALLOCATE (rep(nfull), used(nfull), wred(nfull))
      used = .FALSE.
      rep = 0
      wred = 0.0_dp
      nred = 0
      nskipped = 0

      DO i = 1, nfull
         IF (used(i)) CYCLE
         nred = nred + 1
         rep(nred) = i
         used(i) = .TRUE.
         csym%kplink(1, i) = i
         csym%kpop(i) = 1
         wred(nred) = 1.0_dp

         DO iop = 1, nrot
            krot = reciprocal_rotation(srot(:, :, iop))
            DO isign = 1, 2
               rr(1:3) = MATMUL(REAL(krot(1:3, 1:3), KIND=dp), xkp_full(1:3, i))
               IF (isign == 2) rr(1:3) = -rr(1:3)

               found = .FALSE.
               DO j = 1, nfull
                  diff(1:3) = xkp_full(1:3, j) - rr(1:3)
                  diff(1:3) = diff(1:3) - ANINT(diff(1:3))
                  IF (ALL(ABS(diff(1:3)) < eps)) THEN
                     found = .TRUE.
                     CALL find_k290_kpoint_operation(csym, xkp_full(1:3, i), xkp_full(1:3, j), &
                                                     a1, a2, a3, b1, b2, b3, alat, &
                                                     k290_op, valid)
                     IF (.NOT. valid) THEN
                        nskipped = nskipped + 1
                        EXIT
                     END IF
                     IF (.NOT. used(j)) THEN
                        used(j) = .TRUE.
                        csym%kplink(1, j) = i
                        csym%kpop(j) = k290_op
                        wred(nred) = wred(nred) + 1.0_dp
                     ELSE
                        CPASSERT(csym%kplink(1, j) == i)
                     END IF
                     EXIT
                  END IF
               END DO
               IF (.NOT. found) THEN
                  CALL cp_abort(__LOCATION__, &
                                "KPOINTS%SYMMETRY with SCHEME GENERAL requires the explicit k-point set "// &
                                "to be closed under the SPGLIB symmetry operations.")
               END IF
            END DO
         END DO
      END DO

      IF (nskipped > 0) THEN
         CALL cp_warn(__LOCATION__, &
                      "Some SPGLIB k-point mappings are not represented by the K290 backend; "// &
                      "the GENERAL k-point set was reduced only by the compatible mappings.")
      END IF

      CALL store_general_reduction(csym, xkp_full, rep, wred, nred)

      DEALLOCATE (rep, srot, used, wred)

   END SUBROUTINE reduce_general_spglib_k290

! **************************************************************************************************
!> \brief Store reduced GENERAL k-point representatives.
!> \param csym ...
!> \param xkp_full explicit k-point coordinates
!> \param rep representative indices
!> \param wred representative multiplicities
!> \param nred number of reduced representatives
! **************************************************************************************************
   SUBROUTINE store_general_reduction(csym, xkp_full, rep, wred, nred)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp_full
      INTEGER, DIMENSION(:), INTENT(IN)                  :: rep
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: wred
      INTEGER, INTENT(IN)                                :: nred

      INTEGER                                            :: i, j, nfull

      nfull = SIZE(xkp_full, 2)
      csym%nkpoint = nred
      ALLOCATE (csym%xkpoint(3, nred), csym%wkpoint(nred))
      DO i = 1, nred
         csym%xkpoint(1:3, i) = xkp_full(1:3, rep(i))
         csym%wkpoint(i) = wred(i)
      END DO
      DO i = 1, nfull
         DO j = 1, nred
            IF (csym%kplink(1, i) == rep(j)) THEN
               csym%kplink(2, i) = j
               EXIT
            END IF
         END DO
         CPASSERT(csym%kplink(2, i) /= 0)
      END DO

   END SUBROUTINE store_general_reduction

! **************************************************************************************************
!> \brief Reduce a k-point mesh with SPGLIB rotations and K290 operations
!> \param csym ...
!> \param xkp full k-point mesh in reciprocal lattice coordinates
!> \param wkp reduced k-point weights
!> \param kpop K290 operation mapping the representative k-point to a mesh point
!> \param srot SPGLIB integer rotations in fractional coordinates
!> \param nrot number of stored rotations
!> \param a1 first lattice vector
!> \param a2 second lattice vector
!> \param a3 third lattice vector
!> \param b1 first reciprocal lattice vector
!> \param b2 second reciprocal lattice vector
!> \param b3 third reciprocal lattice vector
!> \param alat lattice scaling used by K290
! **************************************************************************************************
   SUBROUTINE reduce_spglib_kpoint_mesh_k290(csym, xkp, wkp, kpop, srot, nrot, &
                                             a1, a2, a3, b1, b2, b3, alat)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp
      REAL(KIND=dp), DIMENSION(:)                        :: wkp
      INTEGER, DIMENSION(:)                              :: kpop
      INTEGER, DIMENSION(:, :, :), INTENT(IN)            :: srot
      INTEGER, INTENT(IN)                                :: nrot
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: a1, a2, a3, b1, b2, b3
      REAL(KIND=dp), INTENT(IN)                          :: alat

      INTEGER                                            :: i, iop, isign, j, k290_op, nkpts, &
                                                            nskipped
      INTEGER, DIMENSION(3, 3)                           :: krot
      LOGICAL                                            :: valid
      LOGICAL, ALLOCATABLE                               :: allowed(:, :)
      REAL(KIND=dp)                                      :: eps
      REAL(KIND=dp), DIMENSION(3)                        :: rr

      nkpts = SIZE(wkp)
      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      nskipped = 0

      CALL prepare_mesh_operations(csym, xkp(:, 1))
      ALLOCATE (allowed(2, nrot))
      DO iop = 1, nrot
         krot = reciprocal_rotation(srot(:, :, iop))
         allowed(:, iop) = mesh_symmetry(krot, xkp(:, 1), csym%mesh)
      END DO
      wkp = 0.0_dp
      kpop = 0
      csym%kplink(1, :) = 0

      DO i = 1, nkpts
         IF (csym%kplink(1, i) /= 0) CYCLE

         csym%kplink(1, i) = i
         wkp(i) = 1.0_dp
         kpop(i) = 1

         DO iop = 1, nrot
            krot = reciprocal_rotation(srot(:, :, iop))
            DO isign = 1, 2
               IF (.NOT. allowed(isign, iop)) CYCLE
               rr(1:3) = MATMUL(REAL(krot(1:3, 1:3), KIND=dp), xkp(1:3, i))
               IF (isign == 2) rr(1:3) = -rr(1:3)

               j = regular_kpoint_index(rr, xkp(1:3, 1), csym%mesh, eps)
               IF (j == 0 .OR. j == i) CYCLE
               IF (csym%kplink(1, j) /= 0) THEN
                  CPASSERT(csym%kplink(1, j) == i)
                  CYCLE
               END IF

               CALL find_k290_kpoint_operation(csym, xkp(1:3, i), xkp(1:3, j), &
                                               a1, a2, a3, b1, b2, b3, alat, &
                                               k290_op, valid)
               IF (.NOT. valid) THEN
                  nskipped = nskipped + 1
                  CYCLE
               END IF
               csym%kplink(1, j) = i
               wkp(i) = wkp(i) + 1.0_dp
               kpop(j) = k290_op
            END DO
         END DO
      END DO

      DO i = 1, nkpts
         CPASSERT(csym%kplink(1, i) /= 0)
         CPASSERT(kpop(i) /= 0)
      END DO
      IF (nskipped > 0) THEN
         CALL cp_warn(__LOCATION__, &
                      "Some SPGLIB k-point mappings are not represented by the K290 backend; "// &
                      "the mesh was reduced only by the compatible mappings.")
      END IF

   END SUBROUTINE reduce_spglib_kpoint_mesh_k290

! **************************************************************************************************
!> \brief Find a K290 operation that maps one fractional k-point to another
!> \param csym ...
!> \param xref representative k-point
!> \param xtarget target k-point
!> \param a1 first lattice vector
!> \param a2 second lattice vector
!> \param a3 third lattice vector
!> \param b1 first reciprocal lattice vector
!> \param b2 second reciprocal lattice vector
!> \param b3 third reciprocal lattice vector
!> \param alat lattice scaling used by K290
!> \param k290_op K290 operation identifier
!> \param valid whether a matching K290 operation was found
! **************************************************************************************************
   SUBROUTINE find_k290_kpoint_operation(csym, xref, xtarget, a1, a2, a3, b1, b2, b3, alat, &
                                         k290_op, valid)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xref, xtarget, a1, a2, a3, b1, b2, b3
      REAL(KIND=dp), INTENT(IN)                          :: alat
      INTEGER, INTENT(OUT)                               :: k290_op
      LOGICAL, INTENT(OUT)                               :: valid

      INTEGER                                            :: ibsign, iop, kr
      REAL(KIND=dp)                                      :: eps
      REAL(KIND=dp), DIMENSION(3)                        :: diff, rr, wcart

      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      k290_op = 0
      valid = .FALSE.

      DO iop = 1, csym%nrtot
         IF (iop > SIZE(csym%rt, 3)) CYCLE
         IF (csym%ibrot(iop) == 0) CYCLE
         DO ibsign = 1, 2
            IF (ALLOCATED(csym%mesh_op)) THEN
               IF (.NOT. csym%mesh_op(ibsign, iop)) CYCLE
            END IF
            wcart(1:3) = alat*(xref(1)*b1(1:3) + xref(2)*b2(1:3) + xref(3)*b3(1:3))
            wcart(1:3) = kp_apply_operation(wcart(1:3), csym%rt(1:3, 1:3, iop))
            IF (ibsign == 2) THEN
               wcart(1:3) = -wcart(1:3)
               kr = -csym%ibrot(iop)
            ELSE
               kr = csym%ibrot(iop)
            END IF
            rr(1) = DOT_PRODUCT(a1(1:3), wcart(1:3))/alat
            rr(2) = DOT_PRODUCT(a2(1:3), wcart(1:3))/alat
            rr(3) = DOT_PRODUCT(a3(1:3), wcart(1:3))/alat

            diff(1:3) = xtarget(1:3) - rr(1:3)
            diff(1:3) = diff(1:3) - ANINT(diff(1:3))
            IF (ALL(ABS(diff(1:3)) < eps)) THEN
               k290_op = kr
               valid = .TRUE.
               RETURN
            END IF
         END DO
      END DO

   END SUBROUTINE find_k290_kpoint_operation

! **************************************************************************************************
!> \brief Score SPGLIB operations to choose stable atom transformations
!> \param csym ...
!> \param iop operation index
!> \param srot integer rotation in fractional coordinates
!> \return score, lower values are preferred
! **************************************************************************************************
   FUNCTION spglib_operation_score(csym, iop, srot) RESULT(score)
      TYPE(csym_type), INTENT(IN)                        :: csym
      INTEGER, INTENT(IN)                                :: iop
      INTEGER, DIMENSION(3, 3), INTENT(IN)               :: srot
      INTEGER                                            :: score

      INTEGER                                            :: i, nat
      INTEGER, DIMENSION(3, 3)                           :: eye, r2
      REAL(KIND=dp)                                      :: eps

      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      nat = SIZE(csym%f0, 1)
      score = 0
      DO i = 1, nat
         IF (csym%f0(i, iop) /= i) score = score + 100
      END DO
      IF (ANY(ABS(csym%vt(1:3, iop) - ANINT(csym%vt(1:3, iop))) > eps)) score = score + 10

      eye = 0
      eye(1, 1) = 1
      eye(2, 2) = 1
      eye(3, 3) = 1
      r2(1:3, 1:3) = MATMUL(srot(1:3, 1:3), srot(1:3, 1:3))
      IF (ANY(r2(1:3, 1:3) /= eye(1:3, 1:3))) score = score + 1

   END FUNCTION spglib_operation_score

! **************************************************************************************************
!> \brief Reciprocal-space rotation corresponding to a fractional direct-space rotation
!> \param rot direct-space rotation
!> \return reciprocal-space rotation
! **************************************************************************************************
   FUNCTION reciprocal_rotation(rot) RESULT(krot)
      INTEGER, DIMENSION(3, 3), INTENT(IN)               :: rot
      INTEGER, DIMENSION(3, 3)                           :: krot

      REAL(KIND=dp), DIMENSION(3, 3)                     :: rinv

      rinv = inv_3x3(REAL(rot(1:3, 1:3), KIND=dp))
      krot(1:3, 1:3) = NINT(TRANSPOSE(rinv(1:3, 1:3)))

   END FUNCTION reciprocal_rotation

! **************************************************************************************************
!> \brief A rotation must permute the entire quadrature, not just map one pair of points.
!>        In mesh indices both the linear part D R D^-1 and the offset D (R o - o)
!>        must be integral, where D is the diagonal matrix of mesh dimensions.
!> \param krot reciprocal lattice rotation
!> \param origin first mesh point o, including any shift
!> \param mesh dimensions of the regular grid
!> \return compatibility of R and -R, respectively
! **************************************************************************************************
   PURE FUNCTION mesh_symmetry(krot, origin, mesh) RESULT(allowed)
      INTEGER, INTENT(IN)                                :: krot(3, 3)
      REAL(dp), INTENT(IN)                               :: origin(3)
      INTEGER, INTENT(IN)                                :: mesh(3)
      LOGICAL                                            :: allowed(2)

      REAL(dp)                                           :: mapped(3), rotation(3, 3)
      TYPE(crys_sym_grid_type)                           :: grid(1)

      rotation(:, :) = REAL(krot, dp)
      mapped = MATMUL(rotation, origin)
      grid(1) = crys_sym_grid_type(mesh, spherical=.TRUE.)
      allowed(1) = crys_sym_grid_compatible(rotation, mapped - origin, grid)
      allowed(2) = crys_sym_grid_compatible(-rotation, -mapped - origin, grid)
   END FUNCTION mesh_symmetry

! **************************************************************************************************
!> \brief Cache the allowed mappings for representative selection and subsequent star completion.
!> \param csym crystal symmetry with Cartesian rotations and regular mesh dimensions
!> \param origin first mesh point
! **************************************************************************************************
   SUBROUTINE prepare_mesh_operations(csym, origin)
      TYPE(csym_type), INTENT(INOUT)                     :: csym
      REAL(dp), INTENT(IN)                               :: origin(3)

      INTEGER                                            :: i
      REAL(dp)                                           :: h_inv(3, 3), krot(3, 3)

      h_inv = inv_3x3(csym%hmat)
      ALLOCATE (csym%mesh_op(2, csym%nrtot))
      DO i = 1, csym%nrtot
         ! Convert the Cartesian rotation to the reciprocal lattice basis before rounding.
         krot = MATMUL(TRANSPOSE(csym%hmat), MATMUL(csym%rt(:, :, i), TRANSPOSE(h_inv)))
         csym%mesh_op(:, i) = mesh_symmetry(NINT(krot), origin, csym%mesh)
      END DO
   END SUBROUTINE prepare_mesh_operations

! **************************************************************************************************
!> \brief Reduce a CP2K Monkhorst-Pack mesh using K290 symmetry operations
!> \param csym ...
!> \param xkp full k-point mesh in reciprocal lattice coordinates
!> \param wkp reduced k-point weights
!> \param kpop symmetry operation mapping the representative k-point to a mesh point
!> \param nc number of point group operations
!> \param ib K290 operation identifiers
!> \param r K290 rotation matrices
!> \param a1 first lattice vector
!> \param a2 second lattice vector
!> \param a3 third lattice vector
!> \param b1 first reciprocal lattice vector
!> \param b2 second reciprocal lattice vector
!> \param b3 third reciprocal lattice vector
!> \param alat lattice scaling used by K290
! **************************************************************************************************
   SUBROUTINE reduce_kpoint_mesh(csym, xkp, wkp, kpop, nc, ib, r, a1, a2, a3, b1, b2, b3, alat)
      TYPE(csym_type)                                    :: csym
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp
      REAL(KIND=dp), DIMENSION(:)                        :: wkp
      INTEGER, DIMENSION(:)                              :: kpop
      INTEGER, INTENT(IN)                                :: nc
      INTEGER, DIMENSION(48), INTENT(IN)                 :: ib
      REAL(KIND=dp), DIMENSION(3, 3, 48), INTENT(IN)     :: r
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: a1, a2, a3, b1, b2, b3
      REAL(KIND=dp), INTENT(IN)                          :: alat

      INTEGER                                            :: i, ibsign, iop, j, kr, nkpts, &
                                                            nskipped_overlaps
      REAL(KIND=dp)                                      :: eps
      REAL(KIND=dp), DIMENSION(3)                        :: rr, wcart

      nkpts = SIZE(wkp)
      eps = MAX(1.e-12_dp, 10.0_dp*csym%delta)
      nskipped_overlaps = 0

      CALL prepare_mesh_operations(csym, xkp(:, 1))
      wkp = 0.0_dp
      kpop = 0
      csym%kplink(1, :) = 0

      DO i = 1, nkpts
         IF (csym%kplink(1, i) /= 0) CYCLE

         csym%kplink(1, i) = i
         wkp(i) = 1.0_dp
         kpop(i) = 1

         DO iop = 1, nc
            DO ibsign = 1, 2
               IF (.NOT. csym%mesh_op(ibsign, iop)) CYCLE
               kr = ib(iop)
               wcart(1:3) = alat*(xkp(1, i)*b1(1:3) + xkp(2, i)*b2(1:3) + xkp(3, i)*b3(1:3))
               wcart(1:3) = kp_apply_operation(wcart(1:3), r(1:3, 1:3, kr))
               IF (ibsign == 2) THEN
                  wcart(1:3) = -wcart(1:3)
                  kr = -kr
               END IF
               rr(1) = DOT_PRODUCT(a1(1:3), wcart(1:3))/alat
               rr(2) = DOT_PRODUCT(a2(1:3), wcart(1:3))/alat
               rr(3) = DOT_PRODUCT(a3(1:3), wcart(1:3))/alat

               j = regular_kpoint_index(rr, xkp(1:3, 1), csym%mesh, eps)
               ! Some point-group operations are incompatible with the requested Monkhorst-Pack mesh.
               IF (j == 0) CYCLE
               IF (csym%kplink(1, j) == 0) THEN
                  csym%kplink(1, j) = i
                  wkp(i) = wkp(i) + 1.0_dp
                  kpop(j) = kr
               ELSE IF (csym%kplink(1, j) /= i) THEN
                  ! Approximate K290 operation sets need not be closed for structures whose
                  ! coordinates lie close to several symmetry tolerances. Keep the existing
                  ! disjoint orbit instead of aborting or double-counting this mesh point.
                  nskipped_overlaps = nskipped_overlaps + 1
               END IF
            END DO
         END DO
      END DO

      IF (nskipped_overlaps > 0) THEN
         wkp = 1.0_dp
         CALL inversion_symm(xkp, wkp, csym%kplink(1, :), csym%mesh)
         DO i = 1, nkpts
            IF (wkp(i) > 0.0_dp) THEN
               kpop(i) = 1
            ELSE
               kpop(i) = 2
            END IF
         END DO
         csym%nrtot = 0
         csym%inversion_only = .TRUE.
         CALL cp_warn(__LOCATION__, &
                      "The K290 k-point operations produced overlapping, non-closed mesh orbits; "// &
                      "falling back to inversion/time-reversal symmetry. Use SYMMETRY_BACKEND SPGLIB "// &
                      "for full reduction by a closed crystallographic symmetry group.")
      ELSE
         DO i = 1, nkpts
            CPASSERT(csym%kplink(1, i) /= 0)
            CPASSERT(kpop(i) /= 0)
         END DO
      END IF

   END SUBROUTINE reduce_kpoint_mesh

! **************************************************************************************************
!> \brief Return the flat index of a point on a regular Monkhorst-Pack mesh.
!> \param x target k-point in reciprocal lattice coordinates
!> \param origin first point of the generated mesh
!> \param mesh mesh dimensions
!> \param eps coordinate tolerance
!> \return flat mesh index, or zero if x is not on the mesh
! **************************************************************************************************
   PURE FUNCTION regular_kpoint_index(x, origin, mesh, eps) RESULT(index)
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: x, origin
      INTEGER, DIMENSION(3), INTENT(IN)                  :: mesh
      REAL(KIND=dp), INTENT(IN)                          :: eps
      INTEGER                                            :: index

      INTEGER                                            :: idim
      INTEGER, DIMENSION(3)                              :: icoord, istep
      REAL(KIND=dp)                                      :: scaled

      index = 0
      IF (ANY(mesh <= 0)) RETURN
      DO idim = 1, 3
         scaled = (x(idim) - origin(idim))*REAL(mesh(idim), KIND=dp)
         istep(idim) = NINT(scaled)
         IF (ABS(scaled - REAL(istep(idim), KIND=dp)) > eps*REAL(mesh(idim), KIND=dp)) RETURN
         icoord(idim) = MODULO(istep(idim), mesh(idim)) + 1
      END DO

      index = ((icoord(1) - 1)*mesh(2) + icoord(2) - 1)*mesh(3) + icoord(3)

   END FUNCTION regular_kpoint_index

! **************************************************************************************************
!> \brief ...
!> \param nk ...
!> \param xkp ...
!> \param wkp ...
!> \param shift ...
!> \param gamma_centered ...
! **************************************************************************************************
   SUBROUTINE full_grid_gen(nk, xkp, wkp, shift, gamma_centered)
      INTEGER, INTENT(IN)                                :: nk(3)
      REAL(KIND=dp), DIMENSION(:, :)                     :: xkp
      REAL(KIND=dp), DIMENSION(:), OPTIONAL              :: wkp
      REAL(KIND=dp), INTENT(IN)                          :: shift(3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: gamma_centered

      INTEGER                                            :: i, idim, ix, iy, iz
      INTEGER, DIMENSION(3)                              :: ik
      LOGICAL                                            :: gamma_mesh
      REAL(KIND=dp)                                      :: kpt_latt(3)

      IF (PRESENT(gamma_centered)) THEN
         gamma_mesh = gamma_centered
      ELSE
         gamma_mesh = .FALSE.
      END IF

      IF (PRESENT(wkp)) wkp = 0.0_dp
      i = 0
      DO ix = 1, nk(1)
         DO iy = 1, nk(2)
            DO iz = 1, nk(3)
               i = i + 1
               ik(1) = ix
               ik(2) = iy
               ik(3) = iz
               DO idim = 1, 3
                  IF (gamma_mesh .AND. MOD(nk(idim), 2) == 0) THEN
                     kpt_latt(idim) = REAL(2*ik(idim) - nk(idim), KIND=dp)/ &
                                      (2._dp*REAL(nk(idim), KIND=dp))
                  ELSE
                     kpt_latt(idim) = REAL(2*ik(idim) - nk(idim) - 1, KIND=dp)/ &
                                      (2._dp*REAL(nk(idim), KIND=dp))
                  END IF
               END DO
               xkp(1:3, i) = kpt_latt(1:3)
               IF (PRESENT(wkp)) wkp(i) = 1.0_dp
            END DO
         END DO
      END DO
      DO i = 1, nk(1)*nk(2)*nk(3)
         xkp(1:3, i) = xkp(1:3, i) + shift(1:3)
      END DO

   END SUBROUTINE full_grid_gen

! **************************************************************************************************
!> \brief Reduce a regular mesh by inversion/time-reversal in linear time.
!> \param xkp full mesh in the order produced by full_grid_gen
!> \param wkp reduced k-point weights
!> \param link full-mesh index of each point's representative
!> \param mesh mesh dimensions
! **************************************************************************************************
   SUBROUTINE inversion_symm(xkp, wkp, link, mesh)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp
      REAL(KIND=dp), DIMENSION(:)                        :: wkp
      INTEGER, DIMENSION(:)                              :: link
      INTEGER, DIMENSION(3), INTENT(IN)                  :: mesh

      INTEGER                                            :: i, j, nkpts
      REAL(KIND=dp), DIMENSION(3)                        :: diff

      nkpts = SIZE(wkp, 1)

      link(:) = 0
      DO i = 1, nkpts
         IF (link(i) == 0) link(i) = i
         j = regular_kpoint_index(-xkp(1:3, i), xkp(1:3, 1), mesh, 2.e-12_dp)
         ! Keep the first point as representative; zero means -k is off the shifted mesh.
         IF (j <= i) CYCLE
         IF (wkp(j) == 0.0_dp) CYCLE
         ! Use the original coordinate tolerance after allowing for rounding in the index lookup.
         diff(1:3) = xkp(1:3, i) + xkp(1:3, j)
         diff(1:3) = diff(1:3) - ANINT(diff(1:3))
         IF (ALL(ABS(diff(1:3)) < 1.e-12_dp)) THEN
            wkp(i) = wkp(i) + wkp(j)
            wkp(j) = 0.0_dp
            link(j) = i
         END IF
      END DO

   END SUBROUTINE inversion_symm

! **************************************************************************************************
!> \brief ...
!> \param x ...
!> \param r ...
!> \return ...
! **************************************************************************************************
   FUNCTION kp_apply_operation(x, r) RESULT(y)
      REAL(KIND=dp), INTENT(IN)                          :: x(3), r(3, 3)
      REAL(KIND=dp)                                      :: y(3)

      y(1) = r(1, 1)*x(1) + r(1, 2)*x(2) + r(1, 3)*x(3)
      y(2) = r(2, 1)*x(1) + r(2, 2)*x(2) + r(2, 3)*x(3)
      y(3) = r(3, 1)*x(1) + r(3, 2)*x(2) + r(3, 3)*x(3)

   END FUNCTION kp_apply_operation

! **************************************************************************************************
!> \brief ...
!> \param csym ...
! **************************************************************************************************
   SUBROUTINE print_crys_symmetry(csym)
      TYPE(csym_type)                                    :: csym

      INTEGER                                            :: i, iunit, j, plevel

      iunit = csym%punit
      IF (iunit >= 0) THEN
         plevel = csym%plevel
         WRITE (iunit, "(/,T2,A)") "Crystal Symmetry Information"
         IF (csym%symlib) THEN
            WRITE (iunit, '(A,T71,A10)') "       International Symbol: ", ADJUSTR(TRIM(csym%international_symbol))
            WRITE (iunit, '(A,T71,A10)') "       Point Group Symbol: ", ADJUSTR(TRIM(csym%pointgroup_symbol))
            WRITE (iunit, '(A,T71,A10)') "       Schoenflies Symbol: ", ADJUSTR(TRIM(csym%schoenflies))
            !
            WRITE (iunit, '(A,T71,I10)') "       Number of Symmetry Operations: ", csym%n_operations
            IF (plevel > 0) THEN
               DO i = 1, csym%n_operations
                  WRITE (iunit, '(A,i4,T51,3I10,/,T51,3I10,/,T51,3I10)') &
                     "           Rotation #: ", i, (csym%rotations(j, :, i), j=1, 3)
                  WRITE (iunit, '(T36,3F15.7)') csym%translations(:, i)
               END DO
            END IF
         ELSE
            IF (csym%spglib_requested) THEN
               WRITE (iunit, "(T2,A)") "SPGLIB for Crystal Symmetry Information determination is not available"
            ELSE
               WRITE (iunit, "(T2,A)") "SPGLIB Crystal Symmetry Information was not requested"
            END IF
         END IF
      END IF

   END SUBROUTINE print_crys_symmetry

! **************************************************************************************************
!> \brief ...
!> \param csym ...
! **************************************************************************************************
   SUBROUTINE print_kp_symmetry(csym)
      TYPE(csym_type), INTENT(IN)                        :: csym

      INTEGER                                            :: i, iunit, nat, nmesh, plevel

      iunit = csym%punit
      IF (iunit >= 0) THEN
         plevel = csym%plevel
         WRITE (iunit, "(/,T2,A)") "K-point Symmetry Information"
         WRITE (iunit, '(A,T67,I14)') "       Number of Special K-points: ", csym%nkpoint
         WRITE (iunit, '(T19,A,T74,A)') " Wavevector Basis ", " Weight"
         DO i = 1, csym%nkpoint
            WRITE (iunit, '(T2,i10,3F10.5,T71,I10)') i, csym%xkpoint(1:3, i), NINT(csym%wkpoint(i))
         END DO
         nmesh = csym%mesh(1)*csym%mesh(2)*csym%mesh(3)
         IF (nmesh > 0) THEN
            WRITE (iunit, '(/,A,T63,3I6)') "       K-point Mesh: ", csym%mesh(1), csym%mesh(2), csym%mesh(3)
         ELSE
            nmesh = SIZE(csym%kpmesh, 2)
            WRITE (iunit, '(/,A,T70,I10)') "       Explicit K-point Set: ", nmesh
         END IF
         WRITE (iunit, '(T19,A,T54,A)') " Wavevector Basis ", " Special Points    Rotation"
         DO i = 1, nmesh
            WRITE (iunit, '(T2,i10,3F10.5,T45,3I12)') i, csym%kpmesh(1:3, i), &
               csym%kplink(1:2, i), csym%kpop(i)
         END DO
         IF (csym%nrtot > 0) THEN
            WRITE (iunit, '(/,A)') "       Atom Transformation Table"
            nat = SIZE(csym%f0, 1)
            DO i = 1, csym%nrtot
               WRITE (iunit, '(T10,A,I5,(T21,12I5))') " Rot=", csym%ibrot(i), csym%f0(1:nat, i)
            END DO
         END IF
      END IF

   END SUBROUTINE print_kp_symmetry

! **************************************************************************************************
!> \brief Cartesian point group of a fixed reference lattice, independent of atoms and k points.
!> \param hmat Cartesian reference lattice vectors in columns.
!> \param rotations Orthogonal rotations, starting with the identity.
! **************************************************************************************************
   SUBROUTINE crys_sym_lattice_rotations(hmat, rotations)
      REAL(dp), INTENT(IN)                               :: hmat(3, 3)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: rotations(:, :, :)

      REAL(dp), PARAMETER :: identity(3, 3) = RESHAPE([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
         0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])

      INTEGER                                            :: first, n, operation
      INTEGER, ALLOCATABLE                               :: lattice_rotations(:, :, :)
      REAL(dp)                                           :: delta, rotation(3, 3)
      TYPE(csym_type)                                    :: symmetry

      ! An approximate metric symmetry must not define the angular integration rule.
      delta = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(hmat)))
      CALL crys_sym_gen(symmetry, RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), [1], hmat, &
                        delta=delta, use_spglib=spg_get_major_version() > 0)
      IF (symmetry%symlib) THEN
         ALLOCATE (lattice_rotations(3, 3, symmetry%n_operations))
         CALL setup_spglib_operations(symmetry, lattice_rotations, n)
      ELSE
         CALL setup_k290_operations(symmetry)
         n = symmetry%nrtot
      END IF
      first = 0
      DO operation = 1, n
         rotation = symmetry%rt(:, :, operation)
         IF (MAXVAL(ABS(MATMUL(TRANSPOSE(rotation), rotation) - identity)) > 1.e-12_dp) THEN
            first = 0
            EXIT
         END IF
         IF (MAXVAL(ABS(rotation - identity)) <= 1.e-12_dp) first = operation
      END DO
      IF (first > 0) THEN
         ALLOCATE (rotations, SOURCE=symmetry%rt(:, :, :n))
         rotations(:, :, first) = rotations(:, :, 1)
         rotations(:, :, 1) = identity
      ELSE
         ALLOCATE (rotations(3, 3, 1))
         rotations(:, :, 1) = identity
      END IF
      CALL release_csym_type(symmetry)
   END SUBROUTINE crys_sym_lattice_rotations

END MODULE cryssym
