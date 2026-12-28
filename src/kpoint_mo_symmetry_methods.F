!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Utilities for transforming k-point MO coefficients under symmetry operations
! **************************************************************************************************
MODULE kpoint_mo_symmetry_methods
   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              pbc_stable,&
                                              real_to_scaled
   USE cp_cfm_types,                    ONLY: cp_cfm_get_info,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: find_kpoint_rotation_slot,&
                                              kind_rotmat_type,&
                                              kpoint_sym_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: twopi
   USE particle_types,                  ONLY: particle_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'kpoint_mo_symmetry_methods'

   PUBLIC :: kpoint_same_periodic, &
             kpoint_transform_scf_mo, kpoint_cell_gauge_action, orbital_atom_cell_shifts

CONTAINS

! **************************************************************************************************
!> \brief AO action in the cell Fourier gauge H(k)=sum_R exp(+ikR) H(R).
!> \param kpoints Symmetry geometry and Gaussian basis rotation blocks
!> \param representative Source irreducible point
!> \param operation Orbit operation; zero identity, minus one pure time reversal
!> \param TARGET Target fractional k point, modulo reciprocal vectors
!> \param action Scalar AO action, excluding conjugation and physical spin rotation
!> \param rotation Cartesian spatial operation
!> \param antiunitary Whether the source coefficients must be conjugated
!> \param status Zero on success, negative for unavailable or inconsistent mappings
!> \note An atom shifted to image L contributes exp(-i*k_target*L). No atomic-gauge
!>       reciprocal-vector phase or legacy SCF phase calibration belongs in this cell gauge.
! **************************************************************************************************
   SUBROUTINE kpoint_cell_gauge_action(kpoints, representative, operation, TARGET, action, &
                                       rotation, antiunitary, status)
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, INTENT(IN)                                :: representative, operation
      REAL(dp), INTENT(IN)                               :: target(3)
      COMPLEX(dp), INTENT(OUT)                           :: action(:, :)
      REAL(dp), INTENT(OUT)                              :: rotation(3, 3)
      LOGICAL, INTENT(OUT)                               :: antiunitary
      INTEGER, INTENT(OUT)                               :: status

      INTEGER                                            :: a, b, first, i, kind, n, na, nb, slot
      INTEGER, ALLOCATABLE                               :: offset(:), seen(:), width(:)
      REAL(dp)                                           :: angle
      TYPE(kpoint_sym_type), POINTER                     :: sym

      action = 0.0_dp
      rotation = 0.0_dp
      antiunitary = .FALSE.
      status = -1
      n = SIZE(action, 1)
      IF (n < 1 .OR. SIZE(action, 2) /= n .OR. .NOT. ASSOCIATED(kpoints)) RETURN
      IF (representative < 1 .OR. representative > kpoints%nkp) RETURN
      IF (operation == 0 .OR. operation == -1) THEN
         antiunitary = operation == -1
         IF (operation == 0) THEN
            IF (.NOT. kpoint_same_periodic(TARGET, kpoints%xkp(:, representative))) RETURN
         ELSE
            IF (.NOT. kpoint_same_periodic(TARGET, -kpoints%xkp(:, representative))) RETURN
         END IF
         DO i = 1, n
            action(i, i) = 1.0_dp
         END DO
         DO i = 1, 3
            rotation(i, i) = 1.0_dp
         END DO
         status = 0
         RETURN
      END IF
      IF (operation < 1 .OR. .NOT. ASSOCIATED(kpoints%kp_sym)) RETURN
      sym => kpoints%kp_sym(representative)%kpoint_sym
      IF (.NOT. ASSOCIATED(sym)) RETURN
      IF (.NOT. sym%apply_symmetry .OR. operation > sym%nwred) RETURN
      IF (.NOT. kpoint_same_periodic(TARGET, sym%xkp(:, operation))) RETURN
      IF (.NOT. ASSOCIATED(kpoints%atype) .OR. .NOT. ASSOCIATED(kpoints%kind_rotmat)) RETURN
      IF (.NOT. ASSOCIATED(sym%fcell_gauge)) RETURN
      slot = find_kpoint_rotation_slot(kpoints, sym%rotp(operation))
      IF (slot == 0) RETURN
      na = SIZE(kpoints%atype)
      ALLOCATE (offset(na), width(na), seen(na))
      first = 1
      seen = 0
      DO a = 1, na
         kind = kpoints%atype(a)
         IF (kind < 1 .OR. kind > SIZE(kpoints%kind_rotmat, 2)) RETURN
         IF (.NOT. ASSOCIATED(kpoints%kind_rotmat(slot, kind)%rmat)) RETURN
         offset(a) = first
         width(a) = SIZE(kpoints%kind_rotmat(slot, kind)%rmat, 2)
         first = first + width(a)
      END DO
      IF (first /= n + 1) RETURN
      DO a = 1, na
         b = sym%f0(a, operation)
         IF (b < 1 .OR. b > na) RETURN
         seen(b) = seen(b) + 1
         IF (seen(b) /= 1 .OR. kpoints%atype(b) /= kpoints%atype(a)) RETURN
         kind = kpoints%atype(a)
         nb = width(b)
         IF (SIZE(kpoints%kind_rotmat(slot, kind)%rmat, 1) /= nb) RETURN
         angle = -twopi*DOT_PRODUCT(TARGET, REAL(sym%fcell_gauge(:, a, operation), dp))
         action(offset(b):offset(b) + nb - 1, offset(a):offset(a) + width(a) - 1) = &
            CMPLX(COS(angle), SIN(angle), dp)*kpoints%kind_rotmat(slot, kind)%rmat
      END DO
      rotation = sym%rot(:, :, operation)
      antiunitary = sym%rotp(operation) < 0
      status = 0
   END SUBROUTINE kpoint_cell_gauge_action

! **************************************************************************************************
!> \brief Compare two fractional k-points modulo reciprocal lattice vectors.
!> \param xkp_a first k-point
!> \param xkp_b second k-point
!> \return true if the k-points are equivalent
! **************************************************************************************************
   LOGICAL FUNCTION kpoint_same_periodic(xkp_a, xkp_b) RESULT(same)
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp_a, xkp_b

      REAL(KIND=dp), DIMENSION(3)                        :: diff

      diff(1:3) = xkp_a(1:3) - xkp_b(1:3)
      diff(1:3) = diff(1:3) - REAL(NINT(diff(1:3)), KIND=dp)
      same = SUM(ABS(diff(1:3))) < 1.0e-8_dp

   END FUNCTION kpoint_same_periodic

! **************************************************************************************************
!> \brief Transform one SCF MO coefficient matrix to an equivalent full-mesh k-point.
!> \param src source MO coefficients
!> \param dst transformed MO coefficients
!> \param qs_kpoint SCF k-point object containing symmetry operations
!> \param ikred representative k-point index
!> \param isym symmetry operation index; 0 direct copy, -1 time reversal
!> \param success true if the transformation was performed
!> \param reason diagnostic message
! **************************************************************************************************
   SUBROUTINE kpoint_transform_scf_mo(src, dst, qs_kpoint, ikred, &
                                      isym, success, reason)
      TYPE(cp_cfm_type), INTENT(IN)                      :: src, dst
      TYPE(kpoint_type), POINTER                         :: qs_kpoint
      INTEGER, INTENT(IN)                                :: ikred, isym
      LOGICAL, INTENT(OUT)                               :: success
      CHARACTER(LEN=*), INTENT(OUT)                      :: reason

      COMPLEX(KIND=dp)                                   :: coeff, phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: dst_coeff, src_coeff
      INTEGER :: iao, iatom, ikind, imo, irow, irow_source, irow_target, irow_work, nao, natom, &
         nmo, rot_slot, source_atom, source_dim, target_atom, target_dim
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ao_size, ao_start
      INTEGER, DIMENSION(:, :), POINTER                  :: cell_shift
      LOGICAL                                            :: reverse_phase, time_reversal
      REAL(KIND=dp)                                      :: arg, coskl, sinkl
      REAL(KIND=dp), DIMENSION(3)                        :: xkp_phase
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rotmat
      TYPE(kind_rotmat_type), DIMENSION(:), POINTER      :: kind_rot
      TYPE(kpoint_sym_type), POINTER                     :: kpsym

      success = .FALSE.
      reason = ""
      IF (isym == 0) THEN
         CALL cp_cfm_to_cfm(src, dst)
         success = .TRUE.
         RETURN
      END IF

      CALL cp_cfm_get_info(src, nrow_global=nao, ncol_global=nmo)
      ALLOCATE (src_coeff(nao, nmo), dst_coeff(nao, nmo))
      CALL cp_cfm_get_submatrix(src, src_coeff)
      dst_coeff(:, :) = CMPLX(0.0_dp, 0.0_dp, KIND=dp)

      IF (isym == -1) THEN
         dst_coeff(:, :) = CONJG(src_coeff)
         CALL cp_cfm_set_submatrix(dst, dst_coeff)
         success = .TRUE.
         RETURN
      END IF

      IF (.NOT. ASSOCIATED(qs_kpoint%kp_sym)) THEN
         reason = "SCF symmetry operation data are not available"
         RETURN
      END IF
      kpsym => qs_kpoint%kp_sym(ikred)%kpoint_sym
      IF (.NOT. ASSOCIATED(kpsym)) THEN
         reason = "SCF k-point symmetry operation is not available"
         RETURN
      END IF
      IF (isym > kpsym%nwred) THEN
         reason = "SCF k-point symmetry operation index is out of range"
         RETURN
      END IF
      IF (.NOT. ASSOCIATED(qs_kpoint%atype) .OR. .NOT. ASSOCIATED(qs_kpoint%kind_rotmat)) THEN
         reason = "SCF atom mappings or basis rotation matrices are not available"
         RETURN
      END IF

      rot_slot = find_kpoint_rotation_slot(qs_kpoint, kpsym%rotp(isym))
      IF (rot_slot == 0) THEN
         reason = "could not match the SCF symmetry operation to a basis rotation"
         RETURN
      END IF
      kind_rot => qs_kpoint%kind_rotmat(rot_slot, :)
      natom = SIZE(qs_kpoint%atype)
      ALLOCATE (ao_start(natom), ao_size(natom))
      irow = 1
      DO iatom = 1, natom
         ikind = qs_kpoint%atype(iatom)
         IF (.NOT. ASSOCIATED(kind_rot(ikind)%rmat)) THEN
            reason = "a required basis rotation matrix is not available"
            RETURN
         END IF
         ao_start(iatom) = irow
         ao_size(iatom) = SIZE(kind_rot(ikind)%rmat, 2)
         irow = irow + ao_size(iatom)
      END DO
      IF (irow - 1 /= nao) THEN
         reason = "atom-resolved AO dimensions do not match the MO coefficient matrix"
         RETURN
      END IF

      time_reversal = kpsym%rotp(isym) < 0
      IF (ALLOCATED(qs_kpoint%native_density)) THEN
         ! with ultrasoft and PAW pseudopotentials, the orbitals belong to the atom positions of the input,
         ! which can be outside the cell; same phase as in kpoint_star_matrix
         cell_shift => kpsym%fcell(:, :, isym)
         reverse_phase = .TRUE.
      ELSE
         cell_shift => kpsym%fcell_gauge(:, :, isym)
         reverse_phase = qs_kpoint%gamma_centered .AND. ANY(MOD(qs_kpoint%nkp_grid, 2) == 0)
         IF (ASSOCIATED(kpsym%phase_mode)) THEN
            IF (kpsym%phase_mode(isym) > 0) reverse_phase = kpsym%phase_mode(isym) == 2
         END IF
      END IF
      xkp_phase(1:3) = kpsym%xkp(1:3, isym)
      DO iatom = 1, natom
         source_atom = iatom
         target_atom = kpsym%f0(iatom, isym)
         ikind = qs_kpoint%atype(source_atom)
         rotmat => kind_rot(ikind)%rmat
         source_dim = ao_size(source_atom)
         target_dim = ao_size(target_atom)
         IF (SIZE(rotmat, 1) /= target_dim .OR. SIZE(rotmat, 2) /= source_dim) THEN
            reason = "basis rotation dimensions do not match the atom/AO symmetry transform"
            RETURN
         END IF
         arg = DOT_PRODUCT(REAL(cell_shift(:, source_atom), KIND=dp), xkp_phase)
         ! Match symtrans_phase: SCF AOs use the lattice-periodic gauge, so reciprocal
         ! folding adds no atom-position phase to the coefficients.
         IF (reverse_phase) arg = -arg
         coskl = COS(twopi*arg)
         sinkl = SIN(twopi*arg)
         DO imo = 1, nmo
            DO irow_work = 1, source_dim
               irow_source = ao_start(source_atom) + irow_work - 1
               coeff = src_coeff(irow_source, imo)
               IF (time_reversal) coeff = CONJG(coeff)
               phase = CMPLX(coskl, sinkl, KIND=dp)*coeff
               DO iao = 1, target_dim
                  irow_target = ao_start(target_atom) + iao - 1
                  dst_coeff(irow_target, imo) = dst_coeff(irow_target, imo) + &
                                                rotmat(iao, irow_work)*phase
               END DO
            END DO
         END DO
      END DO

      CALL cp_cfm_set_submatrix(dst, dst_coeff)
      success = .TRUE.

   END SUBROUTINE kpoint_transform_scf_mo

! **************************************************************************************************
!> \brief Cell shift of each atom between its position in the input and its image to which the SCF
!>        orbitals belong. The orbital coefficients c(k) of an atom with the shift L become the ones for
!>        the input position by the factor exp(-i 2 pi k L).
!> \param kpoints the SCF k-point object
!> \param particle_set the atoms
!> \param cell the simulation cell
!> \param cell_shift integer shift L for each atom, in units of the lattice vectors
! **************************************************************************************************
   SUBROUTINE orbital_atom_cell_shifts(kpoints, particle_set, cell, cell_shift)
      TYPE(kpoint_type), INTENT(IN)                      :: kpoints
      TYPE(particle_type), DIMENSION(:), INTENT(IN)      :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, DIMENSION(:, :), INTENT(OUT)              :: cell_shift

      INTEGER                                            :: iatom
      REAL(KIND=dp), DIMENSION(3)                        :: r_pbc, scoord, scoord_pbc

      cell_shift(:, :) = 0
      ! with ultrasoft and PAW pseudopotentials, the orbitals already belong to the input positions
      IF (ALLOCATED(kpoints%native_density)) RETURN

      DO iatom = 1, SIZE(particle_set)
         IF (kpoints%symmetry) THEN
            r_pbc = pbc_stable(particle_set(iatom)%r(1:3), cell)
         ELSE
            r_pbc = pbc(particle_set(iatom)%r(1:3), cell)
         END IF
         CALL real_to_scaled(scoord, particle_set(iatom)%r(1:3), cell)
         CALL real_to_scaled(scoord_pbc, r_pbc, cell)
         cell_shift(:, iatom) = NINT(scoord_pbc - scoord)
      END DO

   END SUBROUTINE orbital_atom_cell_shifts

END MODULE kpoint_mo_symmetry_methods
