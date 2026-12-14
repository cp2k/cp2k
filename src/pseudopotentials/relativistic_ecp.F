!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Spin-orbit and outer-core corrections to a scalar semilocal ECP, in real AO order.
!>        See Oleynichenko et al. (2023), doi:10.3390/sym15010197, for the GRPP operator.
!>        We contract the real harmonic projections with the angular momentum matrices and
!>        outer-core projectors using radial quadrature rather than the LIBGRPP integrator.
! **************************************************************************************************
MODULE relativistic_ecp
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: gauss_legendre
   USE upf_projector_integrals,         ONLY: angular_operators,&
                                              upf_projector_angular_init,&
                                              upf_projector_type
   USE upf_types,                       ONLY: split_j_projector
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'relativistic_ecp'

   ! A difference potential sum_i c_i r**(n_i-2) exp(-beta_i r**2).
   ! For an outer-core channel the orbital coefficients multiply normalized
   ! radial Gaussians r**l exp(-alpha_i r**2). twice_j=-1 denotes U+ - U-.
   TYPE, PUBLIC :: ecp_rel_channel
      INTEGER :: l = -1
      INTEGER :: twice_j = -1
      INTEGER, ALLOCATABLE :: power(:)
      REAL(dp), ALLOCATABLE :: c(:), beta(:), coeff(:), alpha(:)
   END TYPE ecp_rel_channel
   PUBLIC :: ecp_relativistic_block
   PUBLIC :: read_ecp_cards, read_ecp_channels, read_grpp

CONTAINS

! **************************************************************************************************
!> \brief Read explicit differences, never infer j splittings from the scalar average.
!> \param input Repeated GRPP_CHANNEL sections of one kind.
!> \param channels Additional channels, unallocated in ordinary scalar calculations.
! **************************************************************************************************
   SUBROUTINE read_ecp_channels(input, channels)
      USE ieee_arithmetic, ONLY: ieee_is_finite
      USE input_section_types, ONLY: section_vals_get, section_vals_type, section_vals_val_get
      USE mathconstants, ONLY: maxfac
      TYPE(section_vals_type), INTENT(IN), POINTER       :: input
      TYPE(ecp_rel_channel), ALLOCATABLE, INTENT(OUT)    :: channels(:)

      INTEGER                                            :: i, nc
      INTEGER, POINTER                                   :: powers(:)
      LOGICAL                                            :: has_alpha, has_coeff
      REAL(dp), POINTER                                  :: alpha(:), beta(:), c(:), coeff(:)

      CALL section_vals_get(input, n_repetition=nc)
      IF (nc == 0) RETURN
      ALLOCATE (channels(nc))
      DO i = 1, nc
         ASSOCIATE (ch => channels(i))
            CALL section_vals_val_get(input, "L", i_rep_section=i, i_val=ch%l)
            CALL section_vals_val_get(input, "TWO_J", i_rep_section=i, i_val=ch%twice_j)
            IF (ch%l < 0 .OR. ch%l > maxfac/2) THEN
               CPABORT("GRPP_CHANNEL requires a supported angular momentum L")
            END IF
            NULLIFY (powers, beta, c, alpha, coeff)
            CALL section_vals_val_get(input, "POWER", i_rep_section=i, i_vals=powers)
            CALL section_vals_val_get(input, "EXPONENT", i_rep_section=i, r_vals=beta)
            CALL section_vals_val_get(input, "COEFFICIENT", i_rep_section=i, r_vals=c)
            IF (.NOT. ALL(ieee_is_finite(beta)) .OR. .NOT. ALL(ieee_is_finite(c))) THEN
               CPABORT("Non-finite GRPP_CHANNEL Gaussian expansion")
            END IF
            IF (SIZE(c) == 0 .OR. SIZE(beta) /= SIZE(c) .OR. SIZE(powers) /= SIZE(c) .OR. &
                ANY(beta <= 0.0_dp) .OR. ANY(powers < -2*ch%l)) THEN
               CPABORT("Invalid GRPP_CHANNEL Gaussian expansion")
            END IF
            ALLOCATE (ch%power, SOURCE=powers)
            ALLOCATE (ch%c, SOURCE=c)
            ALLOCATE (ch%beta, SOURCE=beta)
            CALL section_vals_val_get(input, "CORE_EXPONENT", i_rep_section=i, explicit=has_alpha)
            CALL section_vals_val_get(input, "CORE_COEFFICIENT", i_rep_section=i, explicit=has_coeff)
            IF (ch%twice_j == -1) THEN
               IF (ch%l == 0 .OR. has_alpha .OR. has_coeff) THEN
                  CPABORT("Spin-orbit splitting requires L > 0 and no core orbital")
               END IF
            ELSE
               IF (ch%twice_j < 1 .OR. ABS(ch%twice_j - 2*ch%l) /= 1 .OR. &
                   .NOT. has_alpha .OR. .NOT. has_coeff) THEN
                  CPABORT("Specify TWO_J and the matching outer-core orbital")
               END IF
               CALL section_vals_val_get(input, "CORE_EXPONENT", i_rep_section=i, r_vals=alpha)
               CALL section_vals_val_get(input, "CORE_COEFFICIENT", i_rep_section=i, r_vals=coeff)
               IF (.NOT. ALL(ieee_is_finite(alpha)) .OR. .NOT. ALL(ieee_is_finite(coeff))) THEN
                  CPABORT("Non-finite GRPP_CHANNEL core orbital")
               END IF
               IF (SIZE(alpha) == 0 .OR. SIZE(alpha) /= SIZE(coeff) .OR. ANY(alpha <= 0.0_dp)) THEN
                  CPABORT("Invalid GRPP_CHANNEL core orbital")
               END IF
               ALLOCATE (ch%alpha, SOURCE=alpha)
               ALLOCATE (ch%coeff, SOURCE=coeff)
            END IF
         END ASSOCIATE
      END DO
   END SUBROUTINE read_ecp_channels

! **************************************************************************************************
!> \brief Read explicit Gaussian GenECP or Molpro ECP cards. Neither format
!>        needs a fit. Both list the local term before the angular differences.
!> \param filename External file of element blocks, without basis or job input.
!> \param molpro Read Molpro cards, including optional spin-orbit channels.
!> \param z Atomic number to select.
!> \param para_env Parser communication group.
!> \param pot Scalar potential for the selected element.
!> \param channels Spin-orbit differences, unallocated for scalar data.
! **************************************************************************************************
   SUBROUTINE read_ecp_cards(filename, molpro, z, para_env, pot, channels)
      USE atom_types, ONLY: atom_ecppot_type, ecp_electron_config
      USE cp_parser_methods, ONLY: parser_read_line
      USE cp_parser_types, ONLY: cp_parser_type, parser_create, parser_release
      USE ieee_arithmetic, ONLY: ieee_is_finite
      USE message_passing, ONLY: mp_para_env_type
      USE periodic_table, ONLY: ptable
      USE string_utilities, ONLY: uppercase
      CHARACTER(LEN=*), INTENT(IN)                       :: filename
      LOGICAL, INTENT(IN)                                :: molpro
      INTEGER, INTENT(IN)                                :: z
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(atom_ecppot_type), INTENT(OUT)                :: pot
      TYPE(ecp_rel_channel), ALLOCATABLE, INTENT(OUT)    :: channels(:)

      TYPE(cp_parser_type)                               :: parser
      TYPE(ecp_rel_channel), ALLOCATABLE                 :: block(:)
      CHARACTER(LEN=LEN(parser%input_line))              :: line, pending, label, element
      CHARACTER(LEN=LEN(ptable(z)%symbol))               :: wanted_symbol
      INTEGER                                            :: i, ios, l, nc, nf, nl, np, nso, rows, &
                                                            zero
      LOGICAL                                            :: eof, selected, found

      wanted_symbol = ptable(z)%symbol
      CALL uppercase(wanted_symbol)
      found = .FALSE.
      pending = ""
      CALL parser_create(parser, filename, para_env=para_env, apply_preprocessing=.FALSE.)
      DO
         CALL card(header=.TRUE.)
         IF (eof) EXIT
         nso = 0
         IF (molpro) THEN
            label = ""
            IF (nf == 4) THEN
               READ (line, *, IOSTAT=ios) label, element, nc, nl
               IF (ios /= 0) CPABORT("Invalid MOLECP header in "//TRIM(filename))
            ELSE IF (nf == 5) THEN
               READ (line, *, IOSTAT=ios) label, element, nc, nl, nso
               IF (ios /= 0) CPABORT("Invalid MOLECP header in "//TRIM(filename))
            ELSE
               CPABORT("Expected ECP,element,ncore,lmax[,lso] in "//TRIM(filename))
            END IF
            CALL uppercase(label)
            IF (label /= "ECP") THEN
               CPABORT("Invalid MOLECP header in "//TRIM(filename))
            END IF
         ELSE
            zero = -1
            READ (line, *, IOSTAT=ios) element, zero
            IF (ios /= 0 .OR. nf /= 2 .OR. zero /= 0) THEN
               CPABORT("Expected element and 0 in "//TRIM(filename))
            END IF
            CALL card()
            READ (line, *, IOSTAT=ios) label, nl, nc
            IF (ios /= 0 .OR. nf /= 3) THEN
               CPABORT("Expected name lmax ncore in "//TRIM(filename))
            END IF
         END IF
         CALL uppercase(element)
         selected = element == wanted_symbol
         IF (selected .AND. found) THEN
            CPABORT("Duplicate ECP for "//TRIM(wanted_symbol)//" in "//TRIM(filename))
         END IF
         IF (nc < 0 .OR. (selected .AND. nc >= z) .OR. nl < 0 .OR. nl > SIZE(pot%npot) .OR. &
             nso < 0 .OR. nso > SIZE(pot%npot)) THEN
            CPABORT("Invalid ECP core or channel count in "//TRIM(filename))
         END IF

         ALLOCATE (block(-1:nl + nso - 1))
         rows = 1
         DO l = -1, nl + nso - 1
            IF (.NOT. molpro) CALL card(title=.TRUE.)
            CALL card()
            np = 0
            READ (line, *, IOSTAT=ios) np
            IF (ios /= 0 .OR. nf /= 1 .OR. np < 1) THEN
               CPABORT("Expected a positive ECP expansion length in "//TRIM(filename))
            END IF
            IF (l >= 0 .AND. l < nl) rows = MAX(rows, np)
            ASSOCIATE (ch => block(l))
               ALLOCATE (ch%power(np), ch%beta(np), ch%c(np))
               DO i = 1, np
                  CALL card()
                  READ (line, *, IOSTAT=ios) ch%power(i), ch%beta(i), ch%c(i)
                  IF (ios /= 0 .OR. nf /= 3) THEN
                     CPABORT("Invalid ECP term in "//TRIM(filename))
                  END IF
               END DO
               IF (.NOT. ALL(ieee_is_finite(ch%beta)) .OR. .NOT. ALL(ieee_is_finite(ch%c))) THEN
                  CPABORT("Non-finite ECP parameters in "//TRIM(filename))
               END IF
               IF (ANY(ch%beta <= 0.0_dp) .OR. ANY(ch%power < 0)) THEN
                  CPABORT("Bad ECP power or exponent in "//TRIM(filename))
               END IF
            END ASSOCIATE
         END DO
         IF (selected) THEN
            found = .TRUE.
            pot%pname = filename
            pot%zion = REAL(z - nc, dp)
            CALL ecp_electron_config(pot, z, nc)
            pot%nloc = SIZE(block(-1)%power)
            CALL MOVE_ALLOC(block(-1)%power, pot%nrloc)
            CALL MOVE_ALLOC(block(-1)%beta, pot%bloc)
            CALL MOVE_ALLOC(block(-1)%c, pot%aloc)
            pot%lmax = nl - 1
            ALLOCATE (pot%nrpot(rows, 0:UBOUND(pot%npot, 1)), source=0)
            ALLOCATE (pot%bpot(rows, 0:UBOUND(pot%npot, 1)), pot%apot(rows, 0:UBOUND(pot%npot, 1)), source=0.0_dp)
            DO l = 0, pot%lmax
               np = SIZE(block(l)%power)
               pot%npot(l) = np
               pot%nrpot(:np, l) = block(l)%power
               pot%bpot(:np, l) = block(l)%beta
               pot%apot(:np, l) = block(l)%c
            END DO
            IF (nso > 0) THEN
               ALLOCATE (channels(nso))
               DO l = 1, nso
                  ! Molpro supplies the L.S coefficient, not U(j+) - U(j-).
                  ! The angular contraction below applies 2/(2*l+1).
                  channels(l)%l = l
                  CALL MOVE_ALLOC(block(nl + l - 1)%power, channels(l)%power)
                  CALL MOVE_ALLOC(block(nl + l - 1)%beta, channels(l)%beta)
                  CALL MOVE_ALLOC(block(nl + l - 1)%c, channels(l)%c)
                  channels(l)%c = channels(l)%c*(REAL(l, dp) + 0.5_dp)
               END DO
            END IF
         END IF
         DEALLOCATE (block)
      END DO
      CALL parser_release(parser)
      IF (.NOT. found) THEN
         CPABORT("Missing ECP for "//TRIM(wanted_symbol)//" in "//TRIM(filename))
      END IF

   CONTAINS
! **************************************************************************************************
!> \brief Split Molpro cards at semicolons and reject missing or extra fields.
!> \param header EOF is legal only between element blocks.
!> \param title Skip the free-text GenECP channel title.
! **************************************************************************************************
      SUBROUTINE card(header, title)
         LOGICAL, INTENT(IN), OPTIONAL                      :: header, title

         INTEGER                                            :: j, k
         LOGICAL                                            :: empty_field, in_word

         eof = .FALSE.
         DO
            IF (pending == "") THEN
               CALL parser_read_line(parser, 1, at_end=eof)
               IF (eof) THEN
                  IF (PRESENT(header)) THEN
                     IF (header) RETURN
                  END IF
                  CPABORT("Truncated ECP block in "//TRIM(filename))
               END IF
               pending = parser%input_line
               k = SCAN(pending, "!#")
               IF (k > 0) pending(k:) = " "
            END IF
            k = 0
            IF (molpro) k = INDEX(pending, ";")
            IF (k > 0) THEN
               line = pending(:k - 1)
               pending = pending(k + 1:)
            ELSE
               line = pending
               pending = ""
            END IF
            IF (line /= "") EXIT
         END DO
         IF (PRESENT(title)) THEN
            IF (title) RETURN
         END IF
         ! List-directed READ otherwise accepts null fields, repetition and
         ! early termination, and silently drops a fourth (e.g. SO) column.
         IF (SCAN(line, "/*") /= 0) THEN
            CPABORT("Invalid ECP record in "//TRIM(filename))
         END IF
         nf = 0
         in_word = .FALSE.
         empty_field = .TRUE.
         DO j = 1, LEN_TRIM(line)
            SELECT CASE (line(j:j))
            CASE (",")
               IF (empty_field) THEN
                  CPABORT("Missing ECP field in "//TRIM(filename))
               END IF
               empty_field = .TRUE.
               in_word = .FALSE.
               line(j:j) = " "
            CASE (" ", ACHAR(9))
               in_word = .FALSE.
               line(j:j) = " "
            CASE DEFAULT
               IF (.NOT. in_word) nf = nf + 1
               in_word = .TRUE.
               empty_field = .FALSE.
            END SELECT
         END DO
         IF (empty_field) THEN
            CPABORT("Missing ECP field in "//TRIM(filename))
         END IF
      END SUBROUTINE card
   END SUBROUTINE read_ecp_cards

! **************************************************************************************************
!> \brief Read the starred multi-element GRPP format used by the libgrpp examples.
!>        The last AREP is local. ESOP is the unscaled j difference even for that last l.
!> \param filename File containing orbital and radial expansion blocks.
!> \param z Atomic number to select.
!> \param ncore Number of replaced electrons (not encoded in the file).
!> \param para_env Read on the source rank and broadcast through the CP2K parser.
!> \param pot Scalar potential, including the valence configuration.
!> \param channels Explicit spin-orbit and outer-core differences.
! **************************************************************************************************
   SUBROUTINE read_grpp(filename, z, ncore, para_env, pot, channels)
      USE atom_types, ONLY: atom_ecppot_type, ecp_electron_config
      USE cp_parser_methods, ONLY: parser_read_line
      USE cp_parser_types, ONLY: cp_parser_type, parser_create, parser_release
      USE ieee_arithmetic, ONLY: ieee_is_finite, ieee_quiet_nan, ieee_value
      USE message_passing, ONLY: mp_para_env_type
      CHARACTER(LEN=*), INTENT(IN)                       :: filename
      INTEGER, INTENT(IN)                                :: z, ncore
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(atom_ecppot_type), INTENT(OUT)                :: pot
      TYPE(ecp_rel_channel), ALLOCATABLE, INTENT(OUT)    :: channels(:)

      TYPE expansion
         INTEGER, ALLOCATABLE :: n(:)
         REAL(dp), ALLOCATABLE :: exponent(:), coefficient(:, :)
      END TYPE expansion
      TYPE(expansion), ALLOCATABLE :: orbital(:), radial(:)
      TYPE(cp_parser_type) :: parser
      CHARACTER(LEN=LEN(parser%input_line)) :: line
      INTEGER :: element, norb, nrad, l, np, nc, i, j, ios, rows, count_ch
      LOGICAL :: eof
      REAL(dp) :: missing

      IF (ncore < 0 .OR. ncore >= z) THEN
         CPABORT("Specify GRPP_CORE_ELECTRONS between 0 and Z-1")
      END IF
      missing = ieee_value(0.0_dp, ieee_quiet_nan)
      CALL parser_create(parser, filename, para_env=para_env, apply_preprocessing=.FALSE.)
      DO
         CALL parser_read_line(parser, 1, at_end=eof)
         IF (eof) THEN
            CPABORT("No GRPP entry for this element in "//TRIM(filename))
         END IF
         line = ADJUSTL(parser%input_line)
         IF (line(:1) /= "*") CYCLE
         element = -1
         norb = -1
         nrad = -1
         READ (line(2:), *, IOSTAT=ios) element, norb, nrad
         IF (ios /= 0) THEN
            CPABORT("Expected * Z number_of_orbital_blocks number_of_AREP_blocks")
         END IF
         IF (element == z) EXIT
      END DO
      IF (norb < 0 .OR. norb > nrad .OR. nrad < 1 .OR. nrad > SIZE(pot%npot) + 1) THEN
         CPABORT("Invalid or unsupported GRPP angular block count")
      END IF
      ALLOCATE (orbital(0:norb - 1), radial(0:nrad - 1))
      DO l = 0, norb - 1
         CALL read_size()
         ASSOCIATE (o => orbital(l))
            ALLOCATE (o%exponent(np), o%coefficient(np, nc))
            o%exponent = missing
            o%coefficient = missing
            DO i = 1, np
               CALL parser_read_line(parser, 1)
               READ (parser%input_line, *, IOSTAT=ios) o%exponent(i), o%coefficient(i, :)
               IF (ios /= 0) THEN
                  CPABORT("Malformed GRPP orbital row")
               END IF
            END DO
            CALL validate(o)
         END ASSOCIATE
      END DO

      count_ch = 0
      rows = 1
      DO l = 0, nrad - 1
         CALL read_size()
         ! A file may include inactive pseudospinors and trailing columns.
         ! Only the declared number of outer-core columns is active.
         IF (nc > 0) THEN
            IF (l >= norb) THEN
               CPABORT("Missing GRPP outer-core orbitals")
            END IF
            IF (nc /= SIZE(orbital(l)%coefficient, 2)) THEN
               CPABORT("GRPP outer-core count mismatch")
            END IF
         END IF
         ASSOCIATE (u => radial(l))
            ALLOCATE (u%n(np), u%exponent(np), u%coefficient(np, 2 + nc))
            u%n = -HUGE(i)
            u%exponent = missing
            u%coefficient = missing
            DO i = 1, np
               CALL parser_read_line(parser, 1)
               READ (parser%input_line, *, IOSTAT=ios) u%n(i), u%exponent(i), u%coefficient(i, :)
               IF (ios /= 0) THEN
                  CPABORT("Malformed GRPP potential row")
               END IF
            END DO
            CALL validate(u)
            IF (ANY(u%n < -2*l)) THEN
               CPABORT("Nonintegrable GRPP power")
            END IF
            IF (l == 0 .AND. ANY(u%coefficient(:, 2) /= 0.0_dp)) THEN
               CPABORT("Nonzero s-channel spin splitting")
            END IF
            IF (l < nrad - 1) rows = MAX(rows, np)
            ! An orbital with zero diagonal potential still enters other
            ! orbitals' mixed outer-core matrix elements for the same (l,j).
            count_ch = count_ch + nc
            IF (ANY(u%coefficient(:, 2) /= 0.0_dp)) count_ch = count_ch + 1
         END ASSOCIATE
      END DO
      CALL parser_release(parser)

      pot%pname = filename
      pot%zion = REAL(z - ncore, dp)
      CALL ecp_electron_config(pot, z, ncore)
      pot%lmax = nrad - 2
      ALLOCATE (pot%nrpot(rows, 0:UBOUND(pot%npot, 1)), pot%apot(rows, 0:UBOUND(pot%npot, 1)), &
                pot%bpot(rows, 0:UBOUND(pot%npot, 1)))
      pot%nrpot = 0
      pot%apot = 0.0_dp
      pot%bpot = 0.0_dp
      IF (count_ch > 0) ALLOCATE (channels(count_ch))
      i = 0
      DO l = 0, nrad - 1
         ASSOCIATE (u => radial(l))
            np = SIZE(u%n)
            IF (l == nrad - 1) THEN
               IF (ANY(u%n < 0)) THEN
                  CPABORT("Local GRPP radial powers must be nonnegative")
               END IF
               pot%nloc = np
               ALLOCATE (pot%nrloc, SOURCE=u%n)
               ALLOCATE (pot%aloc, SOURCE=u%coefficient(:, 1))
               ALLOCATE (pot%bloc, SOURCE=u%exponent)
            ELSE
               pot%npot(l) = np
               pot%nrpot(:np, l) = u%n
               pot%apot(:np, l) = u%coefficient(:, 1)
               pot%bpot(:np, l) = u%exponent
            END IF
            DO j = 2, SIZE(u%coefficient, 2)
               IF (j == 2 .AND. ALL(u%coefficient(:, j) == 0.0_dp)) CYCLE
               i = i + 1
               ASSOCIATE (ch => channels(i))
                  ch%l = l
                  ALLOCATE (ch%power, SOURCE=u%n)
                  ALLOCATE (ch%beta, SOURCE=u%exponent)
                  ALLOCATE (ch%c, SOURCE=u%coefficient(:, j))
                  IF (j == 2) CYCLE
                  ! Columns for each n are ordered j=l-1/2, l+1/2. For s only j=1/2 exists.
                  ch%twice_j = ABS(2*l + MERGE(-1, 1, MOD(j, 2) == 1))
                  ALLOCATE (ch%alpha, SOURCE=orbital(l)%exponent)
                  ALLOCATE (ch%coeff, SOURCE=orbital(l)%coefficient(:, j - 2))
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END DO
   CONTAINS
! **************************************************************************************************
!> \brief Read primitive and outer-core column counts for the next angular block.
! **************************************************************************************************
      SUBROUTINE read_size()
         CALL parser_read_line(parser, 1)
         np = -1
         nc = -1
         READ (parser%input_line, *, IOSTAT=ios) np, nc
         IF (ios /= 0 .OR. np < 1 .OR. nc < 0 .OR. nc > HUGE(nc) - 2) THEN
            CPABORT("Invalid GRPP expansion size")
         END IF
      END SUBROUTINE read_size

! **************************************************************************************************
!> \brief Check that every requested column was present and all exponents are positive.
!> \param x Orbital or potential expansion for one angular momentum.
! **************************************************************************************************
      SUBROUTINE validate(x)
         TYPE(expansion), INTENT(IN)                        :: x

         IF (.NOT. ALL(ieee_is_finite(x%exponent)) .OR. .NOT. ALL(ieee_is_finite(x%coefficient))) THEN
            CPABORT("Missing or non-finite GRPP parameter")
         END IF
         IF (ANY(x%exponent <= 0.0_dp)) THEN
            CPABORT("GRPP Gaussian exponents must be positive")
         END IF
      END SUBROUTINE validate
   END SUBROUTINE read_grpp

! **************************************************************************************************
!> \brief Integrate one l block, including all n,n' with the same j. Call outside OpenMP.
!> \param l Angular momentum of this block.
!> \param channels Spin-orbit splitting and/or outer-core differences at this l.
!> \param a Contracted bra basis.
!> \param b Contracted ket basis.
!> \param rac Displacement from bra to potential.
!> \param rbc Displacement from ket to potential.
!> \param block (bra,ket,0:3,0:0 or 0:6). Scalar correction and Im(Lx,Ly,Lz);
!>        last index 0 for values, 1:3 and 4:6 for derivatives on A and B.
! **************************************************************************************************
   SUBROUTINE ecp_relativistic_block(l, channels, a, b, rac, rbc, block)
      USE semilocal_ecp, ONLY: ecp_project_basis, ecp_tail_exponent, ecp_extra_nodes
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      USE semilocal_ecp, ONLY: ecp_rel_device
#endif
      INTEGER, INTENT(IN)                                :: l
      TYPE(ecp_rel_channel), INTENT(IN)                  :: channels(:)
      TYPE(gto_basis_set_type), INTENT(IN)               :: a, b
      REAL(dp), INTENT(IN)                               :: rac(3), rbc(3)
      REAL(dp), INTENT(OUT)                              :: block(:, :, 0:, 0:)

      INTEGER                                            :: axis, d, da, db, degree, first, i, j, &
                                                            k, last, n, na, nb, nc, nd, nm, nq, &
                                                            nr, pass, power, tile
      REAL(dp)                                           :: bound, cutoff, delta, ell, hi, lo, &
                                                            lower, norm, radius, upper, zmax
      REAL(dp), ALLOCATABLE :: metric(:, :), op(:, :, :), pa(:, :, :, :), pb(:, :, :, :), phi(:, :), r(:), &
                          right(:, :), rotated(:, :, :), sa(:, :, :, :), sb(:, :, :, :), SCALE(:, :), u(:, :), w(:), weight(:), x(:)
      TYPE(upf_projector_type)                           :: angular

      na = a%nsgf
      nb = b%nsgf
      nd = UBOUND(block, 4)
      CPASSERT(nd == 0 .OR. nd == 6)
      CPASSERT(ALL(SHAPE(block) == [na, nb, 4, nd + 1]))
      nc = SIZE(channels)
      CPASSERT(l >= 0 .AND. nc > 0)
      nm = 2*l + 1
      degree = MAX(MAXVAL(a%lmax(:a%nset)), MAXVAL(b%lmax(:b%nset))) + MIN(nd, 1)
      CALL upf_projector_angular_init([l], degree, angular)
      ALLOCATE (op(nm, nm, 0:3))
      CALL angular_operators(l, op)
      lo = HUGE(1.0_dp)
      hi = 0.0_dp
      power = 2
      DO i = 1, nc
         ASSOCIATE (ch => channels(i))
            CPASSERT(ALLOCATED(ch%c) .AND. ALLOCATED(ch%power))
            CPASSERT(ALLOCATED(ch%beta))
            CPASSERT(SIZE(ch%c) > 0)
            CPASSERT(SIZE(ch%c) == SIZE(ch%power))
            CPASSERT(SIZE(ch%c) == SIZE(ch%beta))
            CPASSERT(ALL(ch%beta > 0.0_dp) .AND. ALL(ch%power >= -2*l))
            power = MAX(power, MAXVAL(ch%power))
            lo = MIN(lo, MINVAL(ch%beta))
            hi = MAX(hi, MAXVAL(ch%beta))
            IF (ch%twice_j == -1) THEN
               CPASSERT(l > 0)
               CPASSERT(.NOT. ALLOCATED(ch%alpha))
               CPASSERT(.NOT. ALLOCATED(ch%coeff))
            ELSE
               CPASSERT(ch%twice_j > 0 .AND. ABS(ch%twice_j - 2*l) == 1)
               CPASSERT(ALLOCATED(ch%coeff) .AND. ALLOCATED(ch%alpha))
               CPASSERT(SIZE(ch%coeff) > 0)
               CPASSERT(SIZE(ch%coeff) == SIZE(ch%alpha))
               CPASSERT(ALL(ch%alpha > 0.0_dp))
               lo = MIN(lo, MINVAL(ch%alpha))
               hi = MAX(hi, MAXVAL(ch%alpha))
            END IF
         END ASSOCIATE
      END DO
      ! Once a tight Gaussian is below the radial tolerance, it should no
      ! longer limit the panel width. Retain all displaced AO exponents.
      zmax = 0.0_dp
      DO i = 1, a%nset
         zmax = MAX(zmax, MAXVAL(a%zet(:a%npgf(i), i)))
      END DO
      DO i = 1, b%nset
         zmax = MAX(zmax, MAXVAL(b%zet(:b%npgf(i), i)))
      END DO
      ! Use the scalar tail margin and reserve the same polynomial degree for
      ! the Gaussian. Outer-core products use at least 24 nodes per panel.
      nq = MAX(24, MAX(l, degree) + (power + 1)/2 + ecp_extra_nodes)
      cutoff = ecp_tail_exponent + 4*MAX(l, degree) + 2*power
      radius = SQRT(cutoff/lo)
      ALLOCATE (x(nq), w(nq))
      CALL gauss_legendre(nq, x, w)
      DO pass = 1, 2
         lower = 0.0_dp
         nr = 0
         DO WHILE (lower < radius)
            bound = hi
            IF (lower > 0.0_dp) bound = MIN(bound, cutoff/lower**2)
            ! Limit each panel to three Gaussian widths of the tightest active product.
            upper = MIN(radius, lower + 3.0_dp/SQRT(bound + 2*MAX(bound, zmax)))
            CPASSERT(upper > lower)
            IF (pass == 2) THEN
               r(nr + 1:nr + nq) = lower + (upper - lower)*0.5_dp*(1.0_dp + x)
               weight(nr + 1:nr + nq) = 0.5_dp*(upper - lower)*w
            END IF
            lower = upper
            nr = nr + nq
         END DO
         IF (pass == 1) ALLOCATE (r(nr), weight(nr))
      END DO

      ! Column zero holds the spin-orbit metric. The remaining columns
      ! give overlaps with the outer-core spinors and with U times each spinor.
      ALLOCATE (metric(nr, 0:2*nc), phi(nr, nc), u(nr, nc), SCALE(nc, 0:1))
      metric = 0.0_dp
      phi = 0.0_dp
      u = 0.0_dp
      scale = 0.0_dp
      ell = REAL(l, dp) + 1.5_dp
      DO i = 1, nc
         ASSOCIATE (ch => channels(i))
            DO k = 1, SIZE(ch%c)
               IF (ch%c(k) == 0.0_dp) CYCLE
               u(:, i) = u(:, i) + ch%c(k)*r**ch%power(k)*EXP(-ch%beta(k)*r*r)
            END DO
            IF (ch%twice_j == -1) THEN
               metric(:, 0) = metric(:, 0) + (2.0_dp/nm)*weight*u(:, i)
               CYCLE
            END IF
            DO k = 1, SIZE(ch%coeff)
               norm = SQRT(2.0_dp*(2*ch%alpha(k))**ell/GAMMA(ell))
               phi(:, i) = phi(:, i) + ch%coeff(k)*norm*r**l*EXP(-ch%alpha(k)*r*r)
            END DO
            metric(:, i) = weight*r*r*phi(:, i)
            metric(:, nc + i) = weight*u(:, i)*phi(:, i)
            CALL split_j_projector(l, ch%twice_j, SCALE(i, 0), SCALE(i, 1))
         END ASSOCIATE
      END DO
      ! Half of the Hermitian double projection goes on each side.
      DO i = 1, nc
         IF (channels(i)%twice_j == -1) CYCLE
         DO j = 1, nc
            IF (channels(i)%twice_j /= channels(j)%twice_j) CYCLE
            delta = 0.25_dp*SUM(weight*phi(:, i)*phi(:, j)*(u(:, i) + u(:, j)))
            metric(:, nc + i) = metric(:, nc + i) - delta*metric(:, j)
         END DO
      END DO
      DEALLOCATE (phi, u)
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      IF (ecp_rel_device(a, b, rac, rbc, angular, r, metric, scale, op, block)) RETURN
#endif

      ! Tile the radial axis on the host. The outer-core overlaps must
      ! be accumulated over all panels before forming their products.
      block = 0.0_dp
      ALLOCATE (sa(nm, na, 0:nd/2, 2*nc), sb(nm, nb, 0:nd/2, 2*nc), right(nm, nb))
      sa = 0.0_dp
      sb = 0.0_dp
      tile = MIN(nr, 8*nq)
      ALLOCATE (pa(tile, nm, na, 0:nd/2), pb(tile, nm, nb, 0:nd/2), rotated(tile, nm, nb))
      DO first = 1, nr, tile
         last = MIN(nr, first + tile - 1)
         n = last - first + 1
         CALL ecp_project_basis(a, rac, angular, r(first:last), pa(:n, :, :, :))
         CALL ecp_project_basis(b, rbc, angular, r(first:last), pb(:n, :, :, :))
         IF (ANY(scale /= 0.0_dp)) THEN
            CALL DGEMM("T", "N", nm*na*(nd/2 + 1), 2*nc, n, 1.0_dp, pa, tile, metric(first, 1), nr, 1.0_dp, sa, nm*na*(nd/2 + 1))
            CALL DGEMM("T", "N", nm*nb*(nd/2 + 1), 2*nc, n, 1.0_dp, pb, tile, metric(first, 1), nr, 1.0_dp, sb, nm*nb*(nd/2 + 1))
         END IF
         IF (ALL(metric(first:last, 0) == 0.0_dp)) CYCLE
         DO axis = 1, 3
            DO db = 0, nd/2
               rotated = 0.0_dp
               DO j = 1, nb
                  DO i = 1, nm
                     DO k = 1, nm
                        IF (op(i, k, axis) == 0.0_dp) CYCLE
                        rotated(:n, i, j) = rotated(:n, i, j) + op(i, k, axis)*pb(:n, k, j, db)
                     END DO
                     rotated(:n, i, j) = rotated(:n, i, j)*metric(first:last, 0)
                  END DO
               END DO
               DO da = 0, MERGE(nd/2, 0, db == 0)
                  d = MERGE(da, db + 3, db == 0)
                  IF (n < tile) pa(n + 1:, :, :, da) = 0.0_dp
                  CALL DGEMM("T", "N", na, nb, tile*nm, 1.0_dp, pa(1, 1, 1, da), tile*nm, rotated, tile*nm, &
                             1.0_dp, block(:, :, axis, d), na)
               END DO
            END DO
         END DO
      END DO
      DO i = 1, nc
         IF (channels(i)%twice_j == -1) CYCLE
         DO axis = 0, 3
            DO d = 0, nd
               da = MERGE(d, 0, d <= 3)
               db = MAX(0, d - 3)
               right(:, :) = MATMUL(op(:, :, axis), sb(:, :, db, i))
               block(:, :, axis, d) = block(:, :, axis, d) + SCALE(i, MIN(axis, 1))*MATMUL(TRANSPOSE(sa(:, :, da, nc + i)), right)
               right(:, :) = MATMUL(op(:, :, axis), sb(:, :, db, nc + i))
               block(:, :, axis, d) = block(:, :, axis, d) + SCALE(i, MIN(axis, 1))*MATMUL(TRANSPOSE(sa(:, :, da, i)), right)
            END DO
         END DO
      END DO
   END SUBROUTINE ecp_relativistic_block
END MODULE relativistic_ecp
