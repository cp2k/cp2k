!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines that process Quantum Espresso UPF files.
!> \par History
!>    * 07.2018 CP2K-SIRIUS interface [Juerg Hutter]
!>    * 02.2016 created [Juerg Hutter]
! **************************************************************************************************
MODULE atom_upf
   USE cp_parser_methods,               ONLY: parser_get_next_line,&
                                              parser_get_object,&
                                              parser_test_next_token
   USE cp_parser_types,                 ONLY: cp_parser_type,&
                                              parser_create,&
                                              parser_release
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE periodic_table,                  ONLY: get_ptable_info,&
                                              ptable
   USE upf_types,                       ONLY: atom_upfpot_type,&
                                              split_j_projector,&
                                              upf_gipaw_orbitals_type,&
                                              upf_partial_waves_type,&
                                              upf_radial_weights,&
                                              upf_release
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE
   PUBLIC :: atom_read_upf, atom_upfpot_type, atom_release_upf, upf_radial_weights, &
             upf_partial_waves_type

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'atom_upf'

! **************************************************************************************************

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param pot ...
!> \param upf_filename ...
!> \param read_header ...
!> \param read_augmentation Import scalar USPP augmentation and optional full partial waves explicitly.
!>        This reader option does not enable USPP in a calculation method.
!> \param read_paw Import original scalar PAW one-center data and optional GIPAW orbitals.
! **************************************************************************************************
   SUBROUTINE atom_read_upf(pot, upf_filename, read_header, read_augmentation, read_paw)

      TYPE(atom_upfpot_type)                             :: pot
      CHARACTER(LEN=*), INTENT(IN)                       :: upf_filename
      LOGICAL, INTENT(IN), OPTIONAL                      :: read_header, read_augmentation, read_paw

      CHARACTER(LEN=2)                                   :: symbol
      INTEGER                                            :: l, ncore, nel
      LOGICAL                                            :: readall, readaug, readpaw

      IF (PRESENT(read_header)) THEN
         readall = .NOT. read_header
      ELSE
         readall = .TRUE.
      END IF
      readaug = .FALSE.
      IF (PRESENT(read_augmentation)) readaug = read_augmentation
      readpaw = .FALSE.
      IF (PRESENT(read_paw)) readpaw = read_paw
      readaug = readaug .OR. readpaw

      ! filename
      pot%filename = ADJUSTL(TRIM(upf_filename))

      ! Ignore json potentials as SIRIUS will parse those on its own.
      l = LEN_TRIM(pot%filename)
      IF (l >= 5) THEN
         IF (pot%filename(l - 4:l) == '.json') THEN
            pot%zion = 0.0_dp
            RETURN
         END IF
      END IF

      CALL atom_read_upf_v2(pot, upf_filename, readall, readaug, readpaw)

      ! set up econf
      IF (SUM(pot%econf) == 0) THEN
         symbol = ADJUSTL(TRIM(pot%symbol))
         CALL get_ptable_info(symbol, number=ncore)
         pot%econf(0:3) = ptable(ncore)%e_conv(0:3)
         nel = NINT(ncore - pot%zion)
         SELECT CASE (nel)
         CASE DEFAULT
            CPABORT("Unknown Core State")
         CASE (0)
            ! no core electron
         CASE (2)
            pot%econf(0:3) = pot%econf(0:3) - ptable(2)%e_conv(0:3)
         CASE (10)
            pot%econf(0:3) = pot%econf(0:3) - ptable(10)%e_conv(0:3)
         CASE (12)
            ! [Ne] 3s2 core, with 3p semicore in the valence (e.g. GBRV Ga).
            pot%econf(0:3) = pot%econf(0:3) - ptable(10)%e_conv(0:3) - [2, 0, 0, 0]
         CASE (18)
            pot%econf(0:3) = pot%econf(0:3) - ptable(18)%e_conv(0:3)
         CASE (28)
            pot%econf(0:3) = pot%econf(0:3) - ptable(18)%e_conv(0:3)
            pot%econf(2) = pot%econf(2) - 10
         CASE (30)
            ! [Ar] 3d10 4s2 core, with 4p semicore in the valence (e.g. GBRV Pd).
            pot%econf(0:3) = pot%econf(0:3) - ptable(18)%e_conv(0:3) - [2, 0, 10, 0]
         CASE (36)
            pot%econf(0:3) = pot%econf(0:3) - ptable(36)%e_conv(0:3)
         CASE (46)
            pot%econf(0:3) = pot%econf(0:3) - ptable(36)%e_conv(0:3)
            pot%econf(2) = pot%econf(2) - 10
         CASE (54)
            pot%econf(0:3) = pot%econf(0:3) - ptable(54)%e_conv(0:3)
         CASE (60)
            pot%econf(0:3) = pot%econf(0:3) - ptable(36)%e_conv(0:3)
            pot%econf(2) = pot%econf(2) - 10
            pot%econf(3) = pot%econf(3) - 14
         CASE (62)
            ! [Kr] 4d10 4f14 5s2 core, with 5p semicore in the valence (e.g. Pt).
            pot%econf(0:3) = pot%econf(0:3) - [10, 18, 20, 14]
         CASE (68)
            pot%econf(0:3) = pot%econf(0:3) - ptable(54)%e_conv(0:3)
            pot%econf(3) = pot%econf(3) - 14
         CASE (78)
            pot%econf(0:3) = pot%econf(0:3) - ptable(54)%e_conv(0:3)
            pot%econf(2) = pot%econf(2) - 10
            pot%econf(3) = pot%econf(3) - 14
         END SELECT
         !
         CPASSERT(ALL(pot%econf >= 0))
      END IF

      ! name
      IF (pot%pname == "") THEN
         pot%pname = ADJUSTL(TRIM(pot%symbol))
      END IF

   END SUBROUTINE atom_read_upf

! **************************************************************************************************
!> \brief ...
!> \param pot ...
!> \param upf_filename ...
!> \param readall ...
!> \param readaug Read scalar augmentation arrays.
!> \param readpaw Read original PAW one-center data.
! **************************************************************************************************
   SUBROUTINE atom_read_upf_v2(pot, upf_filename, readall, readaug, readpaw)

      TYPE(atom_upfpot_type)                             :: pot
      CHARACTER(LEN=*), INTENT(IN)                       :: upf_filename
      LOGICAL, INTENT(IN)                                :: readall, readaug, readpaw

      CHARACTER(LEN=default_string_length)               :: nametag
      INTEGER                                            :: ib, ntag
      LOGICAL                                            :: at_end
      TYPE(cp_parser_type)                               :: parser

      ntag = 0
      CALL parser_create(parser, upf_filename, apply_preprocessing=.FALSE.)
      DO
         at_end = .FALSE.
         CALL parser_get_next_line(parser, 1, at_end)
         IF (at_end) EXIT
         CALL parser_get_object(parser, nametag, lower_to_upper=.TRUE.)
         IF (nametag(1:1) /= "<") CYCLE
         IF (ntag == 0) THEN
            ! we are looking for UPF tag
            IF (nametag(2:4) == "UPF") THEN
               CALL parser_get_object(parser, nametag, lower_to_upper=.TRUE.)
               ! read UPF file version
               CALL parser_get_object(parser, nametag, lower_to_upper=.TRUE.)
               pot%version = TRIM(nametag)
               CPASSERT(nametag(1:5) == "2.0.1")
               CALL parser_get_object(parser, nametag, lower_to_upper=.TRUE.)
               CPASSERT(nametag(1:1) == ">")
               ntag = 1
            END IF
         ELSE IF (ntag == 1) THEN
            ! we are looking for 1st level tags
            IF (nametag(2:8) == "PP_INFO") THEN
               CPASSERT(nametag(9:9) == ">")
               CALL upf_info_section(parser, pot)
            ELSE IF (nametag(2:10) == "PP_HEADER") THEN
               IF (.NOT. (nametag(11:11) == ">")) THEN
                  CALL upf_header_option(parser, pot)
               END IF
               IF (readaug .AND. pot%is_ultrasoft .AND. .NOT. pot%is_paw .AND. pot%has_wfc) THEN
                  CPASSERT(.NOT. ALLOCATED(pot%partial_waves))
                  ALLOCATE (pot%partial_waves)
               END IF
               IF (readpaw .AND. pot%is_paw) THEN
                  IF (pot%has_so) THEN
                     CPABORT("Native PAW import requires scalar-relativistic data")
                  END IF
                  CPASSERT(.NOT. ALLOCATED(pot%paw))
                  ALLOCATE (pot%paw)
               END IF
            ELSE IF (nametag(2:8) == "PP_MESH") THEN
               IF (.NOT. (nametag(9:9) == ">")) THEN
                  CALL upf_mesh_option(parser, pot)
               END IF
               CALL upf_mesh_section(parser, pot)
            ELSE IF (nametag(2:8) == "PP_NLCC") THEN
               IF (nametag(9:9) == ">") THEN
                  CALL upf_nlcc_section(parser, pot, .FALSE.)
               ELSE
                  CALL upf_nlcc_section(parser, pot, .TRUE.)
               END IF
            ELSE IF (nametag(2:10) == "PP_TAUMOD") THEN
               CPASSERT(pot%mesh_size > 0 .AND. .NOT. ALLOCATED(pot%tau_nlcc))
               ALLOCATE (pot%tau_nlcc(pot%mesh_size))
               CALL upf_real_array(parser, nametag, pot%tau_nlcc, convention=pot%tau_nlcc_convention)
            ELSE IF (nametag(2:11) == "PP_TAUATOM") THEN
               CPASSERT(pot%mesh_size > 0 .AND. .NOT. ALLOCATED(pot%tau_atom))
               ALLOCATE (pot%tau_atom(pot%mesh_size))
               CALL upf_real_array(parser, nametag, pot%tau_atom, convention=pot%tau_atom_convention)
            ELSE IF (nametag(2:9) == "PP_LOCAL") THEN
               IF (nametag(10:10) == ">") THEN
                  CALL upf_local_section(parser, pot, .FALSE.)
               ELSE
                  CALL upf_local_section(parser, pot, .TRUE.)
               END IF
            ELSE IF (nametag(2:12) == "PP_NONLOCAL") THEN
               CPASSERT(nametag(13:13) == ">")
               CALL upf_nonlocal_section(parser, pot, readaug .AND. (.NOT. pot%is_paw .OR. readpaw))
            ELSE IF (nametag(2:13) == "PP_SEMILOCAL") THEN
               CALL upf_semilocal_section(parser, pot)
            ELSE IF (nametag == "<PP_SPIN_ORB>") THEN
               IF (pot%has_so .AND. pot%pseudo_type == "NC") CALL upf_spin_orbit_section(parser, pot)
            ELSE IF (nametag(2:9) == "PP_PSWFC") THEN
               ! skip section for now
            ELSE IF (nametag(2:12) == "PP_FULL_WFC") THEN
               IF (ALLOCATED(pot%partial_waves)) THEN
                  CALL upf_full_wfc_section(parser, pot%partial_waves, nametag, pot%mesh_size, pot%number_of_proj)
               END IF
               IF (ALLOCATED(pot%paw)) THEN
                  CALL upf_full_wfc_section(parser, pot%paw, nametag, pot%mesh_size, pot%number_of_proj)
               END IF
            ELSE IF (nametag(2:11) == "PP_RHOATOM") THEN
               ! skip section for now
            ELSE IF (nametag(2:7) == "PP_PAW") THEN
               IF (ALLOCATED(pot%paw)) CALL upf_paw_section(parser, pot)
            ELSE IF (nametag == "<PP_GIPAW" .OR. nametag == "<PP_GIPAW>") THEN
               IF (ALLOCATED(pot%paw)) CALL upf_gipaw_section(parser, pot, nametag)
            ELSE IF (nametag(2:6) == "/UPF>") THEN
               EXIT
            END IF
         END IF
      END DO
      CALL parser_release(parser)

      CPASSERT(ntag > 0)

      IF (pot%has_so .AND. pot%pseudo_type == "NC" .AND. pot%number_of_proj > 0) THEN
         IF (.NOT. ALLOCATED(pot%dion_so)) THEN
            CPABORT("Fully relativistic NC UPF requires PP_SPIN_ORB")
         END IF
      END IF

      ! rescale projectors
      IF (ALLOCATED(pot%beta)) THEN
         CPASSERT(ALLOCATED(pot%r) .AND. ALLOCATED(pot%rab))
         DO ib = 1, pot%number_of_proj
            IF (pot%r(1) == 0.0_dp) THEN
               pot%beta(2:, ib) = pot%beta(2:, ib)/pot%r(2:)
            ELSE
               pot%beta(:, ib) = pot%beta(:, ib)/pot%r(:)
            END IF
         END DO
      END IF

      ! test for not supported options
      IF (readall) THEN
         IF (pot%is_ultrasoft .AND. .NOT. readaug) THEN
            CPABORT("UPF ultrasoft pseudopotential not implemented")
         END IF
         IF (pot%is_paw .AND. .NOT. readpaw) THEN
            CPABORT("UPF PAW potential not implemented")
         END IF
      END IF
      IF (readaug .AND. (pot%is_ultrasoft .OR. pot%is_paw) .AND. (.NOT. pot%is_paw .OR. readpaw)) THEN
         CPASSERT(ALLOCATED(pot%qij) .AND. ALLOCATED(pot%qijl))
      END IF

      IF (ALLOCATED(pot%paw)) THEN
         CPASSERT(ALLOCATED(pot%paw%ae_wfc) .AND. ALLOCATED(pot%paw%ps_wfc))
         CPASSERT(ALLOCATED(pot%paw%occupations) .AND. ALLOCATED(pot%paw%rho_core))
         CPASSERT(ALLOCATED(pot%paw%vlocal) .AND. ALLOCATED(pot%paw%multipoles))
         CPASSERT(ALL(pot%paw%angular_momenta == pot%lbeta))
         CPASSERT(ALL(ieee_is_finite(pot%qij)) .AND. ALL(ieee_is_finite(pot%qijl)))
      END IF

      IF (ALLOCATED(pot%partial_waves)) THEN
         CPASSERT(ALLOCATED(pot%partial_waves%ae_wfc))
         CPASSERT(ALLOCATED(pot%partial_waves%ps_wfc))
         CPASSERT(ALL(pot%partial_waves%angular_momenta == pot%lbeta))
      END IF

   END SUBROUTINE atom_read_upf_v2

! **************************************************************************************************
!> \brief Resolve j-dependent NC projectors once, including off-diagonal radial couplings.
!> \param parser UPF input positioned at PP_SPIN_ORB.
!> \param pot On return, ATOM and scalar Quickstep both see the spin-averaged D.
! **************************************************************************************************
   SUBROUTINE upf_spin_orbit_section(parser, pot)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type), INTENT(INOUT)              :: pot

      CHARACTER(LEN=*), PARAMETER                        :: prefix = "<PP_RELBETA."

      CHARACTER(LEN=default_string_length)               :: key, tag
      INTEGER                                            :: i, ib, ios, j, l, n
      INTEGER, ALLOCATABLE                               :: twice_j(:)
      LOGICAL                                            :: at_end
      REAL(dp)                                           :: scalar, spin_orbit, total_j

      n = pot%number_of_proj
      IF (n == 0) RETURN
      IF (.NOT. ALLOCATED(pot%dion) .OR. ALLOCATED(pot%dion_so)) THEN
         CPABORT("Expected one PP_SPIN_ORB section after PP_NONLOCAL")
      END IF
      ALLOCATE (twice_j(n), SOURCE=0)
      DO
         CALL upf_next_line(parser, at_end)
         IF (at_end) THEN
            CPABORT("Unterminated PP_SPIN_ORB section")
         END IF
         CALL parser_get_object(parser, tag, lower_to_upper=.TRUE.)
         IF (tag == "</PP_SPIN_ORB>") EXIT
         IF (tag(:LEN(prefix)) /= prefix) CYCLE
         READ (tag(LEN(prefix) + 1:), *, IOSTAT=ios) i
         IF (ios /= 0) THEN
            CPABORT("Malformed PP_RELBETA index")
         END IF
         IF (i < 1 .OR. i > n) THEN
            CPABORT("Invalid PP_RELBETA index")
         END IF
         IF (twice_j(i) /= 0) THEN
            CPABORT("Duplicate PP_RELBETA index")
         END IF
         ib = i
         l = -1
         total_j = -1.0_dp
         DO
            IF (parser_test_next_token(parser) == "EOL") THEN
               CALL upf_next_line(parser, at_end)
               IF (at_end) THEN
                  CPABORT("Unterminated PP_RELBETA tag")
               END IF
            END IF
            CALL parser_get_object(parser, key, lower_to_upper=.TRUE.)
            SELECT CASE (key)
            CASE ("/>", ">")
               EXIT
            CASE ("INDEX")
               CALL parser_get_object(parser, ib)
            CASE ("LLL")
               CALL parser_get_object(parser, l)
            CASE ("JJJ")
               CALL parser_get_object(parser, total_j)
            CASE DEFAULT
               CPABORT("Unknown PP_RELBETA attribute "//TRIM(key))
            END SELECT
         END DO
         IF (ib /= i .OR. l /= pot%lbeta(i) .OR. l < 0) THEN
            CPABORT("PP_RELBETA disagrees with PP_BETA")
         END IF
         IF (.NOT. ieee_is_finite(total_j)) THEN
            CPABORT("Non-finite j in PP_RELBETA")
         END IF
         IF (total_j < 0.5_dp .OR. ABS(total_j - l) /= 0.5_dp) THEN
            CPABORT("Expected j=l+/-1/2 in PP_RELBETA")
         END IF
         twice_j(i) = NINT(2*total_j)
      END DO
      IF (ANY(twice_j == 0)) THEN
         CPABORT("Missing PP_RELBETA for NC projector")
      END IF
      IF (.NOT. ALL(ieee_is_finite(pot%dion))) THEN
         CPABORT("Non-finite PP_DIJ in fully relativistic NC UPF")
      END IF
      IF (MAXVAL(ABS(pot%dion - TRANSPOSE(pot%dion))) > 1.e-12_dp*MAX(1.0_dp, MAXVAL(ABS(pot%dion)))) THEN
         CPABORT("Non-symmetric PP_DIJ in fully relativistic NC UPF")
      END IF
      pot%dion(:, :) = 0.5_dp*(pot%dion + TRANSPOSE(pot%dion))
      ALLOCATE (pot%dion_so(n, n), SOURCE=0.0_dp)
      DO i = 1, n
         CALL split_j_projector(pot%lbeta(i), twice_j(i), scalar, spin_orbit)
         DO j = 1, n
            IF (pot%lbeta(i) /= pot%lbeta(j) .OR. twice_j(i) /= twice_j(j)) THEN
               IF (ABS(pot%dion(i, j)) > 1.e-12_dp) THEN
                  CPABORT("PP_DIJ couples different (l,j) sectors")
               END IF
               pot%dion(i, j) = 0.0_dp
            END IF
            pot%dion_so(i, j) = spin_orbit*pot%dion(i, j)
            pot%dion(i, j) = scalar*pot%dion(i, j)
         END DO
      END DO
   END SUBROUTINE upf_spin_orbit_section

! **************************************************************************************************
!> \brief ...
!> \param parser ...
!> \param pot ...
! **************************************************************************************************
   SUBROUTINE upf_info_section(parser, pot)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type)                             :: pot

      CHARACTER(LEN=default_string_length)               :: line, string
      INTEGER                                            :: icount, iline
      LOGICAL                                            :: at_end

      icount = 0
      DO
         CALL parser_get_next_line(parser, 1, at_end)
         CPASSERT(.NOT. at_end)
         iline = parser%buffer%present_line_number
         line = TRIM(parser%buffer%input_lines(iline))
         CALL parser_get_object(parser, string)
         IF (string(1:10) == "</PP_INFO>") EXIT
         icount = icount + 1
         IF (icount > pot%maxinfo) CYCLE
         pot%info(icount) = line
      END DO
      pot%maxinfo = icount

   END SUBROUTINE upf_info_section

! **************************************************************************************************
!> \brief ...
!> \param parser ...
!> \param pot ...
! **************************************************************************************************
   SUBROUTINE upf_header_option(parser, pot)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type)                             :: pot

      CHARACTER(LEN=1)                                   :: quote
      CHARACTER(LEN=default_string_length)               :: string
      INTEGER                                            :: value_start
      LOGICAL                                            :: at_end

      quote = parser%quote_character
      DO
         IF (parser_test_next_token(parser) == "EOL") THEN
            CALL parser_get_next_line(parser, 1, at_end)
            CPASSERT(.NOT. at_end)
         END IF
         CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
         IF (string == "/>") EXIT
         ! Legacy UPFs can enclose header values containing double quotes in single quotes.
         IF (parser%icol < LEN(parser%input_line)) THEN
            value_start = VERIFY(parser%input_line(parser%icol + 1:), " "//ACHAR(9)//TRIM(parser%separators))
            IF (value_start > 0) THEN
               value_start = value_start + parser%icol
               IF (parser%input_line(value_start:value_start) == "'") parser%quote_character = "'"
            END IF
         END IF
         SELECT CASE (string)
         CASE ("GENERATED")
            CALL parser_get_object(parser, pot%generated, allow_empty=.TRUE.)
         CASE ("AUTHOR")
            CALL parser_get_object(parser, pot%author, allow_empty=.TRUE.)
         CASE ("DATE")
            CALL parser_get_object(parser, pot%date, allow_empty=.TRUE.)
         CASE ("COMMENT")
            CALL parser_get_object(parser, pot%comment, allow_empty=.TRUE.)
         CASE ("ELEMENT")
            CALL parser_get_object(parser, pot%symbol)
            CPASSERT(2 <= LEN(pot%symbol))
         CASE ("PSEUDO_TYPE")
            CALL parser_get_object(parser, pot%pseudo_type)
         CASE ("RELATIVISTIC")
            CALL parser_get_object(parser, pot%relativistic)
         CASE ("IS_ULTRASOFT")
            CALL parser_get_object(parser, pot%is_ultrasoft)
         CASE ("IS_PAW")
            CALL parser_get_object(parser, pot%is_paw)
         CASE ("IS_COULOMB")
            CALL parser_get_object(parser, pot%is_coulomb)
         CASE ("HAS_SO")
            CALL parser_get_object(parser, pot%has_so)
         CASE ("HAS_WFC")
            CALL parser_get_object(parser, pot%has_wfc)
         CASE ("HAS_GIPAW")
            CALL parser_get_object(parser, pot%has_gipaw)
         CASE ("PAW_AS_GIPAW")
            CALL parser_get_object(parser, pot%paw_as_gipaw)
         CASE ("CORE_CORRECTION")
            CALL parser_get_object(parser, pot%core_correction)
         CASE ("WITH_METAGGA_INFO")
            CALL parser_get_object(parser, pot%with_metagga_info)
         CASE ("FUNCTIONAL")
            CALL parser_get_object(parser, pot%functional)
         CASE ("Z_VALENCE")
            CALL parser_get_object(parser, pot%zion)
         CASE ("TOTAL_PSENERGY")
            CALL parser_get_object(parser, pot%total_psenergy)
         CASE ("WFC_CUTOFF")
            CALL parser_get_object(parser, pot%wfc_cutoff)
         CASE ("RHO_CUTOFF")
            CALL parser_get_object(parser, pot%rho_cutoff)
         CASE ("L_MAX")
            CALL parser_get_object(parser, pot%l_max)
         CASE ("L_MAX_RHO")
            CALL parser_get_object(parser, pot%l_max_rho)
         CASE ("L_LOCAL")
            CALL parser_get_object(parser, pot%l_local)
         CASE ("MESH_SIZE")
            CALL parser_get_object(parser, pot%mesh_size)
         CASE ("NUMBER_OF_WFC")
            CALL parser_get_object(parser, pot%number_of_wfc)
         CASE ("NUMBER_OF_PROJ")
            CALL parser_get_object(parser, pot%number_of_proj)
         CASE DEFAULT
            CPABORT("Unknown UPF header attribute "//TRIM(string))
         END SELECT
         parser%quote_character = quote
      END DO

   END SUBROUTINE upf_header_option

! **************************************************************************************************
!> \brief ...
!> \param parser ...
!> \param pot ...
! **************************************************************************************************
   SUBROUTINE upf_mesh_option(parser, pot)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type)                             :: pot

      CHARACTER(LEN=default_string_length)               :: string
      INTEGER                                            :: jj
      LOGICAL                                            :: at_end

      DO
         IF (parser_test_next_token(parser) == "EOL") THEN
            CALL parser_get_next_line(parser, 1, at_end)
            CPASSERT(.NOT. at_end)
         END IF
         CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
         IF (string == ">") EXIT
         SELECT CASE (string)
         CASE ("DX")
            CALL parser_get_object(parser, pot%dx)
         CASE ("XMIN")
            CALL parser_get_object(parser, pot%xmin)
         CASE ("RMAX")
            CALL parser_get_object(parser, pot%rmax)
         CASE ("MESH")
            CALL parser_get_object(parser, jj)
            CPASSERT(pot%mesh_size == jj)
         CASE ("ZMESH")
            CALL parser_get_object(parser, pot%zmesh)
         CASE DEFAULT
            CPABORT("Unknown UPF PP_MESH option <"//TRIM(string)//"> found")
         END SELECT

      END DO

   END SUBROUTINE upf_mesh_option

! **************************************************************************************************
!> \brief ...
!> \param parser ...
!> \param pot ...
! **************************************************************************************************
   SUBROUTINE upf_mesh_section(parser, pot)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type)                             :: pot

      CHARACTER(LEN=default_string_length)               :: line, string, string2
      INTEGER                                            :: icount, m, mc, ms
      LOGICAL                                            :: at_end

      DO
         CALL parser_get_next_line(parser, 1, at_end)
         CPASSERT(.NOT. at_end)
         CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
         SELECT CASE (string)
         CASE ("<PP_R", "<PP_R>")
            m = pot%mesh_size
            ms = pot%mesh_size
            mc = 1
            IF (string /= "<PP_R>") THEN
               ! options
               DO
                  IF (parser_test_next_token(parser) == "EOL") THEN
                     CALL parser_get_next_line(parser, 1, at_end)
                     CPASSERT(.NOT. at_end)
                  END IF
                  CALL parser_get_object(parser, string2, lower_to_upper=.TRUE.)
                  IF (string2 == ">") EXIT
                  SELECT CASE (string2)
                  CASE ("TYPE")
                     CALL parser_get_object(parser, line, lower_to_upper=.TRUE.)
                     CPASSERT(line == "REAL")
                  CASE ("SIZE")
                     CALL parser_get_object(parser, ms)
                     CPASSERT(ms <= m)
                  CASE ("COLUMNS")
                     CALL parser_get_object(parser, mc)
                  CASE DEFAULT
                     CPABORT("Unknown UPF PP_R option <"//TRIM(string2)//"> found")
                  END SELECT
               END DO
            END IF
            ALLOCATE (pot%r(m))
            pot%r = 0.0_dp
            icount = 1
            DO WHILE (icount <= ms)
               IF (parser_test_next_token(parser) == "EOL") THEN
                  CALL parser_get_next_line(parser, 1, at_end)
                  CPASSERT(.NOT. at_end)
               ELSE
                  CALL parser_get_object(parser, pot%r(icount))
                  icount = icount + 1
               END IF
            END DO
         CASE ("<PP_RAB", "<PP_RAB>")
            m = pot%mesh_size
            ms = pot%mesh_size
            mc = 1
            IF (string /= "<PP_RAB>") THEN
               ! options
               DO
                  IF (parser_test_next_token(parser) == "EOL") THEN
                     CALL parser_get_next_line(parser, 1, at_end)
                     CPASSERT(.NOT. at_end)
                  END IF
                  CALL parser_get_object(parser, string2, lower_to_upper=.TRUE.)
                  IF (string2 == ">") EXIT
                  SELECT CASE (string2)
                  CASE ("TYPE")
                     CALL parser_get_object(parser, line, lower_to_upper=.TRUE.)
                     CPASSERT(line == "REAL")
                  CASE ("SIZE")
                     CALL parser_get_object(parser, ms)
                     CPASSERT(ms <= m)
                  CASE ("COLUMNS")
                     CALL parser_get_object(parser, mc)
                  CASE DEFAULT
                     CPABORT("Unknown UPF PP_RAB option <"//TRIM(string2)//"> found")
                  END SELECT
               END DO
            END IF
            ALLOCATE (pot%rab(m))
            pot%rab = 0.0_dp
            icount = 1
            DO WHILE (icount <= ms)
               IF (parser_test_next_token(parser) == "EOL") THEN
                  CALL parser_get_next_line(parser, 1, at_end)
                  CPASSERT(.NOT. at_end)
               ELSE
                  CALL parser_get_object(parser, pot%rab(icount))
                  icount = icount + 1
               END IF
            END DO
         CASE ("</PP_MESH>")
            EXIT
         CASE DEFAULT
            !
         END SELECT
      END DO

   END SUBROUTINE upf_mesh_section

! **************************************************************************************************
!> \brief ...
!> \param parser ...
!> \param pot ...
!> \param options ...
! **************************************************************************************************
   SUBROUTINE upf_nlcc_section(parser, pot, options)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type)                             :: pot
      LOGICAL, INTENT(IN)                                :: options

      CHARACTER(LEN=default_string_length)               :: line, string
      INTEGER                                            :: icount, m, mc, ms
      LOGICAL                                            :: at_end

      m = pot%mesh_size
      ms = m
      mc = 1
      IF (options) THEN
         DO
            IF (parser_test_next_token(parser) == "EOL") THEN
               CALL parser_get_next_line(parser, 1, at_end)
               CPASSERT(.NOT. at_end)
            END IF
            CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
            IF (string == ">") EXIT
            SELECT CASE (string)
            CASE ("TYPE")
               CALL parser_get_object(parser, line, lower_to_upper=.TRUE.)
               CPASSERT(line == "REAL")
            CASE ("SIZE")
               CALL parser_get_object(parser, ms)
               CPASSERT(ms <= m)
            CASE ("COLUMNS")
               CALL parser_get_object(parser, mc)
            CASE DEFAULT
               CPABORT("Unknown UPF PP_NLCC option <"//TRIM(string)//"> found")
            END SELECT
         END DO
      END IF

      ALLOCATE (pot%rho_nlcc(m))
      pot%rho_nlcc = 0.0_dp
      icount = 1
      DO WHILE (icount <= ms)
         IF (parser_test_next_token(parser) == "EOL") THEN
            CALL parser_get_next_line(parser, 1, at_end)
            CPASSERT(.NOT. at_end)
         ELSE
            CALL parser_get_object(parser, pot%rho_nlcc(icount))
            icount = icount + 1
         END IF
      END DO

      CALL parser_get_next_line(parser, 1, at_end)
      CPASSERT(.NOT. at_end)
      CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
      CPASSERT(string == "</PP_NLCC>")

   END SUBROUTINE upf_nlcc_section

! **************************************************************************************************
!> \brief ...
!> \param parser ...
!> \param pot ...
!> \param options ...
! **************************************************************************************************
   SUBROUTINE upf_local_section(parser, pot, options)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type)                             :: pot
      LOGICAL, INTENT(IN)                                :: options

      CHARACTER(LEN=default_string_length)               :: line, string
      INTEGER                                            :: icount, m, mc, ms
      LOGICAL                                            :: at_end

      m = pot%mesh_size
      ms = m
      mc = 1
      IF (options) THEN
         DO
            IF (parser_test_next_token(parser) == "EOL") THEN
               CALL parser_get_next_line(parser, 1, at_end)
               CPASSERT(.NOT. at_end)
            END IF
            CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
            IF (string == ">") EXIT
            SELECT CASE (string)
            CASE ("TYPE")
               CALL parser_get_object(parser, line, lower_to_upper=.TRUE.)
               CPASSERT(line == "REAL")
            CASE ("SIZE")
               CALL parser_get_object(parser, ms)
               CPASSERT(ms <= m)
            CASE ("COLUMNS")
               CALL parser_get_object(parser, mc)
            CASE DEFAULT
               CPABORT("Unknown UPF PP_LOCAL option <"//TRIM(string)//"> found")
            END SELECT
         END DO
      END IF

      ALLOCATE (pot%vlocal(m))
      pot%vlocal = 0.0_dp
      icount = 1
      DO WHILE (icount <= ms)
         IF (parser_test_next_token(parser) == "EOL") THEN
            CALL parser_get_next_line(parser, 1, at_end)
            CPASSERT(.NOT. at_end)
         ELSE
            CALL parser_get_object(parser, pot%vlocal(icount))
            icount = icount + 1
         END IF
      END DO

      ! Ry -> Hartree
      pot%vlocal = 0.5_dp*pot%vlocal

      CALL parser_get_next_line(parser, 1, at_end)
      CPASSERT(.NOT. at_end)
      CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
      CPASSERT(string == "</PP_LOCAL>")

   END SUBROUTINE upf_local_section

! **************************************************************************************************
!> \brief ...
!> \param parser ...
!> \param pot ...
!> \param readaug Import angular-resolved USPP augmentation data.
! **************************************************************************************************
   SUBROUTINE upf_nonlocal_section(parser, pot, readaug)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type)                             :: pot
      LOGICAL, INTENT(IN)                                :: readaug

      CHARACTER(LEN=default_string_length)               :: line, string
      INTEGER                                            :: i1, i2, ibeta, icount, la, m, mc, ms, &
                                                            nbeta
      LOGICAL                                            :: at_end, have_dij

      m = pot%mesh_size
      nbeta = pot%number_of_proj
      ALLOCATE (pot%dion(nbeta, nbeta), pot%beta(m, nbeta), pot%lbeta(nbeta))
      pot%dion = 0.0_dp
      pot%beta = 0.0_dp
      pot%lbeta = -1

      have_dij = .FALSE.
      ibeta = 0
      DO
         CALL parser_get_next_line(parser, 1, at_end)
         CPASSERT(.NOT. at_end)
         CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
         IF (string(1:8) == "<PP_BETA") THEN
            ms = m
            ibeta = ibeta + 1
            i1 = ibeta
            la = 0
            CPASSERT(ibeta <= nbeta)
            DO
               IF (parser_test_next_token(parser) == "EOL") THEN
                  CALL parser_get_next_line(parser, 1, at_end)
                  CPASSERT(.NOT. at_end)
               END IF
               CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
               IF (string == ">") EXIT
               SELECT CASE (string)
               CASE ("TYPE")
                  CALL parser_get_object(parser, line, lower_to_upper=.TRUE.)
                  CPASSERT(line == "REAL")
               CASE ("SIZE")
                  CALL parser_get_object(parser, ms)
                  CPASSERT(ms <= m)
               CASE ("COLUMNS")
                  CALL parser_get_object(parser, mc)
               CASE ("INDEX")
                  CALL parser_get_object(parser, i1)
                  CPASSERT(i1 >= 1 .AND. i1 <= nbeta)
               CASE ("ANGULAR_MOMENTUM")
                  CALL parser_get_object(parser, la)
               CASE ("LABEL")
                  CALL parser_get_object(parser, line, allow_empty=.TRUE.)
                  ! not used currently
               CASE ("CUTOFF_RADIUS_INDEX")
                  CALL parser_get_object(parser, line)
                  ! not used currently
               CASE ("CUTOFF_RADIUS")
                  CALL parser_get_object(parser, line)
                  ! not used currently
               CASE ("ULTRASOFT_CUTOFF_RADIUS")
                  CALL parser_get_object(parser, line)
                  ! not used currently
               CASE ("NORM_CONSERVING_RADIUS")
                  CALL parser_get_object(parser, line)
                  ! Generator metadata; the operator uses the complete tabulated beta.
               CASE DEFAULT
                  CPABORT("Unknown UPF PP_BETA option <"//TRIM(string)//"> found")
               END SELECT
            END DO
            CPASSERT(pot%lbeta(i1) == -1 .AND. la >= 0)
            pot%lbeta(i1) = la
            icount = 1
            DO WHILE (icount <= ms)
               IF (parser_test_next_token(parser) == "EOL") THEN
                  CALL parser_get_next_line(parser, 1, at_end)
                  CPASSERT(.NOT. at_end)
               ELSE
                  CALL parser_get_object(parser, pot%beta(icount, i1))
                  icount = icount + 1
               END IF
            END DO
         ELSE IF (string(1:7) == "<PP_DIJ") THEN
            IF (have_dij) CPABORT("Duplicate PP_DIJ in UPF")
            have_dij = .TRUE.
            ms = nbeta*nbeta
            IF (string /= "<PP_DIJ>") THEN
               DO
                  IF (parser_test_next_token(parser) == "EOL") THEN
                     CALL parser_get_next_line(parser, 1, at_end)
                     CPASSERT(.NOT. at_end)
                  END IF
                  CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
                  IF (string == ">") EXIT
                  SELECT CASE (string)
                  CASE ("TYPE")
                     CALL parser_get_object(parser, line, lower_to_upper=.TRUE.)
                     CPASSERT(line == "REAL")
                  CASE ("SIZE")
                     CALL parser_get_object(parser, ms)
                     CPASSERT(ms == nbeta*nbeta)
                  CASE ("COLUMNS")
                     CALL parser_get_object(parser, mc)
                  CASE DEFAULT
                     CPABORT("Unknown UPF PP_DIJ option <"//TRIM(string)//"> found")
                  END SELECT
               END DO
            END IF
            icount = 1
            DO WHILE (icount <= ms)
               IF (parser_test_next_token(parser) == "EOL") THEN
                  CALL parser_get_next_line(parser, 1, at_end)
                  CPASSERT(.NOT. at_end)
               ELSE
                  i1 = (icount - 1)/nbeta + 1
                  i2 = MOD(icount - 1, nbeta) + 1
                  CALL parser_get_object(parser, pot%dion(i1, i2))
                  icount = icount + 1
               END IF
            END DO
         ELSE IF (string(1:16) == "<PP_AUGMENTATION") THEN
            IF (readaug) CALL upf_augmentation_section(parser, pot)
         ELSE IF (string(1:14) == "</PP_NONLOCAL>") THEN
            EXIT
         END IF
      END DO

      IF (pot%has_so .AND. pot%pseudo_type == "NC" .AND. nbeta > 0 .AND. .NOT. have_dij) THEN
         CPABORT("Missing PP_DIJ in fully relativistic NC UPF")
      END IF
      ! Convert the complete beta*D*beta operator from Ry to Hartree without
      ! changing the tabulated projector amplitude. This also preserves the
      ! projector convention needed by augmentation charges and PAW duality.
      ! Some NC converters put energy units into beta and inverse energy into D;
      ! preserving their numerical beta still gives the correct operator here.
      ! The radial prefactor in PP_BETA is removed after reading the whole file.
      pot%dion = 0.5_dp*pot%dion

   END SUBROUTINE upf_nonlocal_section

! **************************************************************************************************
!> \brief Read angular-momentum-resolved USPP augmentation in its tabulated convention.
!>        PP_Q is retained independently of the radial quadrature of PP_QIJL. Those
!>        quantities need not agree exactly in a finite-precision dataset. No energy
!>        conversion or projector normalization is applied to either augmentation array.
!> \param parser UPF token stream, positioned after the PP_AUGMENTATION tag name.
!> \param pot UPF data with the mesh and all beta angular momenta already read.
! **************************************************************************************************
   SUBROUTINE upf_augmentation_section(parser, pot)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type), INTENT(INOUT)              :: pot

      CHARACTER(LEN=default_string_length)               :: string, tag, value
      INTEGER                                            :: i, iraug, j, k, l, lmax, m, nb, nc, nqf, &
                                                            nqlc, pair, size_data, tag_i, tag_j, &
                                                            tag_l
      LOGICAL                                            :: at_end, is_null, q_with_l, read_q, &
                                                            self_closing
      LOGICAL, ALLOCATABLE                               :: present_channel(:, :)
      REAL(dp), ALLOCATABLE                              :: multipoles(:)

      CPASSERT(.NOT. ALLOCATED(pot%qij) .AND. .NOT. ALLOCATED(pot%qijl))
      CPASSERT(ALL(pot%lbeta >= 0))
      nb = pot%number_of_proj
      m = pot%mesh_size
      lmax = 2*MAXVAL(pot%lbeta)
      q_with_l = .FALSE.
      nqf = -1
      nqlc = lmax + 1
      iraug = -1
      DO
         IF (parser_test_next_token(parser) == "EOL") THEN
            CALL upf_next_line(parser, at_end)
            CPASSERT(.NOT. at_end)
         END IF
         CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
         IF (string == ">") EXIT
         SELECT CASE (string)
         CASE ("Q_WITH_L")
            CALL parser_get_object(parser, q_with_l)
         CASE ("NQF")
            CALL parser_get_object(parser, nqf)
         CASE ("NQLC")
            CALL parser_get_object(parser, nqlc)
         CASE ("SHAPE")
            CPASSERT(ALLOCATED(pot%paw))
            CALL parser_get_object(parser, pot%paw%augmentation_shape)
         CASE ("CUTOFF_R")
            CPASSERT(ALLOCATED(pot%paw))
            CALL parser_get_object(parser, pot%paw%cutoff_radius)
         CASE ("CUTOFF_R_INDEX")
            CPASSERT(ALLOCATED(pot%paw))
            CALL parser_get_object(parser, pot%paw%cutoff_index)
         CASE ("IRAUG")
            CPASSERT(ALLOCATED(pot%paw))
            CALL parser_get_object(parser, iraug)
         CASE ("L_MAX_AUG", "LMAX_AUG")
            CPASSERT(ALLOCATED(pot%paw))
            CALL parser_get_object(parser, pot%paw%lmax_aug)
         CASE ("AUGMENTATION_EPSILON")
            CPASSERT(ALLOCATED(pot%paw))
            CALL parser_get_object(parser, pot%paw%augmentation_epsilon)
         CASE DEFAULT
            CPABORT("Unknown UPF PP_AUGMENTATION option <"//TRIM(string)//"> found")
         END SELECT
      END DO
      IF (.NOT. q_with_l .OR. nqf /= 0) THEN
         CPABORT("Native augmentation import requires angular-resolved PP_QIJL with nqf=0")
      END IF
      IF (nqlc == 0) nqlc = lmax + 1
      CPASSERT(nqlc >= lmax + 1)
      IF (ALLOCATED(pot%paw)) THEN
         IF (pot%paw%cutoff_index < 0) pot%paw%cutoff_index = iraug
         IF (iraug >= 0) THEN
            CPASSERT(iraug == pot%paw%cutoff_index)
         END IF
         CPASSERT(pot%paw%cutoff_index >= 1 .AND. pot%paw%cutoff_index <= m)
         CPASSERT(pot%paw%lmax_aug >= 0 .AND. pot%paw%lmax_aug <= lmax)
         CPASSERT(ieee_is_finite(pot%paw%augmentation_epsilon))
         CPASSERT(pot%paw%augmentation_epsilon >= 0.0_dp)
      END IF
      nc = nb*(nb + 1)/2
      ALLOCATE (pot%qij(nb, nb), pot%qijl(m, nc, 0:lmax), present_channel(nc, 0:lmax))
      pot%qij = 0.0_dp
      pot%qijl = 0.0_dp
      present_channel = .FALSE.
      read_q = .FALSE.
      DO
         CALL upf_next_line(parser, at_end)
         CPASSERT(.NOT. at_end)
         CALL parser_get_object(parser, tag, lower_to_upper=.TRUE.)
         IF (tag == "</PP_AUGMENTATION>") EXIT
         IF (tag(1:2) == "</") CYCLE
         IF (tag == "<PP_MULTIPOLES" .OR. tag == "<PP_MULTIPOLES>") THEN
            CPASSERT(ALLOCATED(pot%paw))
            CPASSERT(.NOT. ALLOCATED(pot%paw%multipoles))
            ALLOCATE (multipoles(nb*nb*(lmax + 1)), pot%paw%multipoles(nb, nb, 0:lmax))
            CALL upf_real_array(parser, tag, multipoles)
            pot%paw%multipoles(:, :, :) = RESHAPE(multipoles, [nb, nb, lmax + 1])
            DEALLOCATE (multipoles)
            CYCLE
         END IF
         IF (.NOT. (tag(1:8) == "<PP_QIJL" .OR. tag == "<PP_Q" .OR. tag == "<PP_Q>")) THEN
            CPABORT("Unexpected UPF augmentation tag "//TRIM(tag)//" in "//TRIM(pot%filename))
         END IF
         i = -1
         j = -1
         l = -1
         pair = -1
         size_data = m
         IF (tag == "<PP_Q" .OR. tag == "<PP_Q>") size_data = nb*nb
         is_null = .FALSE.
         self_closing = .FALSE.
         IF (tag /= "<PP_Q>") THEN
            DO
               IF (parser_test_next_token(parser) == "EOL") THEN
                  CALL upf_next_line(parser, at_end)
                  CPASSERT(.NOT. at_end)
               END IF
               CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
               IF (string == ">") EXIT
               IF (string == "/>") THEN
                  self_closing = .TRUE.
                  EXIT
               END IF
               SELECT CASE (string)
               CASE ("TYPE")
                  CALL parser_get_object(parser, value, lower_to_upper=.TRUE.)
                  CPASSERT(value == "REAL")
               CASE ("SIZE")
                  CALL parser_get_object(parser, size_data)
               CASE ("COLUMNS")
                  CALL parser_get_object(parser, value)
               CASE ("FIRST_INDEX")
                  CALL parser_get_object(parser, i)
               CASE ("SECOND_INDEX")
                  CALL parser_get_object(parser, j)
               CASE ("COMPOSITE_INDEX")
                  CALL parser_get_object(parser, pair)
               CASE ("ANGULAR_MOMENTUM")
                  CALL parser_get_object(parser, l)
               CASE ("IS_NULL")
                  CALL parser_get_object(parser, is_null)
               CASE DEFAULT
                  CPABORT("Unknown UPF augmentation array option <"//TRIM(string)//"> found")
               END SELECT
            END DO
         END IF
         IF (tag(1:8) == "<PP_QIJL") THEN
            CPASSERT(i >= 1 .AND. i <= j .AND. j <= nb)
            CPASSERT(pair == j*(j - 1)/2 + i)
            CPASSERT(l >= ABS(pot%lbeta(i) - pot%lbeta(j)))
            CPASSERT(l <= pot%lbeta(i) + pot%lbeta(j))
            CPASSERT(MODULO(pot%lbeta(i) + pot%lbeta(j) - l, 2) == 0)
            ! Cross-check the tag suffix as well as the explicit attributes.
            string = tag(10:)
            DO k = 1, LEN_TRIM(string)
               IF (string(k:k) == ".") string(k:k) = " "
            END DO
            READ (string, *) tag_i, tag_j, tag_l
            CPASSERT(tag_i == i .AND. tag_j == j .AND. tag_l == l)
            CPASSERT(.NOT. present_channel(pair, l))
            present_channel(pair, l) = .TRUE.
            IF (is_null) THEN
               CPASSERT(self_closing .AND. size_data == 0)
               CYCLE
            END IF
            CPASSERT(.NOT. self_closing .AND. size_data == m)
            DO k = 1, m
               DO WHILE (parser_test_next_token(parser) == "EOL")
                  CALL upf_next_line(parser, at_end)
                  CPASSERT(.NOT. at_end)
               END DO
               CALL parser_get_object(parser, pot%qijl(k, pair, l))
            END DO
         ELSE
            CPASSERT(.NOT. read_q .AND. .NOT. self_closing .AND. .NOT. is_null)
            CPASSERT(size_data == nb*nb)
            DO j = 1, nb
               DO i = 1, nb
                  DO WHILE (parser_test_next_token(parser) == "EOL")
                     CALL upf_next_line(parser, at_end)
                     CPASSERT(.NOT. at_end)
                  END DO
                  CALL parser_get_object(parser, pot%qij(i, j))
               END DO
            END DO
            read_q = .TRUE.
         END IF
      END DO
      CPASSERT(read_q)
      IF (ALLOCATED(pot%paw)) THEN
         CPASSERT(ALLOCATED(pot%paw%multipoles))
      END IF
      DO j = 1, nb
         DO i = 1, j
            pair = j*(j - 1)/2 + i
            DO l = ABS(pot%lbeta(i) - pot%lbeta(j)), pot%lbeta(i) + pot%lbeta(j), 2
               ! PAW writers may omit channels below the stored multipole threshold.
               IF (.NOT. present_channel(pair, l) .AND. ALLOCATED(pot%paw)) THEN
                  IF (ABS(pot%paw%multipoles(i, j, l)) < pot%paw%augmentation_epsilon) CYCLE
               END IF
               CPASSERT(present_channel(pair, l))
            END DO
         END DO
      END DO
   END SUBROUTINE upf_augmentation_section

! **************************************************************************************************
!> \brief ...
!> \brief Import original PAW occupations, AE core density and local potential in Hartree.
!> \param parser ...
!> \param pot ...
! **************************************************************************************************
   SUBROUTINE upf_paw_section(parser, pot)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type), INTENT(INOUT)              :: pot

      CHARACTER(LEN=default_string_length)               :: string, tag
      LOGICAL                                            :: at_end

      DO
         IF (parser_test_next_token(parser) == "EOL") THEN
            CALL upf_next_line(parser, at_end)
            CPASSERT(.NOT. at_end)
         END IF
         CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
         IF (string == ">") EXIT
         SELECT CASE (string)
         CASE ("PAW_DATA_FORMAT")
            CPASSERT(pot%paw%data_format == -1)
            CALL parser_get_object(parser, pot%paw%data_format)
         CASE ("CORE_ENERGY")
            CPASSERT(.NOT. pot%paw%has_core_energy)
            CALL parser_get_object(parser, pot%paw%core_energy)
            CPASSERT(ieee_is_finite(pot%paw%core_energy))
            pot%paw%core_energy = 0.5_dp*pot%paw%core_energy
            pot%paw%has_core_energy = .TRUE.
         CASE DEFAULT
            CPABORT("Unknown UPF PP_PAW option <"//TRIM(string)//"> found")
         END SELECT
      END DO
      IF (pot%paw%data_format /= 2) CPABORT("Native PAW import requires paw_data_format=2")
      DO
         CALL upf_next_line(parser, at_end)
         CPASSERT(.NOT. at_end)
         CALL parser_get_object(parser, tag, lower_to_upper=.TRUE.)
         SELECT CASE (tag)
         CASE ("</PP_PAW>")
            EXIT
         CASE ("<PP_OCCUPATIONS", "<PP_OCCUPATIONS>")
            CPASSERT(.NOT. ALLOCATED(pot%paw%occupations))
            ALLOCATE (pot%paw%occupations(pot%number_of_proj))
            CALL upf_real_array(parser, tag, pot%paw%occupations)
         CASE ("<PP_AE_NLCC", "<PP_AE_NLCC>")
            CPASSERT(.NOT. ALLOCATED(pot%paw%rho_core))
            ALLOCATE (pot%paw%rho_core(pot%mesh_size))
            CALL upf_real_array(parser, tag, pot%paw%rho_core)
         CASE ("<PP_AE_VLOC", "<PP_AE_VLOC>")
            CPASSERT(.NOT. ALLOCATED(pot%paw%vlocal))
            ALLOCATE (pot%paw%vlocal(pot%mesh_size))
            CALL upf_real_array(parser, tag, pot%paw%vlocal)
            pot%paw%vlocal = 0.5_dp*pot%paw%vlocal
         CASE DEFAULT
            CPABORT("Unknown UPF PAW data tag "//TRIM(tag))
         END SELECT
      END DO
   END SUBROUTINE upf_paw_section

! **************************************************************************************************
!> \brief Retain optional GIPAW orbitals without assuming occupations or core assignments.
!> \param parser ...
!> \param pot ...
!> \param opening_tag ...
! **************************************************************************************************
   SUBROUTINE upf_gipaw_section(parser, pot, opening_tag)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type), INTENT(INOUT)              :: pot
      CHARACTER(LEN=*), INTENT(IN)                       :: opening_tag

      CHARACTER(LEN=default_string_length)               :: string, tag
      INTEGER                                            :: data_format
      LOGICAL                                            :: at_end

      data_format = -1
      IF (opening_tag /= "<PP_GIPAW>") THEN
         DO
            IF (parser_test_next_token(parser) == "EOL") THEN
               CALL upf_next_line(parser, at_end)
               CPASSERT(.NOT. at_end)
            END IF
            CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
            IF (string == ">") EXIT
            CPASSERT(string == "GIPAW_DATA_FORMAT" .AND. data_format == -1)
            CALL parser_get_object(parser, data_format)
            CPASSERT(data_format >= 0)
         END DO
      END IF
      DO
         CALL upf_next_line(parser, at_end)
         CPASSERT(.NOT. at_end)
         CALL parser_get_object(parser, tag, lower_to_upper=.TRUE.)
         IF (tag == "</PP_GIPAW>") EXIT
         IF (tag == "<PP_GIPAW_CORE_ORBITALS" .OR. tag == "<PP_GIPAW_CORE_ORBITALS>") THEN
            CPASSERT(.NOT. ALLOCATED(pot%paw%gipaw_core_orbitals))
            ALLOCATE (pot%paw%gipaw_core_orbitals)
            pot%paw%gipaw_core_orbitals%data_format = data_format
            CALL upf_gipaw_core_section(parser, pot%paw%gipaw_core_orbitals, tag, pot%mesh_size)
         END IF
         ! Other GIPAW reconstruction sections do not describe this orbital table.
      END DO
   END SUBROUTINE upf_gipaw_section

! **************************************************************************************************
!> \brief Read indexed signed GIPAW radial orbitals, including an explicitly empty table.
!> \param parser ...
!> \param orbitals ...
!> \param opening_tag ...
!> \param mesh_size ...
! **************************************************************************************************
   SUBROUTINE upf_gipaw_core_section(parser, orbitals, opening_tag, mesh_size)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(upf_gipaw_orbitals_type), INTENT(INOUT)       :: orbitals
      CHARACTER(LEN=*), INTENT(IN)                       :: opening_tag
      INTEGER, INTENT(IN)                                :: mesh_size

      CHARACTER(LEN=*), PARAMETER :: prefix = "<PP_GIPAW_CORE_ORBITAL."

      CHARACTER(LEN=default_string_length)               :: string, tag
      INTEGER                                            :: count, i, index_value, ios, l, last, n
      LOGICAL                                            :: at_end, self_closing
      LOGICAL, ALLOCATABLE                               :: found(:)
      REAL(dp), ALLOCATABLE                              :: values(:)

      count = -1
      self_closing = .FALSE.
      CPASSERT(mesh_size > 0)
      CPASSERT(opening_tag /= "<PP_GIPAW_CORE_ORBITALS>")
      DO
         IF (parser_test_next_token(parser) == "EOL") THEN
            CALL upf_next_line(parser, at_end)
            CPASSERT(.NOT. at_end)
         END IF
         CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
         IF (string == ">") EXIT
         IF (string == "/>") THEN
            self_closing = .TRUE.
            EXIT
         END IF
         CPASSERT(string == "NUMBER_OF_CORE_ORBITALS" .AND. count == -1)
         CALL parser_get_object(parser, count)
         CPASSERT(count >= 0)
      END DO
      CPASSERT(count >= 0)
      ALLOCATE (orbitals%wfc(mesh_size, count), orbitals%indices(count), &
                orbitals%principal_quantum_numbers(count), orbitals%angular_momenta(count))
      ALLOCATE (found(count), values(mesh_size))
      found = .FALSE.
      IF (self_closing) THEN
         CPASSERT(count == 0)
         RETURN
      END IF
      DO
         CALL upf_next_line(parser, at_end)
         CPASSERT(.NOT. at_end)
         CALL parser_get_object(parser, tag, lower_to_upper=.TRUE.)
         IF (tag == "</PP_GIPAW_CORE_ORBITALS>") EXIT
         CPASSERT(tag(1:LEN(prefix)) == prefix)
         last = LEN_TRIM(tag)
         IF (tag(last:last) == ">") last = last - 1
         string = tag(LEN(prefix) + 1:last)
         READ (string, *, IOSTAT=ios) i
         CPASSERT(ios == 0)
         CPASSERT(i >= 1 .AND. i <= count)
         CPASSERT(.NOT. found(i))
         CALL upf_real_array(parser, tag, values, index_value, l, principal_quantum_number=n)
         CPASSERT(index_value == i)
         CPASSERT(n >= 1 .AND. l >= 0 .AND. n > l)
         orbitals%wfc(:, i) = values
         orbitals%indices(i) = index_value
         orbitals%principal_quantum_numbers(i) = n
         orbitals%angular_momenta(i) = l
         found(i) = .TRUE.
      END DO
      CPASSERT(ALL(found))
   END SUBROUTINE upf_gipaw_core_section

! **************************************************************************************************
!> \brief Read semilocal radial potentials in Hartree.
!> \param parser ...
!> \param pot ...
! **************************************************************************************************
   SUBROUTINE upf_semilocal_section(parser, pot)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      TYPE(atom_upfpot_type)                             :: pot

      CHARACTER(LEN=default_string_length)               :: line, string
      INTEGER                                            :: i1, ib, icount, la, lmax, m, mc, ms
      LOGICAL                                            :: at_end

      m = pot%mesh_size
      lmax = pot%l_max
      ALLOCATE (pot%vsemi(m, lmax + 1))
      pot%vsemi = 0.0_dp

      ib = 0
      DO
         CALL parser_get_next_line(parser, 1, at_end)
         CPASSERT(.NOT. at_end)
         CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
         IF (string(1:7) == "<PP_VNL") THEN
            ms = m
            ib = ib + 1
            i1 = ib
            la = 0
            CPASSERT(ib <= lmax + 1)
            DO
               IF (parser_test_next_token(parser) == "EOL") THEN
                  CALL parser_get_next_line(parser, 1, at_end)
                  CPASSERT(.NOT. at_end)
               END IF
               CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
               IF (string == ">") EXIT
               SELECT CASE (string)
               CASE ("TYPE")
                  CALL parser_get_object(parser, line, lower_to_upper=.TRUE.)
                  CPASSERT(line == "REAL")
               CASE ("SIZE")
                  CALL parser_get_object(parser, ms)
                  CPASSERT(ms <= m)
               CASE ("COLUMNS")
                  CALL parser_get_object(parser, mc)
               CASE ("L")
                  CALL parser_get_object(parser, la)
               CASE DEFAULT
                  CPABORT("Unknown UPF PP_VNL option <"//TRIM(string)//"> found")
               END SELECT
            END DO
            i1 = la + 1
            icount = 1
            DO WHILE (icount <= ms)
               IF (parser_test_next_token(parser) == "EOL") THEN
                  CALL parser_get_next_line(parser, 1, at_end)
                  CPASSERT(.NOT. at_end)
               ELSE
                  CALL parser_get_object(parser, pot%vsemi(icount, i1))
                  icount = icount + 1
               END IF
            END DO
         ELSE IF (string(1:15) == "</PP_SEMILOCAL>") THEN
            EXIT
         ELSE
            !
         END IF
      END DO
      ! Ry -> Hartree
      pot%vsemi = 0.5_dp*pot%vsemi

   END SUBROUTINE upf_semilocal_section

! **************************************************************************************************
!> \brief Skip complete XML comment lines before original full-wave data.
!> \param parser ...
!> \param at_end ...
! **************************************************************************************************
   SUBROUTINE upf_next_line(parser, at_end)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      LOGICAL, INTENT(OUT)                               :: at_end

      CHARACTER(LEN=:), ALLOCATABLE                      :: line
      LOGICAL                                            :: in_comment

      in_comment = .FALSE.
      DO
         CALL parser_get_next_line(parser, 1, at_end)
         IF (at_end) THEN
            CPASSERT(.NOT. in_comment)
            RETURN
         END IF
         line = ADJUSTL(parser%buffer%input_lines(parser%buffer%present_line_number))
         IF (.NOT. in_comment .AND. INDEX(line, '<!--') /= 1) RETURN
         in_comment = INDEX(line, '-->') == 0
      END DO
   END SUBROUTINE upf_next_line

! **************************************************************************************************
!> \brief Read an original radial array without normalization or unit conversion.
!> \param parser ...
!> \param tag ...
!> \param values ...
!> \param index_value ...
!> \param angular_momentum ...
!> \param convention Optional explicit normalization metadata.
!> \param principal_quantum_number Original integral principal quantum number, if supplied.
! **************************************************************************************************
   SUBROUTINE upf_real_array(parser, tag, values, index_value, angular_momentum, convention, principal_quantum_number)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      CHARACTER(LEN=*), INTENT(IN)                       :: tag
      REAL(dp), INTENT(OUT)                              :: values(:)
      INTEGER, INTENT(OUT), OPTIONAL                     :: index_value, angular_momentum
      CHARACTER(LEN=*), INTENT(OUT), OPTIONAL            :: convention
      INTEGER, INTENT(OUT), OPTIONAL                     :: principal_quantum_number

      CHARACTER(LEN=default_string_length)               :: name, string, value
      INTEGER                                            :: i, last, n
      LOGICAL                                            :: at_end
      REAL(dp)                                           :: quantum_number

      n = SIZE(values)
      last = LEN_TRIM(tag)
      IF (PRESENT(index_value)) index_value = -1
      IF (PRESENT(angular_momentum)) angular_momentum = -1
      IF (PRESENT(principal_quantum_number)) principal_quantum_number = -1
      IF (PRESENT(convention)) convention = ''
      IF (tag(last:last) == ">") THEN
         name = tag(2:last - 1)
      ELSE
         name = tag(2:last)
         DO
            IF (parser_test_next_token(parser) == "EOL") THEN
               CALL upf_next_line(parser, at_end)
               CPASSERT(.NOT. at_end)
            END IF
            CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
            IF (string == ">") EXIT
            SELECT CASE (string)
            CASE ("TYPE")
               CALL parser_get_object(parser, value, lower_to_upper=.TRUE.)
               CPASSERT(value == "REAL")
            CASE ("SIZE")
               CALL parser_get_object(parser, n)
               CPASSERT(n == SIZE(values))
            CASE ("COLUMNS")
               CALL parser_get_object(parser, value)
            CASE ("CONVENTION")
               CPASSERT(PRESENT(convention))
               CALL parser_get_object(parser, convention, lower_to_upper=.TRUE.)
            CASE ("INDEX")
               CPASSERT(PRESENT(index_value))
               CALL parser_get_object(parser, index_value)
            CASE ("L")
               CPASSERT(PRESENT(angular_momentum))
               ! QE also writes these integer-valued attributes as REAL literals.
               CALL parser_get_object(parser, quantum_number)
               CPASSERT(ieee_is_finite(quantum_number))
               CPASSERT(quantum_number >= 0.0_dp)
               CPASSERT(quantum_number < REAL(HUGE(0), dp))
               CPASSERT(quantum_number == REAL(NINT(quantum_number), dp))
               angular_momentum = NINT(quantum_number)
            CASE ("N")
               CPASSERT(PRESENT(principal_quantum_number))
               CALL parser_get_object(parser, quantum_number)
               CPASSERT(ieee_is_finite(quantum_number))
               CPASSERT(quantum_number >= 1.0_dp)
               CPASSERT(quantum_number < REAL(HUGE(0), dp))
               CPASSERT(quantum_number == REAL(NINT(quantum_number), dp))
               principal_quantum_number = NINT(quantum_number)
            CASE ("LABEL")
               CALL parser_get_object(parser, value, allow_empty=.TRUE.)
            CASE DEFAULT
               CPABORT("Unknown UPF "//TRIM(name)//" option <"//TRIM(string)//"> found")
            END SELECT
         END DO
      END IF
      DO i = 1, n
         DO WHILE (parser_test_next_token(parser) == "EOL")
            CALL upf_next_line(parser, at_end)
            CPASSERT(.NOT. at_end)
         END DO
         CALL parser_get_object(parser, values(i))
      END DO
      CPASSERT(ALL(ieee_is_finite(values)))
      CALL upf_next_line(parser, at_end)
      CPASSERT(.NOT. at_end)
      CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
      CPASSERT(string == "</"//TRIM(name)//">")
   END SUBROUTINE upf_real_array

! **************************************************************************************************
!> \brief Import projector-indexed AE and PS partial waves, retaining r*phi(r).
!> \param parser ...
!> \param waves ...
!> \param opening_tag ...
!> \param mesh_size ...
!> \param number_of_proj ...
! **************************************************************************************************
   SUBROUTINE upf_full_wfc_section(parser, waves, opening_tag, mesh_size, number_of_proj)
      TYPE(cp_parser_type), INTENT(INOUT)                :: parser
      CLASS(upf_partial_waves_type), INTENT(INOUT)       :: waves
      CHARACTER(LEN=*), INTENT(IN)                       :: opening_tag
      INTEGER, INTENT(IN)                                :: mesh_size, number_of_proj

      CHARACTER(LEN=default_string_length)               :: string, suffix, tag
      INTEGER                                            :: i, index_value, ios, l, last, m, n, nb, &
                                                            wave_type
      LOGICAL                                            :: at_end
      LOGICAL, ALLOCATABLE                               :: found(:, :)
      REAL(dp), ALLOCATABLE                              :: values(:)

      nb = number_of_proj
      m = mesh_size
      CPASSERT(nb > 0 .AND. m > 0)
      CPASSERT(.NOT. ALLOCATED(waves%ae_wfc) .AND. .NOT. ALLOCATED(waves%ps_wfc))
      CPASSERT(.NOT. ALLOCATED(waves%angular_momenta))
      IF (opening_tag /= "<PP_FULL_WFC>") THEN
         DO
            IF (parser_test_next_token(parser) == "EOL") THEN
               CALL upf_next_line(parser, at_end)
               CPASSERT(.NOT. at_end)
            END IF
            CALL parser_get_object(parser, string, lower_to_upper=.TRUE.)
            IF (string == ">") EXIT
            CPASSERT(string == "NUMBER_OF_WFC")
            CALL parser_get_object(parser, n)
            CPASSERT(n == nb)
         END DO
      END IF
      ALLOCATE (waves%ae_wfc(m, nb), waves%ps_wfc(m, nb), waves%angular_momenta(nb))
      ALLOCATE (found(nb, 2), values(m))
      found = .FALSE.
      waves%angular_momenta = -1
      DO
         CALL upf_next_line(parser, at_end)
         CPASSERT(.NOT. at_end)
         CALL parser_get_object(parser, tag, lower_to_upper=.TRUE.)
         IF (tag == "</PP_FULL_WFC>") EXIT
         SELECT CASE (tag(1:10))
         CASE ("<PP_AEWFC.")
            wave_type = 1
         CASE ("<PP_PSWFC.")
            wave_type = 2
         CASE DEFAULT
            CPABORT("Unknown UPF full partial-wave tag "//TRIM(tag))
         END SELECT
         last = LEN_TRIM(tag)
         IF (tag(last:last) == ">") last = last - 1
         suffix = tag(11:last)
         READ (suffix, *, IOSTAT=ios) i
         CPASSERT(ios == 0)
         CPASSERT(i >= 1 .AND. i <= nb)
         CPASSERT(.NOT. found(i, wave_type))
         CALL upf_real_array(parser, tag, values, index_value, l)
         IF (index_value /= -1) THEN
            CPASSERT(index_value == i)
         END IF
         CPASSERT(l >= 0)
         IF (waves%angular_momenta(i) >= 0) THEN
            CPASSERT(l == waves%angular_momenta(i))
         END IF
         waves%angular_momenta(i) = l
         IF (wave_type == 1) THEN
            waves%ae_wfc(:, i) = values
         ELSE
            waves%ps_wfc(:, i) = values
         END IF
         found(i, wave_type) = .TRUE.
      END DO
      CPASSERT(ALL(found))
   END SUBROUTINE upf_full_wfc_section

! **************************************************************************************************
!> \brief ...
!> \param upfpot ...
! **************************************************************************************************
   PURE SUBROUTINE atom_release_upf(upfpot)

      TYPE(atom_upfpot_type), INTENT(INOUT)              :: upfpot

      ! Intrinsic assignment releases all allocatable components, including NLCC,
      ! and clears metadata before this temporary is reused for another KIND.
      CALL upf_release(upfpot)

   END SUBROUTINE atom_release_upf
! **************************************************************************************************

END MODULE atom_upf
