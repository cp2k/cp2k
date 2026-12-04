!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Calculation of band structures
!> \par History
!>       2015.06 created [JGH]
!> \author JGH
! **************************************************************************************************
MODULE qs_band_structure
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_release,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE cp_parser_methods,               ONLY: read_float_object
   USE dft_plus_u,                      ONLY: plus_u_kp_prepare,&
                                              tensorial_kp_projectors
   USE hfx_ri_rs_kp,                    ONLY: hfx_matrices_at_band_kpoints
   USE input_constants,                 ONLY: soc_method_none
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              int_8,&
                                              max_line_length
   USE kpoint_methods,                  ONLY: kpoint_env_initialize,&
                                              kpoint_init_cell_index,&
                                              kpoint_initialize_mo_set,&
                                              kpoint_initialize_mos
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_create,&
                                              kpoint_env_type,&
                                              kpoint_release,&
                                              kpoint_sym_create,&
                                              kpoint_type
   USE kpoint_unfolding,                ONLY: unfolding_env_release,&
                                              unfolding_env_type,&
                                              unfolding_finish_set,&
                                              unfolding_fold_kpath,&
                                              unfolding_process_batch,&
                                              unfolding_setup
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: twopi
   USE message_passing,                 ONLY: mp_para_env_type
   USE physcon,                         ONLY: angstrom,&
                                              evolt
   USE qs_effective_mass,               ONLY: calculate_effective_mass,&
                                              check_effective_mass_preconditions
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_env_release,&
                                              qs_environment_type
   USE qs_gamma2kp,                     ONLY: create_kp_from_gamma
   USE qs_mo_types,                     ONLY: get_mo_set
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_scf_diagonalization,          ONLY: diag_kp_smat,&
                                              do_general_diag_kp
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE scf_control_types,               ONLY: scf_control_type
   USE soc_spinor_output,               ONLY: write_spinor_bands
   USE soc_total_energy,                ONLY: abort_if_soc_settings_not_implemented,&
                                              spinors_of_scf_orbitals
   USE string_utilities,                ONLY: uppercase

!$ USE omp_lib, ONLY: omp_get_max_threads
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_band_structure'
   ! Target per-rank working-set budget for band-structure k-point batches:
   ! covers per-group diagonalization workspaces plus batch-resident MOs (and S^{1/2}).
   INTEGER(KIND=int_8), PARAMETER :: bs_batch_mem_bytes = 384_int_8*1024_int_8**2
   ! Approximate number of complex nao x nao solver work matrices per k-point group worker.
   INTEGER(KIND=int_8), PARAMETER :: bs_solver_work_matrices = 5_int_8
   ! DFT%SOC, per k point: P(k), W(k) and M^x, M^y, M^z, complex n_AO x n_AO matrices
   INTEGER(KIND=int_8), PARAMETER :: bs_soc_matrices_per_k = 5_int_8
   ! DFT%SOC, one k point at a time: 2n_AO x 2n_AO Hamiltonian, eigenvectors and heevd work
   ! (4 + 4 + 8 n_AO x n_AO matrices), after the diagonalisation of the scalar bands
   INTEGER(KIND=int_8), PARAMETER :: bs_soc_work_matrices = 16_int_8
   INTEGER(KIND=int_8), PARAMETER :: complex_dp_bytes = 16_int_8
   ! Fractional-coordinate tolerance below which two SPECIAL_POINTs count as identical.
   REAL(KIND=dp), PARAMETER       :: kspecial_dedup_tol = 1.0E-8_dp

   PUBLIC :: calculate_band_structure, calculate_kp_orbitals, calculate_kpoints_for_bs, &
             bs_build_kpath

! **************************************************************************************************

CONTAINS

! **************************************************************************************************
!> \brief Main routine for band structure calculation
!> \param qs_env ...
!> \author JGH
! **************************************************************************************************
   SUBROUTINE calculate_band_structure(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      LOGICAL                                            :: do_kpoints, explicit
      TYPE(section_vals_type), POINTER                   :: bs_input

      bs_input => section_vals_get_subs_vals(qs_env%input, "DFT%PRINT%BAND_STRUCTURE")
      CALL section_vals_get(bs_input, explicit=explicit)
      IF (explicit) THEN
         CALL check_effective_mass_preconditions(qs_env)
         CALL get_qs_env(qs_env, do_kpoints=do_kpoints)
         IF (do_kpoints) THEN
            CALL do_calculate_band_structure(qs_env)
         ELSE
            BLOCK
               TYPE(qs_environment_type), POINTER :: qs_env_kp
               CALL create_kp_from_gamma(qs_env, qs_env_kp)
               CALL do_calculate_band_structure(qs_env_kp)
               CALL qs_env_release(qs_env_kp)
               DEALLOCATE (qs_env_kp)
            END BLOCK
         END IF
      END IF

   END SUBROUTINE calculate_band_structure

! **************************************************************************************************
!> \brief band structure calculation
!> \param qs_env ...
!> \author JGH
! **************************************************************************************************
   SUBROUTINE do_calculate_band_structure(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=default_string_length)               :: filename
      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:)                       :: em_spname, spname
      INTEGER :: batch_size, bs_data_unit, i_rep, ib1, ib2, min_ngr, n_ao, n_bands, n_em, n_rep, &
         nadd, nadd_kp, nelectron, ngr_b, nmo, npoints, unit_nr
      LOGICAL                                            :: do_emass, do_soc, do_unfold, need_shalf
      REAL(KIND=dp)                                      :: path_weight, t1, t2
      REAL(KIND=dp), ALLOCATABLE                         :: spin_texture(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: em_xkp, kpgeneral, kspecial, &
                                                            spinor_energies
      REAL(KIND=dp), DIMENSION(3, 3)                     :: cart_hmat
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoint, scf_kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: bs_input, em_input, kpset, u_input

      bs_input => section_vals_get_subs_vals(qs_env%input, "DFT%PRINT%BAND_STRUCTURE")
      CALL section_vals_val_get(bs_input, "FILE_NAME", c_val=filename)
      CALL section_vals_val_get(bs_input, "ADDED_MOS", i_val=nadd)
      kpset => section_vals_get_subs_vals(bs_input, "KPOINT_SET")
      CALL section_vals_get(kpset, n_repetition=n_rep)
      u_input => section_vals_get_subs_vals(bs_input, "UNFOLDING")
      CALL section_vals_get(u_input, explicit=do_unfold)
      em_input => section_vals_get_subs_vals(bs_input, "EFFECTIVE_MASS")
      CALL section_vals_get(em_input, explicit=do_emass)
      unit_nr = cp_logger_get_default_io_unit()
      NULLIFY (scf_kpoints)
      CALL get_qs_env(qs_env, para_env=para_env, cell=cell, kpoints=scf_kpoints, &
                      dft_control=dft_control)
      CALL get_mo_set(qs_env%mos(1), nao=n_ao, nmo=nmo, nelectron=nelectron)
      ! DFT%SOC: all n_AO orbitals of every k point are the basis of the spinors; twice as many
      ! spinors are written as bands without spin-orbit coupling
      do_soc = dft_control%soc_method /= soc_method_none
      nadd_kp = MERGE(n_ao, nadd, do_soc)
      n_bands = MIN(n_ao, nmo + nadd)
      IF (do_soc) THEN
         n_bands = 2*n_bands
         CALL abort_if_soc_settings_not_implemented(qs_env, calc_forces=.FALSE.)
         IF (do_unfold) CPABORT("DFT%PRINT%BAND_STRUCTURE%UNFOLDING is not implemented with DFT%SOC.")
         IF (do_emass) THEN
            CPABORT("DFT%PRINT%BAND_STRUCTURE%EFFECTIVE_MASS is not implemented with DFT%SOC.")
         END IF
      END IF

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, FMT="(/,T2,A)") "KPOINTS| Band Structure Calculation"
         WRITE (unit_nr, FMT="(T2,A,T71,I10)") "KPOINTS| Number of k-point sets", n_rep
         IF (nadd /= 0) THEN
            WRITE (unit_nr, FMT="(T2,A,T71,I10)") "KPOINTS| Number of added MOs/bands", nadd
         END IF
      END IF
      IF (filename == "") THEN
         bs_data_unit = unit_nr
      ELSE IF (para_env%is_source()) THEN
         CALL open_file(filename, unit_number=bs_data_unit, file_status="UNKNOWN", file_action="WRITE", &
                        file_position="APPEND")
      ELSE
         bs_data_unit = -1
      END IF

      need_shalf = .FALSE.
      IF (ASSOCIATED(scf_kpoints)) THEN
         IF (ALLOCATED(scf_kpoints%lowdin_orbitals)) need_shalf = ANY(scf_kpoints%hubbard_v /= 0.0_dp)
      END IF
      n_em = 0

      IF (do_unfold) THEN
         CALL band_unfolding(qs_env, kpset, u_input, n_rep, nadd, unit_nr, bs_data_unit, &
                             do_emass, em_xkp, em_spname, n_em)
      ELSE
         cart_hmat(:, :) = cell%hmat(:, :)
         IF (cell%input_cell_canonicalized) cart_hmat(:, :) = cell%input_hmat(:, :)
         DO i_rep = 1, n_rep
            t1 = m_walltime()
            CALL bs_build_kpath(kpset, i_rep, cart_hmat, unit_nr, kspecial, spname, kpgeneral)
            IF (do_emass) THEN
               CALL bs_append_emass_points(em_xkp, em_spname, n_em, kspecial, spname)
            END IF
            npoints = SIZE(kpgeneral, 2)
            path_weight = 1.0_dp/REAL(npoints, KIND=dp)
            CALL bs_choose_batch_layout(qs_env, nadd_kp, npoints, need_shalf, do_soc, batch_size, &
                                        min_ngr)
            IF (batch_size < npoints .AND. unit_nr > 0) THEN
               WRITE (unit_nr, FMT="(T2,A,I0,A,I0,A,I0,A,I0,A)") &
                  "KPOINTS| Set ", i_rep, ": batching ", npoints, " k-points in chunks of <= ", &
                  batch_size, " (min group size ", min_ngr, ")"
            END IF
            DO ib1 = 1, npoints, batch_size
               ib2 = MIN(npoints, ib1 + batch_size - 1)
               ngr_b = bs_batch_group_size(para_env%num_pe, min_ngr, ib2 - ib1 + 1)
               NULLIFY (kpoint)
               ! DFT%SOC: the n_AO x n_AO matrices of the spinors take the layout of P(k)
               CALL calculate_kp_orbitals(qs_env, kpoint, "GENERAL", nadd_kp, &
                                          kpgeneral=kpgeneral(1:3, ib1:ib2), &
                                          group_size_ext=ngr_b, alloc_dm=do_soc)
               IF (ib1 == 1) THEN
                  CALL bs_write_set_header(i_rep, kspecial, spname, npoints, n_bands, do_soc, &
                                           unit_nr, bs_data_unit)
               END IF
               IF (do_soc) THEN
                  ! spinors of one k point after the other, released after their spin texture
                  CALL spinors_of_scf_orbitals(qs_env, kpoint, spinor_energies=spinor_energies, &
                                               spin_texture=spin_texture)
                  CALL write_spinor_bands(kpoint, spinor_energies, spin_texture, nelectron, &
                                          n_bands, bs_data_unit, ib1 - 1, path_weight)
                  DEALLOCATE (spinor_energies, spin_texture)
               ELSE
                  CALL bs_write_standard_set(qs_env, kpoint, bs_data_unit, ib1 - 1, path_weight)
               END IF
               CALL kpoint_release(kpoint)
            END DO
            DEALLOCATE (kspecial, spname, kpgeneral)
            t2 = m_walltime()
            IF (unit_nr > 0) THEN
               WRITE (UNIT=unit_nr, FMT="(T2,A,T67,F14.3)") "KPOINTS| Time for k-point line ", t2 - t1
            END IF
         END DO
      END IF

      IF (filename /= "" .AND. para_env%is_source()) CALL close_file(bs_data_unit)

      IF (do_emass) THEN
         IF (n_em == 0) THEN
            IF (unit_nr > 0) THEN
               WRITE (unit_nr, '(T2,A)') 'EFFECTIVE_MASS| No KPOINT_SET specified; nothing to evaluate.'
            END IF
         ELSE
            CALL bs_choose_batch_layout(qs_env, n_ao, n_em, need_shalf, .FALSE., batch_size, &
                                        min_ngr, keep_overlap_spectrum=need_shalf)
            DO ib1 = 1, n_em, batch_size
               ib2 = MIN(n_em, ib1 + batch_size - 1)
               ngr_b = bs_batch_group_size(para_env%num_pe, min_ngr, ib2 - ib1 + 1)
               NULLIFY (kpoint)
               CALL calculate_kp_orbitals(qs_env, kpoint, "GENERAL", n_ao, &
                                          kpgeneral=em_xkp(1:3, ib1:ib2), &
                                          group_size_ext=ngr_b, alloc_dm=.FALSE., &
                                          keep_overlap_spectrum=need_shalf)
               CALL calculate_effective_mass(qs_env, kpoint, em_spname(ib1:ib2), ib1 == 1)
               CALL kpoint_release(kpoint)
            END DO
            DEALLOCATE (em_xkp, em_spname)
         END IF
      END IF

   END SUBROUTINE do_calculate_band_structure

! **************************************************************************************************
!> \brief Append unique special k-points (modulo reciprocal-lattice translations) for effective mass
!> \param em_xkp Accumulated unique fractional k-points (3, >= n_em)
!> \param em_spname Accumulated special-point labels
!> \param n_em Running count of unique points
!> \param xkp_add Candidate fractional k-points to append (3, n)
!> \param spname_add Labels corresponding to xkp_add
! **************************************************************************************************
   SUBROUTINE bs_append_emass_points(em_xkp, em_spname, n_em, xkp_add, spname_add)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: em_xkp
      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:), INTENT(INOUT)        :: em_spname
      INTEGER, INTENT(INOUT)                             :: n_em
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp_add
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), INTENT(IN)                        :: spname_add

      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:)                       :: tmp_spname
      INTEGER                                            :: ip, j
      LOGICAL                                            :: dup
      REAL(KIND=dp)                                      :: dvec(3)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: tmp_xkp

      ALLOCATE (tmp_xkp(3, n_em + SIZE(xkp_add, 2)), &
                tmp_spname(n_em + SIZE(xkp_add, 2)))
      IF (n_em > 0) THEN
         tmp_xkp(:, 1:n_em) = em_xkp(:, 1:n_em)
         tmp_spname(1:n_em) = em_spname(1:n_em)
      END IF
      DO ip = 1, SIZE(xkp_add, 2)
         dup = .FALSE.
         DO j = 1, n_em
            dvec(1:3) = tmp_xkp(1:3, j) - xkp_add(1:3, ip)
            dvec(1:3) = dvec(1:3) - ANINT(dvec(1:3))
            IF (ALL(ABS(dvec(1:3)) <= kspecial_dedup_tol)) THEN
               dup = .TRUE.
               EXIT
            END IF
         END DO
         IF (dup) CYCLE
         n_em = n_em + 1
         tmp_xkp(1:3, n_em) = xkp_add(1:3, ip)
         tmp_spname(n_em) = spname_add(ip)
      END DO
      CALL MOVE_ALLOC(tmp_xkp, em_xkp)
      CALL MOVE_ALLOC(tmp_spname, em_spname)
   END SUBROUTINE bs_append_emass_points

! **************************************************************************************************
!> \brief Read one KPOINT_SET, convert its special points to b-vector units and interpolate
!>        the k-point line between them
!> \param kpset KPOINT_SET section
!> \param i_rep repetition of the KPOINT_SET section
!> \param cart_hmat lattice of the CART_* units (columns are the lattice vectors, Bohr)
!> \param unit_nr output unit for the k-point set summary
!> \param kspecial (3, n_ptr) special points in b-vector units
!> \param spname (n_ptr) special point names
!> \param kpgeneral (3, npoints) k-points of the line in b-vector units
! **************************************************************************************************
   SUBROUTINE bs_build_kpath(kpset, i_rep, cart_hmat, unit_nr, kspecial, spname, kpgeneral)
      TYPE(section_vals_type), POINTER                   :: kpset
      INTEGER, INTENT(IN)                                :: i_rep
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: cart_hmat
      INTEGER, INTENT(IN)                                :: unit_nr
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: kspecial
      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:), INTENT(OUT)          :: spname
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: kpgeneral

      CHARACTER(LEN=default_string_length)               :: ustr
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: strptr
      CHARACTER(LEN=max_line_length)                     :: error_message
      INTEGER                                            :: i, ik, ikk, ip, n_ptr, npline, npoints
      REAL(KIND=dp), DIMENSION(3)                        :: kpptr

      CALL section_vals_val_get(kpset, "NPOINTS", i_rep_section=i_rep, i_val=npline)
      CALL section_vals_val_get(kpset, "UNITS", i_rep_section=i_rep, c_val=ustr)
      CALL uppercase(ustr)
      CALL section_vals_val_get(kpset, "SPECIAL_POINT", i_rep_section=i_rep, n_rep_val=n_ptr)
      ALLOCATE (kspecial(3, n_ptr))
      ALLOCATE (spname(n_ptr))
      DO ip = 1, n_ptr
         CALL section_vals_val_get(kpset, "SPECIAL_POINT", i_rep_section=i_rep, i_rep_val=ip, c_vals=strptr)
         IF (SIZE(strptr(:), 1) == 4) THEN
            spname(ip) = strptr(1)
            DO i = 1, 3
               CALL read_float_object(strptr(i + 1), kpptr(i), error_message)
               IF (LEN_TRIM(error_message) > 0) CPABORT(TRIM(error_message))
            END DO
         ELSE IF (SIZE(strptr(:), 1) == 3) THEN
            spname(ip) = "not specified"
            DO i = 1, 3
               CALL read_float_object(strptr(i), kpptr(i), error_message)
               IF (LEN_TRIM(error_message) > 0) CPABORT(TRIM(error_message))
            END DO
         ELSE
            CPABORT("Input SPECIAL_POINT invalid")
         END IF
         SELECT CASE (ustr)
         CASE ("B_VECTOR")
            kspecial(1:3, ip) = kpptr(1:3)
         CASE ("CART_ANGSTROM")
            kspecial(1:3, ip) = (kpptr(1)*cart_hmat(1, 1:3) + &
                                 kpptr(2)*cart_hmat(2, 1:3) + &
                                 kpptr(3)*cart_hmat(3, 1:3))/twopi*angstrom
         CASE ("CART_BOHR")
            kspecial(1:3, ip) = (kpptr(1)*cart_hmat(1, 1:3) + &
                                 kpptr(2)*cart_hmat(2, 1:3) + &
                                 kpptr(3)*cart_hmat(3, 1:3))/twopi
         CASE DEFAULT
            CPABORT("Unknown unit <"//TRIM(ustr)//"> specified for k-point definition")
         END SELECT
      END DO
      npoints = (n_ptr - 1)*npline + 1
      CPASSERT(npoints >= 1)

      ALLOCATE (kpgeneral(3, npoints))
      kpgeneral(1:3, 1) = kspecial(1:3, 1)
      ikk = 1
      DO ik = 2, n_ptr
         DO ip = 1, npline
            ikk = ikk + 1
            kpgeneral(1:3, ikk) = kspecial(1:3, ik - 1) + &
                                  REAL(ip, KIND=dp)/REAL(npline, KIND=dp)* &
                                  (kspecial(1:3, ik) - kspecial(1:3, ik - 1))
         END DO
      END DO

      IF (unit_nr > 0) THEN
         WRITE (UNIT=unit_nr, FMT="(T2,A,I4,T71,I10)") &
            "KPOINTS| Number of k-points in set ", i_rep, npoints
         WRITE (UNIT=unit_nr, FMT="(T2,A)") &
            "KPOINTS| In units of b-vector [2pi/Bohr]"
         DO ip = 1, n_ptr
            WRITE (UNIT=unit_nr, FMT="(T2,A,I5,1X,A11,3(1X,F12.6))") &
               "KPOINTS| Special point ", ip, ADJUSTL(TRIM(spname(ip))), kspecial(1:3, ip)
         END DO
      END IF

   END SUBROUTINE bs_build_kpath

! **************************************************************************************************
!> \brief Write the header of one k-point set (its special points) to the band structure file
!> \param i_rep index of the k-point set
!> \param kspecial (3, n_ptr) special points in b-vector units
!> \param spname (n_ptr) special point names
!> \param npoints number of k-points of the set
!> \param n_bands number of bands written per k point
!> \param do_soc bands are spinors of DFT%SOC
!> \param unit_nr default output unit
!> \param bs_data_unit band structure data unit
! **************************************************************************************************
   SUBROUTINE bs_write_set_header(i_rep, kspecial, spname, npoints, n_bands, do_soc, unit_nr, &
                                  bs_data_unit)
      INTEGER, INTENT(IN)                                :: i_rep
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: kspecial
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), INTENT(IN)                        :: spname
      INTEGER, INTENT(IN)                                :: npoints, n_bands
      LOGICAL, INTENT(IN)                                :: do_soc
      INTEGER, INTENT(IN)                                :: unit_nr, bs_data_unit

      INTEGER                                            :: ip

      ! on the default output unit the special points are already listed by bs_build_kpath
      IF (bs_data_unit > 0 .AND. (bs_data_unit /= unit_nr)) THEN
         IF (do_soc) THEN
            WRITE (UNIT=bs_data_unit, FMT="(4(A,I0),A)") "# Set ", i_rep, ": ", SIZE(kspecial, 2), &
               " special points, ", npoints, " k-points, ", n_bands, " spinors"
            WRITE (UNIT=bs_data_unit, FMT="(A)") &
               "# Spinors with spin-orbit coupling (DFT%SOC). Spin x, y, z: <sigma_x>, <sigma_y>, "// &
               "<sigma_z> in Cartesian axes,", &
               "# <S> = hbar/2 <sigma>; degenerate spinors: average over the degenerate set."
         ELSE
            WRITE (UNIT=bs_data_unit, FMT="(4(A,I0),A)") "# Set ", i_rep, ": ", SIZE(kspecial, 2), &
               " special points, ", npoints, " k-points, ", n_bands, " bands"
         END IF
         DO ip = 1, SIZE(kspecial, 2)
            WRITE (UNIT=bs_data_unit, FMT="(A,I0,T20,T24,3(1X,F14.8),2X,A)") &
               "#  Special point ", ip, kspecial(1:3, ip), ADJUSTL(TRIM(spname(ip)))
         END DO
      END IF

   END SUBROUTINE bs_write_set_header

! **************************************************************************************************
!> \brief Collect the band energies and occupations of one k-point batch from the k-point
!>        groups and write their blocks to the band structure data unit
!> \param qs_env ...
!> \param kpoint k-points of the batch with their MOs
!> \param bs_data_unit band structure data unit
!> \param ik_offset global k-point index offset preceding this batch
!> \param path_weight uniform path weight (1 / total number of path points)
! **************************************************************************************************
   SUBROUTINE bs_write_standard_set(qs_env, kpoint, bs_data_unit, ik_offset, path_weight)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoint
      INTEGER, INTENT(IN)                                :: bs_data_unit, ik_offset
      REAL(KIND=dp), INTENT(IN)                          :: path_weight

      INTEGER                                            :: ik, ikpgr, imo, ispin, nkp, nmo, nspins
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: my_kpgrp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigval, occnum
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp

      CALL get_qs_env(qs_env, dft_control=dft_control)
      nspins = dft_control%nspins
      kp => kpoint%kp_env(1)
      CALL get_mo_set(kp%mos(1), nmo=nmo)
      CALL get_kpoint_info(kpoint, nkp=nkp, kp_range=kp_range, xkp=xkp)

      ALLOCATE (eigval(nmo), occnum(nmo))
      DO ik = 1, nkp
         my_kpgrp = (ik >= kp_range(1) .AND. ik <= kp_range(2))
         DO ispin = 1, nspins
            IF (my_kpgrp) THEN
               ikpgr = ik - kp_range(1) + 1
               kp => kpoint%kp_env(ikpgr)
               CALL get_mo_set(kp%mos(ispin), eigenvalues=eigenvalues, occupation_numbers=occupation_numbers)
               eigval(1:nmo) = eigenvalues(1:nmo)
               occnum(1:nmo) = occupation_numbers(1:nmo)
            ELSE
               eigval(1:nmo) = 0.0_dp
               occnum(1:nmo) = 0.0_dp
            END IF
            CALL kpoint%para_env_inter_kp%sum(eigval)
            CALL kpoint%para_env_inter_kp%sum(occnum)
            IF (bs_data_unit > 0) THEN
               WRITE (UNIT=bs_data_unit, FMT="(A,I0,T15,A,I0,A,T24,3(1X,F14.8),3X,F14.8)") &
                  "#  Point ", ik_offset + ik, "  Spin ", ispin, ":", xkp(1:3, ik), path_weight
               WRITE (UNIT=bs_data_unit, FMT="(A)") &
                  "#   Band    Energy [eV]     Occupation"
               DO imo = 1, nmo
                  WRITE (UNIT=bs_data_unit, FMT="(T2,I7,2(1X,F14.8))") &
                     imo, eigval(imo)*evolt, occnum(imo)
               END DO
            END IF
         END DO
      END DO
      DEALLOCATE (eigval, occnum)

   END SUBROUTINE bs_write_standard_set

! **************************************************************************************************
!> \brief Band structure unfolding onto the primitive cell of TRANSFORMATION_MATRIX: the
!>        primitive-cell path of every KPOINT_SET is folded onto unique supercell K-points,
!>        which are diagonalized and unfolded in memory-bounded batches (module kpoint_unfolding)
!> \param qs_env ...
!> \param kpset KPOINT_SET section
!> \param u_input UNFOLDING section
!> \param n_rep number of k-point sets
!> \param nadd number of added MOs/bands
!> \param unit_nr default output unit
!> \param bs_data_unit band structure data unit
!> \param do_emass whether EFFECTIVE_MASS is active
!> \param em_xkp accumulated folded supercell k-points for effective mass
!> \param em_spname labels of accumulated special k-points
!> \param n_em running count of unique effective-mass k-points
! **************************************************************************************************
   SUBROUTINE band_unfolding(qs_env, kpset, u_input, n_rep, nadd, unit_nr, bs_data_unit, &
                             do_emass, em_xkp, em_spname, n_em)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: kpset, u_input
      INTEGER, INTENT(IN)                                :: n_rep, nadd, unit_nr, bs_data_unit
      LOGICAL, INTENT(IN)                                :: do_emass
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: em_xkp
      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:), INTENT(INOUT)        :: em_spname
      INTEGER, INTENT(INOUT)                             :: n_em

      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:)                       :: spname
      INTEGER                                            :: batch_size, i_rep, ib1, ib2, min_ngr, &
                                                            nfold, nfold_sp, ngr_b, nmo, npoints, &
                                                            nspins
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ksp_map, path2K
      REAL(KIND=dp)                                      :: sumdev, t1, t2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: kpfolded, kpgeneral, ksp_folded, kspecial
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: eigval_all, occnum_all
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: wall
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(unfolding_env_type)                           :: uf

      CALL get_qs_env(qs_env, dft_control=dft_control, para_env=para_env)
      nspins = dft_control%nspins
      CALL unfolding_setup(uf, qs_env, u_input, unit_nr, bs_data_unit)
      DO i_rep = 1, n_rep
         t1 = m_walltime()
         ! CART_* KPOINT_SET units must convert with the primitive lattice: the
         ! unfolding path points are primitive-cell k-points (avoids double folding)
         CALL bs_build_kpath(kpset, i_rep, uf%h_pc, unit_nr, kspecial, spname, kpgeneral)
         IF (do_emass) THEN
            CALL unfolding_fold_kpath(uf, kspecial, ksp_folded, ksp_map, nfold_sp)
            CALL bs_append_emass_points(em_xkp, em_spname, n_em, &
                                        ksp_folded(1:3, ksp_map(1:SIZE(kspecial, 2))), spname)
            DEALLOCATE (ksp_folded, ksp_map)
         END IF
         npoints = SIZE(kpgeneral, 2)
         CALL unfolding_fold_kpath(uf, kpgeneral, kpfolded, path2K, nfold)
         IF (unit_nr > 0) THEN
            WRITE (unit_nr, FMT="(T2,A,I0,A,I0,A,I0,A)") "UNFOLD_BAND| Set ", i_rep, ": ", &
               npoints, " path points -> ", nfold, " unique supercell K-points"
         END IF
         CALL bs_choose_batch_layout(qs_env, nadd, nfold, .TRUE., .FALSE., batch_size, min_ngr)
         IF (batch_size < nfold .AND. unit_nr > 0) THEN
            WRITE (unit_nr, FMT="(T2,A,I0,A,I0,A,I0,A,I0,A)") &
               "UNFOLD_BAND| Set ", i_rep, ": batching ", nfold, " K-points in chunks of <= ", &
               batch_size, " (min group size ", min_ngr, ")"
         END IF
         sumdev = 0.0_dp
         DO ib1 = 1, nfold, batch_size
            ib2 = MIN(nfold, ib1 + batch_size - 1)
            ngr_b = bs_batch_group_size(para_env%num_pe, min_ngr, ib2 - ib1 + 1)
            NULLIFY (kpoint)
            CALL calculate_kp_orbitals(qs_env, kpoint, "GENERAL", nadd, &
                                       kpgeneral=kpfolded(1:3, ib1:ib2), &
                                       group_size_ext=ngr_b, alloc_dm=.FALSE.)
            IF (ib1 == 1) THEN
               kp => kpoint%kp_env(1)
               CALL get_mo_set(kp%mos(1), nmo=nmo)
               CALL bs_write_set_header(i_rep, kspecial, spname, npoints, nmo, .FALSE., unit_nr, &
                                        bs_data_unit)
               ALLOCATE (wall(npoints, nmo, 0:uf%n_groups, nspins))
               ALLOCATE (eigval_all(nmo, nfold, nspins), occnum_all(nmo, nfold, nspins))
               wall = 0.0_dp
               eigval_all = 0.0_dp
               occnum_all = 0.0_dp
            END IF
            CALL unfolding_process_batch(uf, qs_env, kpoint, kpgeneral, path2K, ib1 - 1, &
                                         wall, eigval_all, occnum_all, sumdev)
            CALL kpoint_release(kpoint)
         END DO
         CALL unfolding_finish_set(para_env, kpfolded, kpgeneral, path2K, eigval_all, occnum_all, &
                                   wall, sumdev, unit_nr, bs_data_unit)
         DEALLOCATE (kpfolded, kspecial, spname, kpgeneral, path2K, wall, eigval_all, occnum_all)
         t2 = m_walltime()
         IF (unit_nr > 0) THEN
            WRITE (UNIT=unit_nr, FMT="(T2,A,T67,F14.3)") "KPOINTS| Time for k-point line ", t2 - t1
         END IF
      END DO
      CALL unfolding_env_release(uf)

   END SUBROUTINE band_unfolding

! **************************************************************************************************
!> \brief Choose k-point batch size and minimum k-point group size so band-structure diagonalization
!>        and unfolding stay within bs_batch_mem_bytes per rank while respecting any explicit
!>        &DFT%KPOINTS%PARALLEL_GROUP_SIZE setting
!> \param qs_env ...
!> \param nadd number of added MOs/bands
!> \param nkp_total total number of k-points in the set
!> \param need_shalf whether S(K)^{1/2} is stored per k-point (unfolding or Loewdin DFT+U)
!> \param do_soc DFT%SOC: adds the memory of the spinor Hamiltonian and its eigenvectors
!> \param batch_size maximum number of k-points processed in one batch
!> \param min_ngr minimum MPI ranks per k-point group
!> \param keep_overlap_spectrum whether lowdin_evec is also retained per k-point
! **************************************************************************************************
   SUBROUTINE bs_choose_batch_layout(qs_env, nadd, nkp_total, need_shalf, do_soc, batch_size, &
                                     min_ngr, keep_overlap_spectrum)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: nadd, nkp_total
      LOGICAL, INTENT(IN)                                :: need_shalf, do_soc
      INTEGER, INTENT(OUT)                               :: batch_size, min_ngr
      LOGICAL, INTENT(IN), OPTIONAL                      :: keep_overlap_spectrum

      INTEGER :: igr, kplocal_max, max_batch, nao, nbatches, ngr, nkp_grp, nmo, nmo_eff, npe, &
         nspins, omp_threads, scf_group_size, user_min_ngr
      INTEGER(KIND=int_8) :: budget_group, min_group_bytes, n_shalf_mats, nao8, nmo8, per_k_bytes, &
         soc_work_bytes, threaded_work_bytes, work_bytes
      LOGICAL                                            :: keep_spect, pgs_explicit
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL get_qs_env(qs_env, dft_control=dft_control, para_env=para_env)
      npe = para_env%num_pe
      nspins = dft_control%nspins
      CALL get_mo_set(qs_env%mos(1), nao=nao, nmo=nmo)
      nmo_eff = MAX(1, MIN(nao, nmo + nadd))

      CALL section_vals_val_get(qs_env%input, "DFT%KPOINTS%PARALLEL_GROUP_SIZE", &
                                i_val=scf_group_size, explicit=pgs_explicit)
      IF (.NOT. pgs_explicit) scf_group_size = -1
      IF (scf_group_size == 0) THEN
         user_min_ngr = npe
      ELSE IF (scf_group_size > 0) THEN
         user_min_ngr = MIN(scf_group_size, npe)
      ELSE
         user_min_ngr = 1
      END IF

      omp_threads = 1
!$    omp_threads = omp_get_max_threads()

      keep_spect = .FALSE.
      IF (PRESENT(keep_overlap_spectrum)) keep_spect = keep_overlap_spectrum
      n_shalf_mats = MERGE(MERGE(2_int_8, 1_int_8, keep_spect), 0_int_8, need_shalf)
      nao8 = INT(nao, KIND=int_8)
      nmo8 = INT(nmo_eff, KIND=int_8)
      work_bytes = bs_solver_work_matrices*nao8*nao8*complex_dp_bytes
      per_k_bytes = (INT(nspins, KIND=int_8)*nao8*nmo8 + &
                     n_shalf_mats*nao8*nao8)*complex_dp_bytes
      soc_work_bytes = 0_int_8
      IF (do_soc) THEN
         per_k_bytes = per_k_bytes + bs_soc_matrices_per_k*nao8*nao8*complex_dp_bytes
         soc_work_bytes = bs_soc_work_matrices*nao8*nao8*complex_dp_bytes
      END IF
      ! the spinors of DFT%SOC are computed serially after the diagonalisation
      threaded_work_bytes = MAX(work_bytes*INT(omp_threads, KIND=int_8), soc_work_bytes)
      work_bytes = MAX(work_bytes, soc_work_bytes)
      min_group_bytes = work_bytes + per_k_bytes

      ngr = npe
      DO igr = npe, user_min_ngr, -1
         IF (MOD(npe, igr) /= 0) CYCLE
         IF (npe/igr > nkp_total) CYCLE
         IF (min_group_bytes <= bs_batch_mem_bytes*INT(igr, KIND=int_8)) ngr = igr
      END DO
      min_ngr = ngr
      nkp_grp = npe/ngr

      budget_group = bs_batch_mem_bytes*INT(ngr, KIND=int_8)
      kplocal_max = 1
      IF (per_k_bytes > 0_int_8) THEN
         IF (ngr == 1 .AND. omp_threads > 1) THEN
            ! For 1-rank groups kp_diag_local_phase spawns MIN(omp_threads, kplocal) OpenMP
            ! workers; stay at kplocal = 1 unless multi-worker workspaces also fit in budget.
            IF (threaded_work_bytes + per_k_bytes <= budget_group) THEN
               kplocal_max = INT(MIN(INT(nkp_total, KIND=int_8), &
                                     MAX(1_int_8, (budget_group - threaded_work_bytes)/per_k_bytes)))
            END IF
         ELSE IF (work_bytes + per_k_bytes <= budget_group) THEN
            kplocal_max = INT(MIN(INT(nkp_total, KIND=int_8), &
                                  MAX(1_int_8, (budget_group - work_bytes)/per_k_bytes)))
         END IF
      END IF

      max_batch = MIN(nkp_total, MAX(1, nkp_grp*kplocal_max))
      nbatches = (nkp_total + max_batch - 1)/max_batch
      batch_size = (nkp_total + nbatches - 1)/nbatches

   END SUBROUTINE bs_choose_batch_layout

! **************************************************************************************************
!> \brief Smallest valid k-point group size (>= min_ngr, dividing npe) with npe/ngr <= nkp_b
!> \param npe total MPI ranks
!> \param min_ngr minimum MPI ranks per k-point group
!> \param nkp_b number of k-points in the current batch
!> \return valid parallel_group_size for kpoint_env_initialize
! **************************************************************************************************
   PURE FUNCTION bs_batch_group_size(npe, min_ngr, nkp_b) RESULT(ngr_b)
      INTEGER, INTENT(IN)                                :: npe, min_ngr, nkp_b
      INTEGER                                            :: ngr_b

      INTEGER                                            :: igr

      ngr_b = npe
      DO igr = npe, min_ngr, -1
         IF (MOD(npe, igr) /= 0) CYCLE
         IF (npe/igr > nkp_b) CYCLE
         ngr_b = igr
      END DO

   END FUNCTION bs_batch_group_size

! **************************************************************************************************
!> \brief diagonalize KS matrices at a set of kpoints
!> \param qs_env ...
!> \param kpoint ...
!> \param scheme ...
!> \param nadd ...
!> \param mp_grid ...
!> \param kpgeneral ...
!> \param group_size_ext ...
!> \param kp_shift ...
!> \param gamma_centered ...
!> \param alloc_dm Allocate per-kpoint density matrices (default .TRUE.)
!> \param keep_overlap_spectrum Retain overlap eigenbasis and eigenvalues for Lowdin derivatives
!> \author JGH
! **************************************************************************************************
   SUBROUTINE calculate_kp_orbitals(qs_env, kpoint, scheme, nadd, mp_grid, kpgeneral, group_size_ext, &
                                    kp_shift, gamma_centered, alloc_dm, keep_overlap_spectrum)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoint
      CHARACTER(LEN=*), INTENT(IN)                       :: scheme
      INTEGER, INTENT(IN)                                :: nadd
      INTEGER, DIMENSION(3), INTENT(IN), OPTIONAL        :: mp_grid
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: kpgeneral
      INTEGER, INTENT(IN), OPTIONAL                      :: group_size_ext
      REAL(KIND=dp), DIMENSION(3), INTENT(IN), OPTIONAL  :: kp_shift
      LOGICAL, INTENT(IN), OPTIONAL                      :: gamma_centered, alloc_dm, &
                                                            keep_overlap_spectrum

      INTEGER                                            :: ik, ispin
      LOGICAL                                            :: diis_step
      REAL(dp), POINTER                                  :: potential(:, :)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type), ALLOCATABLE                     :: hfx_matrix(:, :)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_ks_bands, matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: scf_kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL calculate_kpoints_for_bs(kpoint, scheme, group_size_ext, mp_grid, kpgeneral, &
                                    kp_shift, gamma_centered)

      CALL get_qs_env(qs_env=qs_env, para_env=para_env, blacs_env=blacs_env)
      CALL kpoint_env_initialize(kpoint, para_env, blacs_env)

      CALL kpoint_initialize_mos(kpoint, qs_env%mos, nadd, alloc_dm=alloc_dm)
      CALL kpoint_initialize_mo_set(kpoint)

      CALL get_qs_env(qs_env, sab_kp=sab_nl, dft_control=dft_control)
      CALL kpoint_init_cell_index(kpoint, sab_nl, para_env, dft_control%nimages)

      CALL get_qs_env(qs_env, matrix_ks_kp=matrix_ks, matrix_s_kp=matrix_s, &
                      scf_env=scf_env, scf_control=scf_control, kpoints=scf_kpoints)
      NULLIFY (potential)
      IF (ASSOCIATED(scf_kpoints)) THEN
         IF (ALLOCATED(scf_kpoints%hubbard_v)) THEN
            IF (ANY(scf_kpoints%hubbard_v /= 0.0_dp)) potential => scf_kpoints%hubbard_v
         END IF
      END IF
      IF (ASSOCIATED(potential)) THEN
         IF (ALLOCATED(scf_kpoints%shells)) THEN
            CALL tensorial_kp_projectors(kpoint, scf_kpoints, matrix_s, scf_env%scf_work1(1))
         ELSE
            CALL diag_kp_smat(matrix_s, kpoint, scf_env%scf_work1, &
                              lowdin_forces=keep_overlap_spectrum)
            DO ik = 1, SIZE(kpoint%kp_env)
               CALL plus_u_kp_prepare(kpoint%kp_env(ik), scf_kpoints, .FALSE.)
            END DO
         END IF
      END IF
      ! RI-RS HFX: K_μν(k) at every k point instead of the Fourier sum of the images K(R);
      ! without DFT%XC%HF%RI_RS, hfx_matrix stays unallocated (absent in do_general_diag_kp)
      CALL hfx_matrices_at_band_kpoints(qs_env, kpoint, matrix_ks, matrix_ks_bands, &
                                        hfx_matrix)
      CALL do_general_diag_kp(matrix_ks_bands, matrix_s, kpoint, scf_env, scf_control, .FALSE., &
                              diis_step, &
                              potential=potential, hfx_matrix=hfx_matrix)
      IF (ALLOCATED(hfx_matrix)) THEN
         CALL dbcsr_deallocate_matrix_set(matrix_ks_bands)
         DO ispin = 1, SIZE(hfx_matrix, 2)
            DO ik = 1, SIZE(hfx_matrix, 1)
               CALL cp_cfm_release(hfx_matrix(ik, ispin))
            END DO
         END DO
         DEALLOCATE (hfx_matrix)
      END IF

   END SUBROUTINE calculate_kp_orbitals

! **************************************************************************************************
!> \brief ...
!> \param kpoint ...
!> \param scheme ...
!> \param group_size_ext ...
!> \param mp_grid ...
!> \param kpgeneral ...
!> \param kp_shift ...
!> \param gamma_centered ...
! **************************************************************************************************
   SUBROUTINE calculate_kpoints_for_bs(kpoint, scheme, group_size_ext, mp_grid, kpgeneral, &
                                       kp_shift, gamma_centered)

      TYPE(kpoint_type), POINTER                         :: kpoint
      CHARACTER(LEN=*), INTENT(IN)                       :: scheme
      INTEGER, INTENT(IN), OPTIONAL                      :: group_size_ext
      INTEGER, DIMENSION(3), INTENT(IN), OPTIONAL        :: mp_grid
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: kpgeneral
      REAL(KIND=dp), DIMENSION(3), INTENT(IN), OPTIONAL  :: kp_shift
      LOGICAL, INTENT(IN), OPTIONAL                      :: gamma_centered

      INTEGER                                            :: i, idim, ix, iy, iz, npoints
      INTEGER, DIMENSION(3)                              :: ik
      LOGICAL                                            :: gamma_mesh
      REAL(KIND=dp), DIMENSION(3)                        :: kpt_latt, shift

      CPASSERT(.NOT. ASSOCIATED(kpoint))

      CALL kpoint_create(kpoint)

      IF (PRESENT(kp_shift)) THEN
         shift = kp_shift
      ELSE
         shift = 0.0_dp
      END IF
      IF (PRESENT(gamma_centered)) THEN
         gamma_mesh = gamma_centered
      ELSE
         gamma_mesh = .FALSE.
      END IF

      kpoint%kp_scheme = scheme
      kpoint%symmetry = .FALSE.
      kpoint%verbose = .FALSE.
      kpoint%full_grid = .FALSE.
      kpoint%use_real_wfn = .FALSE.
      kpoint%gamma_centered = gamma_mesh
      kpoint%kp_shift = shift
      kpoint%eps_geo = 1.e-6_dp
      IF (PRESENT(group_size_ext)) THEN
         kpoint%parallel_group_size = group_size_ext
      ELSE
         kpoint%parallel_group_size = -1
      END IF
      SELECT CASE (scheme)
      CASE ("GAMMA")
         kpoint%nkp = 1
         ALLOCATE (kpoint%xkp(3, 1), kpoint%wkp(1))
         kpoint%xkp(1:3, 1) = 0.0_dp
         kpoint%wkp(1) = 1.0_dp
         kpoint%symmetry = .TRUE.
         ALLOCATE (kpoint%kp_sym(1))
         NULLIFY (kpoint%kp_sym(1)%kpoint_sym)
         CALL kpoint_sym_create(kpoint%kp_sym(1)%kpoint_sym)
      CASE ("MONKHORST-PACK", "MACDONALD")
         CPASSERT(PRESENT(mp_grid))
         npoints = mp_grid(1)*mp_grid(2)*mp_grid(3)
         kpoint%nkp_grid(1:3) = mp_grid(1:3)
         kpoint%full_grid = .TRUE.
         kpoint%nkp = npoints
         ALLOCATE (kpoint%xkp(3, npoints), kpoint%wkp(npoints))
         kpoint%wkp(:) = 1._dp/REAL(npoints, KIND=dp)
         i = 0
         DO ix = 1, mp_grid(1)
            DO iy = 1, mp_grid(2)
               DO iz = 1, mp_grid(3)
                  i = i + 1
                  ik = [ix, iy, iz]
                  DO idim = 1, 3
                     IF (gamma_mesh .AND. MOD(mp_grid(idim), 2) == 0) THEN
                        kpt_latt(idim) = REAL(2*ik(idim) - mp_grid(idim), KIND=dp)/ &
                                         (2._dp*REAL(mp_grid(idim), KIND=dp))
                     ELSE
                        kpt_latt(idim) = REAL(2*ik(idim) - mp_grid(idim) - 1, KIND=dp)/ &
                                         (2._dp*REAL(mp_grid(idim), KIND=dp))
                     END IF
                  END DO
                  kpoint%xkp(1:3, i) = kpt_latt(1:3) + shift(1:3)
               END DO
            END DO
         END DO
         ! default: no symmetry settings
         ALLOCATE (kpoint%kp_sym(kpoint%nkp))
         DO i = 1, kpoint%nkp
            NULLIFY (kpoint%kp_sym(i)%kpoint_sym)
            CALL kpoint_sym_create(kpoint%kp_sym(i)%kpoint_sym)
         END DO
      CASE ("GENERAL")
         CPASSERT(PRESENT(kpgeneral))
         npoints = SIZE(kpgeneral, 2)
         kpoint%nkp = npoints
         ALLOCATE (kpoint%xkp(3, npoints), kpoint%wkp(npoints))
         kpoint%wkp(:) = 1._dp/REAL(npoints, KIND=dp)
         kpoint%xkp(1:3, 1:npoints) = kpgeneral(1:3, 1:npoints)
         ! default: no symmetry settings
         ALLOCATE (kpoint%kp_sym(kpoint%nkp))
         DO i = 1, kpoint%nkp
            NULLIFY (kpoint%kp_sym(i)%kpoint_sym)
            CALL kpoint_sym_create(kpoint%kp_sym(i)%kpoint_sym)
         END DO
      CASE DEFAULT
         CPABORT("Unknown kpoint scheme requested")
      END SELECT

   END SUBROUTINE calculate_kpoints_for_bs

END MODULE qs_band_structure
