!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief K-point MO wavefunction dump to TEXT file for post-processing (PDOS, etc.)
!> \par History
!>       2026.02 created
! **************************************************************************************************

MODULE kpoint_mo_dump

   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_get_submatrix,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_deallocate_matrix, dbcsr_desymmetrize, dbcsr_p_type, dbcsr_set, &
        dbcsr_type, dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE input_constants,                 ONLY: soc_method_none
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: rskp_transform
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              get_qs_kind_set,&
                                              qs_kind_type
   USE qs_kpoint_operators,             ONLY: kpoint_slot_s
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: write_kpoint_mo_data

   ! Enum values for AO_EXPORT_TYPE keyword
   INTEGER, PARAMETER, PUBLIC :: mokp_ao_gto_basis = 1, &
                                 mokp_ao_overlap_matrix = 2

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'kpoint_mo_dump'

CONTAINS

! **************************************************************************************************
!> \brief Write k-point resolved MO data to formatted text file.
!>
!>  The output file contains, for each k-point:
!>    - Eigenvalues and occupations
!>    - MO coefficient matrix C(k) (real and imaginary parts)
!>    - Orbital normalization metric (if AO_EXPORT_TYPE = OVERLAP_MATRIX)
!>  Plus a header with cell, atom info, and either GTO basis set definition
!>  (AO_EXPORT_TYPE = GTO_BASIS) or AO metadata list (AO_EXPORT_TYPE = OVERLAP_MATRIX).
!>
!>  Parallel strategy:
!>    MO coefficients:  cp_fm_get_submatrix or cp_cfm_get_submatrix
!>                      (collective on kp-group), then para_env_inter_kp%sum.
!>    S(k):             Built on global communicator using rskp_transform,
!>                      then copy_dbcsr_to_fm + cp_fm_get_submatrix.
!>    File write:       Only on ionode (cp_print_key_unit_nr returns -1 elsewhere).
!>
!> \param qs_env  the QS environment (after converged SCF with k-points)
!> \param print_section  the &MO_KP print key section (contains NDIGITS, AO_EXPORT_TYPE)
!> \param spinor_coeff Distributed SOC eigenvectors for the local k points
!> \param spinor_energies Spinor energies in hartree for all k points
!> \param spinor_occupations Occupations of the spinor states
! **************************************************************************************************
   SUBROUTINE write_kpoint_mo_data(qs_env, print_section, spinor_coeff, spinor_energies, spinor_occupations)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: print_section
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: spinor_coeff
      REAL(dp), DIMENSION(:, :), INTENT(IN), OPTIONAL    :: spinor_energies, spinor_occupations

      CHARACTER(LEN=*), PARAMETER :: routineN = 'write_kpoint_mo_data'
      CHARACTER(LEN=6), PARAMETER                        :: angmom = "spdfgh"

      CHARACTER(LEN=2)                                   :: element_symbol
      CHARACTER(LEN=20)                                  :: fmtstr_gto, fmtstr_sparse, fmtstr_spin, &
                                                            fmtstr_vec
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: C_buf, metric, spin_buf
      INTEGER :: ao_export_type, atom_shell_index, handle, i, iao, iatom, ikind, ikp, ikp_loc, &
         imo, ipgf, iset, isgf_global, ishell, ispin, iw, j, lshell, m_ao, n, nao, natom, ndigits, &
         nkp, nmo, nset_atom, nspins, output_unit, unit_choice, z_nuc
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf, last_sgf
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(:), POINTER                     :: npgf_set, nshell_set
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf_set, l_set, last_sgf_set
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: do_kpoints, native_metric, use_real_wfn, &
                                                            write_overlap, write_spinors
      REAL(KIND=dp)                                      :: expzet, prefac, scale_factor, thresh, &
                                                            zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eval_buf, occ_buf
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Cim_buf, Cre_buf, Sim_buf, Sre_buf
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers, wkp
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp, zet
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: gcc
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env_global
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_S
      TYPE(cp_fm_type)                                   :: fm_S_global
      TYPE(cp_fm_type), POINTER                          :: mo_coeff_re
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dbcsr_type), POINTER                          :: cmatrix, rmatrix, tmpmat
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_kp
      TYPE(mp_para_env_type), POINTER                    :: para_env_global, para_env_inter_kp
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      ! With SPINORS, write the scalar and SOC states together after the final
      ! SOC diagonalization so their MO phases and ordering always agree.
      logger => cp_get_default_logger()
      CALL section_vals_val_get(print_section, "SPINORS", l_val=write_spinors)
      IF (write_spinors) THEN
         IF (.NOT. BTEST(cp_print_key_should_output(logger%iter_info, print_section, ""), cp_p_file)) RETURN
         CALL get_qs_env(qs_env, dft_control=dft_control, do_kpoints=do_kpoints)
         IF (dft_control%soc_method == soc_method_none .OR. .NOT. do_kpoints) THEN
            CPABORT("MO_KP SPINORS requires DFT%SOC and KPOINTS")
         END IF
      END IF
      IF (write_spinors .NEQV. PRESENT(spinor_coeff)) RETURN

      CALL timeset(routineN, handle)
      output_unit = cp_logger_get_default_io_unit(logger)

      ! ================================================================
      ! Gather all required data from qs_env
      ! ================================================================
      NULLIFY (cell, dft_control, kpoints, particle_set, qs_kind_set, matrix_s, &
               sab_nl, para_env_global, blacs_env_global)

      CALL get_qs_env(qs_env, &
                      cell=cell, &
                      dft_control=dft_control, &
                      kpoints=kpoints, &
                      particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, &
                      matrix_s_kp=matrix_s, &
                      para_env=para_env_global, &
                      blacs_env=blacs_env_global)

      nspins = dft_control%nspins
      natom = SIZE(particle_set)

      CALL get_kpoint_info(kpoints, nkp=nkp, xkp=xkp, wkp=wkp, &
                           use_real_wfn=use_real_wfn, kp_range=kp_range, &
                           sab_nl=sab_nl, cell_to_index=cell_to_index, &
                           para_env_inter_kp=para_env_inter_kp)
      CPASSERT(ASSOCIATED(sab_nl))

      ! Total number of AOs and MOs
      CALL get_qs_kind_set(qs_kind_set, nsgf=nao)

      nmo = 0
      IF (SIZE(kpoints%kp_env) > 0) THEN
         mos_kp => kpoints%kp_env(1)%mos
         CALL get_mo_set(mo_set=mos_kp(1), nmo=nmo)
      END IF
      CALL para_env_inter_kp%max(nmo)
      IF (write_spinors) THEN
         CPASSERT(PRESENT(spinor_energies) .AND. PRESENT(spinor_occupations))
         CPASSERT(nspins == 1 .AND. SIZE(spinor_energies, 1) == 2*nmo)
         ALLOCATE (spin_buf(2*nmo, 2*nmo))
      END IF

      IF (output_unit > 0) THEN
         WRITE (output_unit, '(/,T3,A)') "KPOINT_MO_DUMP| Writing k-point wavefunction data"
         WRITE (output_unit, '(T3,A,I6,A,I6,A,I6,A,I4)') &
            "KPOINT_MO_DUMP| nao=", nao, " nmo=", nmo, " nkp=", nkp, " nspins=", nspins
      END IF

      ! ================================================================
      ! Read keywords
      ! ================================================================
      CALL section_vals_val_get(print_section, "UNIT", i_val=unit_choice)
      IF (unit_choice == 2) THEN
         scale_factor = angstrom
      ELSE
         scale_factor = 1.0_dp
      END IF
      CALL section_vals_val_get(print_section, "NDIGITS", i_val=ndigits)
      ndigits = MIN(MAX(3, ndigits), 30)
      CALL section_vals_val_get(print_section, "AO_EXPORT_TYPE", i_val=ao_export_type)
      write_overlap = (ao_export_type == mokp_ao_overlap_matrix)
      native_metric = ALLOCATED(kpoints%native_operators(kpoint_slot_s)%matrices)

      ! Build format strings controlled by NDIGITS
      WRITE (UNIT=fmtstr_sparse, FMT='("(2I6,1X,ES",I0,".",I0,"E3)")') ndigits + 10, ndigits
      WRITE (UNIT=fmtstr_vec, FMT='("(5ES",I0,".",I0,"E3)")') ndigits + 10, ndigits
      WRITE (UNIT=fmtstr_gto, FMT='("(2ES",I0,".",I0,"E3)")') ndigits + 10, ndigits
      WRITE (UNIT=fmtstr_spin, FMT='("(4ES",I0,".",I0,"E3)")') ndigits + 10, ndigits
      thresh = 10.0_dp**(-ndigits)

      ! ================================================================
      ! Build atom-to-AO mapping
      ! ================================================================
      ALLOCATE (first_sgf(natom), last_sgf(natom))
      CALL get_particle_set(particle_set, qs_kind_set, &
                            first_sgf=first_sgf, last_sgf=last_sgf)

      ! ================================================================
      ! Allocate work buffers
      ! ================================================================
      ALLOCATE (Cre_buf(nao, nmo), Cim_buf(nao, nmo))
      IF (.NOT. use_real_wfn) ALLOCATE (C_buf(nao, nmo))
      ALLOCATE (eval_buf(nmo), occ_buf(nmo))

      ! Only the Gaussian overlap needs the real-space transformation.
      IF (write_overlap) THEN
         ALLOCATE (Sre_buf(nao, nao), Sim_buf(nao, nao))
      END IF
      IF (write_overlap .AND. native_metric) ALLOCATE (metric(nao, nao))
      IF (write_overlap .AND. .NOT. native_metric) THEN

         ALLOCATE (rmatrix, cmatrix, tmpmat)
         CALL dbcsr_create(rmatrix, template=matrix_s(1, 1)%matrix, &
                           matrix_type=dbcsr_type_symmetric)
         CALL dbcsr_create(cmatrix, template=matrix_s(1, 1)%matrix, &
                           matrix_type=dbcsr_type_antisymmetric)
         CALL dbcsr_create(tmpmat, template=matrix_s(1, 1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL cp_dbcsr_alloc_block_from_nbl(rmatrix, sab_nl)
         CALL cp_dbcsr_alloc_block_from_nbl(cmatrix, sab_nl)

         NULLIFY (fm_struct_S)
         CALL cp_fm_struct_create(fm_struct_S, context=blacs_env_global, &
                                  nrow_global=nao, ncol_global=nao, &
                                  para_env=para_env_global)
         CALL cp_fm_create(fm_S_global, fm_struct_S, name="S(k) work")
         CALL cp_fm_struct_release(fm_struct_S)
      END IF

      ! ================================================================
      ! Open output file via print key
      ! ================================================================
      iw = cp_print_key_unit_nr(logger, print_section, "", &
                                extension=".mokp", file_status="REPLACE")

      ! ================================================================
      ! WRITE HEADER
      ! ================================================================
      IF (iw > 0) THEN
         ! Version 2.1 keeps the 2.0 layout but stores the augmented normalization metric.
         IF (write_spinors) THEN
            WRITE (iw, '(A)') "# CP2K_KPOINT_MO_DUMP, Version 2.2"
         ELSE IF (write_overlap .AND. native_metric) THEN
            WRITE (iw, '(A)') "# CP2K_KPOINT_MO_DUMP, Version 2.1"
         ELSE
            WRITE (iw, '(A)') "# CP2K_KPOINT_MO_DUMP, Version 2.0"
         END IF
         IF (unit_choice == 2) THEN
            WRITE (iw, '(A)') "# All energies in Hartree, lengths in Angstrom, k-points in fractional reciprocal coords"
         ELSE
            WRITE (iw, '(A)') "# All energies in Hartree, lengths in Bohr, k-points in fractional reciprocal coords"
         END IF
         WRITE (iw, '(A,4I8)') "# DIMENSIONS: natom nspins nao nkp =", natom, nspins, nao, nkp
         WRITE (iw, '(A,I8)') "# NMO =", nmo
         WRITE (iw, '(A,L2)') "# USE_REAL_WFN =", use_real_wfn
         IF (write_overlap) THEN
            WRITE (iw, '(A)') "# AO_EXPORT_TYPE = OVERLAP_MATRIX"
         ELSE
            WRITE (iw, '(A)') "# AO_EXPORT_TYPE = GTO_BASIS"
         END IF
         WRITE (iw, '(A,ES12.5)') "# SPARSE_THRESHOLD =", thresh
         IF (unit_choice == 2) THEN
            WRITE (iw, '(A)') "# CELL_VECTORS [Angstrom]"
         ELSE
            WRITE (iw, '(A)') "# CELL_VECTORS [Bohr]"
         END IF
         WRITE (iw, '(3(F12.6,3X))') &
            cell%hmat(1, 1)*scale_factor, cell%hmat(2, 1)*scale_factor, cell%hmat(3, 1)*scale_factor
         WRITE (iw, '(3(F12.6,3X))') &
            cell%hmat(1, 2)*scale_factor, cell%hmat(2, 2)*scale_factor, cell%hmat(3, 2)*scale_factor
         WRITE (iw, '(3(F12.6,3X))') &
            cell%hmat(1, 3)*scale_factor, cell%hmat(2, 3)*scale_factor, cell%hmat(3, 3)*scale_factor
         ! Atom table
         IF (unit_choice == 2) THEN
            WRITE (iw, '(A)') &
               "# ATOM_LIST: Atom_ID  Element  Z_nuc  Z_eff  X [Ang]  Y [Ang]  Z [Ang]  First_AO  Last_AO"
         ELSE
            WRITE (iw, '(A)') &
               "# ATOM_LIST: Atom_ID  Element  Z_nuc  Z_eff  X [Bohr]  Y [Bohr]  Z [Bohr]  First_AO  Last_AO"
         END IF
         DO iatom = 1, natom
            ikind = particle_set(iatom)%atomic_kind%kind_number
            CALL get_atomic_kind(atomic_kind=particle_set(iatom)%atomic_kind, &
                                 element_symbol=element_symbol, z=z_nuc)
            CALL get_qs_kind(qs_kind_set(ikind), zeff=zeff)
            WRITE (iw, '(I6,2X,A2,2I6,3F15.6,2I10)') &
               iatom, element_symbol, z_nuc, NINT(zeff), particle_set(iatom)%r(:)*scale_factor, &
               first_sgf(iatom), last_sgf(iatom)
         END DO

         ! K-point list
         WRITE (iw, '(A)') "# KPOINT_LIST: ikp  kx  ky  kz  weight"
         DO ikp = 1, nkp
            WRITE (iw, '(I6,4ES18.8)') ikp, xkp(1:3, ikp), wkp(ikp)
         END DO

         IF (write_overlap) THEN
            ! MATRIX mode: write AO metadata since no GTO basis definition is written.
            ! Shell angular momentum ordering: spherical harmonics,
            ! CP2K convention m = -l, -l+1, ..., 0, ..., +l
            WRITE (iw, '(A)') "# AO_LIST: ao_index  atom_id  atom_shell_index  l  m"
            DO iatom = 1, natom
               ikind = particle_set(iatom)%atomic_kind%kind_number
               atom_shell_index = 0
               CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
               IF (ASSOCIATED(orb_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                         nset=nset_atom, nshell=nshell_set, l=l_set, &
                                         first_sgf=first_sgf_set, last_sgf=last_sgf_set)
                  DO iset = 1, nset_atom
                     DO ishell = 1, nshell_set(iset)
                        atom_shell_index = atom_shell_index + 1
                        lshell = l_set(ishell, iset)
                        DO i = first_sgf_set(ishell, iset), last_sgf_set(ishell, iset)
                           isgf_global = first_sgf(iatom) - 1 + i
                           m_ao = i - first_sgf_set(ishell, iset) - lshell
                           WRITE (iw, '(5I8)') isgf_global, iatom, atom_shell_index, lshell, m_ao
                        END DO
                     END DO
                  END DO
               END IF
            END DO
         ELSE
            ! GTO mode: write basis set definition
            ! Contraction coefficients denormalized to MOLDEN convention
            ! (i.e. for raw unnormalized primitive Gaussians).
            ! Shell angular momentum ordering: spherical harmonics,
            ! CP2K convention m = -l, -l+1, ..., 0, ..., +l
            WRITE (iw, '(A)') "# GTO_BASIS (spherical, MOLDEN convention for contraction coefficients)"
            DO iatom = 1, natom
               ikind = particle_set(iatom)%atomic_kind%kind_number
               CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
               IF (ASSOCIATED(orb_basis_set)) THEN
                  WRITE (iw, '(I6,I4)') iatom, 0
                  CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                         nset=nset_atom, npgf=npgf_set, &
                                         nshell=nshell_set, l=l_set, &
                                         zet=zet, gcc=gcc)
                  DO iset = 1, nset_atom
                     DO ishell = 1, nshell_set(iset)
                        lshell = l_set(ishell, iset)
                        IF (lshell + 1 > LEN(angmom)) THEN
                           CPWARN("MOKP: Angular momentum l > 5 not supported in GTO output, skipping")
                           CYCLE
                        END IF
                        WRITE (iw, '(A2,I6,F8.2)') &
                           angmom(lshell + 1:lshell + 1)//" ", npgf_set(iset), 1.0_dp
                        ! Denormalize gcc: undo CP2K's internal normalization
                        ! (same formula as molden_utils.F, reverse of normalise_gcc_orb)
                        prefac = 2.0_dp**lshell*(2.0_dp/pi)**0.75_dp
                        expzet = 0.25_dp*(2*lshell + 3.0_dp)
                        DO ipgf = 1, npgf_set(iset)
                           WRITE (iw, fmtstr_gto) &
                              zet(ipgf, iset), &
                              gcc(ipgf, ishell, iset)/(prefac*zet(ipgf, iset)**expzet)
                        END DO
                     END DO
                  END DO
                  WRITE (iw, '(A)') ""
               END IF
            END DO
         END IF
      END IF

      ! ================================================================
      ! WRITE PER-KPOINT DATA
      ! ================================================================
      DO ikp = 1, nkp

         ! ==============================================================
         ! A) MO coefficients, eigenvalues, occupations (per spin)
         ! ==============================================================
         DO ispin = 1, nspins

            Cre_buf(:, :) = 0.0_dp
            Cim_buf(:, :) = 0.0_dp
            eval_buf(:) = 0.0_dp
            occ_buf(:) = 0.0_dp

            IF (ikp >= kp_range(1) .AND. ikp <= kp_range(2)) THEN
               ikp_loc = ikp - kp_range(1) + 1
               kp => kpoints%kp_env(ikp_loc)
               mos_kp => kp%mos

               CALL get_mo_set(mos_kp(ispin), &
                               eigenvalues=eigenvalues, &
                               occupation_numbers=occupation_numbers)
               eval_buf(1:nmo) = eigenvalues(1:nmo)
               occ_buf(1:nmo) = occupation_numbers(1:nmo)

               IF (use_real_wfn) THEN
                  CALL get_mo_set(mos_kp(ispin), mo_coeff=mo_coeff_re)
                  CALL cp_fm_get_submatrix(mo_coeff_re, Cre_buf)
               ELSE
                  CALL get_mo_set(mos_kp(ispin), cmo_coeff=cmo_coeff)
                  CALL cp_cfm_get_submatrix(cmo_coeff, C_buf)
                  Cre_buf(:, :) = REAL(C_buf, KIND=dp)
                  Cim_buf(:, :) = AIMAG(C_buf)
               END IF
            END IF

            CALL para_env_inter_kp%sum(eval_buf)
            CALL para_env_inter_kp%sum(occ_buf)
            CALL para_env_inter_kp%sum(Cre_buf)
            IF (.NOT. use_real_wfn) CALL para_env_inter_kp%sum(Cim_buf)

            IF (iw > 0) THEN
               WRITE (iw, '(A,2I6)') "# BEGIN_KPOINT_SPIN ikp ispin =", ikp, ispin

               WRITE (iw, '(A)') "# EIGENVALUES"
               WRITE (iw, fmtstr_vec) (eval_buf(n), n=1, nmo)

               WRITE (iw, '(A)') "# OCCUPATIONS"
               WRITE (iw, fmtstr_vec) (occ_buf(n), n=1, nmo)

               WRITE (iw, '(A)') "# MO_COEFF_RE (Sparse: mo_index  ao_index  value)"
               DO imo = 1, nmo
                  DO iao = 1, nao
                     IF (ABS(Cre_buf(iao, imo)) >= thresh) THEN
                        WRITE (iw, fmtstr_sparse) imo, iao, Cre_buf(iao, imo)
                     END IF
                  END DO
               END DO

               IF (.NOT. use_real_wfn) THEN
                  WRITE (iw, '(A)') "# MO_COEFF_IM (Sparse: mo_index  ao_index  value)"
                  DO imo = 1, nmo
                     DO iao = 1, nao
                        IF (ABS(Cim_buf(iao, imo)) >= thresh) THEN
                           WRITE (iw, fmtstr_sparse) imo, iao, Cim_buf(iao, imo)
                        END IF
                     END DO
                  END DO
               END IF
               WRITE (iw, '(A,2I6)') "# END_KPOINT_SPIN ikp ispin =", ikp, ispin
            END IF

         END DO ! ispin

         ! ==============================================================
         ! B) Orbital normalization metric
         ! ==============================================================
         IF (write_overlap) THEN

            IF (native_metric) THEN
               metric = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
               IF (ikp >= kp_range(1) .AND. ikp <= kp_range(2)) THEN
                  ikp_loc = ikp - kp_range(1) + 1
                  CALL cp_cfm_get_submatrix(kpoints%native_operators(kpoint_slot_s)%matrices(ikp_loc, 1), metric)
               END IF
               CALL para_env_inter_kp%sum(metric)
               Sre_buf(:, :) = REAL(metric, KIND=dp)
               Sim_buf(:, :) = AIMAG(metric)
            ELSE
               CALL dbcsr_set(rmatrix, 0.0_dp)
               IF (use_real_wfn) THEN
                  CALL rskp_transform(rmatrix=rmatrix, rsmat=matrix_s, ispin=1, &
                                      xkp=xkp(1:3, ikp), cell_to_index=cell_to_index, &
                                      sab_nl=sab_nl)
                  Sim_buf(:, :) = 0.0_dp
               ELSE
                  CALL dbcsr_set(cmatrix, 0.0_dp)
                  CALL rskp_transform(rmatrix=rmatrix, cmatrix=cmatrix, rsmat=matrix_s, &
                                      ispin=1, xkp=xkp(1:3, ikp), &
                                      cell_to_index=cell_to_index, sab_nl=sab_nl)
                  CALL dbcsr_desymmetrize(cmatrix, tmpmat)
                  CALL copy_dbcsr_to_fm(tmpmat, fm_S_global)
                  CALL cp_fm_get_submatrix(fm_S_global, Sim_buf)
               END IF
               CALL dbcsr_desymmetrize(rmatrix, tmpmat)
               CALL copy_dbcsr_to_fm(tmpmat, fm_S_global)
               CALL cp_fm_get_submatrix(fm_S_global, Sre_buf)
            END IF

            IF (iw > 0) THEN
               WRITE (iw, '(A,I6)') "# BEGIN_OVERLAP ikp =", ikp

               WRITE (iw, '(A)') "# OVERLAP_RE (Sparse: ao_index_1  ao_index_2  value)"
               DO i = 1, nao
                  DO j = 1, nao
                     IF (ABS(Sre_buf(i, j)) >= thresh) THEN
                        WRITE (iw, fmtstr_sparse) i, j, Sre_buf(i, j)
                     END IF
                  END DO
               END DO
               IF (.NOT. use_real_wfn) THEN
                  WRITE (iw, '(A)') "# OVERLAP_IM (Sparse: ao_index_1  ao_index_2  value)"
                  DO i = 1, nao
                     DO j = 1, nao
                        IF (ABS(Sim_buf(i, j)) >= thresh) THEN
                           WRITE (iw, fmtstr_sparse) i, j, Sim_buf(i, j)
                        END IF
                     END DO
                  END DO
               END IF
               WRITE (iw, '(A,I6)') "# END_OVERLAP ikp =", ikp
            END IF

         END IF ! write_overlap

         IF (write_spinors) THEN
            spin_buf = 0.0_dp
            IF (ikp >= kp_range(1) .AND. ikp <= kp_range(2)) THEN
               ikp_loc = ikp - kp_range(1) + 1
               CALL cp_cfm_get_submatrix(spinor_coeff(ikp_loc), spin_buf)
            END IF
            CALL para_env_inter_kp%sum(spin_buf)
            IF (iw > 0) THEN
               WRITE (iw, '(A,I0)') "# BEGIN_SPINORS ikp = ", ikp
               WRITE (iw, '(A)') "# SPINOR_EIGENVALUES"
               WRITE (iw, fmtstr_vec) spinor_energies(:, ikp)
               WRITE (iw, '(A)') "# SPINOR_OCCUPATIONS"
               WRITE (iw, fmtstr_vec) spinor_occupations(:, ikp)
               WRITE (iw, '(A)') "# SPINOR_COEFFICIENTS (per spinor, per MO: Re(up) Im(up) Re(down) Im(down))"
               DO j = 1, 2*nmo
                  ! Same Cartesian spin convention as in soc_spinor_output.
                  WRITE (iw, fmtstr_spin) (-spin_buf(i + nmo, j), spin_buf(i, j), i=1, nmo)
               END DO
               WRITE (iw, '(A,I0)') "# END_SPINORS ikp = ", ikp
            END IF
         END IF

      END DO ! ikp

      ! ================================================================
      ! Finalize
      ! ================================================================
      IF (iw > 0) THEN
         WRITE (iw, '(A)') "# END_OF_FILE"
      END IF

      CALL cp_print_key_finished_output(iw, logger, print_section, "")

      IF (output_unit > 0) THEN
         WRITE (output_unit, '(T3,A)') &
            "KPOINT_MO_DUMP| Data written to .mokp file"
      END IF

      ! Release work arrays
      IF (write_overlap .AND. .NOT. native_metric) THEN
         CALL cp_fm_release(fm_S_global)
         CALL dbcsr_deallocate_matrix(rmatrix)
         CALL dbcsr_deallocate_matrix(cmatrix)
         CALL dbcsr_deallocate_matrix(tmpmat)
         DEALLOCATE (Sre_buf, Sim_buf)
      END IF
      DEALLOCATE (Cre_buf, Cim_buf)
      IF (.NOT. use_real_wfn) DEALLOCATE (C_buf)
      DEALLOCATE (eval_buf, occ_buf)
      DEALLOCATE (first_sgf, last_sgf)

      CALL timestop(handle)

   END SUBROUTINE write_kpoint_mo_data

END MODULE kpoint_mo_dump
