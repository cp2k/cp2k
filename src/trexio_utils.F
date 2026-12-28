!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief The module to read/write TREX IO files for interfacing CP2K with other programs
!> \par History
!>      05.2024 created [SB]
!>      05.2026 improved [KN]
!> \author Stefano Battaglia
!> \author Kosuke Nakano
! **************************************************************************************************
MODULE trexio_utils

   USE ai_onecenter, ONLY: sg_overlap
   USE atomic_kind_types, ONLY: get_atomic_kind
   USE basis_set_types, ONLY: gto_basis_set_type, get_gto_basis_set
   USE cell_types, ONLY: cell_type, pbc, pbc_stable, real_to_scaled
   USE cp2k_info, ONLY: cp2k_version
   USE cp_blacs_env, ONLY: cp_blacs_env_type
   USE cp_control_types, ONLY: dft_control_type
   USE cp_cfm_types, ONLY: cp_cfm_to_fm
   USE cp_dbcsr_operations, ONLY: copy_dbcsr_to_fm
   USE cp_files, ONLY: close_file, file_exists, open_file
   USE cp_fm_types, ONLY: cp_fm_get_info, cp_fm_type, cp_fm_create, cp_fm_set_all, &
                          cp_fm_get_submatrix, cp_fm_to_fm_submat_general, cp_fm_release, &
                          cp_fm_set_element
   USE cp_fm_struct, ONLY: cp_fm_struct_create, &
                           cp_fm_struct_release, &
                           cp_fm_struct_type
   USE cp_log_handling, ONLY: cp_get_default_logger, &
                              cp_logger_get_default_io_unit, &
                              cp_logger_type
   USE cp_dbcsr_api, ONLY: dbcsr_p_type, dbcsr_iterator_type, dbcsr_iterator_start, &
                           dbcsr_iterator_stop, dbcsr_iterator_blocks_left, &
                           dbcsr_iterator_next_block, dbcsr_copy, dbcsr_set, &
                           dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, &
                           dbcsr_type_symmetric, dbcsr_get_matrix_type
   USE cp_dbcsr_contrib, ONLY: dbcsr_reserve_all_blocks
   USE cp_dbcsr_output, ONLY: cp_dbcsr_write_sparse_matrix
   USE cp_output_handling, ONLY: medium_print_level
   USE external_potential_types, ONLY: sgp_potential_type, get_potential
   USE input_section_types, ONLY: section_vals_type, section_vals_get, &
                                  section_vals_val_get
   USE kinds, ONLY: default_path_length, dp
   USE kpoint_types, ONLY: kpoint_type
   USE mathconstants, ONLY: fourpi, pi, fac
   USE mathlib, ONLY: symmetrize_matrix
   USE message_passing, ONLY: mp_para_env_type
   USE orbital_pointers, ONLY: nco, nso
   USE orbital_transformation_matrices, ONLY: orbtramat
   USE particle_types, ONLY: particle_type
   USE qs_energy_types, ONLY: qs_energy_type
   USE qs_environment_types, ONLY: get_qs_env, &
                                   qs_environment_type
   USE qs_kind_types, ONLY: get_qs_kind, get_qs_kind_set, &
                            qs_kind_type
   USE qs_mo_types, ONLY: mo_set_type, get_mo_set, init_mo_set, allocate_mo_set
#ifdef __TREXIO
   USE input_constants, ONLY: plus_u_lowdin, plus_u_tensorial
   USE kinds, ONLY: default_string_length
   USE kpoint_methods, ONLY: kpoint_env_initialize, kpoint_init_cell_index, &
                             kpoint_initialize, kpoint_initialize_mo_set, &
                             kpoint_initialize_mos, kpoint_set_mo_occupation
   USE kpoint_types, ONLY: kpoint_env_type, &
                           get_kpoint_info, get_kpoint_env, kpoint_create, kpoint_release
   USE qs_kpoint_density_state, ONLY: kpoint_density_state_active
   USE qs_neighbor_list_types, ONLY: neighbor_list_set_p_type
   USE qs_scf_diagonalization, ONLY: do_general_diag_kp
   USE qs_scf_types, ONLY: qs_scf_env_type
   USE qs_wannier90, ONLY: prepare_wannier90_scf_mos
   USE scf_control_types, ONLY: scf_control_type
   USE trexio, ONLY: trexio_open, trexio_close, &
                     TREXIO_HDF5, TREXIO_SUCCESS, &
                     trexio_string_of_error, trexio_t, trexio_exit_code, &
                     trexio_write_metadata_code, trexio_write_metadata_code_num, &
                     trexio_write_nucleus_coord, trexio_read_nucleus_coord, &
                     trexio_write_nucleus_num, trexio_read_nucleus_num, &
                     trexio_write_nucleus_charge, trexio_read_nucleus_charge, &
                     trexio_write_nucleus_label, trexio_read_nucleus_label, &
                     trexio_write_nucleus_repulsion, &
                     trexio_write_cell_a, trexio_write_cell_b, trexio_write_cell_c, &
                     trexio_write_cell_g_a, trexio_write_cell_g_b, &
                     trexio_write_cell_g_c, trexio_write_cell_two_pi, &
                     trexio_write_pbc_periodic, trexio_write_pbc_k_point_num, &
                     trexio_write_pbc_k_point, trexio_write_pbc_k_point_weight, &
                     trexio_write_electron_num, trexio_read_electron_num, &
                     trexio_write_electron_up_num, trexio_read_electron_up_num, &
                     trexio_write_electron_dn_num, trexio_read_electron_dn_num, &
                     trexio_write_state_num, trexio_write_state_id, &
                     trexio_write_state_energy, &
                     trexio_write_basis_type, trexio_write_basis_prim_num, &
                     trexio_write_basis_shell_num, trexio_read_basis_shell_num, &
                     trexio_write_basis_nucleus_index, &
                     trexio_write_basis_shell_ang_mom, trexio_read_basis_shell_ang_mom, &
                     trexio_write_basis_shell_factor, &
                     trexio_write_basis_r_power, trexio_write_basis_shell_index, &
                     trexio_write_basis_exponent, trexio_write_basis_coefficient, &
                     trexio_write_basis_prim_factor, &
                     trexio_write_ecp_z_core, trexio_write_ecp_max_ang_mom_plus_1, &
                     trexio_write_ecp_num, trexio_write_ecp_ang_mom, &
                     trexio_write_ecp_nucleus_index, trexio_write_ecp_exponent, &
                     trexio_write_ecp_coefficient, trexio_write_ecp_power, &
                     trexio_write_ao_cartesian, trexio_write_ao_num, &
                     trexio_read_ao_cartesian, trexio_read_ao_num, &
                     trexio_write_ao_shell, trexio_write_ao_normalization, &
                     trexio_read_ao_shell, trexio_read_ao_normalization, &
                     trexio_write_mo_num, trexio_write_mo_energy, &
                     trexio_read_mo_num, trexio_read_mo_energy, &
                     trexio_write_mo_occupation, trexio_write_mo_spin, &
                     trexio_read_mo_occupation, trexio_read_mo_spin, &
                     trexio_write_mo_class, trexio_write_mo_coefficient, &
                     trexio_read_mo_class, trexio_read_mo_coefficient, &
                     trexio_write_mo_coefficient_im, trexio_write_mo_k_point, &
                     trexio_write_mo_type
#endif
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'trexio_utils'

   PUBLIC :: write_trexio, read_trexio

CONTAINS

! **************************************************************************************************
!> \brief Write a trexio file
!> \param qs_env the qs environment with all the info of the computation
!> \param trexio_section the section with the trexio info
!> \param energy_derivative ...
! **************************************************************************************************
   SUBROUTINE write_trexio(qs_env, trexio_section, energy_derivative)
      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      TYPE(section_vals_type), INTENT(IN), POINTER       :: trexio_section
      TYPE(dbcsr_p_type), INTENT(IN), DIMENSION(:), POINTER, OPTIONAL :: energy_derivative

#ifdef __TREXIO
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'write_trexio'

      INTEGER                                            :: handle, output_unit, unit_trexio
      CHARACTER(LEN=default_path_length)                 :: filename, filename_dE
      INTEGER(trexio_t)                                  :: f        ! The TREXIO file handle
      INTEGER(trexio_exit_code)                          :: rc       ! TREXIO return code
      LOGICAL                                            :: explicit, do_kpoints, ecp_semi_local, &
                                                            ecp_local, sgp_potential_present, ionode, &
                                                            use_real_wfn, save_cartesian, &
                                                            trexio_kpoints_created
      REAL(KIND=dp)                                      :: e_nn, zeff, expzet, prefac, zeta, gcca, &
                                                            prim_cart_fac, Nsgto
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: basis_set
      TYPE(kpoint_type), POINTER                         :: kpoints, trexio_kpoints
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: kind_set
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_kp
      TYPE(kpoint_env_type), DIMENSION(:), POINTER       :: kp_env
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_inter_kp
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: fm_mo_coeff, fm_dummy, fm_mo_coeff_im, &
                                                            kp_coeff_re, kp_coeff_im
      TYPE(dbcsr_iterator_type)                          :: iter

      CHARACTER(LEN=2)                                   :: element_symbol
      CHARACTER(LEN=2), DIMENSION(:), ALLOCATABLE        :: label
      INTEGER                                            :: iatom, natoms, periodic, nkp, nel_tot, &
                                                            nspins, ikind, ishell_loc, ishell, &
                                                            shell_num, prim_num, nset, iset, ipgf, z, &
                                                            sl_lmax, ecp_num, nloc, nsemiloc, sl_l, iecp, &
                                                            iao, icgf_atom, ncgf, nao_shell, ao_num, nmo, &
                                                            mo_num, ispin, ikp, imo, ikp_loc, nsgf, ncgf_atom, &
                                                            i, j, k, l, m, unit_dE, &
                                                            row, col, row_size, col_size, &
                                                            row_offset, col_offset
      INTEGER, DIMENSION(2)                              :: nel_spin, kp_range, nmo_spin
      INTEGER, DIMENSION(0:10)                           :: npot
      INTEGER, DIMENSION(:), ALLOCATABLE                 :: nucleus_index, shell_ang_mom, r_power, &
                                                            shell_index, z_core, max_ang_mom_plus_1, &
                                                            ang_mom, powers, ao_shell, mo_spin, mo_kpoint, &
                                                            cp2k_to_trexio_ang_mom, ao_to_atom
      ! Per-atom Bloch-gauge correction:
      ! CP2K's k-space matrix builder (rskp_transform) Bloch-sums real-space blocks with
      ! lattice vectors R supplied by the neighbour list. The neighbour list, in turn,
      ! wraps interatomic vectors through subsys/cell_types.F :: pbc or, for symmetry reduction,
      ! pbc_stable. Hence the effective
      ! per-atom gauge is the image shift between the raw and wrapped coordinates, as used by
      ! kpoint_methods.F :: kpoint_initialize. Derive it through the matching wrapper instead of
      ! duplicating its boundary convention. Since nucleus_coord is written as the raw particle_set(i)%r, we
      ! rephase each atom's MO block by
      ! exp(-i 2*pi * k * agauge_i) so the (coord, MO) pair is self-consistent in the
      ! standard Bloch convention used by TREXIO consumers.
      INTEGER, DIMENSION(:, :), ALLOCATABLE              :: agauge
      REAL(KIND=dp)                                      :: scoord(3), scoord_pbc(3), r_pbc(3), &
                                                            kdotg, cval, sval, re_old, im_old
      INTEGER, DIMENSION(:), POINTER                     :: nshell, npgf
      INTEGER, DIMENSION(:, :), POINTER                  :: l_shell_set
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE           :: charge, shell_factor, exponents, coefficients, &
                                                            prim_factor, ao_normalization, mo_energy, &
                                                            mo_occupation, Sgcc, ecp_coefficients, &
                                                            sgf_coefficients
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp, norm_cgf
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE        :: coord, mo_coefficient, mo_coefficient_im, &
                                                            mos_sgf, dEdP, Sloc
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: zetas, data_block, xkp
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: gcc

      CALL timeset(routineN, handle)

      NULLIFY (cell, logger, dft_control, basis_set, kpoints, trexio_kpoints, particle_set, &
               energy, kind_set)
      NULLIFY (sgp_potential, mos, mos_kp, kp_env, para_env, para_env_inter_kp, blacs_env)
      NULLIFY (fm_struct, nshell, npgf, l_shell_set, wkp, norm_cgf, zetas, data_block, gcc)

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)

      CPASSERT(ASSOCIATED(qs_env))

      ! get filename
      CALL section_vals_val_get(trexio_section, "FILENAME", c_val=filename, explicit=explicit)
      IF (.NOT. explicit) THEN
         filename = TRIM(logger%iter_info%project_name)//'-TREXIO.h5'
      ELSE
         filename = TRIM(filename)//'.h5'
      END IF

      ! Reject incomplete ECP exports before replacing any existing file.
      CALL get_qs_env(qs_env, para_env=para_env, qs_kind_set=kind_set)
      DO ikind = 1, SIZE(kind_set)
         IF (ALLOCATED(kind_set(ikind)%grpp_channels)) THEN
            CPABORT("TREXIO cannot export spin-orbit or outer-core GRPP channels")
         END IF
      END DO
      ionode = para_env%is_source()
      CALL get_qs_env(qs_env, do_kpoints=do_kpoints, kpoints=kpoints)
      trexio_kpoints => kpoints
      trexio_kpoints_created = .FALSE.
      CALL prepare_trexio_kpoint_grid(qs_env, trexio_section, do_kpoints, kpoints, &
                                      trexio_kpoints, trexio_kpoints_created)

      ! inquire whether a file with the same name already exists, if yes, delete it
      IF (ionode) THEN
         IF (file_exists(filename)) THEN
            CALL open_file(filename, unit_number=unit_trexio)
            CALL close_file(unit_number=unit_trexio, file_status="DELETE")
         END IF

         !========================================================================================!
         ! Open the TREXIO file
         !========================================================================================!
         WRITE (output_unit, "((T2,A,A))") 'TREXIO| Writing trexio file ', TRIM(filename)
         f = trexio_open(filename, 'w', TREXIO_HDF5, rc)
         CALL trexio_error(rc)

         !========================================================================================!
         ! Metadata group
         !========================================================================================!
         rc = trexio_write_metadata_code_num(f, 1)
         CALL trexio_error(rc)

         rc = trexio_write_metadata_code(f, cp2k_version, LEN_TRIM(cp2k_version) + 1)
         CALL trexio_error(rc)

         !========================================================================================!
         ! Nucleus group
         !========================================================================================!
         CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set, qs_kind_set=kind_set, natom=natoms)

         rc = trexio_write_nucleus_num(f, natoms)
         CALL trexio_error(rc)

         ALLOCATE (coord(3, natoms))
         ALLOCATE (label(natoms))
         ALLOCATE (charge(natoms))
         DO iatom = 1, natoms
            ! store the coordinates
            coord(:, iatom) = particle_set(iatom)%r(1:3)
            ! figure out the element symbol and to which kind_set entry this atomic_kind corresponds to
            CALL get_atomic_kind(particle_set(iatom)%atomic_kind, element_symbol=element_symbol, kind_number=ikind)
            ! store the element symbol
            label(iatom) = element_symbol
            ! get and store the effective nuclear charge of this kind_type (ikind)
            CALL get_qs_kind(kind_set(ikind), zeff=zeff)
            charge(iatom) = zeff
         END DO

         rc = trexio_write_nucleus_coord(f, coord)
         CALL trexio_error(rc)
         DEALLOCATE (coord)

         rc = trexio_write_nucleus_charge(f, charge)
         CALL trexio_error(rc)
         DEALLOCATE (charge)

         rc = trexio_write_nucleus_label(f, label, 3)
         CALL trexio_error(rc)
         DEALLOCATE (label)

         ! nuclear repulsion energy well-defined for molecules only
         IF (SUM(cell%perd) == 0) THEN
            CALL nuclear_repulsion_energy(particle_set, kind_set, e_nn)
            rc = trexio_write_nucleus_repulsion(f, e_nn)
            CALL trexio_error(rc)
         END IF

         !========================================================================================!
         ! Cell group
         !========================================================================================!
         rc = trexio_write_cell_a(f, cell%hmat(:, 1))
         CALL trexio_error(rc)

         rc = trexio_write_cell_b(f, cell%hmat(:, 2))
         CALL trexio_error(rc)

         rc = trexio_write_cell_c(f, cell%hmat(:, 3))
         CALL trexio_error(rc)

         rc = trexio_write_cell_g_a(f, cell%h_inv(:, 1))
         CALL trexio_error(rc)

         rc = trexio_write_cell_g_b(f, cell%h_inv(:, 2))
         CALL trexio_error(rc)

         rc = trexio_write_cell_g_c(f, cell%h_inv(:, 3))
         CALL trexio_error(rc)

         rc = trexio_write_cell_two_pi(f, 0)
         CALL trexio_error(rc)

         !========================================================================================!
         ! PBC group
         !========================================================================================!
         periodic = 0
         IF (SUM(cell%perd) /= 0) periodic = 1
         rc = trexio_write_pbc_periodic(f, periodic)
         CALL trexio_error(rc)

         IF (do_kpoints) THEN
            CALL get_kpoint_info(trexio_kpoints, nkp=nkp, xkp=xkp, wkp=wkp)

            rc = trexio_write_pbc_k_point_num(f, nkp)
            CALL trexio_error(rc)

            rc = trexio_write_pbc_k_point(f, xkp)
            CALL trexio_error(rc)

            rc = trexio_write_pbc_k_point_weight(f, wkp)
            CALL trexio_error(rc)
         END IF

         !========================================================================================!
         ! Electron group
         !========================================================================================!
         CALL get_qs_env(qs_env, dft_control=dft_control, nelectron_total=nel_tot)

         rc = trexio_write_electron_num(f, nel_tot)
         CALL trexio_error(rc)

         nspins = dft_control%nspins
         IF (nspins == 1) THEN
            ! it is a spin-restricted calculation and we need to split the electrons manually,
            ! because in CP2K they are all otherwise weirdly stored in nelectron_spin(1)
            nel_spin(1) = nel_tot/2
            nel_spin(2) = nel_tot/2
         ELSE
            ! for UKS/ROKS, the two spin channels are populated correctly and according to
            ! the multiplicity
            CALL get_qs_env(qs_env, nelectron_spin=nel_spin)
         END IF
         rc = trexio_write_electron_up_num(f, nel_spin(1))
         CALL trexio_error(rc)
         rc = trexio_write_electron_dn_num(f, nel_spin(2))
         CALL trexio_error(rc)

         !========================================================================================!
         ! State group
         !========================================================================================!
         CALL get_qs_env(qs_env, energy=energy)

         rc = trexio_write_state_num(f, 1)
         CALL trexio_error(rc)

         rc = trexio_write_state_id(f, 1)
         CALL trexio_error(rc)

         ! rc = trexio_write_state_energy(f, energy%total)
         CALL trexio_error(rc)

      END IF ! ionode

      !========================================================================================!
      ! Basis group
      !========================================================================================!
      CALL get_qs_env(qs_env, qs_kind_set=kind_set, natom=natoms, particle_set=particle_set)
      CALL get_qs_kind_set(kind_set, nshell=shell_num, npgf_seg=prim_num)

      CALL section_vals_val_get(trexio_section, "CARTESIAN", l_val=save_cartesian)

      IF (ionode) THEN
         rc = trexio_write_basis_type(f, 'Gaussian', LEN_TRIM('Gaussian') + 1)
         CALL trexio_error(rc)

         rc = trexio_write_basis_shell_num(f, shell_num)
         CALL trexio_error(rc)

         rc = trexio_write_basis_prim_num(f, prim_num)
         CALL trexio_error(rc)
      END IF ! ionode

      ! one-to-one mapping between shells and ...
      ALLOCATE (nucleus_index(shell_num)) ! ...atomic indices
      ALLOCATE (shell_ang_mom(shell_num)) ! ...angular momenta
      ALLOCATE (shell_index(prim_num))    ! ...indices of primitive functions
      ALLOCATE (exponents(prim_num))      ! ...primitive exponents
      ALLOCATE (coefficients(prim_num))   ! ...contraction coefficients
      ALLOCATE (prim_factor(prim_num))    ! ...primitive normalization factors

      ! needed in AO group
      IF (.NOT. save_cartesian) THEN
         ALLOCATE (sgf_coefficients(prim_num))   ! ...contraction coefficients
      END IF

      ishell = 0  ! global shell index
      ipgf = 0    ! global primitives index
      DO iatom = 1, natoms
         ! get the qs_kind (index position in kind_set) for this atom (atomic_kind)
         CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
         ! get the primary (orbital) basis set associated to this qs_kind
         CALL get_qs_kind(kind_set(ikind), basis_set=basis_set, basis_type="ORB")
         ! get the info from the basis set
         CALL get_gto_basis_set(basis_set, &
                                nset=nset, &
                                nshell=nshell, &
                                npgf=npgf, &
                                zet=zetas, &
                                gcc=gcc, &
                                l=l_shell_set)

         DO iset = 1, nset
            DO ishell_loc = 1, nshell(iset)
               ishell = ishell + 1

               ! nucleus_index array
               nucleus_index(ishell) = iatom

               ! shell_ang_mom array
               l = l_shell_set(ishell_loc, iset)
               shell_ang_mom(ishell) = l

               ! shell_index array
               shell_index(ipgf + 1:ipgf + npgf(iset)) = ishell

               ! exponents array
               exponents(ipgf + 1:ipgf + npgf(iset)) = zetas(1:npgf(iset), iset)

               ! compute on the fly the normalization factor as in normalise_gcc_orb
               ! and recover the original contraction coefficients to store them separately
               expzet = 0.25_dp*REAL(2*l + 3, dp)
               prefac = 2.0_dp**l*(2.0_dp/pi)**0.75_dp
               DO i = 1, npgf(iset)
                  gcca = gcc(i, ishell_loc, iset)
                  zeta = zetas(i, iset)
                  prim_cart_fac = prefac*zeta**expzet

                  ! contraction coefficients array
                  coefficients(ipgf + i) = gcca/prim_cart_fac

                  IF (save_cartesian) THEN
                     ! primitives normalization factors array
                     prim_factor(ipgf + i) = prim_cart_fac
                  ELSE
                     ! for spherical harmonics we have a different factor
                     prim_factor(ipgf + i) = sgf_norm(l, exponents(ipgf + i))
                     ! we need these later in the AO group
                     sgf_coefficients(ipgf + i) = coefficients(ipgf + i)*prim_factor(ipgf + i)
                  END IF

               END DO

               ipgf = ipgf + npgf(iset)
            END DO
         END DO
      END DO
      ! just a failsafe check
      CPASSERT(ishell == shell_num)
      CPASSERT(ipgf == prim_num)

      IF (ionode) THEN
         rc = trexio_write_basis_nucleus_index(f, nucleus_index)
         CALL trexio_error(rc)

         rc = trexio_write_basis_shell_ang_mom(f, shell_ang_mom)
         CALL trexio_error(rc)

         ! Normalization factors are shoved in the AO group
         ALLOCATE (shell_factor(shell_num))  ! 1-to-1 map bw shells and normalization factors
         shell_factor(:) = 1.0_dp
         rc = trexio_write_basis_shell_factor(f, shell_factor)
         CALL trexio_error(rc)
         DEALLOCATE (shell_factor)

         ! This is always 0 for Gaussian basis sets
         ALLOCATE (r_power(shell_num))       ! 1-to-1 map bw shells radial function powers
         r_power(:) = 0
         rc = trexio_write_basis_r_power(f, r_power)
         CALL trexio_error(rc)
         DEALLOCATE (r_power)

         rc = trexio_write_basis_shell_index(f, shell_index)
         CALL trexio_error(rc)

         rc = trexio_write_basis_exponent(f, exponents)
         CALL trexio_error(rc)

         rc = trexio_write_basis_coefficient(f, coefficients)
         CALL trexio_error(rc)

         ! Normalization factors are shoved in the AO group
         rc = trexio_write_basis_prim_factor(f, prim_factor)
         CALL trexio_error(rc)
      END IF

      DEALLOCATE (nucleus_index)
      DEALLOCATE (shell_index)
      DEALLOCATE (exponents)
      DEALLOCATE (coefficients)
      DEALLOCATE (prim_factor)
      ! shell_ang_mom is needed in the MO group, so will be deallocated there

      !========================================================================================!
      ! ECP group
      !========================================================================================!
      IF (ionode) THEN
         CALL get_qs_kind_set(kind_set, sgp_potential_present=sgp_potential_present)

         ! figure out whether we actually have ECP potentials
         ecp_num = 0
         IF (sgp_potential_present) THEN
            DO iatom = 1, natoms
               ! get the qs_kind (index position in kind_set) for this atom (atomic_kind)
               CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
               ! get the the sgp_potential associated to this qs_kind
               CALL get_qs_kind(kind_set(ikind), sgp_potential=sgp_potential)

               ! get the info on the potential
               IF (ASSOCIATED(sgp_potential)) THEN
                  CALL get_potential(potential=sgp_potential, ecp_local=ecp_local, ecp_semi_local=ecp_semi_local)
                  IF (ecp_local) THEN
                     ! get number of local terms
                     CALL get_potential(potential=sgp_potential, nloc=nloc)
                     ecp_num = ecp_num + nloc
                  END IF
                  IF (ecp_semi_local) THEN
                     ! get number of semilocal terms
                     CALL get_potential(potential=sgp_potential, npot=npot)
                     ecp_num = ecp_num + SUM(npot)
                  END IF
               END IF
            END DO
         END IF

         ! if we have ECP potentials, populate the ECP group
         IF (ecp_num > 0) THEN
            ALLOCATE (z_core(natoms))
            ALLOCATE (max_ang_mom_plus_1(natoms))
            max_ang_mom_plus_1(:) = 0

            ALLOCATE (ang_mom(ecp_num))
            ALLOCATE (nucleus_index(ecp_num))
            ALLOCATE (exponents(ecp_num))
            ALLOCATE (ecp_coefficients(ecp_num))
            ALLOCATE (powers(ecp_num))

            iecp = 0
            DO iatom = 1, natoms
               ! get the qs_kind (index position in kind_set) for this atom (atomic_kind)
               CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind, z=z)
               ! get the the sgp_potential associated to this qs_kind
               CALL get_qs_kind(kind_set(ikind), sgp_potential=sgp_potential, zeff=zeff)

               ! number of core electrons removed by the ECP
               z_core(iatom) = z - INT(zeff)

               ! get the info on the potential
               IF (ASSOCIATED(sgp_potential)) THEN
                  CALL get_potential(potential=sgp_potential, ecp_local=ecp_local, ecp_semi_local=ecp_semi_local)

                  ! deal with the local part
                  IF (ecp_local) THEN
                     CALL get_potential(potential=sgp_potential, nloc=nloc, sl_lmax=sl_lmax)
                     ang_mom(iecp + 1:iecp + nloc) = sl_lmax + 1
                     nucleus_index(iecp + 1:iecp + nloc) = iatom
                     exponents(iecp + 1:iecp + nloc) = sgp_potential%bloc(1:nloc)
                     ecp_coefficients(iecp + 1:iecp + nloc) = sgp_potential%aloc(1:nloc)
                     powers(iecp + 1:iecp + nloc) = sgp_potential%nrloc(1:nloc) - 2
                     iecp = iecp + nloc
                  END IF

                  ! deal with the semilocal part
                  IF (ecp_semi_local) THEN
                     CALL get_potential(potential=sgp_potential, npot=npot, sl_lmax=sl_lmax)
                     max_ang_mom_plus_1(iatom) = sl_lmax + 1

                     DO sl_l = 0, sl_lmax
                        nsemiloc = npot(sl_l)
                        ang_mom(iecp + 1:iecp + nsemiloc) = sl_l
                        nucleus_index(iecp + 1:iecp + nsemiloc) = iatom
                        exponents(iecp + 1:iecp + nsemiloc) = sgp_potential%bpot(1:nsemiloc, sl_l)
                        ecp_coefficients(iecp + 1:iecp + nsemiloc) = sgp_potential%apot(1:nsemiloc, sl_l)
                        powers(iecp + 1:iecp + nsemiloc) = sgp_potential%nrpot(1:nsemiloc, sl_l) - 2
                        iecp = iecp + nsemiloc
                     END DO
                  END IF
               END IF
            END DO

            ! fail-safe check
            CPASSERT(iecp == ecp_num)

            rc = trexio_write_ecp_num(f, ecp_num)
            CALL trexio_error(rc)

            rc = trexio_write_ecp_z_core(f, z_core)
            CALL trexio_error(rc)
            DEALLOCATE (z_core)

            rc = trexio_write_ecp_max_ang_mom_plus_1(f, max_ang_mom_plus_1)
            CALL trexio_error(rc)
            DEALLOCATE (max_ang_mom_plus_1)

            rc = trexio_write_ecp_ang_mom(f, ang_mom)
            CALL trexio_error(rc)
            DEALLOCATE (ang_mom)

            rc = trexio_write_ecp_nucleus_index(f, nucleus_index)
            CALL trexio_error(rc)
            DEALLOCATE (nucleus_index)

            rc = trexio_write_ecp_exponent(f, exponents)
            CALL trexio_error(rc)
            DEALLOCATE (exponents)

            rc = trexio_write_ecp_coefficient(f, ecp_coefficients)
            CALL trexio_error(rc)
            DEALLOCATE (ecp_coefficients)

            rc = trexio_write_ecp_power(f, powers)
            CALL trexio_error(rc)
            DEALLOCATE (powers)
         END IF

      END IF ! ionode

      !========================================================================================!
      ! Grid group
      !========================================================================================!
      ! TODO

      !========================================================================================!
      ! AO group
      !========================================================================================!
      CALL get_qs_env(qs_env, qs_kind_set=kind_set)
      CALL get_qs_kind_set(kind_set, ncgf=ncgf, nsgf=nsgf)

      IF (save_cartesian) THEN
         ao_num = ncgf
      ELSE
         ao_num = nsgf
      END IF

      IF (ionode) THEN
         IF (save_cartesian) THEN
            rc = trexio_write_ao_cartesian(f, 1)
         ELSE
            rc = trexio_write_ao_cartesian(f, 0)
         END IF
         CALL trexio_error(rc)

         rc = trexio_write_ao_num(f, ao_num)
         CALL trexio_error(rc)
      END IF

      ! one-to-one mapping between AOs and ...
      ALLOCATE (ao_shell(ao_num))         ! ..shells
      ALLOCATE (ao_normalization(ao_num)) ! ..normalization factors
      ALLOCATE (ao_to_atom(ao_num))       ! ..parent atom (needed for the k-point gauge fix)

      IF (.NOT. save_cartesian) THEN
         ! AO order map from CP2K to TREXIO convention
         ! from m = -l, -l+1, ..., 0, ..., l-1, l   of CP2K
         ! to   m =  0, +1, -1, +2, -2, ..., +l, -l of TREXIO
         ALLOCATE (cp2k_to_trexio_ang_mom(ao_num))
         i = 0
         DO ishell = 1, shell_num
            l = shell_ang_mom(ishell)
            DO k = 1, 2*l + 1
               m = (-1)**k*FLOOR(REAL(k, KIND=dp)/2.0_dp)
               cp2k_to_trexio_ang_mom(i + k) = i + l + 1 + m
            END DO
            i = i + 2*l + 1
         END DO
         CPASSERT(i == ao_num)
      END IF

      ! we need to be consistent with the basis group on the shell indices
      ishell = 0  ! global shell index
      iao = 0     ! global AO index
      ipgf = 0    ! global primitives index
      DO iatom = 1, natoms
         ! get the qs_kind (index position in kind_set) for this atom (atomic_kind)
         CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
         ! get the primary (orbital) basis set associated to this qs_kind
         CALL get_qs_kind(kind_set(ikind), basis_set=basis_set, basis_type="ORB")
         ! get the info from the basis set
         CALL get_gto_basis_set(basis_set, &
                                nset=nset, &
                                nshell=nshell, &
                                norm_cgf=norm_cgf, &
                                ncgf=ncgf_atom, &
                                npgf=npgf, &
                                zet=zetas, &
                                l=l_shell_set)

         icgf_atom = 0
         DO iset = 1, nset
            DO ishell_loc = 1, nshell(iset)
               ! global shell index
               ishell = ishell + 1
               ! angular momentum l of this shell
               l = l_shell_set(ishell_loc, iset)

               ! number of AOs in this shell
               IF (save_cartesian) THEN
                  nao_shell = nco(l)
               ELSE
                  nao_shell = nso(l)
               END IF

               ! one-to-one mapping between AOs and shells
               ao_shell(iao + 1:iao + nao_shell) = ishell

               ! one-to-one mapping between AOs and parent atoms
               ao_to_atom(iao + 1:iao + nao_shell) = iatom

               ! one-to-one mapping between AOs and normalization factors
               IF (save_cartesian) THEN
                  ao_normalization(iao + 1:iao + nao_shell) = norm_cgf(icgf_atom + 1:icgf_atom + nao_shell)
               ELSE
                  ! for each shell, compute the overlap between spherical primitives
                  ALLOCATE (Sloc(npgf(iset), npgf(iset)))
                  ALLOCATE (Sgcc(npgf(iset)))
                  CALL sg_overlap(Sloc, l, zetas(1:npgf(iset), iset), zetas(1:npgf(iset), iset))

                  ! and compute the normalizaztion factor for contracted spherical GTOs
                  Sgcc(:) = MATMUL(Sloc, sgf_coefficients(ipgf + 1:ipgf + npgf(iset)))
                  Nsgto = 1.0_dp/SQRT(DOT_PRODUCT(sgf_coefficients(ipgf + 1:ipgf + npgf(iset)), Sgcc))

                  DEALLOCATE (Sloc)
                  DEALLOCATE (Sgcc)

                  ! TREXIO employs solid harmonics and not spherical harmonics like cp2k
                  ! so we need the opposite of Racah normalization, multiplied by the Nsgto
                  ! just computed above
                  ao_normalization(iao + 1:iao + nao_shell) = Nsgto*SQRT((2*l + 1)/(4*pi))
               END IF

               ipgf = ipgf + npgf(iset)
               iao = iao + nao_shell
               icgf_atom = icgf_atom + nco(l)
            END DO
         END DO
         ! just a failsafe check
         CPASSERT(icgf_atom == ncgf_atom)
      END DO

      IF (ionode) THEN
         rc = trexio_write_ao_shell(f, ao_shell)
         CALL trexio_error(rc)

         rc = trexio_write_ao_normalization(f, ao_normalization)
         CALL trexio_error(rc)
      END IF

      DEALLOCATE (ao_shell)
      DEALLOCATE (ao_normalization)
      IF (ALLOCATED(sgf_coefficients)) DEALLOCATE (sgf_coefficients)

      !========================================================================================!
      ! MO group
      !========================================================================================!
      CALL get_qs_env(qs_env, do_kpoints=do_kpoints, kpoints=kpoints, dft_control=dft_control, &
                      particle_set=particle_set, qs_kind_set=kind_set, blacs_env=blacs_env, &
                      cell=cell)
      nspins = dft_control%nspins
      CALL get_qs_kind_set(kind_set, nsgf=nsgf, ncgf=ncgf)
      nmo_spin = 0

      ! figure out that total number of MOs
      mo_num = 0
      IF (do_kpoints) THEN
         CALL get_kpoint_info(trexio_kpoints, kp_env=kp_env, nkp=nkp, use_real_wfn=use_real_wfn)
         CALL get_kpoint_env(kp_env(1), mos=mos_kp)
         DO ispin = 1, nspins
            CALL get_mo_set(mos_kp(ispin), nmo=nmo)
            nmo_spin(ispin) = nmo
         END DO
         mo_num = nkp*SUM(nmo_spin)

         ! we create a distributed fm matrix to gather the MOs from everywhere (in sph basis)
         CALL cp_fm_struct_create(fm_struct, para_env=para_env, context=blacs_env, &
                                  nrow_global=nsgf, ncol_global=mo_num)
         CALL cp_fm_create(fm_mo_coeff, fm_struct)
         CALL cp_fm_set_all(fm_mo_coeff, 0.0_dp)
         IF (.NOT. use_real_wfn) THEN
            CALL cp_fm_create(fm_mo_coeff_im, fm_struct)
            CALL cp_fm_set_all(fm_mo_coeff_im, 0.0_dp)
            CALL cp_fm_create(kp_coeff_re, mos_kp(1)%cmo_coeff%matrix_struct)
            CALL cp_fm_create(kp_coeff_im, mos_kp(1)%cmo_coeff%matrix_struct)
         END IF
         CALL cp_fm_struct_release(fm_struct)
      ELSE
         CALL get_qs_env(qs_env, mos=mos)
         DO ispin = 1, nspins
            CALL get_mo_set(mos(ispin), nmo=nmo)
            nmo_spin(ispin) = nmo
         END DO
         mo_num = SUM(nmo_spin)
      END IF

      ! allocate all the arrays
      ALLOCATE (mo_coefficient(ao_num, mo_num))
      mo_coefficient(:, :) = 0.0_dp
      ALLOCATE (mo_energy(mo_num))
      mo_energy(:) = 0.0_dp
      ALLOCATE (mo_occupation(mo_num))
      mo_occupation(:) = 0.0_dp
      ALLOCATE (mo_spin(mo_num))
      mo_spin(:) = 0
      ! extra arrays for kpoints
      IF (do_kpoints) THEN
         ALLOCATE (mo_coefficient_im(ao_num, mo_num))
         mo_coefficient_im(:, :) = 0.0_dp
         ALLOCATE (mo_kpoint(mo_num))
         mo_kpoint(:) = 0
      END IF

      ! in case of kpoints, we do this in 2 steps:
      ! 1. we gather the MOs of each kpt and pipe them into a single large distributed fm matrix;
      ! 2. we possibly transform the MOs of each kpt to Cartesian AOs and write them in the single large local array;
      IF (do_kpoints) THEN
         CALL get_kpoint_info(trexio_kpoints, kp_env=kp_env, nkp=nkp, kp_range=kp_range)

         DO ispin = 1, nspins
            DO ikp = 1, nkp
               nmo = nmo_spin(ispin)
               ! global index to store the MOs
               imo = (ikp - 1)*nmo + (ispin - 1)*nmo_spin(1)*nkp

               ! do I have this kpoint on this rank?
               IF (ikp >= kp_range(1) .AND. ikp <= kp_range(2)) THEN
                  ikp_loc = ikp - kp_range(1) + 1
                  ! get the mo set for this kpoint
                  CALL get_kpoint_env(kp_env(ikp_loc), mos=mos_kp)

                  IF (use_real_wfn) THEN
                     IF (mos_kp(ispin)%use_mo_coeff_b) THEN
                        CALL copy_dbcsr_to_fm(mos_kp(ispin)%mo_coeff_b, mos_kp(ispin)%mo_coeff)
                     END IF
                  ELSE
                     CALL cp_cfm_to_fm(mos_kp(ispin)%cmo_coeff, kp_coeff_re, kp_coeff_im)
                  END IF
                  IF (use_real_wfn) THEN
                     CALL cp_fm_to_fm_submat_general(mos_kp(ispin)%mo_coeff, fm_mo_coeff, &
                                                     nsgf, nmo, 1, 1, 1, imo + 1, blacs_env)
                  ELSE
                     CALL cp_fm_to_fm_submat_general(kp_coeff_re, fm_mo_coeff, &
                                                     nsgf, nmo, 1, 1, 1, imo + 1, blacs_env)
                  END IF

                  ! copy MO energies to local arrays
                  mo_energy(imo + 1:imo + nmo) = mos_kp(ispin)%eigenvalues(1:nmo)

                  ! copy MO occupations to local arrays
                  mo_occupation(imo + 1:imo + nmo) = mos_kp(ispin)%occupation_numbers(1:nmo)

                  ! same for the imaginary part of MO coefficients
                  IF (.NOT. use_real_wfn) THEN
                     CALL cp_fm_to_fm_submat_general(kp_coeff_im, fm_mo_coeff_im, &
                                                     nsgf, nmo, 1, 1, 1, imo + 1, blacs_env)
                  END IF
               ELSE
                  ! call with a dummy fm for receiving the data
                  CALL cp_fm_to_fm_submat_general(fm_dummy, fm_mo_coeff, &
                                                  nsgf, nmo, 1, 1, 1, imo + 1, blacs_env)
                  IF (.NOT. use_real_wfn) THEN
                     CALL cp_fm_to_fm_submat_general(fm_dummy, fm_mo_coeff_im, &
                                                     nsgf, nmo, 1, 1, 1, imo + 1, blacs_env)
                  END IF
               END IF
            END DO
         END DO
      END IF

      ! reduce MO energies and occupations to the master node
      IF (do_kpoints) THEN
         CALL get_kpoint_info(trexio_kpoints, para_env_inter_kp=para_env_inter_kp)
         CALL para_env_inter_kp%sum(mo_energy)
         CALL para_env_inter_kp%sum(mo_occupation)
      END IF

      ! Bloch-gauge correction (k-points, complex wfn only):
      ! Build per-atom agauge matching kpoint_methods.F :: kpoint_initialize. The MO
      ! coefficients gathered above are referenced to atoms wrapped into [-1/2, 1/2),
      ! while nucleus_coord was written using the raw particle_set(i)%r. We compensate
      ! by multiplying each AO column block by exp(-i 2*pi * k * agauge_i) per k-point.
      IF (do_kpoints .AND. .NOT. use_real_wfn) THEN
         CALL get_kpoint_info(trexio_kpoints, xkp=xkp)
         ALLOCATE (agauge(3, natoms))
         DO iatom = 1, natoms
            CALL real_to_scaled(scoord, particle_set(iatom)%r(1:3), cell)
            IF (kpoints%symmetry) THEN
               r_pbc = pbc_stable(particle_set(iatom)%r(1:3), cell)
            ELSE
               r_pbc = pbc(particle_set(iatom)%r(1:3), cell)
            END IF
            CALL real_to_scaled(scoord_pbc, r_pbc, cell)
            agauge(:, iatom) = NINT(scoord_pbc - scoord)
         END DO
      END IF

      ! second step: here we actually put everything in the local arrays for writing to trexio
      DO ispin = 1, nspins
         ! get number of MOs for this spin
         nmo = nmo_spin(ispin)
         ! allocate local temp array to transform the MOs of each kpoint/spin
         ALLOCATE (mos_sgf(nsgf, nmo))
         mos_sgf(:, :) = 0.0_dp

         IF (do_kpoints) THEN
            DO ikp = 1, nkp
               ! global index to store the MOs
               imo = (ikp - 1)*nmo + (ispin - 1)*nmo_spin(1)*nkp

               ! store kpoint index
               mo_kpoint(imo + 1:imo + nmo) = ikp
               ! store the MO spins
               mo_spin(imo + 1:imo + nmo) = ispin - 1

               ! transform and store the MO coefficients
               CALL cp_fm_get_submatrix(fm_mo_coeff, mos_sgf, 1, imo + 1, nsgf, nmo)
               IF (save_cartesian) THEN
                  CALL spherical_to_cartesian_mo(mos_sgf, particle_set, kind_set, mo_coefficient(:, imo + 1:imo + nmo))
               ELSE
                  ! we have to reorder the MOs since CP2K and TREXIO have different conventions
                  DO i = 1, nsgf
                     mo_coefficient(i, imo + 1:imo + nmo) = mos_sgf(cp2k_to_trexio_ang_mom(i), :)
                  END DO
               END IF

               ! we have to do it for the imaginary part as well
               IF (.NOT. use_real_wfn) THEN
                  CALL cp_fm_get_submatrix(fm_mo_coeff_im, mos_sgf, 1, imo + 1, nsgf, nmo)
                  IF (save_cartesian) THEN
                     CALL spherical_to_cartesian_mo(mos_sgf, particle_set, kind_set, mo_coefficient_im(:, imo + 1:imo + nmo))
                  ELSE
                     ! we have to reorder the MOs since CP2K and TREXIO have different conventions
                     DO i = 1, nsgf
                        mo_coefficient_im(i, imo + 1:imo + nmo) = mos_sgf(cp2k_to_trexio_ang_mom(i), :)
                     END DO
                  END IF

                  ! Apply per-atom Bloch-gauge phase factor exp(-i 2*pi * k_ikp * agauge_iatom)
                  ! to remove the spurious phase the consumer would otherwise pick up from
                  ! the (raw nucleus_coord, agauge-gauge MO) mismatch.
                  DO iao = 1, ao_num
                     iatom = ao_to_atom(iao)
                     kdotg = 2.0_dp*pi*DOT_PRODUCT(xkp(:, ikp), REAL(agauge(:, iatom), KIND=dp))
                     cval = COS(kdotg)
                     sval = SIN(kdotg)
                     DO j = imo + 1, imo + nmo
                        re_old = mo_coefficient(iao, j)
                        im_old = mo_coefficient_im(iao, j)
                        mo_coefficient(iao, j) = cval*re_old + sval*im_old
                        mo_coefficient_im(iao, j) = -sval*re_old + cval*im_old
                     END DO
                  END DO
               END IF
            END DO
         ELSE ! no k-points
            ! global index to store the MOs
            imo = (ispin - 1)*nmo_spin(1)
            ! store the MO energies
            mo_energy(imo + 1:imo + nmo) = mos(ispin)%eigenvalues
            ! store the MO occupations
            mo_occupation(imo + 1:imo + nmo) = mos(ispin)%occupation_numbers
            ! store the MO spins
            mo_spin(imo + 1:imo + nmo) = ispin - 1

            ! check if we are using the dbcsr mo_coeff and copy them to fm if needed
            IF (mos(ispin)%use_mo_coeff_b) CALL copy_dbcsr_to_fm(mos(ispin)%mo_coeff_b, mos(ispin)%mo_coeff)

            ! allocate a normal fortran array to store the spherical MO coefficients
            CALL cp_fm_get_submatrix(mos(ispin)%mo_coeff, mos_sgf)

            IF (save_cartesian) THEN
               CALL spherical_to_cartesian_mo(mos_sgf, particle_set, kind_set, mo_coefficient(:, imo + 1:imo + nmo))
            ELSE
               ! we have to reorder the MOs since CP2K and TREXIO have different conventions
               DO i = 1, nsgf
                  mo_coefficient(i, imo + 1:imo + nmo) = mos_sgf(cp2k_to_trexio_ang_mom(i), :)
               END DO
            END IF
         END IF

         DEALLOCATE (mos_sgf)
      END DO

      IF (ionode) THEN
         rc = trexio_write_mo_type(f, 'Canonical', LEN_TRIM('Canonical') + 1)
         CALL trexio_error(rc)

         rc = trexio_write_mo_num(f, mo_num)
         CALL trexio_error(rc)

         rc = trexio_write_mo_coefficient(f, mo_coefficient)
         CALL trexio_error(rc)

         rc = trexio_write_mo_energy(f, mo_energy)
         CALL trexio_error(rc)

         rc = trexio_write_mo_occupation(f, mo_occupation)
         CALL trexio_error(rc)

         rc = trexio_write_mo_spin(f, mo_spin)
         CALL trexio_error(rc)

         IF (do_kpoints) THEN
            rc = trexio_write_mo_coefficient_im(f, mo_coefficient_im)
            CALL trexio_error(rc)

            rc = trexio_write_mo_k_point(f, mo_kpoint)
            CALL trexio_error(rc)
         END IF
      END IF

      DEALLOCATE (mo_coefficient)
      DEALLOCATE (mo_energy)
      DEALLOCATE (mo_occupation)
      DEALLOCATE (mo_spin)
      IF (do_kpoints) THEN
         DEALLOCATE (mo_coefficient_im)
         DEALLOCATE (mo_kpoint)
         CALL cp_fm_release(fm_mo_coeff)
         IF (.NOT. use_real_wfn) THEN
            CALL cp_fm_release(fm_mo_coeff_im)
            CALL cp_fm_release(kp_coeff_re)
            CALL cp_fm_release(kp_coeff_im)
         END IF
      END IF
      IF (ALLOCATED(ao_to_atom)) DEALLOCATE (ao_to_atom)
      IF (ALLOCATED(agauge)) DEALLOCATE (agauge)
      IF (trexio_kpoints_created) CALL kpoint_release(trexio_kpoints)

      !========================================================================================!
      ! RDM group
      !========================================================================================!
      !TODO

      !========================================================================================!
      ! Energy derivative group
      !========================================================================================!
      IF (PRESENT(energy_derivative)) THEN
         filename_dE = TRIM(logger%iter_info%project_name)//'-TREXIO.dEdP.dat'

         ALLOCATE (dEdP(nsgf, nsgf))
         dEdP(:, :) = 0.0_dp

         DO ispin = 1, nspins
            CALL dbcsr_iterator_start(iter, energy_derivative(ispin)%matrix)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               ! the offsets tell me the global index of the matrix, not the index of the block
               CALL dbcsr_iterator_next_block(iter, row, col, data_block, &
                                              row_size=row_size, col_size=col_size, &
                                              row_offset=row_offset, col_offset=col_offset)

               ! Copy data from block to array
               DO i = 1, row_size
                  DO j = 1, col_size
                     dEdP(row_offset + i - 1, col_offset + j - 1) = data_block(i, j)
                  END DO
               END DO
            END DO
            CALL dbcsr_iterator_stop(iter)

            ! symmetrize the matrix if needed
            SELECT CASE (dbcsr_get_matrix_type(energy_derivative(ispin)%matrix))
            CASE (dbcsr_type_symmetric)
               CALL symmetrize_matrix(dEdP, "upper_to_lower")
            CASE (dbcsr_type_antisymmetric)
               CALL symmetrize_matrix(dEdP, "anti_upper_to_lower")
            CASE (dbcsr_type_no_symmetry)
            CASE DEFAULT
               CPABORT("Unknown matrix type for energy derivative")
            END SELECT
         END DO

         ! reduce the dEdP matrix to the master node
         CALL para_env%sum(dEdP)

         ! print the dEdP matrix to a file
         IF (ionode) THEN
            WRITE (output_unit, "((T2,A,A))") 'TREXIO| Writing derivative file ', TRIM(filename_dE)

            unit_dE = 10
            CALL open_file(file_name=filename_dE, &
                           file_action="WRITE", &
                           file_status="UNKNOWN", &
                           unit_number=unit_dE)
            WRITE (unit_dE, '(I0, 1X, I0)') nsgf, nsgf
            DO i = 1, nsgf
               WRITE (unit_dE, '(*(1X, F15.8))') (dEdP(cp2k_to_trexio_ang_mom(i), &
                                                       cp2k_to_trexio_ang_mom(j)), j=1, nsgf)
            END DO
            CALL close_file(unit_number=unit_dE)
         END IF

         DEALLOCATE (dEdP)
      END IF

      ! Deallocate arrays used throughout the subroutine
      IF (ALLOCATED(shell_ang_mom)) DEALLOCATE (shell_ang_mom)
      IF (ALLOCATED(cp2k_to_trexio_ang_mom)) DEALLOCATE (cp2k_to_trexio_ang_mom)

      !========================================================================================!
      ! Close the TREXIO file
      !========================================================================================!
      IF (ionode) THEN
         rc = trexio_close(f)
         CALL trexio_error(rc)
      END IF

      CALL timestop(handle)
#else
      MARK_USED(qs_env)
      MARK_USED(trexio_section)
      MARK_USED(energy_derivative)
      CPWARN('TREXIO support has not been enabled in this build.')
#endif

   END SUBROUTINE write_trexio

! **************************************************************************************************
!> \brief Prepare the k-point object used for TREXIO export.
!> \param qs_env the QS environment
!> \param trexio_section the TREXIO print section
!> \param do_kpoints true when the SCF used k-points
!> \param kpoints_scf the converged SCF k-point object
!> \param kpoints_out the k-point object to write
!> \param created true if kpoints_out must be released by the caller
! **************************************************************************************************
   SUBROUTINE prepare_trexio_kpoint_grid(qs_env, trexio_section, do_kpoints, kpoints_scf, &
                                         kpoints_out, created)
      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      TYPE(section_vals_type), INTENT(IN), POINTER       :: trexio_section
      LOGICAL, INTENT(IN)                                :: do_kpoints
      TYPE(kpoint_type), POINTER                         :: kpoints_scf, kpoints_out
      LOGICAL, INTENT(OUT)                               :: created

#ifdef __TREXIO
      CHARACTER(LEN=*), PARAMETER :: routineN = 'prepare_trexio_kpoint_grid'

      CHARACTER(LEN=default_string_length)               :: kp_scheme, reuse_reason
      INTEGER                                            :: aligned_blocks, aligned_max_size, handle, &
                                                            nfull, output_unit
      INTEGER, DIMENSION(3)                              :: nkp_grid
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: diis_step, full_grid, full_kpoint_grid, &
                                                            gamma_centered, &
                                                            regular_mesh_is_complete, &
                                                            reuse_scf_mos, reused_scf_mos, &
                                                            symmetry, use_scf_mesh
      REAL(KIND=dp)                                      :: aligned_min_svalue, eps_geo, wsum
      REAL(KIND=dp), DIMENSION(3)                        :: kp_shift
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp_source
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp_source
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)

      created = .FALSE.
      kpoints_out => kpoints_scf
      NULLIFY (blacs_env, cell, cell_to_index, dft_control, logger, matrix_ks, matrix_s, mos, &
               para_env, particle_set, sab_nl, scf_control, scf_env, wkp_source, xkp_source)

      CALL section_vals_val_get(trexio_section, "FULL_KPOINT_GRID", l_val=full_kpoint_grid)
      IF (.NOT. do_kpoints .OR. .NOT. full_kpoint_grid) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CPASSERT(ASSOCIATED(kpoints_scf))

      CALL get_kpoint_info(kpoints_scf, kp_scheme=kp_scheme, symmetry=symmetry, &
                           full_grid=full_grid, nkp_grid=nkp_grid, kp_shift=kp_shift, &
                           gamma_centered=gamma_centered, eps_geo=eps_geo)
      ! with SYMMETRY T and FULL_GRID F, a new mesh is prepared even if no k-point is missing
      use_scf_mesh = (.NOT. symmetry .OR. full_grid)
      regular_mesh_is_complete = .FALSE.
      IF (kp_scheme == "MONKHORST-PACK" .OR. kp_scheme == "MACDONALD") THEN
         ! without SYMMETRY, the SCF can still keep only one of k and -k
         regular_mesh_is_complete = (kpoints_scf%nkp == PRODUCT(nkp_grid))
         use_scf_mesh = use_scf_mesh .AND. regular_mesh_is_complete
      END IF
      IF (use_scf_mesh) THEN
         CALL timestop(handle)
         RETURN
      END IF

      SELECT CASE (TRIM(kp_scheme))
      CASE ("MONKHORST-PACK", "MACDONALD", "GENERAL")
         ! supported below
      CASE DEFAULT
         CPABORT("TREXIO%FULL_KPOINT_GRID supports only MONKHORST-PACK, MACDONALD, and GENERAL k-points.")
      END SELECT

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)
      CALL section_vals_val_get(trexio_section, "REUSE_SCF_MOS", l_val=reuse_scf_mos)
      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, cell=cell, &
                      particle_set=particle_set, mos=mos, dft_control=dft_control, &
                      sab_kp=sab_nl, matrix_ks_kp=matrix_ks, matrix_s_kp=matrix_s, &
                      scf_env=scf_env, scf_control=scf_control)
      CPASSERT(ASSOCIATED(para_env))
      CPASSERT(ASSOCIATED(blacs_env))
      CPASSERT(ASSOCIATED(cell))
      CPASSERT(ASSOCIATED(particle_set))
      CPASSERT(ASSOCIATED(mos))
      CPASSERT(ASSOCIATED(dft_control))
      CPASSERT(ASSOCIATED(sab_nl))
      CPASSERT(ASSOCIATED(matrix_ks))
      CPASSERT(ASSOCIATED(matrix_s))
      CPASSERT(ASSOCIATED(scf_env))
      CPASSERT(ASSOCIATED(scf_control))

      ! for these methods, the diagonalization of matrix_ks below does not give the orbitals or
      ! occupation numbers of the SCF
      IF (dft_control%restricted .OR. dft_control%hairy_probes .OR. &
          kpoint_density_state_active(kpoints_scf) .OR. &
          (dft_control%dft_plus_u .AND. &
           ANY(dft_control%plus_u_method_id == [plus_u_lowdin, plus_u_tensorial]))) THEN
         IF (regular_mesh_is_complete .AND. .NOT. kpoints_scf%use_real_wfn) THEN
            ! no k-point is missing: write the orbitals of the SCF (not if they are real, because
            ! write_trexio applies the phase between atoms only to complex orbitals)
            CALL timestop(handle)
            RETURN
         END IF
         CALL cp_abort(__LOCATION__, &
                       "TREXIO%FULL_KPOINT_GRID cannot recalculate the orbitals with ROKS, HAIRY_PROBES, "// &
                       "PLUS_U_METHOD LOWDIN or TENSORIAL, or ultrasoft or PAW pseudopotentials. Use "// &
                       "KPOINTS%FULL_GRID T with SYMMETRY F.")
      END IF

      NULLIFY (kpoints_out)
      CALL kpoint_create(kpoints_out)
      kpoints_out%kp_scheme = kp_scheme
      kpoints_out%symmetry = .FALSE.
      kpoints_out%full_grid = .TRUE.
      kpoints_out%verbose = .FALSE.
      kpoints_out%use_real_wfn = .FALSE.
      kpoints_out%eps_geo = eps_geo
      kpoints_out%parallel_group_size = para_env%num_pe

      SELECT CASE (TRIM(kp_scheme))
      CASE ("MONKHORST-PACK", "MACDONALD")
         kpoints_out%nkp_grid(1:3) = nkp_grid(1:3)
         kpoints_out%kp_shift(1:3) = kp_shift(1:3)
         kpoints_out%gamma_centered = gamma_centered
         CALL kpoint_initialize(kpoints_out, particle_set, cell)
      CASE ("GENERAL")
         IF (.NOT. ASSOCIATED(kpoints_scf%xkp_input) .OR. &
             .NOT. ASSOCIATED(kpoints_scf%wkp_input)) THEN
            CPABORT("TREXIO%FULL_KPOINT_GRID cannot recover the unreduced GENERAL k-point set.")
         END IF
         xkp_source => kpoints_scf%xkp_input
         wkp_source => kpoints_scf%wkp_input
         nfull = SIZE(wkp_source)
         wsum = SUM(wkp_source)
         IF (wsum <= 0.0_dp) CPABORT("TREXIO%FULL_KPOINT_GRID found invalid GENERAL k-point weights.")
         kpoints_out%nkp = nfull
         ALLOCATE (kpoints_out%xkp(3, nfull), kpoints_out%wkp(nfull))
         kpoints_out%xkp(1:3, 1:nfull) = xkp_source(1:3, 1:nfull)
         kpoints_out%wkp(1:nfull) = wkp_source(1:nfull)/wsum
      END SELECT

      CALL kpoint_env_initialize(kpoints_out, para_env, blacs_env)
      CALL kpoint_initialize_mos(kpoints_out, mos)
      CALL kpoint_initialize_mo_set(kpoints_out)
      CALL kpoint_init_cell_index(kpoints_out, sab_nl, para_env, dft_control%nimages)

      reused_scf_mos = .FALSE.
      reuse_reason = ""
      aligned_blocks = 0
      aligned_max_size = 0
      aligned_min_svalue = 0.0_dp
      ! kpoints_scf must not be diagonalized here: the forces need the SCF orbitals afterwards
      IF (reuse_scf_mos .AND. scf_control%use_ot) THEN
         reuse_reason = "OT orbitals need not be eigenstates of the Kohn-Sham matrix"
      ELSE IF (reuse_scf_mos) THEN
         CALL get_kpoint_info(kpoints_out, cell_to_index=cell_to_index)
         CALL prepare_wannier90_scf_mos(kpoints_out, kpoints_scf, matrix_s, matrix_ks, &
                                        cell_to_index, sab_nl, para_env, reused_scf_mos, &
                                        reuse_reason, aligned_blocks, aligned_max_size, &
                                        aligned_min_svalue)
      END IF
      IF (reused_scf_mos) THEN
         IF (output_unit > 0) THEN
            WRITE (output_unit, '(T2,A)') &
               "TREXIO| Reused SCF MO coefficients for the full k-point grid."
            IF (aligned_blocks > 0) THEN
               WRITE (output_unit, '(T2,A,I0,A,I0,A,ES10.3)') &
                  "TREXIO| Ritz-stabilized ", aligned_blocks, &
                  " degenerate SCF MO subspace(s); largest block has ", aligned_max_size, &
                  " band(s), min metric eigenvalue ", aligned_min_svalue
            END IF
         END IF
      ELSE
         IF (output_unit > 0) THEN
            IF (reuse_scf_mos) THEN
               WRITE (output_unit, '(T2,A,A)') &
                  "TREXIO| Could not reuse SCF MOs: ", TRIM(reuse_reason)
            END IF
            WRITE (output_unit, '(T2,A)') &
               "TREXIO| Diagonalizing the full k-point grid for export."
         END IF
         diis_step = .FALSE.
         CALL do_general_diag_kp(matrix_ks, matrix_s, kpoints_out, scf_env, scf_control, .FALSE., &
                                 diis_step)
         ! do_general_diag_kp sets the occupation numbers only when it updates the density matrix;
         ! OT without smearing keeps the fixed occupation numbers from kpoint_initialize_mos
         IF (scf_control%smear%do_smear .OR. .NOT. scf_control%use_ot) THEN
            CALL kpoint_set_mo_occupation(kpoints_out, scf_control%smear)
         END IF
      END IF
      created = .TRUE.

      CALL timestop(handle)
#else
      MARK_USED(qs_env)
      MARK_USED(trexio_section)
      MARK_USED(do_kpoints)
      MARK_USED(kpoints_scf)
      NULLIFY (kpoints_out)
      created = .FALSE.
#endif

   END SUBROUTINE prepare_trexio_kpoint_grid

! **************************************************************************************************
!> \brief Read a trexio file
!> \param qs_env the qs environment with all the info of the computation
!> \param trexio_filename the trexio filename without the extension
!> \param mo_set_trexio the MO set to read from the trexio file
!> \param energy_derivative the energy derivative to read from the trexio file
! **************************************************************************************************
   SUBROUTINE read_trexio(qs_env, trexio_filename, mo_set_trexio, energy_derivative)
      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: trexio_filename
      TYPE(mo_set_type), INTENT(OUT), DIMENSION(:), POINTER, OPTIONAL :: mo_set_trexio
      TYPE(dbcsr_p_type), INTENT(OUT), DIMENSION(:), POINTER, OPTIONAL :: energy_derivative

#ifdef __TREXIO

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'read_trexio'

      INTEGER                                            :: handle, output_unit, unit_dE
      CHARACTER(LEN=default_path_length)                 :: filename, filename_dE
      INTEGER(trexio_t)                                  :: f        ! The TREXIO file handle
      INTEGER(trexio_exit_code)                          :: rc       ! TREXIO return code

      LOGICAL                                            :: ionode

      CHARACTER(LEN=2)                                   :: element_symbol
      CHARACTER(LEN=2), DIMENSION(:), ALLOCATABLE        :: label

      INTEGER                                            :: ao_num, mo_num, nmo, nspins, ispin, nsgf, &
                                                            save_cartesian, i, j, k, l, m, imo, ishell, &
                                                            nshell, shell_num, nucleus_num, natoms, ikind, &
                                                            iatom, nelectron, nrows, ncols, &
                                                            row, col, row_size, col_size, &
                                                            row_offset, col_offset, myprint
      INTEGER, DIMENSION(2)                              :: nmo_spin, electron_num
      INTEGER, DIMENSION(:), ALLOCATABLE                 :: mo_spin, shell_ang_mom, &
                                                            trexio_to_cp2k_ang_mom

      REAL(KIND=dp)                                      :: zeff, maxocc
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE           :: mo_energy, mo_occupation, charge
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE        :: mo_coefficient, mos_sgf, coord, dEdP, &
                                                            temp
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: data_block

      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(cp_fm_type), POINTER                          :: mo_coeff_ref, mo_coeff_target
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: kind_set
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)

      NULLIFY (logger, mo_coeff_ref, mo_coeff_target, para_env, dft_control, matrix_s, kind_set, mos, particle_set)

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)
      myprint = logger%iter_info%print_level

      CPASSERT(ASSOCIATED(qs_env))

      ! get filename
      IF (.NOT. PRESENT(trexio_filename)) THEN
         filename = TRIM(logger%iter_info%project_name)//'-TREXIO.h5'
         filename_dE = TRIM(logger%iter_info%project_name)//'-TREXIO.dEdP.dat'
      ELSE
         filename = TRIM(trexio_filename)//'.h5'
         filename_dE = TRIM(trexio_filename)//'.dEdP.dat'
      END IF

      CALL get_qs_env(qs_env, para_env=para_env)
      ionode = para_env%is_source()

      ! Open the TREXIO file and check that we have the same molecule as in qs_env
      IF (ionode) THEN
         WRITE (output_unit, "((T2,A,A))") 'TREXIO| Opening file named ', TRIM(filename)
         f = trexio_open(filename, 'r', TREXIO_HDF5, rc)
         CALL trexio_error(rc)

         IF (myprint > medium_print_level) THEN
            WRITE (output_unit, "((T2,A))") 'TREXIO| Reading molecule information...'
         END IF
         rc = trexio_read_nucleus_num(f, nucleus_num)
         CALL trexio_error(rc)

         IF (myprint > medium_print_level) THEN
            WRITE (output_unit, "((T2,A))") 'TREXIO| Reading nuclear coordinates...'
         END IF
         ALLOCATE (coord(3, nucleus_num))
         rc = trexio_read_nucleus_coord(f, coord)
         CALL trexio_error(rc)

         IF (myprint > medium_print_level) THEN
            WRITE (output_unit, "((T2,A))") 'TREXIO| Reading nuclear labels...'
         END IF
         ALLOCATE (label(nucleus_num))
         rc = trexio_read_nucleus_label(f, label, 3)
         CALL trexio_error(rc)

         IF (myprint > medium_print_level) THEN
            WRITE (output_unit, "((T2,A))") 'TREXIO| Reading nuclear charges...'
         END IF
         ALLOCATE (charge(nucleus_num))
         rc = trexio_read_nucleus_charge(f, charge)
         CALL trexio_error(rc)

         ! get the same info from qs_env
         CALL get_qs_env(qs_env, particle_set=particle_set, qs_kind_set=kind_set, natom=natoms)

         ! check that we have the same number of atoms
         CPASSERT(nucleus_num == natoms)

         DO iatom = 1, natoms
            ! compare the coordinates within a certain tolerance
            DO i = 1, 3
               CPASSERT(ABS(coord(i, iatom) - particle_set(iatom)%r(i)) < 1.0E-6_dp)
            END DO

            ! figure out the element symbol and to which kind_set entry this atomic_kind corresponds to
            CALL get_atomic_kind(particle_set(iatom)%atomic_kind, element_symbol=element_symbol, kind_number=ikind)
            ! check that the element symbol is the same
            CPASSERT(TRIM(element_symbol) == TRIM(label(iatom)))

            ! get the effective nuclear charge for this kind
            CALL get_qs_kind(kind_set(ikind), zeff=zeff)
            ! check that the nuclear charge is also the same
            CPASSERT(charge(iatom) == zeff)
         END DO

         WRITE (output_unit, "((T2,A))") 'TREXIO| Molecule is the same as in qs_env'
         ! if we get here, we have the same molecule
         DEALLOCATE (coord)
         DEALLOCATE (label)
         DEALLOCATE (charge)

         ! get info from trexio to map cp2k and trexio AOs
         rc = trexio_read_ao_cartesian(f, save_cartesian)
         CALL trexio_error(rc)

         rc = trexio_read_ao_num(f, ao_num)
         CALL trexio_error(rc)

         rc = trexio_read_basis_shell_num(f, shell_num)
         CALL trexio_error(rc)
      END IF

      CALL para_env%bcast(save_cartesian, para_env%source)
      CALL para_env%bcast(ao_num, para_env%source)
      CALL para_env%bcast(shell_num, para_env%source)

      IF (save_cartesian == 1) THEN
         CPABORT('Reading Cartesian AOs is not yet supported.')
      END IF

      ! check that the number of AOs and shells is the same
      CALL get_qs_env(qs_env, qs_kind_set=kind_set)
      CALL get_qs_kind_set(kind_set, nsgf=nsgf, nshell=nshell)
      CPASSERT(ao_num == nsgf)
      CPASSERT(shell_num == nshell)

      ALLOCATE (shell_ang_mom(shell_num))
      shell_ang_mom(:) = 0

      IF (ionode) THEN
         IF (myprint > medium_print_level) THEN
            WRITE (output_unit, "((T2,A))") 'TREXIO| Reading shell angular momenta...'
         END IF
         rc = trexio_read_basis_shell_ang_mom(f, shell_ang_mom)
         CALL trexio_error(rc)
      END IF

      CALL para_env%bcast(shell_ang_mom, para_env%source)

      ! AO order map from TREXIO to CP2K convention
      ! from m =  0, +1, -1, +2, -2, ..., +l, -l of TREXIO
      !   to m = -l, -l+1, ..., 0, ..., l-1, l   of CP2K
      ALLOCATE (trexio_to_cp2k_ang_mom(nsgf))
      i = 0
      DO ishell = 1, shell_num
         l = shell_ang_mom(ishell)
         DO k = 1, 2*l + 1
            m = (-1)**k*FLOOR(REAL(k, KIND=dp)/2.0_dp)
            trexio_to_cp2k_ang_mom(i + l + 1 + m) = i + k
         END DO
         i = i + 2*l + 1
      END DO
      CPASSERT(i == nsgf)

      ! check whether we want to read MOs
      IF (PRESENT(mo_set_trexio)) THEN
         IF (output_unit > 1) THEN
            WRITE (output_unit, "((T2,A))") 'TREXIO| Reading molecular orbitals...'
         END IF

         ! at the moment, we assume that the basis set is the same
         ! first we read all arrays lengths we need from the trexio file
         IF (ionode) THEN
            rc = trexio_read_mo_num(f, mo_num)
            CALL trexio_error(rc)

            rc = trexio_read_electron_up_num(f, electron_num(1))
            CALL trexio_error(rc)

            rc = trexio_read_electron_dn_num(f, electron_num(2))
            CALL trexio_error(rc)
         END IF

         ! broadcast information to all processors and allocate arrays
         CALL para_env%bcast(mo_num, para_env%source)
         CALL para_env%bcast(electron_num, para_env%source)

         ! check that the number of MOs is the same
         CALL get_qs_env(qs_env, mos=mos, dft_control=dft_control)
         nspins = dft_control%nspins
         nmo_spin(:) = 0
         DO ispin = 1, nspins
            CALL get_mo_set(mos(ispin), nmo=nmo)
            nmo_spin(ispin) = nmo
         END DO
         CPASSERT(mo_num == SUM(nmo_spin))

         ALLOCATE (mo_coefficient(ao_num, mo_num))
         ALLOCATE (mo_energy(mo_num))
         ALLOCATE (mo_occupation(mo_num))
         ALLOCATE (mo_spin(mo_num))

         mo_coefficient(:, :) = 0.0_dp
         mo_energy(:) = 0.0_dp
         mo_occupation(:) = 0.0_dp
         mo_spin(:) = 0

         ! read the MOs info
         IF (ionode) THEN
            IF (myprint > medium_print_level) THEN
               WRITE (output_unit, "((T2,A))") 'TREXIO| Reading MO coefficients...'
            END IF
            rc = trexio_read_mo_coefficient(f, mo_coefficient)
            CALL trexio_error(rc)

            IF (myprint > medium_print_level) THEN
               WRITE (output_unit, "((T2,A))") 'TREXIO| Reading MO energies...'
            END IF
            rc = trexio_read_mo_energy(f, mo_energy)
            CALL trexio_error(rc)

            IF (myprint > medium_print_level) THEN
               WRITE (output_unit, "((T2,A))") 'TREXIO| Reading MO occupations...'
            END IF
            rc = trexio_read_mo_occupation(f, mo_occupation)
            CALL trexio_error(rc)

            IF (myprint > medium_print_level) THEN
               WRITE (output_unit, "((T2,A))") 'TREXIO| Reading MO spins...'
            END IF
            rc = trexio_read_mo_spin(f, mo_spin)
            CALL trexio_error(rc)
         END IF

         ! broadcast the data to all processors
         CALL para_env%bcast(mo_coefficient, para_env%source)
         CALL para_env%bcast(mo_energy, para_env%source)
         CALL para_env%bcast(mo_occupation, para_env%source)
         CALL para_env%bcast(mo_spin, para_env%source)

         ! assume nspins and nmo_spin match the ones in the trexio file
         ! reorder magnetic quantum number
         DO ispin = 1, nspins
            ! global MOs index
            imo = (ispin - 1)*nmo_spin(1)
            ! get number of MOs for this spin
            nmo = nmo_spin(ispin)
            ! allocate local temp array to read MOs
            ALLOCATE (mos_sgf(nsgf, nmo))
            mos_sgf(:, :) = 0.0_dp

            ! we need to reorder the MOs according to CP2K convention
            DO i = 1, nsgf
               mos_sgf(i, :) = mo_coefficient(trexio_to_cp2k_ang_mom(i), imo + 1:imo + nmo)
            END DO

            IF (nspins == 1) THEN
               maxocc = 2.0_dp
               nelectron = electron_num(1) + electron_num(2)
            ELSE
               maxocc = 1.0_dp
               nelectron = electron_num(ispin)
            END IF
            ! the right number of active electrons per spin channel is initialized further down
            CALL allocate_mo_set(mo_set_trexio(ispin), nsgf, nmo, nelectron, 0.0_dp, maxocc, 0.0_dp)

            CALL get_mo_set(mos(ispin), mo_coeff=mo_coeff_ref)
            CALL init_mo_set(mo_set_trexio(ispin), fm_ref=mo_coeff_ref, name="TREXIO MOs")

            CALL get_mo_set(mo_set_trexio(ispin), mo_coeff=mo_coeff_target)
            DO j = 1, nmo
               ! make sure I copy the right spin channel
               CPASSERT(mo_spin(j) == ispin - 1)
               mo_set_trexio(ispin)%eigenvalues(j) = mo_energy(imo + j)
               mo_set_trexio(ispin)%occupation_numbers(j) = mo_occupation(imo + j)
               DO i = 1, nsgf
                  CALL cp_fm_set_element(mo_coeff_target, i, j, mos_sgf(i, j))
               END DO
            END DO

            DEALLOCATE (mos_sgf)
         END DO

         DEALLOCATE (mo_coefficient)
         DEALLOCATE (mo_energy)
         DEALLOCATE (mo_occupation)
         DEALLOCATE (mo_spin)

      END IF ! if MOs should be read

      ! check whether we want to read derivatives
      IF (PRESENT(energy_derivative)) THEN
         IF (output_unit > 1) THEN
            WRITE (output_unit, "((T2,A))") 'TREXIO| Reading energy derivatives...'
         END IF

         ! Temporary solution: allocate here the energy derivatives matrix here
         ! assuming that nsgf is the same as the number read from the dEdP file
         ! TODO: once available in TREXIO, first read size and then allocate
         ! in the same way done for the MOs
         ALLOCATE (temp(nsgf, nsgf))
         temp(:, :) = 0.0_dp

         ! check if file exists and open it
         IF (ionode) THEN
            IF (file_exists(filename_dE)) THEN
               CALL open_file(file_name=filename_dE, file_status="OLD", unit_number=unit_dE)
            ELSE
               CPABORT("Energy derivatives file "//TRIM(filename_dE)//" not found")
            END IF

            ! read the header and check everything is fine
            IF (myprint > medium_print_level) THEN
               WRITE (output_unit, "((T2,A))") 'TREXIO| Reading header information...'
            END IF
            READ (unit_dE, *) nrows, ncols
            IF (myprint > medium_print_level) THEN
               WRITE (output_unit, "((T2,A))") 'TREXIO| Check size of dEdP matrix...'
            END IF
            CPASSERT(nrows == nsgf)
            CPASSERT(ncols == nsgf)

            ! read the data
            IF (myprint > medium_print_level) THEN
               WRITE (output_unit, "((T2,A))") 'TREXIO| Reading dEdP matrix...'
            END IF
            ! Read the data matrix
            DO i = 1, nrows
               READ (unit_dE, *) (temp(i, j), j=1, ncols)
            END DO

            CALL close_file(unit_number=unit_dE)
         END IF

         ! send data to all processes
         CALL para_env%bcast(temp, para_env%source)

         ! Reshuffle
         ALLOCATE (dEdP(nsgf, nsgf))
         dEdP(:, :) = 0.0_dp

         ! Reorder rows and columns according to trexio_to_cp2k_ang_mom mapping
         DO j = 1, nsgf
            DO i = 1, nsgf
               ! either this
               dEdP(i, j) = temp(trexio_to_cp2k_ang_mom(i), trexio_to_cp2k_ang_mom(j))
               ! or this
               ! dEdP(cp2k_to_trexio_ang_mom(i), cp2k_to_trexio_ang_mom(j)) = temp(i, j)
            END DO
         END DO

         DEALLOCATE (temp)

         CALL get_qs_env(qs_env, matrix_s=matrix_s)
         DO ispin = 1, nspins
            ALLOCATE (energy_derivative(ispin)%matrix)

            ! we use the overlap matrix as a template, copying it but removing the sparsity
            CALL dbcsr_copy(energy_derivative(ispin)%matrix, matrix_s(1)%matrix, &
                            name='Energy Derivative', keep_sparsity=.FALSE.)
            CALL dbcsr_set(energy_derivative(ispin)%matrix, 0.0_dp)

            CALL dbcsr_iterator_start(iter, energy_derivative(ispin)%matrix)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, row, col, data_block, &
                                              row_size=row_size, col_size=col_size, &
                                              row_offset=row_offset, col_offset=col_offset)

               ! Copy data from array to block
               DO i = 1, row_size
                  DO j = 1, col_size
                     data_block(i, j) = dEdP(row_offset + i - 1, col_offset + j - 1)
                  END DO
               END DO
            END DO
            CALL dbcsr_iterator_stop(iter)
         END DO

         DEALLOCATE (dEdP)
      END IF ! finished reading energy derivatives

      ! Clean up
      IF (ALLOCATED(shell_ang_mom)) DEALLOCATE (shell_ang_mom)
      IF (ALLOCATED(trexio_to_cp2k_ang_mom)) DEALLOCATE (trexio_to_cp2k_ang_mom)

      ! Close the TREXIO file
      IF (ionode) THEN
         WRITE (output_unit, "((T2,A,A))") 'TREXIO| Closing file named ', TRIM(filename)
         rc = trexio_close(f)
         CALL trexio_error(rc)
      END IF

      CALL timestop(handle)

#else
      MARK_USED(qs_env)
      MARK_USED(trexio_filename)
      MARK_USED(mo_set_trexio)
      MARK_USED(energy_derivative)
      CPWARN('TREXIO support has not been enabled in this build.')
      CPABORT('TREXIO Not Available')
#endif

   END SUBROUTINE read_trexio

#ifdef __TREXIO
! **************************************************************************************************
!> \brief Handles TREXIO errors
!> \param rc the TREXIO return code
! **************************************************************************************************
   SUBROUTINE trexio_error(rc)
      INTEGER(trexio_exit_code), INTENT(IN)              :: rc

      CHARACTER(LEN=128)                                 :: err_msg

      IF (rc /= TREXIO_SUCCESS) THEN
         CALL trexio_string_of_error(rc, err_msg)
         CPABORT('TREXIO Error: '//TRIM(err_msg))
      END IF

   END SUBROUTINE trexio_error

! **************************************************************************************************
!> \brief Computes the nuclear repulsion energy of a molecular system
!> \param particle_set the set of particles in the system
!> \param kind_set the set of qs_kinds in the system
!> \param e_nn the nuclear repulsion energy
! **************************************************************************************************
   SUBROUTINE nuclear_repulsion_energy(particle_set, kind_set, e_nn)
      TYPE(particle_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: kind_set
      REAL(KIND=dp), INTENT(OUT)                         :: e_nn

      INTEGER                                            :: i, ikind, j, jkind, natoms
      REAL(KIND=dp)                                      :: r_ij, zeff_i, zeff_j

      natoms = SIZE(particle_set)
      e_nn = 0.0_dp
      DO i = 1, natoms
         CALL get_atomic_kind(particle_set(i)%atomic_kind, kind_number=ikind)
         CALL get_qs_kind(kind_set(ikind), zeff=zeff_i)
         DO j = i + 1, natoms
            r_ij = NORM2(particle_set(i)%r - particle_set(j)%r)

            CALL get_atomic_kind(particle_set(j)%atomic_kind, kind_number=jkind)
            CALL get_qs_kind(kind_set(jkind), zeff=zeff_j)

            e_nn = e_nn + zeff_i*zeff_j/r_ij
         END DO
      END DO

   END SUBROUTINE nuclear_repulsion_energy

! **************************************************************************************************
!> \brief Returns the normalization coefficient for a spherical GTO
!> \param l the angular momentum quantum number
!> \param expnt the exponent of the Gaussian function
!> \return ...
! **************************************************************************************************
   FUNCTION sgf_norm(l, expnt) RESULT(norm)
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp), INTENT(IN)                          :: expnt
      REAL(KIND=dp)                                      :: norm

      IF (l >= 0) THEN
         norm = SQRT(2**(2*l + 3)*fac(l + 1)*(2*expnt)**(l + 1.5)/(fac(2*l + 2)*SQRT(pi)))
      ELSE
         CPABORT("The angular momentum should be >= 0!")
      END IF

   END FUNCTION sgf_norm

! **************************************************************************************************
!> \brief Computes a spherical to cartesian MO transformation (solid harmonics in reality)
!> \param mos_sgf the MO coefficients in spherical AO basis
!> \param particle_set the set of particles in the system
!> \param qs_kind_set the set of qs_kinds in the system
!> \param mos_cgf the transformed MO coefficients in Cartesian AO basis
! **************************************************************************************************
   SUBROUTINE spherical_to_cartesian_mo(mos_sgf, particle_set, qs_kind_set, mos_cgf)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: mos_sgf
      TYPE(particle_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: qs_kind_set
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: mos_cgf

      INTEGER                                            :: iatom, icgf, ikind, iset, isgf, ishell, &
                                                            lshell, ncgf, nmo, nset, nsgf
      INTEGER, DIMENSION(:), POINTER                     :: nshell
      INTEGER, DIMENSION(:, :), POINTER                  :: l
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set

      CALL get_qs_kind_set(qs_kind_set, ncgf=ncgf, nsgf=nsgf)

      mos_cgf(:, :) = 0.0_dp
      nmo = SIZE(mos_sgf, 2)

      ! Transform spherical MOs to Cartesian MOs
      icgf = 1
      isgf = 1
      DO iatom = 1, SIZE(particle_set)
         NULLIFY (orb_basis_set)
         CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)

         IF (ASSOCIATED(orb_basis_set)) THEN
            CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                   nset=nset, &
                                   nshell=nshell, &
                                   l=l)
            DO iset = 1, nset
               DO ishell = 1, nshell(iset)
                  lshell = l(ishell, iset)
                  CALL dgemm("T", "N", nco(lshell), nmo, nso(lshell), 1.0_dp, &
                             orbtramat(lshell)%c2s, nso(lshell), &
                             mos_sgf(isgf, 1), nsgf, 0.0_dp, &
                             mos_cgf(icgf, 1), ncgf)
                  icgf = icgf + nco(lshell)
                  isgf = isgf + nso(lshell)
               END DO
            END DO
         ELSE
            ! assume atom without basis set
            CPABORT("Unknown basis set type")
         END IF
      END DO ! iatom

   END SUBROUTINE spherical_to_cartesian_mo

! **************************************************************************************************
!> \brief Computes a cartesian to spherical MO transformation
!> \param mos_cgf the transformed MO coefficients in Cartesian AO basis
!> \param particle_set the set of particles in the system
!> \param qs_kind_set the set of qs_kinds in the system
!> \param mos_sgf the MO coefficients in spherical AO basis
! **************************************************************************************************
   SUBROUTINE cartesian_to_spherical_mo(mos_cgf, particle_set, qs_kind_set, mos_sgf)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: mos_cgf
      TYPE(particle_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: qs_kind_set
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: mos_sgf

      INTEGER                                            :: iatom, icgf, ikind, iset, isgf, ishell, &
                                                            lshell, ncgf, nmo, nset, nsgf
      INTEGER, DIMENSION(:), POINTER                     :: nshell
      INTEGER, DIMENSION(:, :), POINTER                  :: l
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set

      CALL get_qs_kind_set(qs_kind_set, ncgf=ncgf, nsgf=nsgf)

      mos_sgf(:, :) = 0.0_dp
      nmo = SIZE(mos_cgf, 2)

      ! Transform Cartesian MOs to spherical MOs
      icgf = 1
      isgf = 1
      DO iatom = 1, SIZE(particle_set)
         NULLIFY (orb_basis_set)
         CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)

         IF (ASSOCIATED(orb_basis_set)) THEN
            CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                   nset=nset, &
                                   nshell=nshell, &
                                   l=l)
            DO iset = 1, nset
               DO ishell = 1, nshell(iset)
                  lshell = l(ishell, iset)
                  CALL dgemm("N", "N", nso(lshell), nmo, nco(lshell), 1.0_dp, &
                             orbtramat(lshell)%s2c, nso(lshell), &
                             mos_cgf(icgf, 1), ncgf, 0.0_dp, &
                             mos_sgf(isgf, 1), nsgf)
                  icgf = icgf + nco(lshell)
                  isgf = isgf + nso(lshell)
               END DO
            END DO
         ELSE
            ! assume atom without basis set
            CPABORT("Unknown basis set type")
         END IF
      END DO ! iatom

   END SUBROUTINE cartesian_to_spherical_mo
#endif

END MODULE trexio_utils
