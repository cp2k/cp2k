!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Export Quickstep orbitals to a QVF archive, once per print iteration.
! **************************************************************************************************
MODULE qs_qvf
   USE admm_types,                      ONLY: admm_type
   USE admm_utils,                      ONLY: admm_correct_for_eigenvalues,&
                                              admm_uncorrect_for_eigenvalues
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp2k_info,                       ONLY: cp2k_version
   USE cp_cfm_types,                    ONLY: cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_generate_filename,&
                                              cp_print_key_should_output
   USE input_constants,                 ONLY: sic_eo,&
                                              soc_method_none
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              dp
   USE kpoint_types,                    ONLY: kpoint_type
   USE mathconstants,                   ONLY: pi
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              get_qs_kind_set,&
                                              qs_kind_type
   USE qs_kpoint_operators,             ONLY: kpoint_operator_context_create,&
                                              kpoint_operator_context_release,&
                                              kpoint_operator_context_type,&
                                              kpoint_operator_store
   USE qs_kpoint_state,                 ONLY: qs_kpoint_state_ritz
   USE qs_mo_methods,                   ONLY: calculate_subspace_eigenvalues
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qvf_archive,                     ONLY: &
        qvf_archive_type, qvf_begin, qvf_close, qvf_end, qvf_int, qvf_numbers, qvf_open, qvf_put, &
        qvf_section, qvf_tensor
   USE scf_control_types,               ONLY: has_fixed_ot_virtuals,&
                                              scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: write_qvf
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_qvf'

CONTAINS
! **************************************************************************************************
!> \brief Collect scalar orbitals and optional SOC eigenstates. Only the source rank stores the full grid.
!> \param qs_env Quickstep environment
!> \param soc_grid Complete scalar reference used in the SOC diagonalization
!> \param mixing SOC eigenvectors in the scalar MO basis
!> \param energy Spinor energies in hartree
!> \param filling Spinor occupations
! **************************************************************************************************
   SUBROUTINE write_qvf(qs_env, soc_grid, mixing, energy, filling)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), OPTIONAL, POINTER               :: soc_grid
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: mixing
      REAL(dp), DIMENSION(:, :), INTENT(IN), OPTIONAL    :: energy, filling

      CHARACTER(LEN=*), PARAMETER                        :: key = "DFT%PRINT%QVF"
      TYPE(scf_control_type), POINTER                    :: scf
      TYPE(admm_type), POINTER                           :: admm
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: ks
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: h_kp, s_kp
      TYPE(kpoint_operator_context_type)                 :: context
      TYPE(cp_fm_type)                                   :: canonical
      TYPE(cp_cfm_type)                                  :: rotated
      LOGICAL                                            :: project
      TYPE(qvf_archive_type)                             :: archive
      TYPE(cp_logger_type), POINTER                      :: logger
      CHARACTER(LEN=2), ALLOCATABLE                      :: sym(:)
      CHARACTER(LEN=default_path_length)                 :: filename
      COMPLEX(dp), ALLOCATABLE                           :: c(:, :, :, :), dm(:, :, :, :), &
                                                            spin(:, :, :, :), tmp(:, :), u(:, :)
      INTEGER                                            :: a, choice, i, iao, iset, j, k, l, &
                                                            loc, m, n, na, nat, nk, nm, np, ns, &
                                                            nset, nsh, s, sh, shell
      INTEGER, ALLOCATABLE                               :: counts(:), shells(:, :), shift(:, :), &
                                                            z(:)
      INTEGER, POINTER                                   :: angular(:, :), lengths(:), nprim(:)
      LOGICAL                                            :: density, grid, owns, real_mo, root, occupied, &
                                                            soc
      REAL(dp)                                           :: angle
      REAL(dp), ALLOCATABLE :: alpha(:), buf(:, :), contraction(:), eps(:, :, :), occ(:, :, :), &
                               points(:, :), pop(:), val(:), weights(:), xyz(:, :), zeff(:)
      REAL(dp), POINTER                                  :: e(:), f(:), gcc(:, :, :), zet(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_cfm_type), POINTER                         :: cm
      TYPE(cp_fm_type), POINTER                          :: re
      TYPE(dft_control_type), POINTER                    :: dft
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(kpoint_type), POINTER                         :: kp
      TYPE(mo_set_type), POINTER                         :: local_mos(:), mos(:)
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds_set(:)
      TYPE(section_vals_type), POINTER                   :: print_key

      logger => cp_get_default_logger()
      IF (.NOT. BTEST(cp_print_key_should_output(logger%iter_info, qs_env%input, key), cp_p_file)) RETURN
      print_key => section_vals_get_subs_vals(qs_env%input, key)
      CALL section_vals_val_get(print_key, "SPINORS", l_val=soc)
      CALL section_vals_val_get(print_key, "DENSITY_MATRIX", l_val=density)
      CALL section_vals_val_get(print_key, "ORBITALS", i_val=choice)
      occupied = choice == 2
      NULLIFY (cell, kp, atoms, kinds_set, dft, mos, local_mos, basis, re, cm, scf, admm, ks, h_kp, s_kp)
      CALL get_qs_env(qs_env, cell=cell, kpoints=kp, particle_set=atoms, qs_kind_set=kinds_set, &
                      dft_control=dft, do_kpoints=grid, mos=mos, scf_control=scf)
      IF (soc .AND. dft%soc_method == soc_method_none) CPABORT("QVF SPINORS requires DFT%SOC")
      IF (soc .NEQV. PRESENT(soc_grid)) RETURN
      IF (soc) THEN
         CPASSERT(PRESENT(mixing) .AND. PRESENT(energy) .AND. PRESENT(filling))
         kp => soc_grid
         grid = .TRUE.
         IF (occupied) CPABORT("QVF SPINORS requires ORBITALS ALL")
      END IF
      root = logger%para_env%is_source()
      ns = dft%nspins
      nat = SIZE(atoms)
      CALL get_qs_kind_set(kinds_set, nsgf=na)
      IF (ns /= 1 .AND. ns /= 2) CPABORT("QVF supports one or two collinear SCF channels")
      IF (na <= 0) CPABORT("QVF requires a Gaussian orbital basis")
      nk = 1
      real_mo = .TRUE.
      IF (grid) THEN
         IF (ALL(cell%perd == 0)) CPABORT("QVF Bloch orbitals and spinors require a periodic cell")
         nk = kp%nkp
         real_mo = kp%use_real_wfn
         IF (.NOT. kp%full_grid .AND. (kp%symmetry .OR. nk > 1 .OR. ANY(ABS(kp%xkp) > 1.e-12_dp) .OR. &
                                       ANY(kp%nkp_grid > 1))) THEN
            CPABORT("Set KPOINTS FULL_GRID T for direct QVF export")
         END IF
      END IF
      ! Fixed-occupation OT determines an occupied space. Work on copies so that print keys
      ! cannot change the pairing of the SCF orbitals and their derivatives used for forces.
      project = scf%use_ot .AND. .NOT. (dft%smear .OR. scf%smear%do_smear .OR. has_fixed_ot_virtuals(scf, dft%smear))
      IF (project) THEN
         IF (dft%restricted .OR. dft%sic_method_id == sic_eo .OR. soc) THEN
            CPABORT("QVF needs canonical SCF orbitals for ROKS, explicit-orbital SIC or SOC")
         END IF
         IF (grid) THEN
            IF (real_mo) CPABORT("QVF with k-point OT requires complex wavefunctions")
            CALL get_qs_env(qs_env, matrix_ks_kp=h_kp, matrix_s_kp=s_kp)
            CALL kpoint_operator_context_create(context, kp, nspin=ns)
            CALL kpoint_operator_store(context, h_kp, s_kp)
            CALL kpoint_operator_context_release(context)
         ELSE
            CALL get_qs_env(qs_env, matrix_ks=ks, admm_env=admm)
         END IF
      END IF
      ALLOCATE (counts(ns), points(3, nk), weights(nk))
      points = 0.0_dp
      weights = 1.0_dp
      counts = 0
      ! Use a common band count across the full integration grid. Determine it
      ! before gathering any coefficient matrices, including for fractional occupations.
      IF (grid) THEN
         points(:, :) = kp%xkp
         weights(:) = kp%wkp
         DO loc = 1, SIZE(kp%kp_env)
            CALL count_bands(kp%kp_env(loc)%mos, occupied, counts)
         END DO
         DO s = 1, ns
            CALL kp%para_env_inter_kp%max(counts(s))
         END DO
      ELSE
         CALL count_bands(mos, occupied, counts)
      END IF
      nm = MAXVAL(counts)
      IF (nm <= 0) CPABORT("QVF requires SCF orbitals")
      IF (grid) counts = nm
      ! The GTO format needs at least one row even for an empty UKS channel.
      IF (ANY(counts <= 0)) CPABORT("No SCF orbitals for a QVF spin channel")
      IF (soc) THEN
         IF (ns /= 1 .OR. SIZE(energy, 1) /= 2*nm) CPABORT("Unexpected SOC reference dimensions")
      END IF
      IF (root) THEN
         filename = cp_print_key_generate_filename(logger, print_key, extension=".qvf", my_local=.FALSE.)
         ALLOCATE (xyz(3, nat), zeff(nat), z(nat), sym(nat), shift(3, na))
         CALL get_qs_kind_set(kinds_set, nshell=nsh, npgf_seg=np)
         ALLOCATE (shells(3, nsh), alpha(np), contraction(np))
         shell = 0
         np = 0
         iao = 0
         DO a = 1, nat
            CALL get_atomic_kind(atoms(a)%atomic_kind, element_symbol=sym(a), z=z(a))
            CALL get_qs_kind(kinds_set(atoms(a)%atomic_kind%kind_number), zeff=zeff(a), basis_set=basis)
            xyz(:, a) = atoms(a)%r*angstrom
            IF (.NOT. ASSOCIATED(basis)) CPABORT("QVF requires a basis for every atom")
            CALL get_gto_basis_set(basis, nset=nset, npgf=nprim, nshell=lengths, l=angular, zet=zet, gcc=gcc)
            DO iset = 1, nset
               DO sh = 1, lengths(iset)
                  n = nprim(iset)
                  l = angular(sh, iset)
                  shell = shell + 1
                  IF (iao + 2*l + 1 > na) CPABORT("QVF basis dimension mismatch")
                  ! Undo Quickstep's lattice translation of each AO centre
                  ! when writing Bloch coefficients at the original positions.
                  DO i = 1, 2*l + 1
                     iao = iao + 1
                     shift(:, iao) = NINT(MATMUL(cell%h_inv, atoms(a)%r))*cell%perd
                  END DO
                  shells(:, shell) = [a - 1, l, n]
                  alpha(np + 1:np + n) = zet(1:n, iset)
                  CALL normalize_contraction(l, zet(1:n, iset), gcc(1:n, sh, iset), contraction(np + 1:np + n))
                  np = np + n
               END DO
            END DO
         END DO
         IF (iao /= na) CPABORT("QVF basis does not span the SCF space")
         ALLOCATE (eps(nm, ns, nk), occ(nm, ns, nk), c(na, nm, ns, nk))
         IF (density) ALLOCATE (dm(na, na, ns, nk))
         IF (soc) ALLOCATE (spin(na, 2, 2*nm, nk))
      END IF
      ALLOCATE (tmp(na, nm), val(nm), pop(nm))
      IF (real_mo) ALLOCATE (buf(na, nm))
      IF (.NOT. grid) local_mos => mos
      IF (soc) ALLOCATE (u(2*nm, 2*nm))
      DO k = 1, nk
         owns = .TRUE.
         loc = 1
         IF (grid) THEN
            owns = k >= kp%kp_range(1) .AND. k <= kp%kp_range(2)
            loc = k - kp%kp_range(1) + 1
            IF (owns) local_mos => kp%kp_env(loc)%mos
         END IF
         DO s = 1, ns
            tmp = 0.0_dp
            val = 0.0_dp
            pop = 0.0_dp
            IF (owns) THEN
               CALL get_mo_set(local_mos(s), nmo=m, eigenvalues=e, occupation_numbers=f)
               IF (m < counts(s) .OR. (.NOT. occupied .AND. m /= counts(s))) THEN
                  CPABORT("Inconsistent band count in QVF export")
               END IF
               m = counts(s)
               pop(:m) = f(:m)
               IF (.NOT. project) val(:m) = e(:m)
               IF (project .AND. grid) THEN
                  CALL qs_kpoint_state_ritz(kp, loc, s, 1, rotated, val(:m))
                  CALL cp_cfm_get_submatrix(rotated, tmp)
                  CALL cp_cfm_release(rotated)
               ELSE IF (project) THEN
                  CALL get_mo_set(local_mos(s), mo_coeff=re)
                  CALL cp_fm_create(canonical, re%matrix_struct, ncol=m)
                  CALL cp_fm_to_fm(re, canonical, m)
                  IF (dft%do_admm) CALL admm_correct_for_eigenvalues(s, admm, ks(s)%matrix)
                  CALL calculate_subspace_eigenvalues(canonical, ks(s)%matrix, val(:m), do_rotation=.TRUE.)
                  IF (dft%do_admm) CALL admm_uncorrect_for_eigenvalues(s, admm, ks(s)%matrix)
                  CALL cp_fm_get_submatrix(canonical, buf(:, :m))
                  CALL cp_fm_release(canonical)
                  tmp(:, :m) = buf(:, :m)
               ELSE IF (real_mo) THEN
                  CALL get_mo_set(local_mos(s), mo_coeff=re)
                  CALL cp_fm_get_submatrix(re, buf(:, :m))
                  tmp(:, :m) = buf(:, :m)
               ELSE
                  CALL get_mo_set(local_mos(s), cmo_coeff=cm)
                  CALL cp_cfm_get_submatrix(cm, tmp)
               END IF
            END IF
            IF (grid) THEN
               CALL kp%para_env_inter_kp%sum(tmp)
               CALL kp%para_env_inter_kp%sum(val)
               CALL kp%para_env_inter_kp%sum(pop)
            END IF
            IF (root) THEN
               IF (grid) THEN
                  DO i = 1, na
                     angle = 2*pi*DOT_PRODUCT(points(:, k), REAL(shift(:, i), dp))
                     tmp(i, :) = tmp(i, :)*EXP(CMPLX(0.0_dp, angle, KIND=dp))
                  END DO
               END IF
               c(:, :, s, k) = tmp
               eps(:, s, k) = val
               occ(:, s, k) = pop
               IF (density) THEN
                  DO j = 1, nm
                     tmp(:, j) = pop(j)*tmp(:, j)
                  END DO
                  ! Store row-major D_ij = sum_m f_m C_im conj(C_jm).
                  dm(:, :, s, k) = MATMUL(CONJG(c(:, :, s, k)), TRANSPOSE(tmp))
               END IF
            END IF
         END DO
         IF (soc) THEN
            u = 0.0_dp
            IF (owns) CALL cp_cfm_get_submatrix(mixing(loc), u)
            CALL kp%para_env_inter_kp%sum(u)
            IF (root) THEN
               spin(:, 1, :, k) = -MATMUL(c(:, :, 1, k), u(nm + 1:, :))
               spin(:, 2, :, k) = MATMUL(c(:, :, 1, k), u(:nm, :))
            END IF
         END IF
      END DO
      IF (.NOT. root) RETURN
      CALL qvf_open(archive, filename, cp2k_version, density, soc)
      CALL write_structure()
      CALL write_orbitals()
      IF (density) THEN
         CALL qvf_section(archive, "wf_density", "x_vibyverse.density_matrix")
         CALL qvf_tensor(archive, "x_ao_density", [nk, ns, na, na, 2], amplitudes=dm)
      END IF
      IF (soc) THEN
         CALL qvf_section(archive, "wf_spinors", "x_cp2k.spinors")
         CALL qvf_tensor(archive, "x_spinor_coefficients", [nk, 2*nm, 2, na, 2], amplitudes=spin)
         CALL qvf_tensor(archive, "x_spinor_energies", [nk, 2*nm], values=energy)
         CALL qvf_tensor(archive, "x_spinor_occupations", [nk, 2*nm], values=filling)
      END IF
      CALL qvf_close(archive)

   CONTAINS

! **************************************************************************************************
!> \brief Write the cell and unwrapped atom positions in angstrom.
! **************************************************************************************************
      SUBROUTINE write_structure()
         INTEGER                                            :: atom, axis

         CALL qvf_section(archive, "structure", "structure")
         CALL qvf_begin(archive, "structure")
         CALL qvf_put(archive, '{"atoms":[')
         DO atom = 1, nat
            IF (atom > 1) CALL qvf_put(archive, ',')
            CALL qvf_put(archive, '{"symbol":"'//TRIM(sym(atom))//'","atomic_number":'// &
                         qvf_int(z(atom))//',"position":')
            CALL qvf_numbers(archive, xyz(:, atom))
            CALL qvf_put(archive, '}')
         END DO
         CALL qvf_put(archive, '],"pbc":[')
         DO axis = 1, 3
            IF (axis > 1) CALL qvf_put(archive, ',')
            CALL qvf_put(archive, MERGE("true ", "false", cell%perd(axis) /= 0))
         END DO
         IF (ANY(cell%perd /= 0)) THEN
            CALL qvf_put(archive, '],"lattice_vectors":[')
            DO axis = 1, 3
               IF (axis > 1) CALL qvf_put(archive, ',')
               CALL qvf_numbers(archive, cell%hmat(:, axis)*angstrom)
            END DO
         END IF
         CALL qvf_put(archive, ']}')
         CALL qvf_end(archive)
      END SUBROUTINE write_structure

! **************************************************************************************************
!> \brief Write the normalized spherical Gaussian basis in the same order as the coefficient rows.
! **************************************************************************************************
      SUBROUTINE write_basis()
         INTEGER                                            :: first, ik, index, last
         REAL(dp)                                           :: electrons

         CALL qvf_begin(archive, "basis")
         CALL qvf_put(archive, '{"structure_ref":"structure","pure":true,"n_ao":'//qvf_int(na))
         electrons = 0.0_dp
         DO ik = 1, nk
            electrons = electrons + weights(ik)*SUM(occ(:, :, ik))
         END DO
         IF (ABS(electrons - ANINT(electrons)) < 1.e-7_dp) THEN
            CALL qvf_put(archive, ',"n_electrons":'//qvf_int(NINT(electrons)))
         END IF
         CALL qvf_put(archive, ',"shells":[')
         last = 0
         DO index = 1, shell
            first = last + 1
            last = last + shells(3, index)
            IF (index > 1) CALL qvf_put(archive, ',')
            CALL qvf_put(archive, '{"center":'//qvf_int(shells(1, index))//',"l":'// &
                         qvf_int(shells(2, index))//',"pure":true,"exponents":')
            CALL qvf_numbers(archive, alpha(first:last))
            CALL qvf_put(archive, ',"coefficients":')
            CALL qvf_numbers(archive, contraction(first:last))
            CALL qvf_put(archive, '}')
         END DO
         CALL qvf_put(archive, ']}')
         CALL qvf_end(archive)
      END SUBROUTINE write_basis

! **************************************************************************************************
!> \brief Export a full Bloch mesh or real molecular orbitals with independent UKS band counts.
! **************************************************************************************************
      SUBROUTINE write_orbitals()
         CHARACTER(LEN=:), ALLOCATABLE                      :: role
         INTEGER                                            :: bands, channel, ik

         IF (grid) THEN
            CALL qvf_section(archive, "wf", "wavefunction.bloch")
         ELSE
            CALL qvf_section(archive, "wf", "wavefunction.gto")
         END IF
         CALL write_basis()
         IF (grid) THEN
            CALL qvf_begin(archive, "kpoints")
            CALL qvf_put(archive, '{"kpoints":[')
            DO ik = 1, nk
               IF (ik > 1) CALL qvf_put(archive, ',')
               CALL qvf_numbers(archive, points(:, ik))
            END DO
            CALL qvf_put(archive, '],"weights":')
            CALL qvf_numbers(archive, weights)
            CALL qvf_put(archive, '}')
            CALL qvf_end(archive)
            CALL qvf_tensor(archive, "mo_coefficients", [nk, ns, nm, na, 2], amplitudes=c)
            CALL qvf_tensor(archive, "energies", [nk, ns, nm], values=eps)
            CALL qvf_tensor(archive, "occupations", [nk, ns, nm], values=occ)
         ELSE
            DO channel = 1, ns
               role = "mo_coefficients"
               IF (ns == 2) role = role//TRIM(MERGE("_alpha", "_beta ", channel == 1))
               bands = counts(channel)
               CALL qvf_tensor(archive, role, [bands, na], amplitudes=c(:, :bands, channel, 1), real_only=.TRUE.)
            END DO
         END IF
         CALL qvf_begin(archive, "mo_metadata")
         CALL qvf_put(archive, '{"spin":"'//TRIM(MERGE("restricted  ", "unrestricted", ns == 1))// &
                      '","n_ao":'//qvf_int(na)//',"orbital_kind":"canonical","x_source_format":"CP2K QVF",'// &
                      '"x_effective_charges":')
         CALL qvf_numbers(archive, zeff)
         IF (grid) THEN
            CALL qvf_put(archive, ',"x_complete_mesh":true,"complex":true,"k_point_convention":"fractional",'// &
                         '"n_spin":'//qvf_int(ns)//',"n_mo":'//qvf_int(nm))
         ELSE
            IF (ALL(cell%perd /= 0)) CALL qvf_put(archive, ',"k_point":[0,0,0],"x_gamma_only":true')
            DO channel = 1, ns
               IF (ns == 2) CALL qvf_put(archive, MERGE(',"alpha":{', ',"beta":{ ', channel == 1))
               IF (ns == 1) CALL qvf_put(archive, ',')
               bands = counts(channel)
               CALL qvf_put(archive, '"n_mo":'//qvf_int(bands)//',"energies":')
               CALL qvf_numbers(archive, eps(:bands, channel, 1))
               CALL qvf_put(archive, ',"occupations":')
               CALL qvf_numbers(archive, occ(:bands, channel, 1))
               IF (ns == 2) CALL qvf_put(archive, '}')
            END DO
         END IF
         IF (density) THEN
            CALL qvf_put(archive, ',"x_density_matrix":{"section":"wf_density","role":"x_ao_density",'// &
                         '"weighted":false,"scalar_reference":true}')
         END IF
         IF (soc) THEN
            CALL qvf_put(archive, ',"x_spinor":{"section":"wf_spinors","version":1,"basis":"Cartesian Pauli up/down",'// &
                         '"bands":'//qvf_int(2*nm)//',"source":"CP2K SOC","scalar_reference":true}')
         END IF
         CALL qvf_put(archive, '}')
         CALL qvf_end(archive)
      END SUBROUTINE write_orbitals
   END SUBROUTINE write_qvf

! **************************************************************************************************
!> \brief Count the bands to export for each spin, preserving the SCF ordering.
!> \param mos SCF orbitals for one k point
!> \param occupied Selection from the ORBITALS keyword
!> \param counts Maximum number of bands over the k points seen so far
! **************************************************************************************************
   SUBROUTINE count_bands(mos, occupied, counts)
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mos
      LOGICAL, INTENT(IN)                                :: occupied
      INTEGER, DIMENSION(:), INTENT(INOUT)               :: counts

      INTEGER                                            :: n, s
      REAL(dp), DIMENSION(:), POINTER                    :: pop

      DO s = 1, SIZE(counts)
         CALL get_mo_set(mos(s), nmo=n, occupation_numbers=pop)
         IF (occupied) THEN
            DO WHILE (n > 1)
               IF (pop(n) > 0.0_dp) EXIT
               n = n - 1
            END DO
         END IF
         counts(s) = MAX(counts(s), n)
      END DO
   END SUBROUTINE count_bands

! **************************************************************************************************
!> \brief Convert the Quickstep Gaussian factors to a unit-normalized contraction of normalized primitives.
!> \param l Angular momentum of this shell
!> \param alpha Gaussian exponents
!> \param gcc Contraction coefficients including the primitive normalization
!> \param coeff Coefficients in QVF order
! **************************************************************************************************
   SUBROUTINE normalize_contraction(l, alpha, gcc, coeff)
      INTEGER, INTENT(IN)                                :: l
      REAL(dp), DIMENSION(:), INTENT(IN)                 :: alpha, gcc
      REAL(dp), DIMENSION(:), INTENT(OUT)                :: coeff

      INTEGER                                            :: p, q
      REAL(dp)                                           :: norm

      coeff = gcc/(2.0_dp**l*(2.0_dp/pi)**0.75_dp*alpha**(0.5_dp*l + 0.75_dp))
      norm = 0.0_dp
      DO p = 1, SIZE(alpha)
         DO q = 1, SIZE(alpha)
            norm = norm + coeff(p)*coeff(q)*(2*SQRT(alpha(p)*alpha(q))/(alpha(p) + alpha(q)))**(l + 1.5_dp)
         END DO
      END DO
      IF (norm <= 1.e-14_dp) CPABORT("Invalid QVF contraction")
      coeff = coeff/SQRT(norm)
   END SUBROUTINE normalize_contraction
END MODULE qs_qvf
