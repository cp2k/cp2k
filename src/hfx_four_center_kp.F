!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Four-center exchange on the ADMM real-space image matrices of a regular k mesh.
! **************************************************************************************************
MODULE hfx_four_center_kp
   USE admm_types,                      ONLY: get_admm_env
   USE ai_contraction,                  ONLY: decontraction
   USE ao_util,                         ONLY: exp_radius_very_extended
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              pbc_stable
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_block_p,&
                                              dbcsr_p_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE four_center_integral_interface,  ONLY: contract_image_derivatives,&
                                              evaluate_eri_screen,&
                                              four_center_integral_context_type,&
                                              four_center_work_bytes,&
                                              prepare_four_center_image
   USE four_center_integral_methods,    ONLY: accumulate_eri4_shell
   USE four_center_integral_preparation,ONLY: prepare_eri4_pair
   USE hfx_screening_methods,           ONLY: get_1D_idx
   USE hfx_types,                       ONLY: &
        hfx_basis_type, hfx_cache_bytes, hfx_create_neighbor_cells, hfx_kp_atom_image_type, &
        hfx_kp_neighbors_type, hfx_kp_primitive_pair_type, hfx_kp_shell_pair_type, hfx_type, &
        kp_eri_cache_type, kp_eri_page_type, kp_eri_record_type, kp_eri_row_type
   USE input_constants,                 ONLY: do_admm_basis_projection,&
                                              do_admm_exch_scaling_none,&
                                              do_admm_purify_none,&
                                              do_hfx_auto_shells,&
                                              do_potential_short,&
                                              do_potential_truncated,&
                                              hfx_library_is_libint
   USE input_section_types,             ONLY: section_vals_type
   USE kinds,                           ONLY: dp,&
                                              dp_size,&
                                              int_8,&
                                              int_size
   USE kpoint_types,                    ONLY: kpoint_type
   USE machine,                         ONLY: m_flush,&
                                              m_memory
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: nco,&
                                              ncoset
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_fb_hash_table_types,          ONLY: fb_hash_table_add,&
                                              fb_hash_table_create,&
                                              fb_hash_table_get,&
                                              fb_hash_table_has_data,&
                                              fb_hash_table_obj,&
                                              fb_hash_table_release
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE r12_fundamentals,                ONLY: r12_fundamentals_init
   USE virial_types,                    ONLY: virial_type

!$ USE omp_lib, ONLY: omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: four_center_exchange_kp
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_four_center_kp'

   ! Round conservative screening bounds outwards.
   REAL(dp), PARAMETER :: guard = 1.0_dp + 1.0E-12_dp

   ! Each thread keeps separate AC and BD blocks for the lifetime of a derivative traversal.
   INTEGER, PARAMETER :: max_density_slots = 32  ! per operand

   TYPE image_pairs_type
      INTEGER, ALLOCATABLE :: atoms(:, :), lattice(:, :), offset(:)
      REAL(dp), ALLOCATABLE :: displacement(:, :), density(:, :), pnorm(:, :)
      LOGICAL :: screen_initial = .FALSE.
   END TYPE image_pairs_type

   TYPE density_slot_type
      INTEGER :: key(3) = 0
      REAL(dp) :: pnorm(2) = 0.0_dp
   END TYPE density_slot_type

   TYPE pair_bound_type
      ! Coulomb norms at zero separation, and the decay exponent for each primitive pair.
      REAL(dp), ALLOCATABLE :: pgf(:, :, :, :, :)
      REAL(dp) :: largest = 0.0_dp, decay = HUGE(0.0_dp)
   END TYPE pair_bound_type

   TYPE force_screen_type
      LOGICAL :: virial = .FALSE.
      REAL(dp) :: pmax = 1.0_dp, max_ac = 0.0_dp, cutoff = 0.0_dp
      INTEGER(int_8) :: available = 0_int_8
   END TYPE force_screen_type

   TYPE exchange_block_type
      INTEGER :: pair = 0, mirror = 0
      TYPE(kp_eri_row_type), POINTER :: cache => NULL()
      INTEGER(int_8) :: primitive = 0_int_8, spherical = 0_int_8, incore = 0_int_8
      REAL(dp) :: energy = 0.0_dp
      TYPE(cp_2d_r_p_type) :: block(2) = cp_2d_r_p_type()
   END TYPE exchange_block_type

CONTAINS

! **************************************************************************************************
!> \brief Build K on the same image blocks used for the projected density.
!> \param qs_env Quickstep environment
!> \param x Per-thread HFX integral engines for the active HF section
!> \param rho Projected density image matrices by spin
!> \param ks Auxiliary KS image matrices
!> \param energy Exchange energy per primitive cell, including the HF fraction
!> \param correction_factor refresh bounds when the density exceeds this multiple of its initial value
!> \param hfx_section HF input section for cache statistics
!> \param calculate_forces accumulate the explicit exchange gradient and requested analytical stress
! **************************************************************************************************
   SUBROUTINE four_center_exchange_kp(qs_env, x, rho, ks, energy, correction_factor, hfx_section, calculate_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_type), TARGET                             :: x(:)
      TYPE(dbcsr_p_type), POINTER                        :: rho(:, :), ks(:, :)
      REAL(dp), INTENT(OUT)                              :: energy
      REAL(dp), INTENT(IN)                               :: correction_factor
      TYPE(section_vals_type), OPTIONAL, POINTER         :: hfx_section
      LOGICAL, INTENT(IN), OPTIONAL                      :: calculate_forces

      CHARACTER(LEN=*), PARAMETER :: routineN = 'four_center_exchange_kp'

      INTEGER                                            :: density_slots, extent(3), first, &
                                                            force_handle, handle, i, ik, ip, &
                                                            ithread, iw, mesh(3), natom, nc, &
                                                            npair, shells
      INTEGER(int_8)                                     :: bytes_left, maxco, mem_before, &
                                                            npair_images, slot_bytes
      INTEGER, ALLOCATABLE                               :: atom_of_kind(:), kind_of(:)
      LOGICAL :: build_cache, cell_changed, derivatives, first_build, geometry_changed, &
         has_density, need_index, print_info, use_virial
      REAL(dp)                                           :: eps, shift(3)
      REAL(dp), ALLOCATABLE                              :: gradient(:, :, :)
      TYPE(atomic_kind_type), POINTER                    :: kinds(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft
      TYPE(exchange_block_type), ALLOCATABLE             :: outputs(:)
      TYPE(fb_hash_table_obj)                            :: density_index
      TYPE(force_screen_type)                            :: screen
      TYPE(hfx_kp_neighbors_type), ALLOCATABLE           :: neighbors(:)
      TYPE(hfx_type), POINTER                            :: hfx
      REAL(dp)                                           :: strain(3, 3, SIZE(x))
      TYPE(image_pairs_type)                             :: pairs
      TYPE(kpoint_type), POINTER                         :: kp
      TYPE(mp_para_env_type), POINTER                    :: para
      TYPE(neighbor_list_set_p_type), POINTER            :: sab(:)
      TYPE(particle_type), POINTER                       :: particle(:)
      TYPE(qs_force_type), POINTER                       :: force(:)
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)
      derivatives = .FALSE.
      IF (PRESENT(calculate_forces)) derivatives = calculate_forces
      hfx => x(1)
      CALL get_qs_env(qs_env, kpoints=kp, cell=cell, particle_set=particle, atomic_kind_set=kinds, &
                      dft_control=dft, para_env=para, s_mstruct_changed=geometry_changed)
      IF (dft%roks .OR. SIZE(rho, 1) < 1 .OR. SIZE(rho, 1) > 2) THEN
         CPABORT("Four-center HFX with k-points requires RKS or UKS")
      END IF
      IF (.NOT. dft%do_admm_mo) THEN
         CPABORT("Four-center HFX with k-points requires MO-based ADMM")
      END IF
      ASSOCIATE (admm => dft%admm_control)
         IF (admm%method /= do_admm_basis_projection .OR. admm%purification_method /= do_admm_purify_none .OR. &
             admm%charge_constrain .OR. admm%scaling_model /= do_admm_exch_scaling_none) THEN
            CPABORT("HFX k-points require unscaled BASIS_PROJECTION with purification NONE")
         END IF
      END ASSOCIATE
      IF (hfx%general_parameter%hfx_library /= hfx_library_is_libint) THEN
         CPABORT("Four-center HFX with k-points requires Libint")
      END IF
      IF (ALL(hfx%potential_parameter%potential_type /= [do_potential_short, do_potential_truncated])) THEN
         CPABORT("Four-center HFX with k-points requires SHORTRANGE or TRUNCATED exchange")
      END IF
      IF (COUNT(cell%perd /= 0) < 2 .OR. hfx%periodic_parameter%mode /= do_hfx_auto_shells) THEN
         CPABORT("Four-center HFX k-points require 2D or 3D PBC and automatic image shells")
      END IF
      mesh = kp%nkp_grid
      IF (kp%kp_scheme == "GAMMA") mesh = 1
      IF (kp%kp_scheme == "GENERAL" .OR. ANY(mesh < 1)) THEN
         CPABORT("Four-center HFX with k-points requires a regular mesh")
      END IF
      IF (ANY(cell%perd == 0 .AND. (mesh /= 1 .OR. ABS(kp%kp_shift - ANINT(kp%kp_shift)) > 1.0E-12_dp))) THEN
         CPABORT("Four-center HFX requires one unshifted k-point along the vacuum axis")
      END IF
      ! The k-to-real density transform includes the weights of symmetry partners.
      ! Real image densities require a mesh closed under k -> -k, including half-grid shifts.
      shift = 2.0_dp*mesh*kp%kp_shift
      IF (ANY(ABS(shift - ANINT(shift)) > 1.0E-12_dp)) THEN
         CPABORT("Four-center HFX requires a k-point mesh closed under time reversal")
      END IF
      DO ik = 1, kp%nkp
         IF (kp%use_real_wfn .AND. ANY(ABS(2*kp%xkp(:, ik) - NINT(2*kp%xkp(:, ik))) > 1.0E-10_dp)) THEN
            CPABORT("Four-center HFX at this k-point requires WAVEFUNCTIONS COMPLEX")
         END IF
      END DO

      ! hfx_create already built the periodic images for the initial cell.
      cell_changed = ANY(cell%hmat /= hfx%neighbor_cell_hmat)
      IF (cell_changed) THEN
         shells = hfx%periodic_parameter%mode
         hfx%periodic_parameter%number_of_shells = shells
         CALL hfx_create_neighbor_cells(hfx, shells, cell, 1, mesh)
      END IF
      IF (geometry_changed .OR. cell_changed) THEN
         IF (ALLOCATED(hfx%kp_neighbors)) DEALLOCATE (hfx%kp_neighbors)
         IF (ALLOCATED(hfx%kp_eri)) DEALLOCATE (hfx%kp_eri)
      END IF
      first_build = .NOT. ALLOCATED(hfx%kp_neighbors)
      print_info = .FALSE.
      IF (first_build .AND. PRESENT(hfx_section)) THEN
         logger => cp_get_default_logger()
         print_info = BTEST(cp_print_key_should_output(logger%iter_info, hfx_section, "HF_INFO"), cp_p_file)
         IF (print_info) CALL m_memory(mem_before)
      END IF
      CALL get_admm_env(qs_env%admm_env, sab_aux_fit=sab)
      CALL get_atomic_kind_set(kinds, kind_of=kind_of)
      CALL collect_image_pairs(para, sab, kp, rho, ks, pairs, outputs)
      eps = hfx%screening_parameter%eps_schwarz
      IF (eps <= 0.0_dp .OR. eps >= 1.0_dp) THEN
         CPABORT("Four-center HFX with k-points requires 0 < EPS_SCHWARZ < 1")
      END IF
      CALL r12_fundamentals_init(4*hfx%basis_info%max_am + MERGE(1, 0, derivatives), hfx%potential_parameter, para)
      natom = SIZE(particle)
      npair = SIZE(pairs%offset)
      IF (npair == 0) THEN
         IF (ALLOCATED(hfx%kp_eri)) DEALLOCATE (hfx%kp_eri)
         energy = 0.0_dp
         CALL timestop(handle)
         RETURN
      END IF
      extent = MAXVAL(ABS(pairs%lattice), DIM=2)
      pairs%screen_initial = hfx%screening_parameter%do_initial_p_screening
      IF (pairs%screen_initial .AND. (first_build .OR. correction_factor > 0.0_dp)) THEN
         CALL update_initial_bounds(hfx, pairs, kind_of, first_build, correction_factor)
      END IF
      IF (first_build) ALLOCATE (hfx%kp_neighbors(natom))
      IF (.NOT. ALLOCATED(hfx%kp_neighbors(1)%image)) THEN
         CALL build_pair_images(x, cell, particle, kp%symmetry, kind_of, eps, neighbors)
         CALL MOVE_ALLOC(neighbors, hfx%kp_neighbors)
      END IF
      IF (print_info) THEN
         CALL para%max(mem_before)
         iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", extension=".scfLog")
         IF (iw > 0) THEN
            ! Geometry is replicated. Count each directed pair image with surviving shells once.
            npair_images = 0_int_8
            DO i = 1, SIZE(hfx%kp_neighbors)
               npair_images = npair_images + COUNT(hfx%kp_neighbors(i)%image%nshell > 0, KIND=int_8)
            END DO
            WRITE (iw, '(/,T3,A,T60,I21)') "HFX_MEM_INFO| Est. max. program size before HFX [MiB]:", mem_before/1024**2
            WRITE (iw, '(T3,A,T60,I21)') "HFX_MEM_INFO| HFX memory limit per MPI rank [MiB]:", hfx%memory_parameter%max_memory
            WRITE (iw, '(T3,A,T60,I21)') "HFX_MEM_INFO| Number of periodic image cells (bra):", SIZE(hfx%neighbor_cells)
            WRITE (iw, '(T3,A,T60,I21)') "HFX_MEM_INFO| Number of density matrix images:", SIZE(rho, 2)
            WRITE (iw, '(T3,A,T60,I21)') "HFX_MEM_INFO| Number of retained atom-pair images:", npair_images
            CALL m_flush(iw)
         END IF
      END IF
      CALL find_transpose_blocks(outputs, pairs, hfx%kp_neighbors, extent)
      CALL prepare_eri_cache(hfx, pairs, outputs, SIZE(x), build_cache)
      bytes_left = 0_int_8
      need_index = .TRUE.
      IF (ALLOCATED(hfx%kp_eri)) THEN
         bytes_left = hfx%kp_eri%bytes_left
         need_index = derivatives .OR. build_cache .OR. ANY(hfx%kp_eri%row%resume(1) /= 0)
      END IF
      IF (need_index) THEN
         CALL fb_hash_table_create(density_index, 2*npair)
         DO ip = 1, npair
            ASSOCIATE (atoms => pairs%atoms(:, ip))
               nc = hfx%basis_parameter(kind_of(atoms(1)))%nsgf_total*hfx%basis_parameter(kind_of(atoms(2)))%nsgf_total
               first = pairs%offset(ip)
               ! The cache covers structural pairs, including those with zero density on this step.
               has_density = ANY(pairs%density(first:first + nc - 1, :) /= 0.0_dp)
               IF (build_cache .OR. has_density) THEN
                  CALL fb_hash_table_add(density_index, image_key(atoms(1), atoms(2), pairs%lattice(:, ip), extent, natom), &
                                         MERGE(ip, -ip, has_density))
               END IF
            END ASSOCIATE
         END DO
      END IF
!$OMP PARALLEL DEFAULT(NONE) PRIVATE(ithread) &
!$OMP   SHARED(x, hfx, density_index, extent, pairs, outputs, kind_of, build_cache, bytes_left, print_info)
      ithread = 1
!$    ithread = omp_get_thread_num() + 1
      CALL contract_image_pairs(hfx, x(ithread)%eri4_context, hfx%kp_neighbors, density_index, extent, kind_of, &
                                pairs, outputs, build_cache, bytes_left, print_info, hfx%potential_parameter%cutoff_radius, &
                                density_slots=0)
!$OMP END PARALLEL
      IF (ALLOCATED(hfx%kp_eri)) hfx%kp_eri%bytes_left = bytes_left
      IF (print_info) THEN
         CALL print_eri_cache_stats(iw, para, hfx%kp_eri, outputs)
         CALL cp_print_key_finished_output(iw, logger, hfx_section, "HF_INFO")
      END IF
      IF (derivatives) THEN
         CALL timeset("four_center_derivatives_kp", force_handle)
         CALL get_qs_env(qs_env, force=force, virial=virial)
         CALL get_atomic_kind_set(kinds, atom_of_kind=atom_of_kind)
         use_virial = virial%pv_availability .AND. .NOT. virial%pv_numer
         ! A later scalar traversal reconstructs the same geometry and cache cursor order.
         IF (ALLOCATED(hfx%kp_eri)) screen%available = neighbor_bytes(hfx%kp_neighbors) + hfx%kp_eri%bytes_left
         DO i = 1, SIZE(outputs)
            NULLIFY (outputs(i)%cache)
         END DO
         DO i = 1, natom
            DEALLOCATE (hfx%kp_neighbors(i)%image)
         END DO
         screen%virial = use_virial
         screen%max_ac = MAXVAL(NORM2(pairs%displacement, DIM=1))
         IF (hfx%screening_parameter%do_p_screening_forces) THEN
            ALLOCATE (pairs%pnorm(SIZE(rho, 1), npair))
            DO ip = 1, npair
               first = pairs%offset(ip)
               nc = PRODUCT(hfx%basis_parameter(kind_of(pairs%atoms(:, ip)))%nsgf_total)
               pairs%pnorm(:, ip) = SUM(ABS(pairs%density(first:first + nc - 1, :)), DIM=1)
            END DO
            ! Cauchy-Schwarz in spin space bounds every AC,BD density product.
            screen%pmax = MAX(1.0_dp, MAXVAL(SUM(pairs%pnorm**2, DIM=1)))
         END IF
         eps = hfx%screening_parameter%eps_schwarz_forces
         CALL build_pair_images(x, cell, particle, kp%symmetry, kind_of, eps, neighbors, screen)
         ! One block for each operand is already part of the derivative workspace.
         ! Use only memory left after the derivative geometry and any resident scalar ERIs.
         density_slots = 1
         IF (hfx%memory_parameter%max_memory > 0 .AND. SIZE(outputs) > 0) THEN
            bytes_left = hfx_cache_bytes(hfx%memory_parameter, kp_workspace_bytes(hfx, pairs, outputs, SIZE(x), neighbors))
            IF (ALLOCATED(hfx%kp_eri)) bytes_left = bytes_left - (hfx%kp_eri%budget - hfx%kp_eri%bytes_left)
            maxco = MAXVAL([(SIZE(hfx%basis_parameter(i)%sphi, 1), i=1, SIZE(hfx%basis_parameter))])
            slot_bytes = SIZE(rho, 1)*maxco**2*dp_size + STORAGE_SIZE(density_slot_type())/8
            density_slots = 1 + INT(MIN(max_density_slots - 1_int_8, MAX(0_int_8, bytes_left)/(2_int_8*SIZE(x))/slot_bytes))
         END IF
         ALLOCATE (gradient(3, natom, SIZE(x)))
         gradient = 0.0_dp
         strain = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) PRIVATE(ithread) SHARED(gradient, strain, density_slots) &
!$OMP   SHARED(x, hfx, density_index, extent, kind_of, pairs, outputs, bytes_left, use_virial, neighbors, screen)
         ithread = 1
!$       ithread = omp_get_thread_num() + 1
         CALL contract_image_pairs(hfx, x(ithread)%eri4_context, neighbors, density_index, extent, kind_of, &
                                   pairs, outputs, .FALSE., bytes_left, .FALSE., screen%cutoff, density_slots, &
                                   gradient(:, :, ithread), strain(:, :, ithread), use_virial)
!$OMP END PARALLEL
         DO i = 1, natom
            ASSOCIATE (g => force(kind_of(i))%fock_4c(:, atom_of_kind(i)))
               g = g + SUM(gradient(:, i, :), DIM=2)
            END ASSOCIATE
         END DO
         IF (use_virial) virial%pv_fock_4c = virial%pv_fock_4c + SUM(strain, DIM=3)
         CALL timestop(force_handle)
      END IF
      CALL fb_hash_table_release(density_index)
      energy = SUM(outputs%energy)
      CALL para%sum(energy)
      CALL timestop(handle)
   END SUBROUTINE four_center_exchange_kp

! **************************************************************************************************
!> \brief Replicate the directed density blocks. Each rank builds only its local KS blocks.
!> \param para MPI environment of the real-space matrices
!> \param sab auxiliary atom-pair neighbor list
!> \param kp k-point environment with the cell-to-matrix mapping
!> \param rho projected density image matrices
!> \param ks exchange image matrices
!> \param pairs directed blocks in physical atom order, shared by all ranks
!> \param outputs locally owned targets and their index in pairs
! **************************************************************************************************
   SUBROUTINE collect_image_pairs(para, sab, kp, rho, ks, pairs, outputs)
      TYPE(mp_para_env_type), POINTER                    :: para
      TYPE(neighbor_list_set_p_type), POINTER            :: sab(:)
      TYPE(kpoint_type), POINTER                         :: kp
      TYPE(dbcsr_p_type), POINTER                        :: rho(:, :), ks(:, :)
      TYPE(image_pairs_type), INTENT(OUT)                :: pairs
      TYPE(exchange_block_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: outputs(:)

      INTEGER                                            :: a, c, cell(3), icol, img, ip, irow, &
                                                            ispin, local, m, n, nb, offset, pass
      LOGICAL                                            :: found
      REAL(dp)                                           :: rac(3)
      REAL(dp), POINTER                                  :: dst(:, :)
      TYPE(cp_2d_r_p_type)                               :: src(SIZE(rho, 1))
      LOGICAL                                            :: has_density(SIZE(rho, 1))
      INTEGER                                            :: counts(2, 0:para%num_pe - 1)
      TYPE(neighbor_list_iterator_p_type), POINTER       :: it(:)

      counts = 0
      DO pass = 1, 2
         local = 0
         CALL neighbor_list_iterator_create(it, sab)
         DO WHILE (neighbor_list_iterate(it) == 0)
            CALL get_iterator_info(it, iatom=a, jatom=c, cell=cell, r=rac)
            img = kp%cell_to_index(cell(1), cell(2), cell(3))
            CPASSERT(img >= 1 .AND. img <= SIZE(ks, 2))
            irow = MIN(a, c)
            icol = MAX(a, c)
            local = local + 1
            IF (pass == 1) THEN
               CALL dbcsr_get_block_p(ks(1, img)%matrix, irow, icol, dst, found)
               CPASSERT(found)
               nb = SIZE(dst)
               m = MERGE(1, 2, a == c)
               counts(:, para%mepos) = counts(:, para%mepos) + [m, m*nb]
               CYCLE
            END IF
            outputs(local)%pair = ip + 1
            DO ispin = 1, SIZE(rho, 1)
               CALL dbcsr_get_block_p(ks(ispin, img)%matrix, irow, icol, outputs(local)%block(ispin)%array, found)
               CPASSERT(found)
               CALL dbcsr_get_block_p(rho(ispin, img)%matrix, irow, icol, src(ispin)%array, has_density(ispin))
            END DO
            nb = SIZE(outputs(local)%block(1)%array)
            DO m = 1, MERGE(1, 2, a == c)
               ip = ip + 1
               pairs%offset(ip) = offset + 1
               IF (m == 1) THEN
                  pairs%atoms(:, ip) = [a, c]
                  pairs%displacement(:, ip) = rac
                  pairs%lattice(:, ip) = cell
               ELSE
                  pairs%atoms(:, ip) = [c, a]
                  pairs%displacement(:, ip) = -rac
                  pairs%lattice(:, ip) = -cell
               END IF
               DO ispin = 1, SIZE(rho, 1)
                  IF (.NOT. has_density(ispin)) CYCLE
                  IF (pairs%atoms(1, ip) <= pairs%atoms(2, ip)) THEN
                     pairs%density(offset + 1:offset + nb, ispin) = RESHAPE(src(ispin)%array, [nb])
                  ELSE
                     pairs%density(offset + 1:offset + nb, ispin) = RESHAPE(TRANSPOSE(src(ispin)%array), [nb])
                  END IF
               END DO
               offset = offset + nb
            END DO
         END DO
         CALL neighbor_list_iterator_release(it)
         IF (pass == 1) THEN
            CALL para%sum(counts)
            n = SUM(counts(1, :))
            ALLOCATE (pairs%atoms(2, n), pairs%lattice(3, n), pairs%offset(n), pairs%displacement(3, n), &
                      pairs%density(SUM(counts(2, :)), SIZE(rho, 1)))
            ALLOCATE (outputs(local))
            pairs%atoms = 0
            pairs%lattice = 0
            pairs%offset = 0
            pairs%displacement = 0.0_dp
            pairs%density = 0.0_dp
            ip = SUM(counts(1, :para%mepos - 1))
            offset = SUM(counts(2, :para%mepos - 1))
         END IF
      END DO
      CALL para%sum(pairs%atoms)
      CALL para%sum(pairs%lattice)
      CALL para%sum(pairs%offset)
      CALL para%sum(pairs%displacement)
      CALL para%sum(pairs%density)
   END SUBROUTINE collect_image_pairs

! **************************************************************************************************
!> \brief Initial density bound shared by conjugate shell blocks and all their physical images.
!> \param hfx exchange environment
!> \param kind_of atomic kind indices
!> \param a first atom
!> \param b second atom
!> \param ia shell set on a
!> \param ib shell set on b
!> \return entry in the existing HFX shell-pair screening table
! **************************************************************************************************
   FUNCTION initial_bound(hfx, kind_of, a, b, ia, ib) RESULT(bound)
      TYPE(hfx_type), INTENT(IN)                         :: hfx
      INTEGER, INTENT(IN)                                :: kind_of(:), a, b, ia, ib
      REAL(dp), POINTER                                  :: bound

      INTEGER                                            :: i, j, ka, kb, kpair

      ka = kind_of(a)
      kb = kind_of(b)
      kpair = INT(get_1D_idx(ka, kb, SIZE(hfx%basis_parameter, KIND=int_8)))
      i = hfx%map_atom_to_kind_atom(a)
      j = hfx%map_atom_to_kind_atom(b)
      IF (ka < kb .OR. (ka == kb .AND. a < b) .OR. (a == b .AND. ia <= ib)) THEN
         bound => hfx%initial_p(kpair)%p_kind(ia, ib, i, j)
      ELSE
         bound => hfx%initial_p(kpair)%p_kind(ib, ia, j, i)
      END IF
   END FUNCTION initial_bound

! **************************************************************************************************
!> \brief Freeze spin and image maxima at the first scalar build of each geometry.
!> \param hfx exchange environment and geometry cache
!> \param pairs replicated real-space density
!> \param kind_of atomic kind indices
!> \param first_build capture a new reference density
!> \param correction_factor allow a shell pair to return to ordinary Schwarz screening when it grows
! **************************************************************************************************
   SUBROUTINE update_initial_bounds(hfx, pairs, kind_of, first_build, correction_factor)
      TYPE(hfx_type), INTENT(INOUT)                      :: hfx
      TYPE(image_pairs_type), INTENT(IN)                 :: pairs
      INTEGER, INTENT(IN)                                :: kind_of(:)
      LOGICAL, INTENT(IN)                                :: first_build
      REAL(dp), INTENT(IN)                               :: correction_factor

      INTEGER                                            :: a, b, col, first, ia, ib, ip, j, na, nb, &
                                                            spin
      LOGICAL                                            :: changed, empty_guess
      REAL(dp)                                           :: norm
      REAL(dp), POINTER                                  :: bound

      IF (first_build) THEN
         ! A missing projected guess cannot provide bounds for subsequent SCF steps.
         empty_guess = ALL(pairs%density == 0.0_dp)
         DO j = 1, SIZE(hfx%initial_p)
            hfx%initial_p(j)%p_kind = MERGE(1.0_dp, 0.0_dp, empty_guess)
         END DO
         IF (empty_guess) RETURN
      END IF
      changed = .FALSE.
      DO ip = 1, SIZE(pairs%offset)
         a = pairs%atoms(1, ip)
         b = pairs%atoms(2, ip)
         ASSOCIATE (ba => hfx%basis_parameter(kind_of(a)), bb => hfx%basis_parameter(kind_of(b)))
            DO ib = 1, bb%nset
               nb = bb%nsgf(ib)
               DO ia = 1, ba%nset
                  bound => initial_bound(hfx, kind_of, a, b, ia, ib)
                  IF (bound >= 1.0_dp) CYCLE
                  na = ba%nsgf(ia)
                  norm = 0.0_dp
                  DO spin = 1, SIZE(pairs%density, 2)
                     DO col = bb%first_sgf(1, ib), bb%first_sgf(1, ib) + nb - 1
                        first = pairs%offset(ip) + ba%first_sgf(1, ia) - 1 + (col - 1)*ba%nsgf_total
                        norm = MAX(norm, MAXVAL(ABS(pairs%density(first:first + na - 1, spin))))
                     END DO
                  END DO
                  ! Bound the sum over all density elements contracted into one exchange entry.
                  norm = norm*REAL(na, dp)*REAL(nb, dp)
                  IF (first_build) THEN
                     bound = MAX(bound, MIN(1.0_dp, norm))
                  ELSE IF (norm > correction_factor*bound) THEN
                     bound = 1.0_dp
                     changed = .TRUE.
                  END IF
               END DO
            END DO
         END ASSOCIATE
      END DO
      IF (changed .AND. ALLOCATED(hfx%kp_eri)) DEALLOCATE (hfx%kp_eri)
   END SUBROUTINE update_initial_bounds

! **************************************************************************************************
!> \brief Key for a directed atom pair and its physical image in the density neighbor list.
!> \param a ordered atom indices
!> \param b ordered atom indices
!> \param lattice relative cell in the neighbor-list gauge
!> \param extent largest absolute cell index in each direction
!> \param natom number of atoms
!> \return packed atom and cell index
! **************************************************************************************************
   PURE FUNCTION image_key(a, b, lattice, extent, natom) RESULT(key)
      INTEGER, INTENT(IN)                                :: a, b, lattice(3), extent(3), natom
      INTEGER(int_8)                                     :: key

      key = INT(a - 1, int_8)*natom + b - 1
      key = key*(2*extent(3) + 1) + lattice(3) + extent(3)
      key = key*(2*extent(2) + 1) + lattice(2) + extent(2)
      key = key*(2*extent(1) + 1) + lattice(1) + extent(1)
   END FUNCTION image_key

! **************************************************************************************************
!> \brief Bound a Cartesian Gaussian and its first derivatives by Gaussians of half the exponent.
!> \param zeta primitive exponent
!> \param shift distance between the polynomial and Gaussian centers
!> \param lmin lowest angular momentum
!> \param lmax highest angular momentum
!> \return scalar and first-derivative prefactors
! **************************************************************************************************
   PURE FUNCTION gaussian_bounds(zeta, shift, lmin, lmax) RESULT(bound)
      REAL(dp), INTENT(IN)                               :: zeta, shift
      INTEGER, INTENT(IN)                                :: lmin, lmax
      REAL(dp)                                           :: bound(2)

      INTEGER                                            :: l
      REAL(dp)                                           :: c(-1:lmax + 1)

      ! Expand (r+shift)**l and bound r**j exp(-zeta*r**2/2) by (l/(e*zeta))**(j/2) for j<=l.
      c(-1:0) = [0.0_dp, 1.0_dp]
      DO l = 1, lmax + 1
         c(l) = (shift + SQRT(l/(EXP(1.0_dp)*zeta)))**l
      END DO
      bound(1) = MAXVAL(c(lmin:lmax))
      bound(2) = MAXVAL([(l*c(l - 1) + 2.0_dp*zeta*c(l + 1), l=lmin, lmax)])
   END FUNCTION gaussian_bounds

! **************************************************************************************************
!> \brief Precompute distance-independent Coulomb envelopes for a pair of atomic kinds.
!> \param ba first basis
!> \param bb second basis
!> \param forces include the derivative on either center
!> \param bound pair envelopes and weakest decay
! **************************************************************************************************
   SUBROUTINE pair_envelopes(ba, bb, forces, bound)
      TYPE(hfx_basis_type), INTENT(IN)                   :: ba, bb
      LOGICAL, INTENT(IN)                                :: forces
      TYPE(pair_bound_type), INTENT(OUT)                 :: bound

      INTEGER                                            :: i, ip, j, jp
      REAL(dp)                                           :: a(2), b(2), p, prefactor, za, zb

      ALLOCATE (bound%pgf(4, MAXVAL(ba%npgf), MAXVAL(bb%npgf), ba%nset, bb%nset))
      DO i = 1, ba%nset
         DO j = 1, bb%nset
            DO ip = 1, ba%npgf(i)
               za = ba%zet(ip, i)
               a = gaussian_bounds(za, 0.0_dp, ba%lmin(i), ba%lmax(i))
               DO jp = 1, bb%npgf(j)
                  zb = bb%zet(jp, j)
                  b = gaussian_bounds(zb, 0.0_dp, bb%lmin(j), bb%lmax(j))
                  p = 0.5_dp*(za + zb)
                  ! Square root of the Coulomb self integral of exp(-p*r**2). Both kernels
                  ! are positive semidefinite and pointwise bounded by 1/r.
                  prefactor = SQRT(2.0_dp*pi**2.5_dp/(p**2*SQRT(2.0_dp*p)))*ba%max_contraction(i)*bb%max_contraction(j)
                  ASSOCIATE (g => bound%pgf(:, ip, jp, i, j))
                     g(1) = prefactor*a(1)*b(1)
                     g(2) = MERGE(prefactor*MAX(a(1)*b(2), a(2)*b(1)), 0.0_dp, forces)
                     g(3) = 0.5_dp*za*zb/(za + zb)
                     g(4) = prefactor
                     bound%largest = MAX(bound%largest, g(1), g(2))
                     bound%decay = MIN(bound%decay, g(3))
                  END ASSOCIATE
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE pair_envelopes

! **************************************************************************************************
!> \brief Enumerate pair images using Gaussian envelopes on the actual displacement.
!> \param x per-thread integral engines and rank-local screening data
!> \param cell primitive cell
!> \param particle atomic positions
!> \param stable_images use the same half-cell convention as the ADMM neighbor lists
!> \param kind_of atomic kinds
!> \param eps screening threshold of this traversal
!> \param neighbors surviving pair images
!> \param screen density, stress and workspace bounds, and resulting derivative screening range
! **************************************************************************************************
   SUBROUTINE build_pair_images(x, cell, particle, stable_images, kind_of, eps, neighbors, screen)
      TYPE(hfx_type), INTENT(INOUT), TARGET              :: x(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), INTENT(IN)                    :: particle(:)
      LOGICAL, INTENT(IN)                                :: stable_images
      INTEGER, INTENT(IN)                                :: kind_of(:)
      REAL(dp), INTENT(IN)                               :: eps
      TYPE(hfx_kp_neighbors_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: neighbors(:)
      TYPE(force_screen_type), INTENT(INOUT), OPTIONAL, &
         TARGET                                          :: screen

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_pair_images'

      INTEGER                                            :: a, b, gauge(3), handle, hi(3), i, &
                                                            ithread, ix, iy, iz, ka, kb, lim(3), &
                                                            lo(3), n, pass, t(3)
      INTEGER(int_8), POINTER                            :: available
      LOGICAL                                            :: forces
      LOGICAL, ALLOCATABLE                               :: bra(:, :, :)
      REAL(dp)                                           :: base(3), d(3), decay, length2, log_eps, &
                                                            log_max, origin(3), product_eps, &
                                                            radius, reciprocal(3), width(3)
      REAL(dp), ALLOCATABLE                              :: pos(:, :)
      TYPE(hfx_type), POINTER                            :: hfx
      TYPE(pair_bound_type), ALLOCATABLE                 :: bounds(:, :)

      CALL timeset(routineN, handle)
      hfx => x(1)
      forces = PRESENT(screen)
      product_eps = 0.0_dp
      IF (hfx%explicit_sr_cutoff) THEN
         ! A manual erfc range defines one spatial domain for the energy and its derivatives.
         product_eps = MAX(TINY(0.0_dp), MIN(hfx%screening_parameter%eps_schwarz, hfx%screening_parameter%eps_schwarz_forces))
      ELSE IF (.NOT. forces .AND. hfx%potential_parameter%potential_type == do_potential_short) THEN
         product_eps = eps
      END IF
      ! Only a derivative build alongside a live ERI cache needs synchronized reservations.
      NULLIFY (available)
      IF (forces .AND. ALLOCATED(hfx%kp_eri)) available => screen%available
      n = SIZE(hfx%basis_parameter)
      ALLOCATE (bounds(n, n))
      DO ka = 1, n
         DO kb = 1, n
            CALL pair_envelopes(hfx%basis_parameter(ka), hfx%basis_parameter(kb), forces, bounds(ka, kb))
         END DO
      END DO
      log_max = LOG(MAX(TINY(0.0_dp), MAXVAL(bounds%largest)))
      log_eps = LOG(MAX(TINY(0.0_dp), eps)) - LOG(guard)
      IF (forces) THEN
         log_eps = log_eps - LOG(screen%pmax)
         IF (screen%virial) THEN
            ! For r=max(|AB|,|CD|), the sum of the B,C,D lever arms is <= 2*r+2*|AC|.
            ! Absorb r into half of the weakest Gaussian decay before bounding the image domain.
            decay = MINVAL(bounds%decay)
            radius = SQRT(2.0_dp*MAX(0.0_dp, 2*log_max - log_eps + LOG(1 + 2*screen%max_ac + 2/SQRT(decay)))/decay)
            log_eps = log_eps - LOG(MAX(1.0_dp, 2*(radius + screen%max_ac)))
         END IF
         screen%cutoff = hfx%potential_parameter%cutoff_radius
         IF (hfx%potential_parameter%potential_type == do_potential_short .AND. .NOT. hfx%explicit_sr_cutoff) THEN
            ! Extend the automatic erfc range for the active force or stress tolerance.
            radius = SQRT(MAX(0.0_dp, LOG(2.0_dp) + 2*log_max - log_eps))/hfx%potential_parameter%omega
            screen%cutoff = MAX(screen%cutoff, radius)
         END IF
      END IF
      IF (.NOT. forces .OR. hfx%explicit_sr_cutoff) THEN
         lim = 0
         DO i = 1, SIZE(hfx%neighbor_cells)
            lim = MAX(lim, ABS(NINT(hfx%neighbor_cells(i)%cell)))
         END DO
         ALLOCATE (bra(-lim(1):lim(1), -lim(2):lim(2), -lim(3):lim(3)))
         bra = .FALSE.
         DO i = 1, SIZE(hfx%neighbor_cells)
            t = NINT(hfx%neighbor_cells(i)%cell)
            bra(t(1), t(2), t(3)) = .TRUE.
         END DO
      END IF
      reciprocal = NORM2(cell%h_inv, DIM=2)
      ALLOCATE (pos(3, SIZE(particle)), neighbors(SIZE(particle)))
      DO a = 1, SIZE(particle)
         IF (stable_images) THEN
            pos(:, a) = pbc_stable(particle(a)%r, cell)
         ELSE
            pos(:, a) = pbc(particle(a)%r, cell)
         END IF
      END DO
!$OMP PARALLEL DEFAULT(NONE) SHARED(x, hfx, cell, particle, kind_of, pos, bounds, reciprocal, log_max, log_eps, &
!$OMP   neighbors, bra, lim, product_eps, available) PRIVATE(ithread, i, A, b, ka, kb, pass, n, base, gauge, radius, &
!$OMP   origin, width, lo, hi, iz, iy, ix, t, d, length2)
!$OMP DO
      DO a = 1, SIZE(particle)
         ka = kind_of(a)
         DO pass = 1, 2
            n = 0
            DO b = 1, SIZE(particle)
               kb = kind_of(b)
               base = pbc(particle(b)%r - particle(a)%r, cell)
               gauge = NINT(MATMUL(cell%h_inv, base - (pos(:, b) - pos(:, a))))
               IF (bounds(ka, kb)%largest == 0.0_dp) CYCLE
               radius = SQRT(MAX(0.0_dp, LOG(bounds(ka, kb)%largest) + log_max - log_eps)/bounds(ka, kb)%decay)
               origin = -MATMUL(cell%h_inv, base)
               width = reciprocal*radius
               ! Restrict both AB and CD translations, including the extended derivative search.
               lo = FLOOR(origin - width)*cell%perd
               hi = CEILING(origin + width)*cell%perd
               DO iz = lo(3), hi(3)
                  DO iy = lo(2), hi(2)
                     DO ix = lo(1), hi(1)
                        t = [ix, iy, iz]
                        d = base + MATMUL(cell%hmat, REAL(t, dp))
                        length2 = DOT_PRODUCT(d, d)
                        IF (length2 > guard*radius**2) CYCLE
                        n = n + 1
                        IF (pass == 1) CYCLE
                        neighbors(a)%image(n)%atom = b
                        neighbors(a)%image(n)%lattice = t + gauge
                        neighbors(a)%image(n)%center = 0.5_dp*d
                        neighbors(a)%image(n)%bra = .NOT. ALLOCATED(bra)
                        IF (ALLOCATED(bra)) THEN
                           IF (ALL(ABS(t) <= lim)) neighbors(a)%image(n)%bra = bra(ix, iy, iz)
                        END IF
                     END DO
                  END DO
               END DO
            END DO
            IF (pass == 1) THEN
               CALL reserve_pair_bytes(hfx%kp_eri, available, INT(n, int_8)*(STORAGE_SIZE(hfx_kp_atom_image_type())/8))
               ALLOCATE (neighbors(a)%image(n))
            END IF
         END DO
      END DO
!$OMP END DO
      ! Screen independent images even when the primitive cell contains only one atom.
      ithread = 1
!$    ithread = omp_get_thread_num() + 1
      DO a = 1, SIZE(neighbors)
         ka = kind_of(a)
!$OMP DO SCHEDULE(DYNAMIC)
         DO i = 1, SIZE(neighbors(a)%image)
            kb = kind_of(neighbors(a)%image(i)%atom)
            CALL build_shell_pairs(hfx, x(ithread)%eri4_context, ka, kb, bounds(ka, kb), log_max - log_eps, &
                                   product_eps, available, neighbors(a)%image(i))
         END DO
!$OMP END DO NOWAIT
      END DO
!$OMP END PARALLEL
      CALL timestop(handle)
   END SUBROUTINE build_pair_images

! **************************************************************************************************
!> \brief Cache screened Gaussian pairs and enclosing product-center spheres.
!> \param hfx shared basis, interaction potential and scalar cache
!> \param context thread-local integral engine
!> \param ka kind of the first atom
!> \param kb kind of the second atom
!> \param bound Gaussian envelopes for this kind pair
!> \param log_ratio logarithm of the largest possible partner norm divided by the threshold
!> \param product_eps positive threshold for the short-range Gaussian product extent, zero for the Coulomb envelope
!> \param available remaining space alongside a scalar ERI cache
!> \param pair image to populate
! **************************************************************************************************
   SUBROUTINE build_shell_pairs(hfx, context, ka, kb, bound, log_ratio, product_eps, available, pair)
      TYPE(hfx_type), INTENT(INOUT)                      :: hfx
      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      INTEGER, INTENT(IN)                                :: ka, kb
      TYPE(pair_bound_type), INTENT(IN)                  :: bound
      REAL(dp), INTENT(IN)                               :: log_ratio, product_eps
      INTEGER(int_8), INTENT(INOUT), OPTIONAL            :: available
      TYPE(hfx_kp_atom_image_type), INTENT(INOUT)        :: pair

      REAL(dp), PARAMETER                                :: origin(3) = 0.0_dp

      INTEGER                                            :: i, ip, j, jp, k, la, lb, n
      REAL(dp)                                           :: attenuation, ca(2), cb(2), d(3), deriv, &
                                                            distance, length2, log_size, norm, &
                                                            prefactor, self, tmax(3), tmin(3), za, &
                                                            zb
      TYPE(hfx_kp_primitive_pair_type)                   :: pgf

      d = 2.0_dp*pair%center
      length2 = DOT_PRODUCT(d, d)
      distance = SQRT(length2)
      ASSOCIATE (ba => hfx%basis_parameter(ka), bb => hfx%basis_parameter(kb))
         CALL reserve_pair_bytes(hfx%kp_eri, available, INT(ba%nset, int_8)*bb%nset*(STORAGE_SIZE(hfx_kp_shell_pair_type())/8))
         ALLOCATE (pair%shell(ba%nset*bb%nset))
         DO i = 1, ba%nset
            DO j = 1, bb%nset
               ASSOCIATE (shell => pair%shell(pair%nshell + 1))
                  n = 0
                  tmin = HUGE(0.0_dp)
                  tmax = -HUGE(0.0_dp)
                  DO ip = 1, ba%npgf(i)
                     DO jp = 1, bb%npgf(j)
                        ASSOCIATE (g => bound%pgf(:, ip, jp, i, j))
                           IF (MAX(g(1), g(2)) == 0.0_dp) CYCLE
                           log_size = LOG(MAX(g(1), g(2))) - g(3)*length2 + log_ratio
                           IF (log_size < 0.0_dp) CYCLE
                           ! Center the polynomial bound on P to retain the full Gaussian product attenuation.
                           za = ba%zet(ip, i)
                           zb = bb%zet(jp, j)
                           ca = gaussian_bounds(za, distance*zb/(za + zb), ba%lmin(i), ba%lmax(i))
                           cb = gaussian_bounds(zb, distance*za/(za + zb), bb%lmin(j), bb%lmax(j))
                           attenuation = EXP(-g(3)*length2)
                           prefactor = g(4)*attenuation**2
                           norm = MIN(g(1)*attenuation, prefactor*ca(1)*cb(1))
                           deriv = MIN(g(2)*attenuation, prefactor*MAX(ca(1)*cb(2), ca(2)*cb(1)))
                           IF (MAX(norm, deriv) == 0.0_dp) CYCLE
                           log_size = LOG(MAX(norm, deriv)) + log_ratio
                           IF (log_size < 0.0_dp) CYCLE
                           ASSOCIATE (ex => pgf%exponents, image => pgf%image)
                              ex%ipgf = ip
                              ex%jpgf = jp
                              CALL prepare_eri4_pair(origin, d, ba%zet(ip, i), bb%zet(jp, j), length2, ex, image)
                              IF (product_eps > 0.0_dp) THEN
                                 ! Evaluate the HFX product radius at the actual image geometry.
                                 image%R = exp_radius_very_extended(ba%lmin(i), ba%lmax(i), bb%lmin(j), bb%lmax(j), &
                                                                    ra=origin, rb=d, rp=image%P, zetp=ex%zetapzetb, &
                                                                    eps=product_eps, &
                                                                    prefactor=EXP(image%S1234), cutoff=1.0_dp, epsabs=1.0E-12_dp)
                              ELSE
                                 ! Splitting off half the relative Gaussian exponent bounds the
                                 ! remaining Coulomb integral by twice its concentric value.
                                 image%R = SQRT(4.0_dp*(LOG(2.0_dp) + log_size)*ex%ZetaInv)
                              END IF
                              self = 0.0_dp
                              DO la = ba%lmin(i), ba%lmax(i)
                                 DO lb = bb%lmin(j), bb%lmax(j)
                                    CALL evaluate_eri_screen(context, origin, d, origin, d, &
                                                             ex%zeta, ex%zetb, ex%zeta, ex%zetb, la, lb, la, lb, &
                                                             self, hfx%potential_parameter, image%R, image%R)
                                 END DO
                              END DO
                              image%pgf_max = norm
                              pgf%norm = SQRT(self)*ba%max_contraction(i)*bb%max_contraction(j)
                              IF (LOG(MAX(TINY(0.0_dp), pgf%norm, deriv)) + log_ratio < 0.0_dp) CYCLE
                              IF (n == 0) THEN
                                 CALL reserve_pair_bytes(hfx%kp_eri, available, INT(ba%npgf(i), int_8)*bb%npgf(j)* &
                                                         (STORAGE_SIZE(pgf)/8))
                                 ALLOCATE (shell%pgf(ba%npgf(i)*bb%npgf(j)))
                              END IF
                              n = n + 1
                              pgf%deriv = deriv
                              shell%pgf(n) = pgf
                              shell%norm = MAX(shell%norm, pgf%norm)
                              shell%deriv = MAX(shell%deriv, deriv)
                              tmin = MIN(tmin, image%P)
                              tmax = MAX(tmax, image%P)
                           END ASSOCIATE
                        END ASSOCIATE
                     END DO
                  END DO
                  IF (n == 0) CYCLE
                  shell%i = i
                  shell%j = j
                  shell%nprim = n
                  shell%center = 0.5_dp*(tmin + tmax)
                  DO k = 1, n
                     ASSOCIATE (image => shell%pgf(k)%image)
                        shell%radius = MAX(shell%radius, image%R + NORM2(image%P - shell%center))
                        pair%radius = MAX(pair%radius, image%R + NORM2(image%P - pair%center))
                     END ASSOCIATE
                  END DO
                  pair%norm = MAX(pair%norm, shell%norm)
                  pair%deriv = MAX(pair%deriv, shell%deriv)
                  pair%nshell = pair%nshell + 1
               END ASSOCIATE
            END DO
         END DO
      END ASSOCIATE
   END SUBROUTINE build_shell_pairs

! **************************************************************************************************
!> \brief Identify local K_AA(-R) blocks obtainable by transposing K_AA(R).
!>        Exchanging bra and ket must preserve the finite HFX image domain.
!> \param outputs locally owned exchange blocks
!> \param pairs directed density blocks
!> \param neighbors screened Gaussian pairs
!> \param extent density cell index bounds
! **************************************************************************************************
   SUBROUTINE find_transpose_blocks(outputs, pairs, neighbors, extent)
      TYPE(exchange_block_type), INTENT(INOUT)           :: outputs(:)
      TYPE(image_pairs_type), INTENT(IN)                 :: pairs
      TYPE(hfx_kp_neighbors_type), INTENT(IN)            :: neighbors(:)
      INTEGER, INTENT(IN)                                :: extent(3)

      INTEGER                                            :: a, i, ip, mirror, natom
      LOGICAL                                            :: found
      TYPE(fb_hash_table_obj)                            :: local
      LOGICAL                                            :: complete(SIZE(neighbors))

      natom = SIZE(neighbors)
      DO a = 1, natom
         complete(a) = ALL(neighbors(a)%image%bra .OR. neighbors(a)%image%nshell == 0)
      END DO
      CALL fb_hash_table_create(local, MAX(1, SIZE(outputs)))
      DO i = 1, SIZE(outputs)
         ip = outputs(i)%pair
         a = pairs%atoms(1, ip)
         IF (a /= pairs%atoms(2, ip) .OR. .NOT. complete(a) .OR. ALL(pairs%lattice(:, ip) == 0)) CYCLE
         CALL fb_hash_table_get(local, image_key(a, a, -pairs%lattice(:, ip), extent, natom), mirror, found)
         IF (found) THEN
            outputs(i)%mirror = mirror
         ELSE
            CALL fb_hash_table_add(local, image_key(a, a, pairs%lattice(:, ip), extent, natom), i)
         END IF
      END DO
      CALL fb_hash_table_release(local)
   END SUBROUTINE find_transpose_blocks

! **************************************************************************************************
!> \brief Attach rank-local cache rows only when the physical density/output layout matches.
!> \param hfx current HF replica
!> \param pairs directed density layout
!> \param outputs locally owned exchange blocks
!> \param nthreads number of integral workspaces on this rank
!> \param build true when this call fills newly allocated cache rows
! **************************************************************************************************
   SUBROUTINE prepare_eri_cache(hfx, pairs, outputs, nthreads, build)
      TYPE(hfx_type), INTENT(INOUT), TARGET              :: hfx
      TYPE(image_pairs_type), INTENT(IN)                 :: pairs
      TYPE(exchange_block_type), INTENT(INOUT)           :: outputs(:)
      INTEGER, INTENT(IN)                                :: nthreads
      LOGICAL, INTENT(OUT)                               :: build

      INTEGER                                            :: i, n, stat
      INTEGER(int_8)                                     :: budget, overhead
      LOGICAL                                            :: matches
      TYPE(kp_eri_cache_type), ALLOCATABLE               :: fresh

      build = .FALSE.
      n = SIZE(pairs%offset)
      IF (hfx%memory_parameter%max_memory <= 0) THEN
         IF (ALLOCATED(hfx%kp_eri)) DEALLOCATE (hfx%kp_eri)
         RETURN
      END IF
      IF (ALLOCATED(hfx%kp_eri)) THEN
         ! Saved offsets refer to the directed density order and to the local ownership of AC.
         ASSOCIATE (cache => hfx%kp_eri)
            matches = cache%max_memory == hfx%memory_parameter%max_memory .AND. &
                      SIZE(cache%row) == SIZE(outputs) .AND. SIZE(cache%layout, 2) == n
            IF (matches) matches = ALL(cache%row%pair == outputs%pair) .AND. &
                                   ALL(cache%layout(1:2, :) == pairs%atoms) .AND. ALL(cache%layout(3:5, :) == pairs%lattice)
         END ASSOCIATE
         IF (.NOT. matches) DEALLOCATE (hfx%kp_eri)
      END IF
      IF (.NOT. ALLOCATED(hfx%kp_eri)) THEN
         budget = hfx_cache_bytes(hfx%memory_parameter, kp_workspace_bytes(hfx, pairs, outputs, nthreads))
         overhead = SIZE(outputs, KIND=int_8)*(STORAGE_SIZE(kp_eri_row_type())/8) + &
                    5_int_8*n*int_size + STORAGE_SIZE(kp_eri_cache_type())/8
         IF (budget <= overhead .OR. SIZE(outputs) == 0) RETURN
         ALLOCATE (fresh, STAT=stat)
         IF (stat /= 0) RETURN
         ALLOCATE (fresh%row(SIZE(outputs)), STAT=stat)
         IF (stat /= 0) RETURN
         ALLOCATE (fresh%layout(5, n), STAT=stat)
         IF (stat /= 0) RETURN
         fresh%max_memory = hfx%memory_parameter%max_memory
         fresh%budget = budget
         fresh%bytes_left = budget - overhead
         fresh%layout(1:2, :) = pairs%atoms
         fresh%layout(3:5, :) = pairs%lattice
         fresh%row%pair = outputs%pair
         CALL MOVE_ALLOC(fresh, hfx%kp_eri)
         build = .TRUE.
      END IF
      DO i = 1, SIZE(outputs)
         outputs(i)%cache => hfx%kp_eri%row(i)
      END DO
   END SUBROUTINE prepare_eri_cache

! **************************************************************************************************
!> \brief Report the first build at this geometry in scalar ERIs, as in Gamma-only HFX.
!> \param iw HF_INFO output unit
!> \param para real-space MPI environment
!> \param cache rank-local storage, possibly absent on some ranks
!> \param outputs counts for locally owned exchange blocks
! **************************************************************************************************
   SUBROUTINE print_eri_cache_stats(iw, para, cache, outputs)
      INTEGER, INTENT(IN)                                :: iw
      TYPE(mp_para_env_type), POINTER                    :: para
      TYPE(kp_eri_cache_type), ALLOCATABLE, INTENT(IN)   :: cache
      TYPE(exchange_block_type), INTENT(IN)              :: outputs(:)

      CHARACTER(LEN=15)                                  :: storage
      INTEGER(int_8)                                     :: counts(5), largest(2)

      counts = [SUM(outputs%primitive), SUM(outputs%spherical), SUM(outputs%incore), 0_int_8, 0_int_8]
      ! A direct tail can encounter only zero density on the first step but be needed later.
      IF (ALLOCATED(cache)) THEN
         counts(4) = cache%budget - cache%bytes_left
         counts(5) = COUNT(cache%row%resume(1) /= 0, KIND=int_8)
      ELSE
         counts(5) = COUNT(outputs%mirror == 0, KIND=int_8)
      END IF
      largest(1) = counts(4)
      CALL m_memory(largest(2))
      CALL para%sum(counts)
      CALL para%max(largest)
      IF (iw > 0) THEN
         IF (counts(5) == 0) THEN
            storage = "IN-CORE"
         ELSE IF (counts(3) > 0) THEN
            storage = "PARTIAL IN-CORE"
         ELSE
            storage = "DIRECT"
         END IF
         WRITE (iw, '(T3,A,T60,I21)') "HFX_MEM_INFO| Number of cart. primitive ERI's calculated:", counts(1)
         WRITE (iw, '(T3,A,T60,I21)') "HFX_MEM_INFO| Number of sph. ERI's calculated:", counts(2)
         WRITE (iw, '(T3,A,T60,I21)') "HFX_MEM_INFO| Number of sph. ERI's stored in-core:", counts(3)
         WRITE (iw, '(T3,A,T60,I21)') "HFX_MEM_INFO| Number of sph. ERI's calculated on the fly:", counts(2) - counts(3)
         WRITE (iw, '(T3,A,T60,A21)') "HFX_MEM_INFO| ERI storage mode:", TRIM(storage)
         WRITE (iw, '(T3,A,T60,F21.3)') "HFX_MEM_INFO| Total ERI cache allocation [MiB]:", REAL(counts(4), dp)/1024**2
         WRITE (iw, '(T3,A,T60,F21.3)') "HFX_MEM_INFO| Largest ERI cache per MPI rank [MiB]:", REAL(largest(1), dp)/1024**2
         WRITE (iw, '(T3,A,T60,I21,/)') "HFX_MEM_INFO| Est. max. program size after HFX  [MiB]:", largest(2)/1024**2
         CALL m_flush(iw)
      END IF
   END SUBROUTINE print_eri_cache_stats

! **************************************************************************************************
!> \brief Estimate HFX workspace already committed before admitting ERIs to MAX_MEMORY.
!> \param hfx geometry and shared screening data
!> \param pairs global real-space density and image metadata
!> \param outputs rank-local output descriptors
!> \param nthreads number of integral workspaces on this rank
!> \param force_neighbors use the derivative geometry and workspaces for the current force evaluation
!> \return estimated bytes of rank-local workspaces
! **************************************************************************************************
   FUNCTION kp_workspace_bytes(hfx, pairs, outputs, nthreads, force_neighbors) RESULT(bytes)
      TYPE(hfx_type), INTENT(IN)                         :: hfx
      TYPE(image_pairs_type), INTENT(IN)                 :: pairs
      TYPE(exchange_block_type), INTENT(IN)              :: outputs(:)
      INTEGER, INTENT(IN)                                :: nthreads
      TYPE(hfx_kp_neighbors_type), INTENT(IN), OPTIONAL  :: force_neighbors(:)
      INTEGER(int_8)                                     :: bytes

      INTEGER                                            :: i
      INTEGER(int_8)                                     :: maxco, nbuffer, ncart, npair, nproduct, &
                                                            nscalar

      npair = SIZE(pairs%offset, KIND=int_8)
      ncart = ncoset(hfx%basis_info%max_am)
      maxco = MAXVAL([(SIZE(hfx%basis_parameter(i)%sphi, 1), i=1, SIZE(hfx%basis_parameter))])
      nbuffer = 13_int_8*nco(hfx%basis_info%max_am)**4 + 2*SIZE(pairs%density, 2)*maxco**2 + &
                2*maxco*hfx%basis_info%max_sgf_set + 3_int_8*SIZE(hfx%kp_neighbors) + 9
      IF (PRESENT(force_neighbors)) THEN
         bytes = neighbor_bytes(force_neighbors) + 2_int_8*nthreads*(STORAGE_SIZE(density_slot_type())/8)
      ELSE
         ! A live scalar cache reserves the larger of the two mandatory workspaces.
         nscalar = INT(hfx%basis_info%max_sgf_set, int_8)**4 + 3*ncart**4 + &
                   SIZE(pairs%density, 2)*INT(hfx%basis_info%max_sgf, int_8)**2
         IF (pairs%screen_initial) nscalar = nscalar + 2*INT(hfx%basis_info%max_set, int_8)**2
         nbuffer = MAX(nbuffer, nscalar)
         bytes = neighbor_bytes(hfx%kp_neighbors)
      END IF
      bytes = bytes + nthreads*(nbuffer*dp_size + STORAGE_SIZE(hfx)/8_int_8 + &
                                four_center_work_bytes(hfx%eri4_context, hfx%basis_info%max_am) + &
                                SUM(INT(hfx%basis_parameter%nset, int_8))*dp_size)
      ! Include up to four hash slots per directed pair (a power-of-two table at half capacity).
      bytes = bytes + SIZE(pairs%density, KIND=int_8)*dp_size + npair*(3*dp_size + 6*int_size + 4*2*dp_size) + &
              SIZE(outputs, KIND=int_8)*(STORAGE_SIZE(outputs)/8) + hfx%memory_parameter%size_p_screen*dp_size
      bytes = bytes + SIZE(hfx%atomic_pair_list, KIND=int_8)*(2*(STORAGE_SIZE(hfx%atomic_pair_list)/8) + &
                                                              STORAGE_SIZE(hfx%atomic_block_offset)/8 + &
                                                              STORAGE_SIZE(hfx%is_assoc_atomic_block)/8)
      bytes = bytes + SIZE(hfx%neighbor_cells, KIND=int_8)*(STORAGE_SIZE(hfx%neighbor_cells)/8)
      IF (ASSOCIATED(hfx%map_atom_to_kind_atom)) bytes = bytes + SIZE(hfx%map_atom_to_kind_atom, KIND=int_8)*int_size
      IF (hfx%screening_parameter%do_p_screening_forces) bytes = bytes + npair*SIZE(pairs%density, 2)*dp_size
      nproduct = SUM([(INT(hfx%basis_parameter(i)%nset, int_8)*MAXVAL(hfx%basis_parameter(i)%npgf), &
                       i=1, SIZE(hfx%basis_parameter))])
      bytes = bytes + 4*nproduct**2*dp_size + &
              SIZE(hfx%basis_parameter, KIND=int_8)**2*(STORAGE_SIZE(pair_bound_type())/8) + &
              SIZE(hfx%kp_neighbors, KIND=int_8)*(3*dp_size + 2*(STORAGE_SIZE(hfx_kp_neighbors_type())/8))
   END FUNCTION kp_workspace_bytes

! **************************************************************************************************
!> \brief Storage of the image, shell and primitive lists.
!> \param neighbors atom-pair geometry
!> \return allocated list bytes
! **************************************************************************************************
   PURE FUNCTION neighbor_bytes(neighbors) RESULT(bytes)
      TYPE(hfx_kp_neighbors_type), INTENT(IN)            :: neighbors(:)
      INTEGER(int_8)                                     :: bytes

      INTEGER                                            :: a, i, j

      bytes = 0_int_8
      DO a = 1, SIZE(neighbors)
         ASSOCIATE (images => neighbors(a)%image)
            bytes = bytes + SIZE(images, KIND=int_8)*(STORAGE_SIZE(images)/8)
            DO i = 1, SIZE(images)
               ASSOCIATE (shells => images(i)%shell)
                  bytes = bytes + SIZE(shells, KIND=int_8)*(STORAGE_SIZE(shells)/8)
                  DO j = 1, images(i)%nshell
                     bytes = bytes + SIZE(shells(j)%pgf, KIND=int_8)*(STORAGE_SIZE(shells(j)%pgf)/8)
                  END DO
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END DO
   END FUNCTION neighbor_bytes

! **************************************************************************************************
!> \brief Release the scalar cache if the derivative image list needs its space.
!> \param cache rank-local scalar ERI cache
!> \param available workspace available alongside a live scalar cache during the derivative build
!> \param bytes next allocation
! **************************************************************************************************
   SUBROUTINE reserve_pair_bytes(cache, available, bytes)
      TYPE(kp_eri_cache_type), ALLOCATABLE, &
         INTENT(INOUT)                                   :: cache
      INTEGER(int_8), INTENT(INOUT), OPTIONAL            :: available
      INTEGER(int_8), INTENT(IN)                         :: bytes

      IF (.NOT. PRESENT(available)) RETURN
!$OMP CRITICAL(hfx_kp_pair_memory)
      available = available - bytes
      IF (available < 0_int_8 .AND. ALLOCATED(cache)) DEALLOCATE (cache)
!$OMP END CRITICAL(hfx_kp_pair_memory)
   END SUBROUTINE reserve_pair_bytes

! **************************************************************************************************
!> \brief For each local AC block, join screened AB and CD images to P_BD at R_AC + R_CD - R_AB.
!> \param hfx basis and operator data
!> \param context thread-local backend workspace
!> \param neighbors read-only pair geometry for the current structure
!> \param density_index lookup for nonzero density blocks
!> \param extent bounds of the density images
!> \param kind_of atomic kinds
!> \param pairs directed densities and displacements
!> \param outputs locally owned KS blocks and energy terms
!> \param build_cache fill the geometry-only ERI cache on this call
!> \param bytes_left shared rank budget for new ERI pages
!> \param print_info collect first-build integral counts
!> \param cutoff operator range for the product-center screen
!> \param density_slots number of Cartesian density blocks per operand and thread
!> \param gradient thread-local atomic gradients for a derivative traversal
!> \param strain thread-local derivative with respect to homogeneous strain
!> \param use_virial accumulate the strain derivative
! **************************************************************************************************
   SUBROUTINE contract_image_pairs(hfx, context, neighbors, density_index, extent, kind_of, pairs, outputs, &
                                   build_cache, bytes_left, print_info, cutoff, density_slots, gradient, strain, use_virial)
      TYPE(hfx_type), INTENT(IN)                         :: hfx
      TYPE(four_center_integral_context_type), INTENT(INOUT) :: context
      TYPE(hfx_kp_neighbors_type), INTENT(IN), TARGET    :: neighbors(:)
      TYPE(fb_hash_table_obj), INTENT(IN)                :: density_index
      INTEGER, INTENT(IN)                                :: extent(3), kind_of(:), density_slots
      TYPE(image_pairs_type), TARGET, INTENT(IN)         :: pairs
      TYPE(exchange_block_type), INTENT(INOUT)           :: outputs(:)

      LOGICAL, INTENT(IN)                                :: build_cache, print_info
      INTEGER(int_8), INTENT(INOUT)                      :: bytes_left
      REAL(dp), INTENT(IN)                               :: cutoff
      REAL(dp), OPTIONAL, INTENT(INOUT)                  :: gradient(:, :), strain(3, 3)
      LOGICAL, OPTIONAL, INTENT(IN)                      :: use_virial

      INTEGER                                            :: i, iab, icd, ip, jp, a, b, c, d, ka, &
                                                            kb, kc, kd, ncart, na, nb, nc, start, &
                                                            lattice(3), resume(4), first_cd
      INTEGER                                            :: ispin, nspins, last_b, last_d
      LOGICAL                                            :: found, derivatives, stress
      INTEGER                                            :: atom(4), center, maxco, slot_ac, &
                                                            slot_bd, stat
      REAL(dp)                                           :: g_image(3, 4), centers(3, 3), factor, &
                                                            eps_force, eps_pair, weight
      TYPE(density_slot_type)                            :: slots(density_slots, 2)
      REAL(dp), ALLOCATABLE                              :: initial_ac(:, :), initial_bd(:, :)
      REAL(dp), ALLOCATABLE                              :: cart(:, :, :, :, :), work(:)
      TYPE(kp_eri_page_type), POINTER                    :: page
      REAL(dp)                                           :: rc(3), delta(3), eps, &
                                                            exchange_factor
      REAL(dp), ALLOCATABLE                              :: scratch(:, :)
      REAL(dp), ALLOCATABLE, TARGET                      :: eri(:), kwork(:, :)
      REAL(dp), POINTER                                  :: k_ac(:, :), p(:, :)
      TYPE(hfx_basis_type), POINTER                      :: basis(:)
      TYPE(hfx_kp_atom_image_type), POINTER              :: ab, cd

      IF (SIZE(outputs) == 0) RETURN
      basis => hfx%basis_parameter
      eps = hfx%screening_parameter%eps_schwarz
      ncart = ncoset(hfx%basis_info%max_am)
      nspins = SIZE(pairs%density, 2)
      ! RKS supplies the spin-summed density, UKS supplies each spin density separately.
      exchange_factor = -hfx%general_parameter%fraction*MERGE(0.5_dp, 1.0_dp, nspins == 1)
      derivatives = PRESENT(gradient)
      stress = .FALSE.
      IF (PRESENT(use_virial)) stress = use_virial
      eps_pair = eps
      IF (derivatives) THEN
         maxco = MAXVAL([(SIZE(basis(i)%sphi, 1), i=1, SIZE(basis))])
         ALLOCATE (cart(maxco, maxco, nspins, density_slots, 2), STAT=stat)
         IF (stat /= 0) ALLOCATE (cart(maxco, maxco, nspins, 1, 2))
         ALLOCATE (work(13*nco(hfx%basis_info%max_am)**4))
      ELSE
         ALLOCATE (kwork(hfx%basis_info%max_sgf**2, nspins))
         IF (fb_hash_table_has_data(density_index)) ALLOCATE (eri(hfx%basis_info%max_sgf_set**4), scratch(ncart**4, 3))
         IF (pairs%screen_initial .AND. ALLOCATED(eri)) THEN
            ALLOCATE (initial_ac(hfx%basis_info%max_set, hfx%basis_info%max_set))
            ALLOCATE (initial_bd, MOLD=initial_ac)
            last_b = 0
            last_d = 0
         END IF
      END IF

!$OMP DO SCHEDULE(DYNAMIC)
      DO i = 1, SIZE(outputs)
         IF (.NOT. derivatives .AND. outputs(i)%mirror /= 0) CYCLE
         ip = outputs(i)%pair
         a = pairs%atoms(1, ip)
         c = pairs%atoms(2, ip)
         ka = kind_of(a)
         kc = kind_of(c)
         rc = pairs%displacement(:, ip)
         na = basis(ka)%nsgf_total
         nc = basis(kc)%nsgf_total
         IF (derivatives) THEN
            start = pairs%offset(ip)
            IF (ALL(pairs%density(start:start + na*nc - 1, :) == 0.0_dp)) CYCLE
            ! Fractional k and the Fourier phases are fixed under homogeneous strain.
            factor = exchange_factor*MERGE(0.5_dp, 1.0_dp, a == c)
         ELSE
            kwork(1:na*nc, :) = 0.0_dp
         END IF
         resume = 1
         NULLIFY (page)
         IF (.NOT. derivatives .AND. ASSOCIATED(outputs(i)%cache)) THEN
            IF (build_cache) THEN
               page => outputs(i)%cache%first
            ELSE
               CALL replay_eri_row(outputs(i)%cache, pairs%density, kwork, na)
               resume = outputs(i)%cache%resume
            END IF
         END IF
         ! A zero cursor denotes a fully cached row, including a screened-empty row.
         IF (resume(1) == 0) resume(1) = SIZE(neighbors(a)%image) + 1
         IF (ALLOCATED(initial_ac) .AND. resume(1) <= SIZE(neighbors(a)%image)) THEN
            CALL load_initial_bounds(a, c, initial_ac)
         END IF
         DO iab = resume(1), SIZE(neighbors(a)%image)
            ab => neighbors(a)%image(iab)
            IF (.NOT. ab%bra .OR. ab%nshell == 0) CYCLE
            b = ab%atom
            kb = kind_of(b)
            nb = basis(kb)%nsgf_total
            first_cd = MERGE(resume(2), 1, iab == resume(1))
            DO icd = first_cd, SIZE(neighbors(c)%image)
               cd => neighbors(c)%image(icd)
               IF (cd%nshell == 0) CYCLE
               IF (.NOT. derivatives .AND. ab%norm*cd%norm*guard < eps) CYCLE
               delta = (ab%center - cd%center) - rc
               IF (DOT_PRODUCT(delta, delta) > guard*(cutoff + ab%radius + cd%radius)**2) CYCLE
               lattice = pairs%lattice(:, ip) + cd%lattice - ab%lattice
               IF (ANY(ABS(lattice) > extent)) CYCLE
               d = cd%atom
               CALL fb_hash_table_get(density_index, image_key(b, d, lattice, extent, SIZE(kind_of)), jp, found)
               IF (.NOT. found) CYCLE
               IF (jp < 0 .AND. .NOT. ASSOCIATED(page)) CYCLE
               jp = ABS(jp)
               IF (derivatives .AND. .NOT. stress .AND. a == b .AND. a == c .AND. a == d) CYCLE
               kd = kind_of(d)
               start = pairs%offset(jp)
               IF (derivatives) THEN
                  g_image = 0.0_dp
                  eps_force = hfx%screening_parameter%eps_schwarz_forces
                  IF (stress) THEN
                     ! Positions of B, C and D relative to A. Each pair center is its bond midpoint.
                     centers(:, 1) = 2.0_dp*ab%center
                     centers(:, 2) = rc
                     centers(:, 3) = rc + 2.0_dp*cd%center
                     eps_force = eps_force/MAX(1.0_dp, MAXVAL(SUM(ABS(centers), DIM=2)))
                  END IF
                  weight = 1.0_dp
                  IF (ALLOCATED(pairs%pnorm)) weight = DOT_PRODUCT(pairs%pnorm(:, ip), pairs%pnorm(:, jp))
                  IF (weight == 0.0_dp) CYCLE
                  eps_pair = eps_force/MAX(TINY(0.0_dp), weight)
                  IF (MAX(ab%deriv*cd%norm, ab%norm*cd%deriv)*guard < eps_pair) CYCLE
               END IF
               IF (ALLOCATED(initial_bd)) THEN
                  IF (b /= last_b .OR. d /= last_d) THEN
                     CALL load_initial_bounds(b, d, initial_bd)
                     last_b = b
                     last_d = d
                  END IF
               END IF
               CALL add_shell_quartets(ab, cd, outputs(i))
               IF (derivatives) THEN
                  atom = [a, b, c, d]
                  DO center = 1, 4
                     gradient(:, atom(center)) = gradient(:, atom(center)) + factor*g_image(:, center)
                  END DO
                  IF (stress) strain = strain + factor*MATMUL(g_image(:, 2:4), TRANSPOSE(centers))
               END IF
            END DO
         END DO
         IF (derivatives) CYCLE
         start = pairs%offset(ip)
         DO ispin = 1, nspins
            k_ac(1:na, 1:nc) => kwork(1:na*nc, ispin)
            k_ac(:, :) = exchange_factor*k_ac
            p(1:na, 1:nc) => pairs%density(start:start + na*nc - 1, ispin)
            outputs(i)%energy = outputs(i)%energy + MERGE(0.5_dp, 1.0_dp, a == c)*SUM(k_ac*p)
            IF (a > c) THEN
               outputs(i)%block(ispin)%array(:, :) = TRANSPOSE(k_ac)
            ELSE
               outputs(i)%block(ispin)%array(:, :) = k_ac
            END IF
         END DO
      END DO
!$OMP END DO
      IF (derivatives) RETURN
!$OMP DO SCHEDULE(STATIC)
      DO i = 1, SIZE(outputs)
         jp = outputs(i)%mirror
         IF (jp == 0) CYCLE
         ip = outputs(i)%pair
         na = SIZE(outputs(i)%block(1)%array, 1)
         start = pairs%offset(ip)
         DO ispin = 1, nspins
            k_ac => outputs(i)%block(ispin)%array
            k_ac(:, :) = TRANSPOSE(outputs(jp)%block(ispin)%array)
            p(1:na, 1:na) => pairs%density(start:start + na*na - 1, ispin)
            outputs(i)%energy = outputs(i)%energy + 0.5_dp*SUM(k_ac*p)
         END DO
      END DO
!$OMP END DO

   CONTAINS

! **************************************************************************************************
!> \brief Reuse the initial density bounds for all images of a directed atom pair.
!> \param atom1 first atom
!> \param atom2 second atom
!> \param bounds shell bounds indexed by the second and first atoms' shell sets
! **************************************************************************************************
      SUBROUTINE load_initial_bounds(atom1, atom2, bounds)
         INTEGER, INTENT(IN)                                :: atom1, atom2
         REAL(dp), INTENT(OUT)                              :: bounds(:, :)

         INTEGER                                            :: i, j

         DO i = 1, basis(kind_of(atom1))%nset
            DO j = 1, basis(kind_of(atom2))%nset
               bounds(j, i) = initial_bound(hfx, kind_of, atom1, atom2, i, j)
            END DO
         END DO
      END SUBROUTINE load_initial_bounds

! **************************************************************************************************
!> \brief Screen shell quartets and accumulate exchange for this pair of atom images.
!> \param ab bra atom-pair image
!> \param cd ket atom-pair image
!> \param output locally owned AC exchange block and cache cursor
! **************************************************************************************************
      SUBROUTINE add_shell_quartets(ab, cd, output)
         TYPE(hfx_kp_atom_image_type), INTENT(IN), TARGET   :: ab, cd
         TYPE(exchange_block_type), INTENT(INOUT)           :: output

         INTEGER                                            :: fa, fb, fc, fd, first_si, first_sj, &
                                                               ia, ib, ic, id, ig, jg, lmax(4), &
                                                               lmin(4), ma, max_l, mb, mc, md, si, &
                                                               sj
         INTEGER(int_8)                                     :: neri
         LOGICAL                                            :: first_product, resume_pair
         REAL(dp) :: contraction_bound, derivative_bound, distance, estimate, inv_rho, &
            max_contraction, pq(3), pq2, radial, spatial_bound
         REAL(dp), CONTIGUOUS, POINTER                      :: block(:, :, :, :)
         TYPE(hfx_basis_type), POINTER                      :: ba, bb, bc, bd
         TYPE(hfx_kp_primitive_pair_type), POINTER          :: g, h
         TYPE(hfx_kp_shell_pair_type), POINTER              :: bra, ket
         TYPE(kp_eri_record_type)                           :: rec

         resume_pair = iab == resume(1) .AND. icd == resume(2)
         first_si = MERGE(resume(3), 1, resume_pair)
         ba => basis(ka)
         bb => basis(kb)
         bc => basis(kc)
         bd => basis(kd)
         DO si = first_si, ab%nshell
            bra => ab%shell(si)
            IF (.NOT. derivatives .AND. bra%norm*cd%norm*guard < eps) CYCLE
            ia = bra%i
            ib = bra%j
            first_sj = MERGE(resume(4), 1, resume_pair .AND. si == first_si)
            DO sj = first_sj, cd%nshell
               ket => cd%shell(sj)
               ic = ket%i
               id = ket%j
               IF (derivatives) THEN
                  IF (MAX(bra%deriv*ket%norm, bra%norm*ket%deriv)*guard < eps_pair) CYCLE
               ELSE
                  estimate = bra%norm*ket%norm*guard
                  ! Use the same quartet mask when the input and output density blocks are exchanged.
                  IF (ALLOCATED(initial_ac)) estimate = estimate*MAX(initial_ac(ic, ia), initial_bd(id, ib))
                  IF (estimate < eps) CYCLE
               END IF
               pq = (bra%center - ket%center) - rc
               IF (DOT_PRODUCT(pq, pq) > guard*(cutoff + bra%radius + ket%radius)**2) CYCLE
               ma = ba%nsgf(ia)
               mb = bb%nsgf(ib)
               mc = bc%nsgf(ic)
               md = bd%nsgf(id)
               IF (.NOT. derivatives) block(1:ma, 1:mb, 1:mc, 1:md) => eri(1:ma*mb*mc*md)
               max_contraction = ba%max_contraction(ia)*bb%max_contraction(ib)*bc%max_contraction(ic)*bd%max_contraction(id)
               contraction_bound = max_contraction
               lmin = [ba%lmin(ia), bb%lmin(ib), bc%lmin(ic), bd%lmin(id)]
               lmax = [ba%lmax(ia), bb%lmax(ib), bc%lmax(ic), bd%lmax(id)]
               max_l = SUM(lmax) + MERGE(1, 0, derivatives)
               estimate = 0.0_dp
               neri = 0
               first_product = .TRUE.
               DO ig = 1, bra%nprim
                  g => bra%pgf(ig)
                  DO jg = 1, ket%nprim
                     h => ket%pgf(jg)
                     IF (derivatives) THEN
                        derivative_bound = MAX(g%deriv*h%norm, g%norm*h%deriv)*guard
                        IF (derivative_bound < eps_pair) CYCLE
                     ELSE IF (g%norm*h%norm*guard < eps) THEN
                        CYCLE
                     END IF
                     pq = g%image%P - (rc + h%image%P)
                     pq2 = DOT_PRODUCT(pq, pq)
                     IF (pq2 > (g%image%R + h%image%R + cutoff)**2) CYCLE
                     ! Relative coordinate of the two Gaussian envelopes has exponent 1/inv_rho.
                     ! For truncated Coulomb, integrate its angular average up to R: beyond R
                     ! the result is <= sqrt(pi)*erfc((d-R)/sqrt(inv_rho))/(4*d/sqrt(inv_rho))
                     ! times its concentric Coulomb integral. For erfc exchange complete the square.
                     inv_rho = 2.0_dp*(g%exponents%ZetaInv + h%exponents%ZetaInv)
                     IF (hfx%potential_parameter%potential_type == do_potential_short) THEN
                        radial = 1.0_dp/(1.0_dp + hfx%potential_parameter%omega**2*inv_rho)
                        radial = radial*EXP(-hfx%potential_parameter%omega**2*radial*pq2)
                     ELSE IF (pq2 > cutoff**2) THEN
                        distance = SQRT(pq2)
                        radial = MIN(1.0_dp, SQRT(pi*inv_rho)/(4*distance)*EXP(-(distance - cutoff)**2/inv_rho))
                     ELSE
                        radial = 1.0_dp
                     END IF
                     IF (derivatives) THEN
                        spatial_bound = MAX(g%deriv*h%image%pgf_max, g%image%pgf_max*h%deriv)*radial*guard
                        derivative_bound = MIN(derivative_bound, spatial_bound)
                        IF (derivative_bound < eps_pair) CYCLE
                     ELSE IF (g%image%pgf_max*h%image%pgf_max*radial*guard < eps) THEN
                        CYCLE
                     END IF
                     IF (first_product) THEN
                        first_product = .FALSE.
                        IF (derivatives) THEN
                           CALL cartesian_density(pairs, ip, ba, bc, ia, ic, slots(:, 1), cart(:, :, :, :, 1), slot_ac)
                           CALL cartesian_density(pairs, jp, bb, bd, ib, id, slots(:, 2), cart(:, :, :, :, 2), slot_bd)
                           IF (ALLOCATED(pairs%pnorm)) THEN
                              contraction_bound = DOT_PRODUCT(slots(slot_ac, 1)%pnorm, slots(slot_bd, 2)%pnorm)
                           END IF
                        ELSE
                           block = 0.0_dp
                        END IF
                     END IF
                     IF (derivatives) THEN
                        ! Share the threshold among the primitives and angular components of the shell quartet.
                        IF (contraction_bound == 0.0_dp .OR. derivative_bound*contraction_bound < eps_force*max_contraction) CYCLE
                     END IF
                     CALL prepare_four_center_image(context, g%exponents, h%exponents, g%image, h%image, &
                                                    rc, pq2, hfx%potential_parameter, max_l)
                     IF (derivatives) THEN
                        CALL contract_image_derivatives(context, lmin, lmax, &
                                                        [g%exponents%ipgf, g%exponents%jpgf, h%exponents%ipgf, h%exponents%jpgf], &
                                                        cart(:, :, :, slot_ac, 1), cart(:, :, :, slot_bd, 2), &
                                                        contraction_bound, eps_force, g_image, work)
                        CYCLE
                     END IF
                     CALL accumulate_eri4_shell(context, lmin, lmax, block, ba%contraction(:, ia), bb%contraction(:, ib), &
                                                bc%contraction(:, ic), bd%contraction(:, id), g%exponents, h%exponents, &
                                                max_contraction, eps, estimate, neri, scratch(:, 1), scratch(:, 2), scratch(:, 3))
                  END DO
               END DO
               IF (derivatives) CYCLE
               IF (print_info) output%primitive = output%primitive + neri
               IF (estimate < eps) CYCLE
               fa = ba%first_sgf(1, ia)
               fb = bb%first_sgf(1, ib)
               fc = bc%first_sgf(1, ic)
               fd = bd%first_sgf(1, id)
               rec%n = [ma, mb, mc, md]
               rec%density_offset = start + fb - 1 + (fd - 1)*nb
               rec%density_ld = nb
               rec%exchange_offset = fa + (fc - 1)*na
               IF (ASSOCIATED(page)) THEN
                  CALL store_eri_block(page, bytes_left, rec, eri)
                  IF (.NOT. ASSOCIATED(page)) output%cache%resume = [iab, icd, si, sj]
               END IF
               IF (print_info) THEN
                  output%spherical = output%spherical + SIZE(block, KIND=int_8)
                  IF (ASSOCIATED(page)) output%incore = output%incore + SIZE(block, KIND=int_8)
               END IF
               CALL contract_eri_block(rec, eri, pairs%density, kwork, na)
            END DO
         END DO
      END SUBROUTINE add_shell_quartets
   END SUBROUTINE contract_image_pairs

! **************************************************************************************************
!> \brief Transform a shell pair of the real image density to primitive Cartesian Gaussians.
!> \param pairs packed, directed density blocks
!> \param ip atom-pair image
!> \param ba basis on the first center
!> \param bc basis on the second center
!> \param ia first shell set
!> \param ic second shell set
!> \param slots image and shell indices and spin norms in this thread's cache
!> \param cart Cartesian density blocks by spin and cache slot
!> \param slot index of the requested Cartesian density block
! **************************************************************************************************
   SUBROUTINE cartesian_density(pairs, ip, ba, bc, ia, ic, slots, cart, slot)
      TYPE(image_pairs_type), INTENT(IN), TARGET :: pairs
      INTEGER, INTENT(IN) :: ip, ia, ic
      TYPE(hfx_basis_type), INTENT(IN) :: ba, bc
      TYPE(density_slot_type), INTENT(INOUT) :: slots(:)
      REAL(dp), CONTIGUOUS, INTENT(INOUT) :: cart(:, :, :, :)
      INTEGER, INTENT(OUT) :: slot

      INTEGER :: a, c, fa, fc, ma, mc, na, nc, first, spin
      REAL(dp), CONTIGUOUS, POINTER :: density(:, :)

      ! Offset the linear shell-pair index by the density image.
      slot = 1 + INT(MODULO(INT(ip, int_8) + (ia - 1_int_8)*bc%nset + ic, SIZE(cart, 4, KIND=int_8)))
      IF (ALL(slots(slot)%key == [ip, ia, ic])) RETURN
      slots(slot)%key = [ip, ia, ic]
      fa = ba%first_sgf(1, ia)
      fc = bc%first_sgf(1, ic)
      ma = ba%nsgf(ia)
      mc = bc%nsgf(ic)
      na = ba%npgf(ia)*ncoset(ba%lmax(ia))
      nc = bc%npgf(ic)*ncoset(bc%lmax(ic))
      a = ba%nsgf_total
      c = bc%nsgf_total
      first = pairs%offset(ip)
      DO spin = 1, SIZE(cart, 3)
         density(1:a, 1:c) => pairs%density(first:first + a*c - 1, spin)
         CALL decontraction(density(fa:fa + ma - 1, fc:fc + mc - 1), cart(:, :, spin, slot), &
                            ba%sphi(:, fa:fa + ma - 1), na, ma, bc%sphi(:, fc:fc + mc - 1), nc, mc)
         IF (ALLOCATED(pairs%pnorm)) slots(slot)%pnorm(spin) = SUM(ABS(cart(:na, :nc, spin, slot)))
      END DO
   END SUBROUTINE cartesian_density

! **************************************************************************************************
!> \brief Contract the same spherical shell quartet with each spin density.
!> \param rec shell dimensions and starting offsets
!> \param eri contracted ERIs in A,B,C,D order
!> \param density directed density blocks for this SCF iteration
!> \param exchange local exchange block in Fortran order
!> \param ld leading dimension of the exchange block
! **************************************************************************************************
   PURE SUBROUTINE contract_eri_block(rec, eri, density, exchange, ld)
      TYPE(kp_eri_record_type), INTENT(IN)               :: rec
      REAL(dp), INTENT(IN) :: eri(rec%n(1), rec%n(2), rec%n(3), *)
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: density(:, :)
      REAL(dp), CONTIGUOUS, INTENT(INOUT)                :: exchange(:, :)
      INTEGER, INTENT(IN)                                :: ld

      INTEGER                                            :: b, c, d, ispin, k, p

      DO ispin = 1, SIZE(density, 2)
         DO d = 1, rec%n(4)
            p = rec%density_offset + (d - 1)*rec%density_ld
            DO c = 1, rec%n(3)
               k = rec%exchange_offset + (c - 1)*ld
               DO b = 1, rec%n(2)
                  exchange(k:k + rec%n(1) - 1, ispin) = exchange(k:k + rec%n(1) - 1, ispin) + &
                                                        eri(:, b, c, d)*density(p + b - 1, ispin)
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE contract_eri_block

! **************************************************************************************************
!> \brief Replay the stored prefix, in the original summation order, with the current density.
!> \param row records for one physical AC image
!> \param density directed density blocks for this SCF iteration
!> \param exchange local exchange block
!> \param ld leading dimension of the exchange block
! **************************************************************************************************
   SUBROUTINE replay_eri_row(row, density, exchange, ld)
      TYPE(kp_eri_row_type), INTENT(IN), TARGET          :: row
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: density(:, :)
      REAL(dp), CONTIGUOUS, INTENT(INOUT)                :: exchange(:, :)
      INTEGER, INTENT(IN)                                :: ld

      INTEGER                                            :: i, p
      TYPE(kp_eri_page_type), POINTER                    :: page

      page => row%first
      DO
         p = 1
         DO i = 1, page%nrecord
            CALL contract_eri_block(page%record(i), page%value(p:), density, exchange, ld)
            p = p + PRODUCT(page%record(i)%n)
         END DO
         IF (.NOT. ALLOCATED(page%next)) EXIT
         page => page%next
      END DO
   END SUBROUTINE replay_eri_row

! **************************************************************************************************
!> \brief Append a shell quartet, reserving memory on this rank only when a new page is needed.
!> \param page current write cursor, disassociated when the quartet cannot be stored
!> \param bytes_left shared rank budget remaining after workspaces and previously allocated pages
!> \param rec shell dimensions and offsets
!> \param eri contiguous shell integrals
! **************************************************************************************************
   SUBROUTINE store_eri_block(page, bytes_left, rec, eri)
      TYPE(kp_eri_page_type), INTENT(INOUT), POINTER     :: page
      INTEGER(int_8), INTENT(INOUT)                      :: bytes_left
      TYPE(kp_eri_record_type), INTENT(IN)               :: rec
      REAL(dp), INTENT(IN)                               :: eri(:)

      INTEGER                                            :: n, nr, nv, stat
      INTEGER(int_8)                                     :: bytes, header
      LOGICAL                                            :: fits
      REAL(dp), ALLOCATABLE                              :: values(:)
      TYPE(kp_eri_record_type), ALLOCATABLE              :: records(:)

      n = PRODUCT(rec%n)
      fits = .FALSE.
      IF (ALLOCATED(page%value)) THEN
         fits = page%nrecord < SIZE(page%record) .AND. n <= SIZE(page%value) - page%nvalue
      END IF
      IF (.NOT. fits) THEN
         ! Grow both buffers according to actual use. No previous page is copied during growth.
         nr = 2*MAX(8, MIN(page%nrecord, SHIFTR(HUGE(nr), 1)))
         nv = MAX(n, 2*MAX(32, MIN(page%nvalue, SHIFTR(HUGE(nv), 1))))
         header = MERGE(INT(STORAGE_SIZE(page)/8, int_8), 0_int_8, ALLOCATED(page%value))
!$OMP CRITICAL(hfx_kp_eri_page)
         DO
            bytes = header + INT(nr, int_8)*(STORAGE_SIZE(rec)/8) + INT(nv, int_8)*dp_size
            IF (bytes <= bytes_left) EXIT
            IF (nr == 1 .AND. nv == n) EXIT
            nr = MAX(1, nr/2)
            nv = MAX(n, nv/2)
         END DO
         fits = bytes <= bytes_left
         IF (fits) bytes_left = bytes_left - bytes
!$OMP END CRITICAL(hfx_kp_eri_page)
         IF (.NOT. fits) THEN
            NULLIFY (page)
            RETURN
         END IF
         ALLOCATE (records(nr), STAT=stat)
         IF (stat == 0) ALLOCATE (values(nv), STAT=stat)
         IF (stat == 0 .AND. ALLOCATED(page%value)) THEN
            ALLOCATE (page%next, STAT=stat)
            IF (stat == 0) page => page%next
         END IF
         IF (stat /= 0) THEN
!$OMP CRITICAL(hfx_kp_eri_page)
            bytes_left = bytes_left + bytes
!$OMP END CRITICAL(hfx_kp_eri_page)
            NULLIFY (page)
            RETURN
         END IF
         CALL MOVE_ALLOC(records, page%record)
         CALL MOVE_ALLOC(values, page%value)
      END IF
      page%nrecord = page%nrecord + 1
      page%record(page%nrecord) = rec
      page%value(page%nvalue + 1:page%nvalue + n) = eri(:n)
      page%nvalue = page%nvalue + n
   END SUBROUTINE store_eri_block
END MODULE hfx_four_center_kp
