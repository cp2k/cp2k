!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Calculation of the local pseudopotential contribution to the core Hamiltonian
!>         <a|V(local)|b> = <a|Sum e^a*rc**2|b>
!> \par History
!>      - core_ppnl refactored from qs_core_hamiltonian [Joost VandeVondele, 2008-11-01]
!>      - adapted for PPL [jhu, 2009-02-23]
!>      - OpenMP added [Iain Bethune, Fiona Reid, 2013-11-13]
!>      - Bug fix: correct orbital pointer range [07.2014,JGH]
!>      - k-point aware [07.2015,JGH]
!>      - Extended by the derivatives for DFPT [Sandra Luber, Edward Ditler, 2021]
! **************************************************************************************************
MODULE core_ppl

   USE ai_contraction, ONLY: force_trace
   USE ai_overlap_ppl, ONLY: ecploc_integral, &
                             ppl_integral, &
                             ppl_integral_ri
   USE atomic_kind_types, ONLY: atomic_kind_type, &
                                get_atomic_kind_set
   USE basis_set_types, ONLY: gto_basis_set_p_type, &
                              gto_basis_set_type
   USE block_p_types, ONLY: block_p_type
   USE cp_dbcsr_api, ONLY: dbcsr_add, &
                           dbcsr_get_block_p, &
                           dbcsr_p_type
   USE external_potential_types, ONLY: get_potential, &
                                       gth_potential_type, &
                                       sgp_potential_type
   USE gamma, ONLY: init_md_ftable
   USE grpp_methods, ONLY: build_core_grpp, &
                           has_grpp
   USE kinds, ONLY: dp, &
                    int_8
   USE lri_environment_types, ONLY: lri_kind_type
   USE orbital_pointers, ONLY: init_orbital_pointers, &
                               ncoset
   USE particle_types, ONLY: particle_type
   USE qs_force_types, ONLY: qs_force_type
   USE qs_kind_types, ONLY: get_qs_kind, &
                            get_qs_kind_set, &
                            qs_kind_type
   USE qs_neighbor_list_types, ONLY: get_iterator_info, &
                                     neighbor_list_iterator_create, &
                                     neighbor_list_iterator_p_type, &
                                     neighbor_list_iterator_release, &
                                     neighbor_list_set_p_type, &
                                     nl_set_sub_iterator, &
                                     nl_sub_iterate
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
   USE semilocal_ecp, ONLY: ecp_packet, ecp_prefer_device, ecp_prepare_device, ecp_submit, ecp_finish
#endif
   USE semilocal_ecp, ONLY: &
      ecp_cache, ecp_center, ecp_collect, ecp_compress, ecp_cost, ecp_evaluate, ecp_init, &
      ecp_plan, ecp_rule_cache, ecp_store_projection, ecp_work
   USE upf_local_integrals, ONLY: upf_local_init, &
                                  upf_local_matrix, &
                                  upf_local_ri
   USE util, ONLY: sort
   USE virial_methods, ONLY: virial_pair_force
   USE virial_types, ONLY: virial_type

!$ USE OMP_LIB, ONLY: omp_get_max_threads, omp_get_thread_num, omp_get_num_threads
!$ USE OMP_LIB, ONLY: omp_lock_kind, &
!$                    omp_init_lock, omp_set_lock, &
!$                    omp_unset_lock, omp_destroy_lock

#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'core_ppl'

   PUBLIC :: build_core_ppl, build_core_ppl_ri

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param matrix_h ...
!> \param matrix_p ...
!> \param force ...
!> \param virial ...
!> \param calculate_forces ...
!> \param use_virial ...
!> \param nder ...
!> \param qs_kind_set ...
!> \param atomic_kind_set ...
!> \param particle_set ...
!> \param sab_orb ...
!> \param sac_ppl ...
!> \param nimages ...
!> \param cell_to_index ...
!> \param basis_type ...
!> \param deltaR Weighting factors of the derivatives wrt. nuclear positions
!> \param atcore ...
!> \param cache Displacement-dependent angular projections shared with the force build.
!> \param rules Radial rules shared by all centres of each ECP kind.
!> \param gth_only Integrate GTH centers only, retaining the orbital bases of all kinds.
! **************************************************************************************************
   SUBROUTINE build_core_ppl(matrix_h, matrix_p, force, virial, calculate_forces, use_virial, nder, &
                             qs_kind_set, atomic_kind_set, particle_set, sab_orb, sac_ppl, &
                             nimages, cell_to_index, basis_type, deltaR, atcore, cache, rules, gth_only)

      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_h, matrix_p
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(virial_type), POINTER                         :: virial
      LOGICAL, INTENT(IN)                                :: calculate_forces
      LOGICAL                                            :: use_virial
      INTEGER                                            :: nder
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb, sac_ppl
      INTEGER, INTENT(IN)                                :: nimages
      INTEGER, DIMENSION(:, :, :), OPTIONAL, POINTER     :: cell_to_index
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: deltaR
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: atcore
      TYPE(ecp_cache), ALLOCATABLE, INTENT(INOUT), &
         TARGET                                          :: cache(:)
      TYPE(ecp_rule_cache), ALLOCATABLE, INTENT(INOUT)   :: rules(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: gth_only

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_core_ppl'

      INTEGER :: atom_a, handle, i, iatom, icol, ikind, img, irow, iset, jatom, jkind, jset, &
                 katom, kkind, ldai, ldsab, maxco, maxder, maxl, maxlgto, maxlppl, maxnset, maxsgf, mepos, &
                 n_local, natom, ncoa, ncob, ncomp, nexp_lpot, nexp_max, nexp_ppl, nkind, nloc, nseta, &
                 nsetb, nthread, sgfa, sgfb, slot
      INTEGER, ALLOCATABLE                               :: nct_ppl(:)
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_kind, kind_of
      INTEGER, DIMENSION(3)                              :: cellind
      INTEGER, DIMENSION(:), POINTER                     :: la_max, la_min, lb_max, lb_min, &
                                                            nct_lpot, npgfa, npgfb, nsgfa, nsgfb
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgfa, first_sgfb
      LOGICAL                                            :: do_dR, do_upf, doat, dokp, ecp_local, &
                                                            ecp_semi_local, found, have_upf, &
                                                            lpotextended, only_gaussians, only_gth
      REAL(KIND=dp)                                      :: alpha, dab, dac, dbc, f0, ppl_radius
      REAL(KIND=dp), ALLOCATABLE                         :: ppl_fwork(:, :, :), ppl_work(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: upf_v, work
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: center_block(:, :), hab(:, :, :, :, :), &
                                                            pab(:, :, :, :), upf_da(:, :, :), &
                                                            upf_db(:, :, :)
      REAL(KIND=dp), DIMENSION(3)                        :: disp_a, disp_b, force_a, force_b, rab, &
                                                            rac, rbc
      REAL(KIND=dp), DIMENSION(3, 3)                     :: pv_thread

      PROCEDURE(ppl_integral), POINTER                   :: local_integral
      REAL(KIND=dp), POINTER                             :: destination(:, :), value(:, :), density(:, :)
      REAL(KIND=dp), POINTER                             :: response(:, :, :), upf_left(:, :, :), upf_right(:, :, :)
      REAL(dp), ALLOCATABLE :: cval_ppl(:, :)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: a_local, alpha_lpot, c_local, cexp_ppl, &
                                                            set_radius_a, set_radius_b
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: cval_lpot, p_block, rpgfa, rpgfb, sphi_a, sphi_b, zeta, zetb
      REAL(dp), ALLOCATABLE :: alpha_ppl(:)
      TYPE(block_p_type)                                 :: blocks(3)
      TYPE(ecp_plan), ALLOCATABLE, TARGET :: plans(:)
      TYPE(ecp_center), ALLOCATABLE, TARGET :: centers(:)
      TYPE(ecp_work) :: scratch
      INTEGER, ALLOCATABLE :: tasks(:), order(:)
      INTEGER :: workers, c, kind, is
      REAL(dp) :: zmax
      REAL(dp), ALLOCATABLE :: cost(:), kind_work(:), kind_width(:)
      INTEGER :: image(3), site, task, ntasks
      REAL(dp) :: ecp_energy
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      TYPE(ecp_packet), ALLOCATABLE, TARGET :: packets(:)
#endif
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_list
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_a, basis_set_b
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: ap_iterator
      REAL(KIND=dp), DIMENSION(SIZE(particle_set))       :: at_thread
      REAL(KIND=dp), DIMENSION(3, SIZE(particle_set))    :: force_thread
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential

!$    INTEGER(kind=omp_lock_kind), &
!$       ALLOCATABLE, DIMENSION(:) :: locks
!$    INTEGER                                            :: lock_num, hash, hash1, hash2
!$    INTEGER(KIND=int_8)                                :: iatom8
!$    INTEGER, PARAMETER                                 :: nlock = 501

      only_gth = .FALSE.
      IF (PRESENT(gth_only)) only_gth = gth_only
      do_dR = PRESENT(deltaR)
      doat = PRESENT(atcore)
      IF ((calculate_forces .OR. doat) .AND. do_dR) THEN
         CPABORT("core_ppl: incompatible options")
      END IF

      MARK_USED(int_8)

      ncomp = MERGE(3, 1, do_dR)

      IF (calculate_forces) THEN
         CALL timeset(routineN//"_forces", handle)
      ELSE
         CALL timeset(routineN, handle)
      END IF

      nkind = SIZE(atomic_kind_set)
      natom = SIZE(particle_set)

      dokp = (nimages > 1)

      IF (dokp) THEN
         IF (PRESENT(cell_to_index)) THEN
            CPASSERT(ASSOCIATED(cell_to_index))
         ELSE
            CPABORT("Missing cell_to_index for k-point calculation")
         END IF
      END IF

      IF (calculate_forces .OR. doat) THEN
         IF (SIZE(matrix_p, 1) == 2) THEN
            DO img = 1, nimages
               CALL dbcsr_add(matrix_p(1, img)%matrix, matrix_p(2, img)%matrix, &
                              alpha_scalar=1.0_dp, beta_scalar=1.0_dp)
               CALL dbcsr_add(matrix_p(2, img)%matrix, matrix_p(1, img)%matrix, &
                              alpha_scalar=-2.0_dp, beta_scalar=1.0_dp)
            END DO
         END IF
      END IF
      force_thread = 0.0_dp
      at_thread = 0.0_dp

      maxder = ncoset(nder)

      CALL get_qs_kind_set(qs_kind_set, maxco=maxco, maxlgto=maxlgto, &
                           maxsgf=maxsgf, maxnset=maxnset, maxlppl=maxlppl, &
                           basis_type=basis_type)

      maxl = MAX(maxlgto, maxlppl)
      CALL init_orbital_pointers(2*maxl + 2*nder + 1)
      ! ecploc_integral calls fgamma up to order la + lb + 2; the table must not grow inside the
      ! parallel region below, where other threads read it
      CALL init_md_ftable(2*maxlgto + 2)

      ldsab = MAX(maxco, ncoset(maxlppl), maxsgf, maxlppl)
      ldai = ncoset(maxl + nder + 1)

      nexp_max = 30
      ALLOCATE (basis_set_list(nkind), plans(nkind))
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), sgp_potential=sgp_potential)
         IF (.NOT. only_gth .AND. ASSOCIATED(sgp_potential)) THEN
            nexp_max = MAX(nexp_max, sgp_potential%nloc)
            CALL ecp_init(plans(ikind), sgp_potential, maxlgto + MERGE(1, 0, calculate_forces), &
                          prepare_forces=.NOT. calculate_forces)
         END IF
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=basis_set_a, basis_type=basis_type)
         IF (ASSOCIATED(basis_set_a)) THEN
            basis_set_list(ikind)%gto_basis_set => basis_set_a
         ELSE
            NULLIFY (basis_set_list(ikind)%gto_basis_set)
         END IF
      END DO

      have_upf = .FALSE.
      IF (.NOT. only_gth) CALL prepare_upf_local(qs_kind_set, 2*maxlgto + 1, have_upf)

      pv_thread = 0.0_dp

      nthread = 1
!$    nthread = omp_get_max_threads()

      IF (ANY(plans%ready)) THEN
         ALLOCATE (centers(natom), tasks(natom))
         IF (ALLOCATED(cache)) THEN
            IF (SIZE(cache) /= natom) DEALLOCATE (cache)
         END IF
         IF (.NOT. ALLOCATED(cache)) ALLOCATE (cache(natom))
         IF (ALLOCATED(rules)) THEN
            IF (SIZE(rules) /= nkind) DEALLOCATE (rules)
         END IF
         IF (.NOT. ALLOCATED(rules)) ALLOCATE (rules(nkind))
      END IF

      ! iterator for basis/potential list
      CALL neighbor_list_iterator_create(ap_iterator, sac_ppl, search=.TRUE., nthread=nthread)

!$OMP PARALLEL &
!$OMP DEFAULT (NONE) &
!$OMP SHARED  (ap_iterator, basis_set_list, calculate_forces, use_virial, &
!$OMP          matrix_h, matrix_p, atomic_kind_set, qs_kind_set, particle_set, &
!$OMP          sab_orb, sac_ppl, nthread, ncoset, nkind, cell_to_index, nexp_max, &
!$OMP          ldsab, maxnset, maxder, ncomp, do_dR, deltaR, doat, only_gth, &
!$OMP          maxlgto, nder, maxco, dokp, locks, natom, have_upf, plans, centers, tasks, ntasks, cache, rules) &
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
!$OMP SHARED (packets) &
#endif
!$OMP PRIVATE (scratch, TASK, ecp_energy) &
!$OMP PRIVATE (workers, c, kind, is, zmax, order, cost, kind_work, kind_width) &
!$OMP PRIVATE (ikind, jkind, iatom, jatom, rab, basis_set_a, basis_set_b, &
!$OMP          first_sgfa, la_max, la_min, npgfa, nsgfa, sphi_a, &
!$OMP          zeta, first_sgfb, lb_max, lb_min, npgfb, nsetb, rpgfb, set_radius_b, sphi_b, &
!$OMP          zetb, dab, irow, icol, blocks, found, iset, ncoa, lock_num, &
!$OMP          sgfa, jset, ncob, sgfb, nsgfb, p_block, work, pab, hab, center_block, disp_a, disp_b, &
!$OMP          value, density, response, upf_left, upf_right, kkind, nseta, &
!$OMP          gth_potential, sgp_potential, alpha, cexp_ppl, lpotextended, &
!$OMP          ppl_radius, nexp_lpot, nexp_ppl, alpha_ppl, alpha_lpot, nct_ppl, &
!$OMP          nct_lpot, cval_ppl, cval_lpot, rac, dac, rbc, dbc, &
!$OMP          set_radius_a,  rpgfa, force_a, force_b, ppl_fwork, mepos, &
!$OMP          slot, f0, katom, ppl_work, cellind, img, ecp_local, ecp_semi_local, &
!$OMP          nloc, n_local, a_local, c_local, &
!$OMP          only_gaussians, image, site, &
!$OMP          ldai, hash, hash1, hash2, iatom8, do_upf, upf_v, upf_da, upf_db, local_integral, destination) &
!$OMP REDUCTION (+ : pv_thread, force_thread, at_thread )

!$OMP SINGLE
!$    ALLOCATE (locks(nlock))
!$OMP END SINGLE

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_init_lock(locks(lock_num))
!$    END DO
!$OMP END DO

      mepos = 0
!$    mepos = omp_get_thread_num()

      ALLOCATE (alpha_ppl(nexp_max), nct_ppl(nexp_max), cval_ppl(4, nexp_max))
      ALLOCATE (work(ldsab, ldsab), hab(ldsab, ldsab, ncomp, maxnset, maxnset))
      IF (doat) ALLOCATE (center_block(ldsab, ldsab))
      IF (have_upf) THEN
         ALLOCATE (upf_v(ldsab, ldsab))
         IF (calculate_forces .OR. do_dR) ALLOCATE (upf_da(ldsab, ldsab, 3), upf_db(ldsab, ldsab, 3))
      END IF
      ldai = ncoset(2*maxlgto + 2*nder)
      ALLOCATE (ppl_work(ldai, ldai, MAX(maxder, 2*maxlgto + 2*nder + 1)))
      IF (calculate_forces .OR. doat) THEN
         ALLOCATE (pab(maxco, maxco, maxnset, maxnset))
      END IF
      IF (calculate_forces .OR. do_dR) THEN
         ldai = ncoset(maxlgto)
         ALLOCATE (ppl_fwork(ldai, ldai, MAX(4, maxder)))
      END IF

      ! Disassociated pointers denote absent optional arguments to the integral kernels.
      NULLIFY (value, response, density, upf_left, upf_right)
      disp_a = 0.0_dp
      disp_b = 0.0_dp

!$OMP DO SCHEDULE(GUIDED)
      DO slot = 1, sab_orb(1)%nl_size
         ikind = sab_orb(1)%nlist_task(slot)%ikind
         jkind = sab_orb(1)%nlist_task(slot)%jkind
         iatom = sab_orb(1)%nlist_task(slot)%iatom
         jatom = sab_orb(1)%nlist_task(slot)%jatom
         cellind(:) = sab_orb(1)%nlist_task(slot)%cell(:)
         rab(1:3) = sab_orb(1)%nlist_task(slot)%r(1:3)

         basis_set_a => basis_set_list(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_a)) CYCLE
         basis_set_b => basis_set_list(jkind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_b)) CYCLE

         ! basis ikind
         first_sgfa => basis_set_a%first_sgf
         la_max => basis_set_a%lmax
         la_min => basis_set_a%lmin
         npgfa => basis_set_a%npgf
         nseta = basis_set_a%nset
         nsgfa => basis_set_a%nsgf_set
         rpgfa => basis_set_a%pgf_radius
         set_radius_a => basis_set_a%set_radius
         sphi_a => basis_set_a%sphi
         zeta => basis_set_a%zet
         ! basis jkind
         first_sgfb => basis_set_b%first_sgf
         lb_max => basis_set_b%lmax
         lb_min => basis_set_b%lmin
         npgfb => basis_set_b%npgf
         nsetb = basis_set_b%nset
         nsgfb => basis_set_b%nsgf_set
         rpgfb => basis_set_b%pgf_radius
         set_radius_b => basis_set_b%set_radius
         sphi_b => basis_set_b%sphi
         zetb => basis_set_b%zet

         dab = SQRT(SUM(rab*rab))

         IF (dokp) THEN
            img = cell_to_index(cellind(1), cellind(2), cellind(3))
         ELSE
            img = 1
         END IF

         ! *** Use the symmetry of the first derivatives ***
         IF (iatom == jatom) THEN
            f0 = 1.0_dp
         ELSE
            f0 = 2.0_dp
         END IF

         ! *** Create matrix blocks for a new matrix block column ***
         IF (iatom <= jatom) THEN
            irow = iatom
            icol = jatom
         ELSE
            irow = jatom
            icol = iatom
         END IF
!$       iatom8 = INT(irow - 1, int_8)*INT(natom, int_8) + INT(icol, int_8)
!$       hash1 = INT(MOD(iatom8, INT(nlock, int_8)) + 1)
         DO i = 1, ncomp
            CALL dbcsr_get_block_p(matrix_h(i, img)%matrix, irow, icol, blocks(i)%block, found)
            CPASSERT(found)
         END DO
         NULLIFY (p_block)
         IF (calculate_forces .OR. doat) THEN
            CALL dbcsr_get_block_p(matrix_p(1, img)%matrix, irow, icol, p_block, found)
            IF (ASSOCIATED(p_block)) THEN
               DO iset = 1, nseta
                  ncoa = npgfa(iset)*ncoset(la_max(iset))
                  sgfa = first_sgfa(1, iset)
                  DO jset = 1, nsetb
                     ncob = npgfb(jset)*ncoset(lb_max(jset))
                     sgfb = first_sgfb(1, jset)

                     ! *** Decontract density matrix block ***
                     IF (iatom <= jatom) THEN
                        work(1:ncoa, 1:nsgfb(jset)) = MATMUL(sphi_a(1:ncoa, sgfa:sgfa + nsgfa(iset) - 1), &
                                                             p_block(sgfa:sgfa + nsgfa(iset) - 1, sgfb:sgfb + nsgfb(jset) - 1))
                     ELSE
                        work(1:ncoa, 1:nsgfb(jset)) = MATMUL(sphi_a(1:ncoa, sgfa:sgfa + nsgfa(iset) - 1), &
                                                       TRANSPOSE(p_block(sgfb:sgfb + nsgfb(jset) - 1, sgfa:sgfa + nsgfa(iset) - 1)))
                     END IF

                     pab(1:ncoa, 1:ncob, iset, jset) = MATMUL(work(1:ncoa, 1:nsgfb(jset)), &
                                                              TRANSPOSE(sphi_b(1:ncob, sgfb:sgfb + nsgfb(jset) - 1)))
                  END DO
               END DO
            ELSE
               pab = 0.0_dp
            END IF
         END IF

         hab = 0.0_dp

         ! loop over all kinds for pseudopotential atoms
         DO kkind = 1, nkind

            CALL get_qs_kind(qs_kind_set(kkind), gth_potential=gth_potential, &
                             sgp_potential=sgp_potential)
            IF (only_gth) THEN
               IF (.NOT. ASSOCIATED(gth_potential) .OR. qs_kind_set(kkind)%ghost) CYCLE
               IF (gth_potential%nexp_ppl == 0 .AND. .NOT. gth_potential%lpotextended) CYCLE
            END IF
            ecp_semi_local = .FALSE.
            do_upf = .FALSE.
            only_gaussians = .TRUE.
            IF (ASSOCIATED(gth_potential)) THEN
               CALL get_potential(potential=gth_potential, &
                                  alpha_ppl=alpha, cexp_ppl=cexp_ppl, &
                                  lpot_present=lpotextended, ppl_radius=ppl_radius)
               nexp_ppl = 1
               alpha_ppl(1) = alpha
               nct_ppl(1) = SIZE(cexp_ppl)
               cval_ppl(1:nct_ppl(1), 1) = cexp_ppl(1:nct_ppl(1))
               IF (lpotextended) THEN
                  CALL get_potential(potential=gth_potential, &
                                     nexp_lpot=nexp_lpot, alpha_lpot=alpha_lpot, nct_lpot=nct_lpot, &
                                     cval_lpot=cval_lpot)
                  CPASSERT(nexp_lpot < nexp_max)
                  nexp_ppl = nexp_lpot + 1
                  alpha_ppl(2:nexp_lpot + 1) = alpha_lpot(1:nexp_lpot)
                  nct_ppl(2:nexp_lpot + 1) = nct_lpot(1:nexp_lpot)
                  DO i = 1, nexp_lpot
                     cval_ppl(1:nct_lpot(i), i + 1) = cval_lpot(1:nct_lpot(i), i)
                  END DO
               END IF
            ELSE IF (ASSOCIATED(sgp_potential)) THEN
               CALL get_potential(potential=sgp_potential, ecp_local=ecp_local, ecp_semi_local=ecp_semi_local, &
                                  ppl_radius=ppl_radius)
               do_upf = ALLOCATED(sgp_potential%upf_data)
               IF (do_upf) THEN
                  CPASSERT(.NOT. ecp_local .AND. .NOT. ecp_semi_local)
               ELSE IF (ecp_local) THEN
                  nloc = sgp_potential%nloc
                  nexp_ppl = nloc
                  nct_ppl(1:nloc) = sgp_potential%nrloc(:nloc)
                  alpha_ppl(1:nloc) = sgp_potential%bloc(:nloc)
                  cval_ppl(1, 1:nloc) = sgp_potential%aloc(:nloc)
                  only_gaussians = .FALSE.
               ELSE
                  CALL get_potential(potential=sgp_potential, n_local=n_local, a_local=a_local, c_local=c_local)
                  nexp_ppl = n_local
                  CPASSERT(nexp_ppl <= nexp_max)
                  nct_ppl(1:n_local) = 1
                  alpha_ppl(1:n_local) = a_local(1:n_local)
                  cval_ppl(1, 1:n_local) = c_local(1:n_local)
               END IF
               IF (ecp_local .AND. .NOT. plans(kkind)%ready) THEN
                  IF (SUM(ABS(sgp_potential%aloc(:nloc))) < 1.0e-12_dp) CYCLE
               END IF
            ELSE
               CYCLE
            END IF

            local_integral => ppl_integral
            IF (.NOT. only_gaussians) local_integral => ecploc_integral
            CALL nl_set_sub_iterator(ap_iterator, ikind, kkind, iatom, mepos=mepos)

            DO WHILE (nl_sub_iterate(ap_iterator, mepos=mepos) == 0)

               CALL get_iterator_info(ap_iterator, mepos=mepos, jatom=katom, r=rac)
               IF (do_dR) THEN
                  disp_a = deltaR(:, iatom) - deltaR(:, katom)
                  disp_b = deltaR(:, jatom) - deltaR(:, katom)
                  IF (.NOT. (ANY(ABS(disp_a) > 0.0_dp) .OR. ANY(ABS(disp_b) > 0.0_dp))) CYCLE
               END IF

               dac = SQRT(SUM(rac*rac))
               rbc(:) = rac(:) - rab(:)
               dbc = SQRT(SUM(rbc*rbc))
               IF ((MAXVAL(set_radius_a(:)) + ppl_radius < dac) .OR. &
                   (MAXVAL(set_radius_b(:)) + ppl_radius < dbc)) THEN
                  CYCLE
               END IF

               IF (plans(kkind)%ready) THEN
                  CALL get_iterator_info(ap_iterator, mepos=mepos, cell=image)
!$                hash = MOD(katom - 1, nlock) + 1
!$                CALL omp_set_lock(locks(hash))
                  IF (do_dR) THEN
                     CALL ecp_collect(centers(katom), kkind, [iatom, jatom], cellind, image, rac, rbc, dab, &
                                      basis_set_a, basis_set_b, blocks(1)%block, p_block, blocks(2)%block, &
                                      blocks(3)%block, disp_a, disp_b)
                  ELSE
                     CALL ecp_collect(centers(katom), kkind, [iatom, jatom], cellind, image, rac, rbc, dab, &
                                      basis_set_a, basis_set_b, blocks(1)%block, p_block)
                  END IF
!$                CALL omp_unset_lock(locks(hash))
               END IF

               DO iset = 1, nseta
                  IF (set_radius_a(iset) + ppl_radius < dac) CYCLE
                  ncoa = npgfa(iset)*ncoset(la_max(iset))
                  DO jset = 1, nsetb
                     IF (set_radius_b(jset) + ppl_radius < dbc) CYCLE
                     IF (set_radius_a(iset) + set_radius_b(jset) < dab) CYCLE
                     ncob = npgfb(jset)*ncoset(lb_max(jset))

                     IF (do_dR) THEN
                        response => hab(:, :, :, iset, jset)
                     ELSE IF (doat) THEN
                        center_block(:ncoa, :ncob) = 0.0_dp
                        value => center_block
                     ELSE
                        value => hab(:, :, 1, iset, jset)
                     END IF
                     IF (calculate_forces) density => pab(:, :, iset, jset)

                     IF (do_upf) THEN
                        IF (ALLOCATED(upf_da)) THEN
                           upf_left => upf_da(:ncoa, :ncob, :)
                           upf_right => upf_db(:ncoa, :ncob, :)
                        END IF
                        CALL upf_local_matrix(sgp_potential%upf_local, &
                                              la_max(iset), zeta(:npgfa(iset), iset), &
                                              lb_max(jset), zetb(:npgfb(jset), jset), rab, rac, &
                                              upf_v(:ncoa, :ncob), upf_left, upf_right)
                        IF (do_dR) THEN
                           DO i = 1, 3
                              response(:ncoa, :ncob, i) = response(:ncoa, :ncob, i) + &
                                                          upf_left(:, :, i)*disp_a(i) + upf_right(:, :, i)*disp_b(i)
                           END DO
                        ELSE
                           value(:ncoa, :ncob) = value(:ncoa, :ncob) + upf_v(:ncoa, :ncob)
                        END IF
                        IF (calculate_forces) THEN
                           CALL force_trace(force_a, upf_left, density, ncoa, ncob, 3)
                           CALL force_trace(force_b, upf_right, density, ncoa, ncob, 3)
                        END IF
                     ELSE
                        CALL local_integral( &
                           la_max(iset), la_min(iset), npgfa(iset), &
                           rpgfa(:, iset), zeta(:, iset), &
                           lb_max(jset), lb_min(jset), npgfb(jset), &
                           rpgfb(:, jset), zetb(:, jset), &
                           nexp_ppl, alpha_ppl, nct_ppl, cval_ppl, ppl_radius, &
                           rab, dab, rac, dac, rbc, dbc, value, ppl_work, density, force_a, force_b, ppl_fwork, &
                           response, disp_a, disp_b)
                     END IF

                     IF (calculate_forces) THEN
                        ! The potential-center derivative follows from translational invariance.
                        force_thread(:, iatom) = force_thread(:, iatom) + f0*force_a
                        force_thread(:, jatom) = force_thread(:, jatom) + f0*force_b
                        force_thread(:, katom) = force_thread(:, katom) - f0*(force_a + force_b)
                        IF (use_virial) THEN
                           CALL virial_pair_force(pv_thread, f0, force_a, rac)
                           CALL virial_pair_force(pv_thread, f0, force_b, rbc)
                        END IF
                     END IF
                     IF (doat) THEN
                        at_thread(katom) = at_thread(katom) + f0*SUM(center_block(:ncoa, :ncob)*pab(:ncoa, :ncob, iset, jset))
                        hab(:ncoa, :ncob, 1, iset, jset) = hab(:ncoa, :ncob, 1, iset, jset) + center_block(:ncoa, :ncob)
                     END IF
                  END DO
               END DO
            END DO
         END DO

         DO iset = 1, nseta
            ncoa = npgfa(iset)*ncoset(la_max(iset))
            sgfa = first_sgfa(1, iset)
            DO jset = 1, nsetb
               ncob = npgfb(jset)*ncoset(lb_max(jset))
               sgfb = first_sgfb(1, jset)
!$             IF (iatom <= jatom) THEN
!$                hash2 = MOD((iset - 1)*nsetb + jset, nlock) + 1
!$             ELSE
!$                hash2 = MOD((jset - 1)*nseta + iset, nlock) + 1
!$             END IF
!$             hash = MOD(hash1 + hash2, nlock) + 1
               DO i = 1, ncomp
                  work(:ncoa, :nsgfb(jset)) = MATMUL(hab(:ncoa, :ncob, i, iset, jset), &
                                                     sphi_b(:ncob, sgfb:sgfb + nsgfb(jset) - 1))
                  destination => blocks(i)%block
!$                CALL omp_set_lock(locks(hash))
                  IF (iatom <= jatom) THEN
                     CALL dgemm("T", "N", nsgfa(iset), nsgfb(jset), ncoa, 1.0_dp, &
                                sphi_a(1, sgfa), SIZE(sphi_a, 1), work(1, 1), SIZE(work, 1), &
                                1.0_dp, destination(sgfa, sgfb), SIZE(destination, 1))
                  ELSE
                     CALL dgemm("T", "N", nsgfb(jset), nsgfa(iset), ncoa, 1.0_dp, &
                                work(1, 1), SIZE(work, 1), sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                                1.0_dp, destination(sgfb, sgfa), SIZE(destination, 1))
                  END IF
!$                CALL omp_unset_lock(locks(hash))
               END DO
            END DO
         END DO
      END DO ! slot
!$OMP END DO

      ! All local blocks are complete. Different centres may update the same
      ! Hamiltonian element, but the images and their gradients are private.
      IF (ALLOCATED(centers)) THEN
!$OMP SINGLE
         workers = 1
!$       workers = omp_get_num_threads()
         ntasks = COUNT(centers%npair > 0)
         ALLOCATE (order(ntasks), cost(ntasks), kind_work(nkind), kind_width(nkind))
         tasks(:ntasks) = PACK([(c, c=1, natom)], centers%npair > 0)
         ! Start the expensive centres first to reduce the tail of the dynamic loop.
         kind_work = 0.0_dp
         kind_width = 0.0_dp
         DO c = 1, ntasks
            kind = centers(tasks(c))%kind
            cost(c) = -ecp_cost(centers(tasks(c)), plans(kind))
            kind_work(kind) = kind_work(kind) - cost(c)
            kind_width(kind) = kind_width(kind) + SQRT(-cost(c)/plans(kind)%angular%nproj)
         END DO
         zmax = 0.0_dp
         DO kind = 1, nkind
            IF (.NOT. ASSOCIATED(basis_set_list(kind)%gto_basis_set)) CYCLE
            basis_set_a => basis_set_list(kind)%gto_basis_set
            DO is = 1, basis_set_a%nset
               zmax = MAX(zmax, MAXVAL(basis_set_a%zet(:basis_set_a%npgf(is), is)))
            END DO
         END DO
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
         IF (ANY(plans%use_device)) THEN
            ! CPU integration can compress individual channels, including for displacement response.
            IF (.NOT. do_dR .AND. ecp_prefer_device(centers, plans, workers)) THEN
               ALLOCATE (packets(ntasks))
            ELSE
               plans%use_device = .FALSE.
            END IF
         END IF
#endif
         DO kind = 1, nkind
            IF (kind_work(kind) == 0.0_dp) CYCLE
            CALL get_qs_kind(qs_kind_set(kind), sgp_potential=sgp_potential)
            CALL ecp_compress(plans(kind), sgp_potential, zmax, kind_work(kind)/workers, &
                              columns=kind_width(kind)/workers, cache=rules(kind))
         END DO
         IF (ntasks > 1) THEN
            CALL sort(cost, ntasks, order)
            tasks(:ntasks) = tasks(order)
         END IF
         DEALLOCATE (order, cost, kind_work, kind_width)
!$OMP END SINGLE
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
         IF (ALLOCATED(packets)) THEN
!$OMP DO SCHEDULE(DYNAMIC, 1)
            DO task = 1, ntasks
               katom = tasks(task)
               kkind = centers(katom)%kind
               CALL get_qs_kind(qs_kind_set(kkind), sgp_potential=sgp_potential)
               CALL ecp_prepare_device(centers(katom), plans(kkind), sgp_potential, calculate_forces, packets(task), cache(katom))
            END DO
!$OMP END DO
!$OMP SINGLE
            CALL ecp_submit(packets)
!$OMP END SINGLE
         END IF
#endif
!$OMP DO SCHEDULE(DYNAMIC, 1)
         DO task = 1, ntasks
            katom = tasks(task)
            kkind = centers(katom)%kind
            CALL get_qs_kind(qs_kind_set(kkind), sgp_potential=sgp_potential)
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
            IF (ALLOCATED(packets)) THEN
               CALL ecp_finish(centers(katom), plans(kkind), sgp_potential, calculate_forces, ecp_energy, scratch, packets(task))
            ELSE
               CALL ecp_evaluate(centers(katom), plans(kkind), sgp_potential, calculate_forces, ecp_energy, scratch, cache(katom))
            END IF
#else
            CALL ecp_evaluate(centers(katom), plans(kkind), sgp_potential, calculate_forces, ecp_energy, scratch, cache(katom))
#endif
            IF (.NOT. (calculate_forces .OR. do_dR)) CALL ecp_store_projection(cache(katom), centers(katom))
            IF (doat) at_thread(katom) = at_thread(katom) + ecp_energy
            IF (calculate_forces) THEN
               DO site = 1, centers(katom)%count
                  iatom = centers(katom)%sites(site)%atom
                  force_a = centers(katom)%sites(site)%gradient
                  force_thread(:, iatom) = force_thread(:, iatom) + force_a
                  force_thread(:, katom) = force_thread(:, katom) - force_a
                  IF (use_virial) CALL virial_pair_force(pv_thread, 1.0_dp, force_a, centers(katom)%sites(site)%r)
               END DO
            END IF
            DEALLOCATE (centers(katom)%sites, centers(katom)%pairs)
         END DO
!$OMP END DO
      END IF

      DEALLOCATE (work, ppl_work, hab)
      IF (ALLOCATED(center_block)) DEALLOCATE (center_block)
      IF (ALLOCATED(ppl_fwork)) DEALLOCATE (ppl_fwork)
      IF (ALLOCATED(upf_v)) DEALLOCATE (upf_v)
      IF (ALLOCATED(upf_da)) DEALLOCATE (upf_da, upf_db)
      IF (calculate_forces .OR. doat) THEN
         DEALLOCATE (pab)
      END IF

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_destroy_lock(locks(lock_num))
!$    END DO
!$OMP END DO

!$OMP SINGLE
!$    DEALLOCATE (locks)
!$OMP END SINGLE NOWAIT

      DEALLOCATE (alpha_ppl, nct_ppl, cval_ppl)
!$OMP END PARALLEL

      CALL neighbor_list_iterator_release(ap_iterator)

      IF (ALLOCATED(centers)) DEALLOCATE (centers)
      IF (calculate_forces .AND. ALLOCATED(cache)) DEALLOCATE (cache)
      DEALLOCATE (basis_set_list)

      ! The scalar outer-core correction uses the total density before UKS restoration.
      IF (.NOT. only_gth .AND. has_grpp(qs_kind_set)) THEN
         CALL build_core_grpp(matrix_h, matrix_p, force, virial, calculate_forces, use_virial, &
                              qs_kind_set, atomic_kind_set, sab_orb, sac_ppl, nimages, cell_to_index, &
                              basis_type, .FALSE., deltaR, atcore)
      END IF

      IF (calculate_forces .OR. doat) THEN
         ! *** If LSD, then recover alpha density and beta density     ***
         ! *** from the total density (1) and the spin density (2)     ***
         IF (SIZE(matrix_p, 1) == 2) THEN
            DO img = 1, nimages
               CALL dbcsr_add(matrix_p(1, img)%matrix, matrix_p(2, img)%matrix, &
                              alpha_scalar=0.5_dp, beta_scalar=0.5_dp)
               CALL dbcsr_add(matrix_p(2, img)%matrix, matrix_p(1, img)%matrix, &
                              alpha_scalar=-1.0_dp, beta_scalar=1.0_dp)
            END DO
         END IF
      END IF

      IF (calculate_forces) THEN
         CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)
!$OMP DO
         DO iatom = 1, natom
            atom_a = atom_of_kind(iatom)
            ikind = kind_of(iatom)
            force(ikind)%gth_ppl(:, atom_a) = force(ikind)%gth_ppl(:, atom_a) + force_thread(:, iatom)
         END DO
!$OMP END DO
         DEALLOCATE (atom_of_kind, kind_of)
      END IF
      IF (doat) THEN
         atcore(1:natom) = atcore(1:natom) + at_thread(1:natom)
      END IF

      IF (calculate_forces .AND. use_virial) THEN
         virial%pv_ppl = virial%pv_ppl + pv_thread
         virial%pv_virial = virial%pv_virial + pv_thread
      END IF

      CALL timestop(handle)

   END SUBROUTINE build_core_ppl

! **************************************************************************************************
!> \brief ...
!> \param lri_ppl_coef ...
!> \param force ...
!> \param virial ...
!> \param calculate_forces ...
!> \param use_virial ...
!> \param qs_kind_set ...
!> \param atomic_kind_set ...
!> \param particle_set ...
!> \param sac_ppl ...
!> \param basis_type ...
! **************************************************************************************************
   SUBROUTINE build_core_ppl_ri(lri_ppl_coef, force, virial, calculate_forces, use_virial, &
                                qs_kind_set, atomic_kind_set, particle_set, sac_ppl, &
                                basis_type)

      TYPE(lri_kind_type), DIMENSION(:), POINTER         :: lri_ppl_coef
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(virial_type), POINTER                         :: virial
      LOGICAL, INTENT(IN)                                :: calculate_forces
      LOGICAL                                            :: use_virial
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sac_ppl
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_core_ppl_ri'
      INTEGER, PARAMETER                                 :: nexp_max = 30

      INTEGER :: atom_a, handle, i, iatom, ikind, iset, katom, kkind, maxco, maxlgto, maxsgf, &
                 n_local, natom, ncoa, nexp_lpot, nexp_ppl, nfun, nkind, nloc, nseta, sgfa, sgfb, slot
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_kind, kind_of
      INTEGER, DIMENSION(1:10)                           :: nrloc
      INTEGER, DIMENSION(:), POINTER                     :: la_max, la_min, nct_lpot, npgfa, nsgfa
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgfa
      INTEGER, DIMENSION(nexp_max)                       :: nct_ppl
      LOGICAL                                            :: do_upf, ecp_local, ecp_semi_local, &
                                                            lpotextended
      REAL(KIND=dp)                                      :: alpha, dac, ppl_radius
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: va, work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dva, dvas
      REAL(KIND=dp), DIMENSION(1:10)                     :: aloc, bloc
      REAL(KIND=dp), DIMENSION(3)                        :: force_a, rac
      REAL(KIND=dp), DIMENSION(3, 3)                     :: pv_thread
      REAL(KIND=dp), DIMENSION(4, nexp_max)              :: cval_ppl
      REAL(KIND=dp), DIMENSION(:), POINTER               :: a_local, alpha_lpot, c_local, cexp_ppl, &
                                                            set_radius_a
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: bcon, cval_lpot, rpgfa, sphi_a, zeta
      REAL(KIND=dp), DIMENSION(nexp_max)                 :: alpha_ppl
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_list
      TYPE(gto_basis_set_type), POINTER                  :: basis_set
      REAL(KIND=dp), DIMENSION(3, SIZE(particle_set))    :: force_thread
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential

!$    INTEGER(kind=omp_lock_kind), &
!$       ALLOCATABLE, DIMENSION(:) :: locks
!$    INTEGER                                            :: lock_num, hash
!$    INTEGER, PARAMETER                                 :: nlock = 501

      IF (calculate_forces) THEN
         CALL timeset(routineN//"_forces", handle)
      ELSE
         CALL timeset(routineN, handle)
      END IF

      nkind = SIZE(atomic_kind_set)
      natom = SIZE(particle_set)

      force_thread = 0.0_dp
      pv_thread = 0.0_dp
      CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)

      ALLOCATE (basis_set_list(nkind))
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=basis_set, basis_type=basis_type)
         IF (ASSOCIATED(basis_set)) THEN
            basis_set_list(ikind)%gto_basis_set => basis_set
         ELSE
            NULLIFY (basis_set_list(ikind)%gto_basis_set)
         END IF
      END DO

      CALL get_qs_kind_set(qs_kind_set, maxco=maxco, maxsgf=maxsgf, maxlgto=maxlgto, basis_type=basis_type)
      CALL prepare_upf_local(qs_kind_set, maxlgto + 1)

!$OMP PARALLEL &
!$OMP DEFAULT (NONE) &
!$OMP SHARED  (maxco,maxsgf,basis_set_list,calculate_forces,lri_ppl_coef,qs_kind_set,&
!$OMP          locks,natom,use_virial,virial,ncoset,atom_of_kind,sac_ppl) &
!$OMP PRIVATE (ikind,kkind,iatom,katom,atom_a,rac,va,dva,dvas,basis_set,slot,&
!$OMP          first_sgfa,la_max,la_min,npgfa,nseta,nsgfa,rpgfa,set_radius_a,lock_num,&
!$OMP          sphi_a,zeta,gth_potential,sgp_potential,alpha,cexp_ppl,lpotextended,ppl_radius,&
!$OMP          nexp_ppl,alpha_ppl,nct_ppl,cval_ppl,nloc,n_local,nrloc,a_local,aloc,bloc,c_local,nfun,work,&
!$OMP          hash,dac,force_a,iset,sgfa,sgfb,ncoa,bcon,cval_lpot,nct_lpot,alpha_lpot,nexp_lpot,&
!$OMP          ecp_local,ecp_semi_local,do_upf) &
!$OMP REDUCTION (+ : pv_thread, force_thread )

!$OMP SINGLE
!$    ALLOCATE (locks(nlock))
!$OMP END SINGLE

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_init_lock(locks(lock_num))
!$    END DO
!$OMP END DO

      ALLOCATE (va(maxco), work(maxsgf))
      IF (calculate_forces) THEN
         ALLOCATE (dva(maxco, 3), dvas(maxco, 3))
      END IF

!$OMP DO SCHEDULE(GUIDED)
      DO slot = 1, sac_ppl(1)%nl_size

         ikind = sac_ppl(1)%nlist_task(slot)%ikind
         kkind = sac_ppl(1)%nlist_task(slot)%jkind
         iatom = sac_ppl(1)%nlist_task(slot)%iatom
         katom = sac_ppl(1)%nlist_task(slot)%jatom
         rac(1:3) = sac_ppl(1)%nlist_task(slot)%r(1:3)
         atom_a = atom_of_kind(iatom)

         basis_set => basis_set_list(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set)) CYCLE

         ! basis ikind
         first_sgfa => basis_set%first_sgf
         la_max => basis_set%lmax
         la_min => basis_set%lmin
         npgfa => basis_set%npgf
         nseta = basis_set%nset
         nsgfa => basis_set%nsgf_set
         nfun = basis_set%nsgf
         rpgfa => basis_set%pgf_radius
         set_radius_a => basis_set%set_radius
         sphi_a => basis_set%sphi
         zeta => basis_set%zet

         CALL get_qs_kind(qs_kind_set(kkind), gth_potential=gth_potential, &
                          sgp_potential=sgp_potential)
         ecp_semi_local = .FALSE.
         do_upf = .FALSE.
         IF (ASSOCIATED(gth_potential)) THEN
            CALL get_potential(potential=gth_potential, &
                               alpha_ppl=alpha, cexp_ppl=cexp_ppl, &
                               lpot_present=lpotextended, ppl_radius=ppl_radius)
            nexp_ppl = 1
            alpha_ppl(1) = alpha
            nct_ppl(1) = SIZE(cexp_ppl)
            cval_ppl(1:nct_ppl(1), 1) = cexp_ppl(1:nct_ppl(1))
            IF (lpotextended) THEN
               CALL get_potential(potential=gth_potential, &
                                  nexp_lpot=nexp_lpot, alpha_lpot=alpha_lpot, nct_lpot=nct_lpot, cval_lpot=cval_lpot)
               CPASSERT(nexp_lpot < nexp_max)
               nexp_ppl = nexp_lpot + 1
               alpha_ppl(2:nexp_lpot + 1) = alpha_lpot(1:nexp_lpot)
               nct_ppl(2:nexp_lpot + 1) = nct_lpot(1:nexp_lpot)
               DO i = 1, nexp_lpot
                  cval_ppl(1:nct_lpot(i), i + 1) = cval_lpot(1:nct_lpot(i), i)
               END DO
            END IF
         ELSE IF (ASSOCIATED(sgp_potential)) THEN
            CALL get_potential(potential=sgp_potential, ecp_local=ecp_local, ecp_semi_local=ecp_semi_local, &
                               ppl_radius=ppl_radius)
            CPASSERT(.NOT. ecp_semi_local)
            do_upf = ALLOCATED(sgp_potential%upf_data)
            IF (do_upf) THEN
               CPASSERT(.NOT. ecp_local)
            ELSE IF (ecp_local) THEN
               CALL get_potential(potential=sgp_potential, nloc=nloc, nrloc=nrloc, aloc=aloc, bloc=bloc)
               IF (SUM(ABS(aloc(1:nloc))) < 1.0e-12_dp) CYCLE
               nexp_ppl = nloc
               CPASSERT(nexp_ppl <= nexp_max)
               nct_ppl(1:nloc) = nrloc(1:nloc)
               alpha_ppl(1:nloc) = bloc(1:nloc)
               cval_ppl(1, 1:nloc) = aloc(1:nloc)
            ELSE
               CALL get_potential(potential=sgp_potential, n_local=n_local, a_local=a_local, c_local=c_local)
               nexp_ppl = n_local
               CPASSERT(nexp_ppl <= nexp_max)
               nct_ppl(1:n_local) = 1
               alpha_ppl(1:n_local) = a_local(1:n_local)
               cval_ppl(1, 1:n_local) = c_local(1:n_local)
            END IF
         ELSE
            CYCLE
         END IF

         dac = SQRT(SUM(rac*rac))
         IF ((MAXVAL(set_radius_a(:)) + ppl_radius < dac)) CYCLE
         IF (calculate_forces) force_a = 0.0_dp
         work(1:nfun) = 0.0_dp

         DO iset = 1, nseta
            IF (set_radius_a(iset) + ppl_radius < dac) CYCLE
            ! integrals
            ncoa = npgfa(iset)*ncoset(la_max(iset))
            IF (do_upf) THEN
               IF (calculate_forces) THEN
                  CALL upf_local_ri(sgp_potential%upf_local, la_max(iset), zeta(:npgfa(iset), iset), &
                                    rac, va(:ncoa), dva(:ncoa, :))
               ELSE
                  CALL upf_local_ri(sgp_potential%upf_local, la_max(iset), zeta(:npgfa(iset), iset), rac, va(:ncoa))
               END IF
            ELSE IF (calculate_forces) THEN
               va = 0.0_dp
               dva = 0.0_dp
               CALL ppl_integral_ri( &
                  la_max(iset), la_min(iset), npgfa(iset), rpgfa(:, iset), zeta(:, iset), &
                  nexp_ppl, alpha_ppl, nct_ppl, cval_ppl, ppl_radius, &
                  -rac, dac, va, dva)
            ELSE
               va = 0.0_dp
               CALL ppl_integral_ri( &
                  la_max(iset), la_min(iset), npgfa(iset), rpgfa(:, iset), zeta(:, iset), &
                  nexp_ppl, alpha_ppl, nct_ppl, cval_ppl, ppl_radius, &
                  -rac, dac, va)
            END IF
            ! contraction
            sgfa = first_sgfa(1, iset)
            sgfb = sgfa + nsgfa(iset) - 1
            ncoa = npgfa(iset)*ncoset(la_max(iset))
            bcon => sphi_a(1:ncoa, sgfa:sgfb)
            work(sgfa:sgfb) = MATMUL(TRANSPOSE(bcon), va(1:ncoa))
            IF (calculate_forces) THEN
               dvas(1:nsgfa(iset), 1:3) = MATMUL(TRANSPOSE(bcon), dva(1:ncoa, 1:3))
               force_a(1) = force_a(1) + SUM(lri_ppl_coef(ikind)%acoef(atom_a, sgfa:sgfb)*dvas(1:nsgfa(iset), 1))
               force_a(2) = force_a(2) + SUM(lri_ppl_coef(ikind)%acoef(atom_a, sgfa:sgfb)*dvas(1:nsgfa(iset), 2))
               force_a(3) = force_a(3) + SUM(lri_ppl_coef(ikind)%acoef(atom_a, sgfa:sgfb)*dvas(1:nsgfa(iset), 3))
            END IF
         END DO
!$       hash = MOD(iatom, nlock) + 1
!$       CALL omp_set_lock(locks(hash))
         lri_ppl_coef(ikind)%v_int(atom_a, 1:nfun) = lri_ppl_coef(ikind)%v_int(atom_a, 1:nfun) + work(1:nfun)
!$       CALL omp_unset_lock(locks(hash))
         IF (calculate_forces) THEN
            force_thread(1, iatom) = force_thread(1, iatom) + force_a(1)
            force_thread(2, iatom) = force_thread(2, iatom) + force_a(2)
            force_thread(3, iatom) = force_thread(3, iatom) + force_a(3)
            force_thread(1, katom) = force_thread(1, katom) - force_a(1)
            force_thread(2, katom) = force_thread(2, katom) - force_a(2)
            force_thread(3, katom) = force_thread(3, katom) - force_a(3)
            IF (use_virial) THEN
               CALL virial_pair_force(pv_thread, 1.0_dp, force_a, rac)
            END IF
         END IF
      END DO

      DEALLOCATE (va, work)
      IF (calculate_forces) THEN
         DEALLOCATE (dva, dvas)
      END IF

!$OMP END PARALLEL

      IF (calculate_forces) THEN
         DO iatom = 1, natom
            atom_a = atom_of_kind(iatom)
            ikind = kind_of(iatom)
            force(ikind)%gth_ppl(1, atom_a) = force(ikind)%gth_ppl(1, atom_a) + force_thread(1, iatom)
            force(ikind)%gth_ppl(2, atom_a) = force(ikind)%gth_ppl(2, atom_a) + force_thread(2, iatom)
            force(ikind)%gth_ppl(3, atom_a) = force(ikind)%gth_ppl(3, atom_a) + force_thread(3, iatom)
         END DO
      END IF
      DEALLOCATE (atom_of_kind, kind_of)

      IF (calculate_forces .AND. use_virial) THEN
         virial%pv_ppl = virial%pv_ppl + pv_thread
         virial%pv_virial = virial%pv_virial + pv_thread
      END IF

      DEALLOCATE (basis_set_list)

      CALL timestop(handle)

   END SUBROUTINE build_core_ppl_ri

! **************************************************************************************************

! **************************************************************************************************
!> \brief Initialize immutable native local-potential caches before OpenMP work.
!> \param qs_kind_set Atomic kinds with original UPF data.
!> \param degree Maximum Cartesian product degree required by the caller.
!> \param have_upf Whether any kind uses the native local operator.
! **************************************************************************************************
   SUBROUTINE prepare_upf_local(qs_kind_set, degree, have_upf)
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      INTEGER, INTENT(IN)                                :: degree
      LOGICAL, INTENT(OUT), OPTIONAL                     :: have_upf

      INTEGER                                            :: ikind
      TYPE(sgp_potential_type), POINTER                  :: potential

      IF (PRESENT(have_upf)) have_upf = .FALSE.
      DO ikind = 1, SIZE(qs_kind_set)
         CALL get_qs_kind(qs_kind_set(ikind), sgp_potential=potential)
         IF (.NOT. ASSOCIATED(potential)) CYCLE
         IF (.NOT. ALLOCATED(potential%upf_data)) CYCLE
         IF (PRESENT(have_upf)) have_upf = .TRUE.
         IF (potential%upf_local%radial%degree < degree) THEN
            CALL upf_local_init(potential%upf_data, potential%alpha_core_charge, degree, potential%upf_local)
         END IF
      END DO
   END SUBROUTINE prepare_upf_local

END MODULE core_ppl
