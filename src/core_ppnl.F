!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Calculation of the non-local pseudopotential contribution to the core Hamiltonian
!>         <a|V(non-local)|b> = <a|p(l,i)>*h(i,j)*<p(l,j)|b>
!> \par History
!>      - refactered from qs_core_hamiltian [Joost VandeVondele, 2008-11-01]
!>      - full rewrite [jhu, 2009-01-23]
!>      - Extended by the derivatives for DFPT [Sandra Luber, Edward Ditler, 2021]
! **************************************************************************************************
MODULE core_ppnl
   USE ai_overlap, ONLY: overlap
   USE atomic_kind_types, ONLY: atomic_kind_type, &
                                get_atomic_kind_set
   USE basis_set_types, ONLY: gto_basis_set_p_type, &
                              gto_basis_set_type
   USE block_p_types, ONLY: block_p_type
   USE cp_dbcsr_api, ONLY: dbcsr_add, &
                           dbcsr_get_block_p, &
                           dbcsr_p_type
   USE external_potential_types, ONLY: gth_potential_p_type, &
                                       gth_potential_type, &
                                       sgp_potential_p_type, &
                                       sgp_potential_type
   USE kinds, ONLY: dp, &
                    int_8
   USE orbital_pointers, ONLY: coset, &
                               indco, &
                               init_orbital_pointers, &
                               nco, &
                               ncoset
   USE particle_types, ONLY: particle_type
   USE qs_force_types, ONLY: qs_force_type
   USE qs_kind_types, ONLY: get_qs_kind, &
                            get_qs_kind_set, &
                            qs_kind_type
   USE qs_neighbor_list_types, ONLY: neighbor_list_set_p_type
   USE sap_kind_types, ONLY: alist_type, &
                             clist_type, &
                             get_alist, &
                             ppnl_negligible, &
                             release_sap_int, &
                             sap_int_type, &
                             sap_sort
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
   USE ecp_gpu, ONLY: cp2k_ecp_release
#endif
   USE upf_projector_integrals, ONLY: upf_projector_init, &
                                      upf_projector_overlap, &
                                      upf_projector_type
   USE virial_methods, ONLY: virial_pair_force
   USE virial_types, ONLY: virial_type

!$ USE OMP_LIB, ONLY: omp_lock_kind, &
!$                    omp_init_lock, omp_set_lock, &
!$                    omp_unset_lock, omp_destroy_lock

#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'core_ppnl'

   PUBLIC :: build_core_ppnl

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
!> \param sap_ppnl ...
!> \param eps_ppnl ...
!> \param nimages ...
!> \param cell_to_index ...
!> \param basis_type ...
!> \param deltaR Weighting factors of the derivatives wrt. nuclear positions
!> \param matrix_l ...
!> \param atcore ...
!> \param matrix_p_l real-space matrices p^α(R), (α, image), of the force of Σ_α Σ_R Σ_μν p^α_μν(R) L^α_μν(R)
!>        with the stored blocks of matrix_l; needs matrix_l and calculate_forces
! **************************************************************************************************
   SUBROUTINE build_core_ppnl(matrix_h, matrix_p, force, virial, calculate_forces, use_virial, nder, &
                              qs_kind_set, atomic_kind_set, particle_set, sab_orb, sap_ppnl, eps_ppnl, &
                              nimages, cell_to_index, basis_type, deltaR, matrix_l, atcore, matrix_p_l)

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
         POINTER                                         :: sab_orb, sap_ppnl
      REAL(KIND=dp), INTENT(IN)                          :: eps_ppnl
      INTEGER, INTENT(IN)                                :: nimages
      INTEGER, DIMENSION(:, :, :), OPTIONAL, POINTER     :: cell_to_index
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: deltaR
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_l
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: atcore
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_p_l

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_core_ppnl'
      INTEGER, PARAMETER                                 :: min_device_moments = 8192

      INTEGER :: atom_a, first_col, handle, i, i_dim, iac, iatom, ib, ibc, icol, ikind, ilist, &
         img, irow, iset, j, jatom, jb, jkind, jneighbor, kac, katom, kbc, kkind, l, lc_max, &
         lc_min, ldai, ldsab, lppnl, maxco, maxder, maxl, maxlgto, maxlppnl, maxppnl, maxsgf, na, &
         natom, nb, ncoa, ncoc, ncol, nkind, nlist, nneighbor, nnl, np, nppnl, nprjc, nrow, nseta, &
         nsgfa, prjc, sgfa, slot
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_kind, kind_of
      INTEGER, DIMENSION(3)                              :: cell_b, cell_c
      INTEGER, DIMENSION(:), POINTER                     :: la_max, la_min, npgfa, nprj_ppnl, &
                                                            nsgf_seta
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgfa
      LOGICAL                                            :: do_dR, do_gth, do_kp, do_soc, &
                                                            do_soc_force, do_upf, doat, found, &
                                                            ppnl_present, scalar_active, soc_active
      REAL(KIND=dp)                                      :: dac, disp_col, disp_row, f0, ppnl_radius
      REAL(KIND=dp), ALLOCATABLE                         :: upf_int(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: radp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: sab, work, work_l
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: ai_work
      REAL(KIND=dp), DIMENSION(1)                        :: rprjc, zetc
      REAL(KIND=dp), DIMENSION(3)                        :: fa, fb, force_col, force_row, rac
      REAL(KIND=dp), DIMENSION(3, 3)                     :: pv_thread
      REAL(KIND=dp), DIMENSION(:), POINTER               :: a_nl, alpha_ppnl, hprj, set_radius_a
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: col_weighted, cprj, destination, &
                                                            h_block, p_block, row_weighted, rpgfa, &
                                                            sphi_a, vprj_ppnl, wprj_ppnl, zeta
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: col_overlap, row_overlap
      REAL(KIND=dp), POINTER                             :: energy
      REAL(KIND=dp), TARGET                              :: atk
      TYPE(alist_type), POINTER                          :: alist_ac, alist_bc
      TYPE(block_p_type)                                 :: angular_blocks(3), response_blocks(3), &
                                                            soc_density(3)
      TYPE(clist_type), POINTER                          :: a_edge, b_edge, clist, col_edge, row_edge
      TYPE(gth_potential_p_type), DIMENSION(:), POINTER  :: gpotential
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      REAL(KIND=dp), DIMENSION(SIZE(particle_set))       :: at_thread
      REAL(KIND=dp), DIMENSION(3, SIZE(particle_set))    :: force_thread
      TYPE(sap_int_type), DIMENSION(:), POINTER          :: sap_int
      TYPE(sgp_potential_p_type), DIMENSION(:), POINTER  :: spotential
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential
      TYPE(upf_projector_type), POINTER                  :: upf

! Radial nodes times primitives times Bessel orders. Below this work
! estimate the launch and transfers can outweigh offloading the moments.

!$    INTEGER(kind=omp_lock_kind), &
!$       ALLOCATABLE, DIMENSION(:) :: locks
!$    INTEGER(KIND=int_8)                                :: iatom8
!$    INTEGER                                            :: lock_num, hash
!$    INTEGER, PARAMETER                                 :: nlock = 501

      do_dR = .FALSE.
      IF (PRESENT(deltaR)) do_dR = .TRUE.
      doat = .FALSE.
      IF (PRESENT(atcore)) doat = .TRUE.
      IF ((calculate_forces .OR. doat) .AND. do_dR) THEN
         CPABORT("core_ppl: incompatible options")
      END IF

      IF (calculate_forces) THEN
         CALL timeset(routineN//"_forces", handle)
      ELSE
         CALL timeset(routineN, handle)
      END IF

      do_soc = PRESENT(matrix_l)
      do_soc_force = PRESENT(matrix_p_l)
      IF (do_soc_force .AND. .NOT. (do_soc .AND. calculate_forces .AND. nder == 1)) THEN
         CPABORT("core_ppnl: matrix_p_l needs matrix_l, calculate_forces and nder = 1")
      END IF

      ppnl_present = ASSOCIATED(sap_ppnl)

      IF (ppnl_present) THEN

         nkind = SIZE(atomic_kind_set)
         natom = SIZE(particle_set)

         do_kp = (nimages > 1)

         IF (do_kp) THEN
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

         maxder = ncoset(nder)

         CALL get_qs_kind_set(qs_kind_set, &
                              maxco=maxco, &
                              maxlgto=maxlgto, &
                              maxsgf=maxsgf, &
                              maxlppnl=maxlppnl, &
                              maxppnl=maxppnl, &
                              basis_type=basis_type)

         maxl = MAX(maxlgto, maxlppnl)
         CALL init_orbital_pointers(maxl + nder + 1)

         ldsab = MAX(maxco, ncoset(maxlppnl), maxsgf, maxppnl)
         ldai = ncoset(maxl + nder + 1)

         ! sap_int needs to be shared as multiple threads need to access this
         ALLOCATE (sap_int(nkind*nkind))
         DO i = 1, nkind*nkind
            NULLIFY (sap_int(i)%alist, sap_int(i)%asort, sap_int(i)%aindex)
            sap_int(i)%nalist = 0
         END DO

         ! Set up direct access to basis and potential
         ALLOCATE (basis_set(nkind), gpotential(nkind), spotential(nkind))
         DO ikind = 1, nkind
            CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set, basis_type=basis_type)
            IF (ASSOCIATED(orb_basis_set)) THEN
               basis_set(ikind)%gto_basis_set => orb_basis_set
            ELSE
               NULLIFY (basis_set(ikind)%gto_basis_set)
            END IF
            CALL get_qs_kind(qs_kind_set(ikind), gth_potential=gth_potential, sgp_potential=sgp_potential)
            NULLIFY (gpotential(ikind)%gth_potential)
            NULLIFY (spotential(ikind)%sgp_potential)
            IF (ASSOCIATED(gth_potential)) THEN
               gpotential(ikind)%gth_potential => gth_potential
               IF (do_soc .AND. (.NOT. gth_potential%soc)) THEN
                  CPABORT("Spin-orbit coupling selected, but GTH potential without SOC parameters provided")
               END IF
            ELSE IF (ASSOCIATED(sgp_potential)) THEN
               spotential(ikind)%sgp_potential => sgp_potential
               IF (ALLOCATED(sgp_potential%upf_data)) THEN
                  IF (sgp_potential%upf_data%number_of_proj > 0) THEN
                     IF (sgp_potential%upf_projectors%degree < maxlgto + nder) THEN
                        CALL upf_projector_init(sgp_potential%upf_data, maxlgto + nder, sgp_potential%upf_projectors)
                     END IF
                  END IF
               END IF
               IF (do_soc .AND. ALLOCATED(sgp_potential%upf_data)) THEN
                  IF (.NOT. ALLOCATED(sgp_potential%upf_projectors%d_so)) THEN
                     CPABORT("SOC needs fully relativistic NC UPFs")
                  END IF
               END IF
            END IF
         END DO

         ! Prepend projector images in reverse order to retain the neighbor list order in each bucket.
         DO slot = sap_ppnl(1)%nl_size, 1, -1

            ikind = sap_ppnl(1)%nlist_task(slot)%ikind
            kkind = sap_ppnl(1)%nlist_task(slot)%jkind
            iatom = sap_ppnl(1)%nlist_task(slot)%iatom
            katom = sap_ppnl(1)%nlist_task(slot)%jatom
            nlist = sap_ppnl(1)%nlist_task(slot)%nlist
            ilist = sap_ppnl(1)%nlist_task(slot)%ilist
            nneighbor = sap_ppnl(1)%nlist_task(slot)%nnode

            iac = ikind + nkind*(kkind - 1)
            IF (.NOT. ASSOCIATED(basis_set(ikind)%gto_basis_set)) CYCLE
            IF (.NOT. ASSOCIATED(gpotential(kkind)%gth_potential) .AND. &
                .NOT. ASSOCIATED(spotential(kkind)%sgp_potential)) CYCLE
            IF (.NOT. ASSOCIATED(sap_int(iac)%alist)) THEN
               sap_int(iac)%a_kind = ikind
               sap_int(iac)%p_kind = kkind
               sap_int(iac)%nalist = nlist
               ALLOCATE (sap_int(iac)%alist(nlist))
               DO i = 1, nlist
                  NULLIFY (sap_int(iac)%alist(i)%clist)
                  sap_int(iac)%alist(i)%aatom = 0
                  sap_int(iac)%alist(i)%nclist = 0
               END DO
            END IF
            alist_ac => sap_int(iac)%alist(ilist)
            IF (.NOT. ASSOCIATED(alist_ac%clist)) THEN
               alist_ac%aatom = iatom
               alist_ac%nclist = nneighbor
               ALLOCATE (alist_ac%clist(nneighbor))
               alist_ac%clist(:)%catom = 0
               ! A power-of-two table needs at most two buckets per neighbor.
               ALLOCATE (alist_ac%image_head(0:MASKR(BIT_SIZE(nneighbor) - LEADZ(nneighbor))), &
                         alist_ac%image_next(nneighbor), SOURCE=0)
            END IF
            jneighbor = sap_ppnl(1)%nlist_task(slot)%inode
            i = projector_bucket(alist_ac, katom, sap_ppnl(1)%nlist_task(slot)%cell)
            alist_ac%image_next(jneighbor) = alist_ac%image_head(i)
            alist_ac%image_head(i) = jneighbor
         END DO

         ! Calculate the overlap integrals <a|p>
!$OMP PARALLEL &
!$OMP DEFAULT (NONE) &
!$OMP SHARED  (basis_set, gpotential, spotential, maxder, ncoset, &
!$OMP          sap_ppnl, sap_int, nkind, ldsab, ldai, maxsgf, nder, nco, do_soc ) &
!$OMP PRIVATE (ikind, kkind, iatom, katom, nlist, ilist, nneighbor, jneighbor, &
!$OMP          cell_c, rac, iac, first_sgfa, la_max, la_min, npgfa, nseta, nsgfa, nsgf_seta, &
!$OMP          slot, sphi_a, zeta, cprj, hprj, lppnl, nppnl, nprj_ppnl, &
!$OMP          do_upf, upf, upf_int, &
!$OMP          clist, iset, ncoa, sgfa, prjc, work, work_l, sab, ai_work, nprjc, &
!$OMP          ppnl_radius, ncoc, rpgfa, first_col, vprj_ppnl, wprj_ppnl, i, j, l, do_gth, &
!$OMP          set_radius_a, rprjc, dac, lc_max, lc_min, zetc, alpha_ppnl, &
!$OMP          na, nb, np, nnl, a_nl, radp, ib, jb)

         ALLOCATE (sab(ldsab, ldsab*maxder), work(ldsab, ldsab*maxder))
         sab = 0.0_dp
         ALLOCATE (ai_work(ldai, ldai, ncoset(nder + 1)))
         ai_work = 0.0_dp
         IF (do_soc) ALLOCATE (work_l(maxsgf, ldsab))

!$OMP DO SCHEDULE(GUIDED)
         DO slot = 1, sap_ppnl(1)%nl_size

            ikind = sap_ppnl(1)%nlist_task(slot)%ikind
            kkind = sap_ppnl(1)%nlist_task(slot)%jkind
            iatom = sap_ppnl(1)%nlist_task(slot)%iatom
            katom = sap_ppnl(1)%nlist_task(slot)%jatom
            nlist = sap_ppnl(1)%nlist_task(slot)%nlist
            ilist = sap_ppnl(1)%nlist_task(slot)%ilist
            nneighbor = sap_ppnl(1)%nlist_task(slot)%nnode
            jneighbor = sap_ppnl(1)%nlist_task(slot)%inode
            cell_c(:) = sap_ppnl(1)%nlist_task(slot)%cell(:)
            rac(1:3) = sap_ppnl(1)%nlist_task(slot)%r(1:3)

            iac = ikind + nkind*(kkind - 1)
            IF (.NOT. ASSOCIATED(basis_set(ikind)%gto_basis_set)) CYCLE
            ! Get definition of basis set
            first_sgfa => basis_set(ikind)%gto_basis_set%first_sgf
            la_max => basis_set(ikind)%gto_basis_set%lmax
            la_min => basis_set(ikind)%gto_basis_set%lmin
            npgfa => basis_set(ikind)%gto_basis_set%npgf
            nseta = basis_set(ikind)%gto_basis_set%nset
            nsgfa = basis_set(ikind)%gto_basis_set%nsgf
            nsgf_seta => basis_set(ikind)%gto_basis_set%nsgf_set
            rpgfa => basis_set(ikind)%gto_basis_set%pgf_radius
            set_radius_a => basis_set(ikind)%gto_basis_set%set_radius
            sphi_a => basis_set(ikind)%gto_basis_set%sphi
            zeta => basis_set(ikind)%gto_basis_set%zet
            ! Get definition of PP projectors
            do_upf = .FALSE.
            IF (ASSOCIATED(gpotential(kkind)%gth_potential)) THEN
               ! GTH potential
               do_gth = .TRUE.
               alpha_ppnl => gpotential(kkind)%gth_potential%alpha_ppnl
               cprj => gpotential(kkind)%gth_potential%cprj
               lppnl = gpotential(kkind)%gth_potential%lppnl
               nppnl = gpotential(kkind)%gth_potential%nppnl
               nprj_ppnl => gpotential(kkind)%gth_potential%nprj_ppnl
               ppnl_radius = gpotential(kkind)%gth_potential%ppnl_radius
               vprj_ppnl => gpotential(kkind)%gth_potential%vprj_ppnl
               wprj_ppnl => gpotential(kkind)%gth_potential%wprj_ppnl
            ELSE IF (ASSOCIATED(spotential(kkind)%sgp_potential)) THEN
               ! SGP potential
               do_gth = .FALSE.
               nprjc = spotential(kkind)%sgp_potential%nppnl
               IF (nprjc == 0) CYCLE
               do_upf = ALLOCATED(spotential(kkind)%sgp_potential%upf_data)
               IF (do_upf) THEN
                  ! USPP D0 is assembled with the full projector-mediated AO pattern.
                  IF (spotential(kkind)%sgp_potential%upf_data%is_ultrasoft .OR. &
                      spotential(kkind)%sgp_potential%upf_data%is_paw) CYCLE
                  upf => spotential(kkind)%sgp_potential%upf_projectors
                  nppnl = upf%nproj
               ELSE
                  nnl = spotential(kkind)%sgp_potential%n_nonlocal
                  lppnl = spotential(kkind)%sgp_potential%lmax
                  a_nl => spotential(kkind)%sgp_potential%a_nonlocal
                  ppnl_radius = spotential(kkind)%sgp_potential%ppnl_radius
                  ALLOCATE (radp(nnl))
                  radp(:) = ppnl_radius
                  cprj => spotential(kkind)%sgp_potential%cprj_ppnl
                  hprj => spotential(kkind)%sgp_potential%vprj_ppnl
                  nppnl = SIZE(cprj, 2)
               END IF
            ELSE
               CYCLE
            END IF

            dac = SQRT(SUM(rac*rac))
            clist => sap_int(iac)%alist(ilist)%clist(jneighbor)
            clist%catom = katom
            clist%cell = cell_c
            clist%rac = rac
            ALLOCATE (clist%acint(nsgfa, nppnl, maxder), &
                      clist%achint(nsgfa, nppnl, 1))
            clist%acint = 0.0_dp
            clist%achint = 0.0_dp
            IF (do_soc) ALLOCATE (clist%alkint(nsgfa, nppnl, 3), SOURCE=0.0_dp)

            clist%nsgf_cnt = 0
            NULLIFY (clist%sgf_list)
            DO iset = 1, nseta
               ncoa = npgfa(iset)*ncoset(la_max(iset))
               sgfa = first_sgfa(1, iset)
               IF (do_gth) THEN
                  ! GTH potential
                  prjc = 1
                  work = 0.0_dp
                  DO l = 0, lppnl
                     nprjc = nprj_ppnl(l)*nco(l)
                     IF (nprjc == 0) CYCLE
                     rprjc(1) = ppnl_radius
                     IF (set_radius_a(iset) + rprjc(1) < dac) CYCLE
                     lc_max = l + 2*(nprj_ppnl(l) - 1)
                     lc_min = l
                     zetc(1) = alpha_ppnl(l)
                     ncoc = ncoset(lc_max)

                     ! Calculate the primitive overlap integrals
                     CALL overlap(la_max(iset), la_min(iset), npgfa(iset), rpgfa(:, iset), zeta(:, iset), &
                                  lc_max, lc_min, 1, rprjc, zetc, rac, dac, sab, nder, .TRUE., ai_work, ldai)
                     ! Transformation step projector functions (Cartesian -> spherical)
                     na = ncoa
                     nb = nprjc
                     np = ncoc
                     DO i = 1, maxder
                        first_col = (i - 1)*ldsab
                        ! CALL dgemm("N", "N", ncoa, nprjc, ncoc, 1.0_dp, sab(1, first_col + 1), SIZE(sab, 1), &
                        !            cprj(1, prjc), SIZE(cprj, 1), 0.0_dp, work(1, first_col + prjc), ldsab)
                        work(1:na, first_col + prjc:first_col + prjc + nb - 1) = &
                           MATMUL(sab(1:na, first_col + 1:first_col + np), cprj(1:np, prjc:prjc + nb - 1))
                     END DO

                     prjc = prjc + nprjc

                  END DO
                  na = nsgf_seta(iset)
                  nb = nppnl
                  np = ncoa
                  DO i = 1, maxder
                     first_col = (i - 1)*ldsab + 1
                     ! Contraction step (basis functions)
                     ! CALL dgemm("T", "N", nsgf_seta(iset), nppnl, ncoa, 1.0_dp, sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                     !           work(1, first_col), ldsab, 0.0_dp, clist%acint(sgfa, 1, i), nsgfa)
                     clist%acint(sgfa:sgfa + na - 1, 1:nb, i) = &
                        MATMUL(TRANSPOSE(sphi_a(1:np, sgfa:sgfa + na - 1)), work(1:np, first_col:first_col + nb - 1))
                  END DO
                  clist%achint(sgfa:sgfa + na - 1, :, 1) = &
                     MATMUL(clist%acint(sgfa:sgfa + na - 1, :, 1), vprj_ppnl)
                  IF (do_soc) THEN
                     CALL rotate_gth_projectors(clist%acint(:, :, 1), sgfa, na, nprj_ppnl(0:lppnl), wprj_ppnl, &
                                                work_l, clist%alkint)
                  END IF
               ELSE IF (do_upf) THEN
                  na = nsgf_seta(iset)
                  nb = nppnl
                  np = ncoa
                  ALLOCATE (upf_int(np, nb, maxder))
                  CALL upf_projector_overlap(upf, la_max(iset), zeta(:npgfa(iset), iset), &
                                             rac, nder, upf_int, use_device=SIZE(upf%r)*npgfa(iset)* &
                                             (la_max(iset) + nder + upf%lmax + 1) >= min_device_moments)
                  DO i = 1, maxder
                     clist%acint(sgfa:sgfa + na - 1, 1:nb, i) = &
                        MATMUL(TRANSPOSE(sphi_a(1:np, sgfa:sgfa + na - 1)), upf_int(:, :, i))
                  END DO
                  clist%achint(sgfa:sgfa + na - 1, :, 1) = MATMUL(clist%acint(sgfa:sgfa + na - 1, :, 1), upf%d)
                  IF (do_soc) THEN
                     DO i = 1, 3
                        clist%alkint(sgfa:sgfa + na - 1, :, i) = &
                           MATMUL(clist%acint(sgfa:sgfa + na - 1, :, 1), upf%d_so(:, :, i))
                     END DO
                  END IF
                  DEALLOCATE (upf_int)
               ELSE
                  ! SGP potential
                  ! Calculate the primitive overlap integrals
                  CALL overlap(la_max(iset), la_min(iset), npgfa(iset), rpgfa(:, iset), zeta(:, iset), &
                               lppnl, 0, nnl, radp, a_nl, rac, dac, sab, nder, .TRUE., ai_work, ldai)
                  na = nsgf_seta(iset)
                  nb = nppnl
                  np = ncoa
                  DO i = 1, maxder
                     first_col = (i - 1)*ldsab + 1
                     ! Transformation step projector functions (cartesian->spherical)
                     ! CALL dgemm("N", "N", ncoa, nppnl, nprjc, 1.0_dp, sab(1, first_col), ldsab, &
                     !            cprj(1, 1), SIZE(cprj, 1), 0.0_dp, work(1, 1), ldsab)
                     work(1:np, 1:nb) = MATMUL(sab(1:np, first_col:first_col + nprjc - 1), cprj(1:nprjc, 1:nb))
                     ! Contraction step (basis functions)
                     ! CALL dgemm("T", "N", nsgf_seta(iset), nppnl, ncoa, 1.0_dp, sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                     !            work(1, 1), ldsab, 0.0_dp, clist%acint(sgfa, 1, i), nsgfa)
                     clist%acint(sgfa:sgfa + na - 1, 1:nb, i) = &
                        MATMUL(TRANSPOSE(sphi_a(1:np, sgfa:sgfa + na - 1)), work(1:np, 1:nb))
                  END DO
                  ncoc = sgfa + na - 1
                  DO j = 1, nppnl
                     clist%achint(sgfa:ncoc, j, 1) = clist%acint(sgfa:ncoc, j, 1)*hprj(j)
                  END DO
               END IF
            END DO
            clist%maxac = MAXVAL(ABS(clist%acint(:, :, 1)))
            clist%maxach = MAXVAL(ABS(clist%achint(:, :, 1)))
            IF (do_soc) clist%maxalk = MAXVAL(ABS(clist%alkint))
            IF (.NOT. do_gth .AND. .NOT. do_upf) DEALLOCATE (radp)
         END DO

         DEALLOCATE (sab, ai_work, work)
         IF (do_soc) DEALLOCATE (work_l)
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
         CALL cp2k_ecp_release()
#endif
!$OMP END PARALLEL

         ! Set up a sorting index
         CALL sap_sort(sap_int)
         ! All integrals needed have been calculated and stored in sap_int
         ! We now calculate the Hamiltonian matrix elements

         force_thread = 0.0_dp
         at_thread = 0.0_dp
         pv_thread = 0.0_dp

!$OMP PARALLEL &
!$OMP DEFAULT (NONE) &
!$OMP SHARED  (do_kp, basis_set, matrix_h, matrix_l, cell_to_index,&
!$OMP          sab_orb, matrix_p, matrix_p_l, sap_int, nkind, eps_ppnl, force, spotential, &
!$OMP          doat, do_dR, deltaR, &
!$OMP          locks, virial, use_virial, calculate_forces, do_soc, do_soc_force, natom) &
!$OMP PRIVATE (ikind, jkind, iatom, jatom, cell_b, cell_c, &
!$OMP          slot, f0, irow, icol, h_block, lock_num, &
!$OMP          angular_blocks, response_blocks, soc_density, destination, disp_row, disp_col, atk, &
!$OMP          found, p_block, i_dim, iac, ibc, alist_ac, alist_bc, a_edge, b_edge, row_edge, col_edge, &
!$OMP          row_overlap, col_overlap, row_weighted, col_weighted, &
!$OMP          energy, scalar_active, soc_active, &
!$OMP          nrow, ncol, katom, j, fa, fb, force_row, force_col, &
!$OMP          kkind, kac, kbc, i, img, hash, iatom8) &
!$OMP REDUCTION (+ : at_thread, pv_thread, force_thread )

!$OMP SINGLE
!$       ALLOCATE (locks(nlock))
!$OMP END SINGLE

!$OMP DO
!$       DO lock_num = 1, nlock
!$          call omp_init_lock(locks(lock_num))
!$       END DO
!$OMP END DO

         NULLIFY (energy)
         IF (doat) energy => atk

!$OMP DO SCHEDULE(GUIDED)
         DO slot = 1, sab_orb(1)%nl_size

            ikind = sab_orb(1)%nlist_task(slot)%ikind
            jkind = sab_orb(1)%nlist_task(slot)%jkind
            iatom = sab_orb(1)%nlist_task(slot)%iatom
            jatom = sab_orb(1)%nlist_task(slot)%jatom
            cell_b(:) = sab_orb(1)%nlist_task(slot)%cell(:)

            IF (.NOT. ASSOCIATED(basis_set(ikind)%gto_basis_set)) CYCLE
            IF (.NOT. ASSOCIATED(basis_set(jkind)%gto_basis_set)) CYCLE

            ! Use the symmetry of the first derivatives
            IF (iatom == jatom) THEN
               f0 = 1.0_dp
            ELSE
               f0 = 2.0_dp
            END IF

            IF (do_kp) THEN
               img = cell_to_index(cell_b(1), cell_b(2), cell_b(3))
            ELSE
               img = 1
            END IF

            ! Create matrix blocks for a new matrix block column
            IF (iatom <= jatom) THEN
               irow = iatom
               icol = jatom
            ELSE
               irow = jatom
               icol = iatom
            END IF
            NULLIFY (h_block)
            CALL dbcsr_get_block_p(matrix_h(1, img)%matrix, irow, icol, h_block, found)
            IF (.NOT. ASSOCIATED(h_block)) CYCLE
            IF (do_soc) THEN
               DO i_dim = 1, 3
                  NULLIFY (angular_blocks(i_dim)%block)
                  CALL dbcsr_get_block_p(matrix_l(i_dim, img)%matrix, irow, icol, angular_blocks(i_dim)%block, found)
                  IF (do_soc_force) THEN
                     NULLIFY (soc_density(i_dim)%block)
                     CALL dbcsr_get_block_p(matrix_p_l(i_dim, img)%matrix, irow, icol, soc_density(i_dim)%block, found)
                  END IF
               END DO
            END IF

            IF (do_dR) THEN
               response_blocks(1)%block => h_block
               DO i_dim = 2, 3
                  NULLIFY (response_blocks(i_dim)%block)
                  CALL dbcsr_get_block_p(matrix_h(i_dim, img)%matrix, irow, icol, response_blocks(i_dim)%block, found)
               END DO
            END IF

            NULLIFY (p_block)
            IF (calculate_forces .OR. doat) THEN
               CALL dbcsr_get_block_p(matrix_p(1, img)%matrix, irow, icol, p_block, found)
            END IF

            ! loop over all kinds for projector atom
!$          iatom8 = INT(irow - 1, int_8)*INT(natom, int_8) + INT(icol, int_8)
!$          hash = INT(MOD(iatom8, INT(nlock, int_8)) + 1)

            DO kkind = 1, nkind
               IF (ASSOCIATED(spotential(kkind)%sgp_potential)) THEN
                  IF (ALLOCATED(spotential(kkind)%sgp_potential%upf_data)) THEN
                     IF (spotential(kkind)%sgp_potential%upf_data%is_ultrasoft .OR. &
                         spotential(kkind)%sgp_potential%upf_data%is_paw) CYCLE
                  END IF
               END IF
               iac = ikind + nkind*(kkind - 1)
               ibc = jkind + nkind*(kkind - 1)
               IF (.NOT. ASSOCIATED(sap_int(iac)%alist)) CYCLE
               IF (.NOT. ASSOCIATED(sap_int(ibc)%alist)) CYCLE
               CALL get_alist(sap_int(iac), alist_ac, iatom)
               CALL get_alist(sap_int(ibc), alist_bc, jatom)
               IF (.NOT. ASSOCIATED(alist_ac)) CYCLE
               IF (.NOT. ASSOCIATED(alist_bc)) CYCLE
               IF (alist_bc%nclist == 0) CYCLE
               DO kac = 1, alist_ac%nclist
                  a_edge => alist_ac%clist(kac)
                  IF (a_edge%catom == 0) CYCLE
                  ! The same projector image must satisfy R_AC = R_AB + R_BC.
                  cell_c = a_edge%cell - cell_b
                  i = projector_bucket(alist_bc, a_edge%catom, cell_c)
                  kbc = alist_bc%image_head(i)
                  DO WHILE (kbc /= 0)
                     b_edge => alist_bc%clist(kbc)
                     kbc = alist_bc%image_next(kbc)
                     IF (a_edge%catom /= b_edge%catom) CYCLE
                     IF (ANY(b_edge%cell /= cell_c)) CYCLE
                     scalar_active = .NOT. ppnl_negligible(a_edge, b_edge, eps_ppnl)
                     soc_active = .FALSE.
                     IF (do_soc) THEN
                        ! Keep the scalar acceptance for SOC forces, and screen the SOC interaction independently.
                        soc_active = scalar_active .OR. &
                                     a_edge%maxalk*b_edge%maxac >= eps_ppnl .OR. &
                                     a_edge%maxac*b_edge%maxalk >= eps_ppnl
                     END IF
                     IF (.NOT. (scalar_active .OR. soc_active)) CYCLE

                     ! Use the matrix storage order after matching and screening the neighbor images.
                     IF (iatom <= jatom) THEN
                        row_edge => a_edge
                        col_edge => b_edge
                     ELSE
                        row_edge => b_edge
                        col_edge => a_edge
                     END IF
                     katom = row_edge%catom
                     row_overlap => row_edge%acint
                     col_overlap => col_edge%acint
                     row_weighted => row_edge%achint(:, :, 1)
                     col_weighted => col_edge%achint(:, :, 1)
                     nrow = SIZE(row_overlap, 1)
                     ncol = SIZE(col_overlap, 1)
!$                   CALL omp_set_lock(locks(hash))
                     IF (scalar_active) THEN
                        IF (do_dR) THEN
                           DO i = 1, 3
                              j = i + 1
                              disp_row = deltaR(i, irow) - deltaR(i, katom)
                              disp_col = deltaR(i, icol) - deltaR(i, katom)
                              destination => response_blocks(i)%block
                              IF (ABS(disp_row) > 0.0_dp) THEN
                                 destination(:nrow, :ncol) = destination(:nrow, :ncol) + &
                                                             disp_row*MATMUL(row_overlap(:, :, j), TRANSPOSE(col_weighted))
                              END IF
                              IF (ABS(disp_col) > 0.0_dp) THEN
                                 destination(:nrow, :ncol) = destination(:nrow, :ncol) + &
                                                             disp_col*MATMUL(row_weighted, TRANSPOSE(col_overlap(:, :, j)))
                              END IF
                           END DO
                        ELSE
                           h_block(:nrow, :ncol) = h_block(:nrow, :ncol) + &
                                                   MATMUL(row_weighted, TRANSPOSE(col_overlap(:, :, 1)))
                        END IF
                     END IF
                     IF (soc_active) THEN
                        DO i_dim = 1, 3
                           destination => angular_blocks(i_dim)%block
                           destination(:nrow, :ncol) = destination(:nrow, :ncol) + &
                                                       MATMUL(row_edge%alkint(:, :, i_dim), TRANSPOSE(col_overlap(:, :, 1)))
                        END DO
                     END IF
!$                   CALL omp_unset_lock(locks(hash))

                     IF (calculate_forces) THEN
                        force_row = 0.0_dp
                        force_col = 0.0_dp
                     END IF
                     IF (scalar_active .AND. ASSOCIATED(p_block)) THEN
                        IF (calculate_forces) THEN
                           CALL contract_projector_force(p_block, row_overlap, col_overlap, row_weighted, col_weighted, &
                                                         fa, fb, energy)
                           force_row = f0*fa
                           force_col = f0*fb
                        ELSE IF (doat) THEN
                           atk = projector_atomic_energy(p_block, row_weighted, col_overlap(:, :, 1))
                        END IF
                        IF (doat) at_thread(katom) = at_thread(katom) + f0*atk
                     END IF
                     IF (soc_active .AND. do_soc_force) THEN
                        ! Moving the angular momentum operator to the column overlap changes its sign.
                        ! The SOC density blocks already account for their transposed partners.
                        DO i_dim = 1, 3
                           destination => soc_density(i_dim)%block
                           IF (.NOT. ASSOCIATED(destination)) CYCLE
                           CALL contract_projector_force(destination, row_overlap, col_overlap, &
                                                         row_edge%alkint(:, :, i_dim), col_edge%alkint(:, :, i_dim), fa, fb)
                           force_row = force_row - fa
                           force_col = force_col + fb
                        END DO
                     END IF
                     IF (calculate_forces) THEN
                        force_thread(:, irow) = force_thread(:, irow) + force_row
                        force_thread(:, icol) = force_thread(:, icol) + force_col
                        force_thread(:, katom) = force_thread(:, katom) - (force_row + force_col)
                        IF (use_virial) THEN
                           CALL virial_pair_force(pv_thread, 1.0_dp, force_row, row_edge%rac)
                           CALL virial_pair_force(pv_thread, 1.0_dp, force_col, col_edge%rac)
                        END IF
                     END IF
                     EXIT
                  END DO
               END DO
            END DO
         END DO

!$OMP DO
!$       DO lock_num = 1, nlock
!$          call omp_destroy_lock(locks(lock_num))
!$       END DO
!$OMP END DO

!$OMP SINGLE
!$       DEALLOCATE (locks)
!$OMP END SINGLE NOWAIT

!$OMP END PARALLEL

         CALL release_sap_int(sap_int)

         DEALLOCATE (basis_set, gpotential, spotential)
         IF (calculate_forces) THEN
            CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)
!$OMP DO
            DO iatom = 1, natom
               atom_a = atom_of_kind(iatom)
               ikind = kind_of(iatom)
               force(ikind)%gth_ppnl(:, atom_a) = force(ikind)%gth_ppnl(:, atom_a) + force_thread(:, iatom)
            END DO
!$OMP END DO
            DEALLOCATE (atom_of_kind, kind_of)
         END IF

         IF (calculate_forces .AND. use_virial) THEN
            virial%pv_ppnl = virial%pv_ppnl + pv_thread
            virial%pv_virial = virial%pv_virial + pv_thread
         END IF

         IF (doat) THEN
            atcore(1:natom) = atcore(1:natom) + at_thread
         END IF

         IF (calculate_forces .OR. doat) THEN
            ! If LSD, then recover alpha density and beta density
            ! from the total density (1) and the spin density (2)
            IF (SIZE(matrix_p, 1) == 2) THEN
               DO img = 1, nimages
                  CALL dbcsr_add(matrix_p(1, img)%matrix, matrix_p(2, img)%matrix, &
                                 alpha_scalar=0.5_dp, beta_scalar=0.5_dp)
                  CALL dbcsr_add(matrix_p(2, img)%matrix, matrix_p(1, img)%matrix, &
                                 alpha_scalar=-1.0_dp, beta_scalar=1.0_dp)
               END DO
            END IF
         END IF

      END IF !ppnl_present

      CALL timestop(handle)

   END SUBROUTINE build_core_ppnl

! **************************************************************************************************
!> \brief Map a projector atom and its periodic image to a bucket in one AO neighbor list.
!> \param list neighbors of the AO center
!> \param catom projector atom
!> \param cell lattice translation relative to the AO center
!> \return bucket index, with collisions resolved by comparing the atom and cell
! **************************************************************************************************
   PURE FUNCTION projector_bucket(list, catom, cell) RESULT(bucket)
      TYPE(alist_type), INTENT(IN)                       :: list
      INTEGER, INTENT(IN)                                :: catom, cell(3)
      INTEGER                                            :: bucket

      INTEGER(KIND=int_8), PARAMETER :: &
         primes(3) = [73856093_int_8, 19349663_int_8, 83492791_int_8]

      INTEGER(KIND=int_8)                                :: key

      ! Mix the high bits into the index for atom numbers separated by a power-of-two stride.
      key = 2654435769_int_8*INT(catom, int_8) + DOT_PRODUCT(INT(cell, int_8), primes)
      bucket = INT(IAND(SHIFTR(key, 16), UBOUND(list%image_head, 1, KIND=int_8)))
   END FUNCTION projector_bucket

! **************************************************************************************************
!> \brief Apply the three real angular momentum generators to GTH projector overlaps.
!> The radial power and Gaussian commute with rotations about the projector center.
!> \param overlap Contracted overlaps with Cartesian projectors.
!> \param first First AO row of the shell.
!> \param nrow Number of AO rows of the shell.
!> \param nrad Number of radial projectors per angular momentum.
!> \param coupling Spin-orbit projector coupling.
!> \param work Scratch for the rotated overlaps of one shell and direction.
!> \param weighted Rotated overlaps multiplied by the spin-orbit coupling.
! **************************************************************************************************
   SUBROUTINE rotate_gth_projectors(overlap, first, nrow, nrad, coupling, work, weighted)
      REAL(dp), INTENT(IN)                               :: overlap(:, :)
      INTEGER, INTENT(IN)                                :: first, nrow, nrad(0:)
      REAL(dp), INTENT(IN)                               :: coupling(:, :)
      REAL(dp), INTENT(INOUT)                            :: work(:, :), weighted(:, :, :)

      INTEGER                                            :: angular, axis, column, ico, j, k, l, &
                                                            last, nproj, offset, powers(3), &
                                                            radial, shifted(3), source

      nproj = SIZE(overlap, 2)
      last = first + nrow - 1
      DO axis = 1, 3
         j = MODULO(axis, 3) + 1
         k = MODULO(axis + 1, 3) + 1
         work(:nrow, :nproj) = 0.0_dp
         offset = nrad(0)
         DO l = 1, UBOUND(nrad, 1)
            DO angular = 1, nco(l)
               ico = ncoset(l - 1) + angular
               powers = indco(:, ico)
               DO radial = 0, nrad(l) - 1
                  column = offset + radial*nco(l)
                  IF (powers(k) > 0) THEN
                     shifted = powers
                     shifted(j) = shifted(j) + 1
                     shifted(k) = shifted(k) - 1
                     source = column + coset(shifted(1), shifted(2), shifted(3)) - ncoset(l - 1)
                     work(:nrow, column + angular) = REAL(powers(k), dp)*overlap(first:last, source)
                  END IF
                  IF (powers(j) > 0) THEN
                     shifted = powers
                     shifted(j) = shifted(j) - 1
                     shifted(k) = shifted(k) + 1
                     source = column + coset(shifted(1), shifted(2), shifted(3)) - ncoset(l - 1)
                     work(:nrow, column + angular) = work(:nrow, column + angular) - &
                                                     REAL(powers(j), dp)*overlap(first:last, source)
                  END IF
               END DO
            END DO
            offset = offset + nrad(l)*nco(l)
         END DO
         weighted(first:last, :, axis) = MATMUL(work(:nrow, :nproj), coupling)
      END DO
   END SUBROUTINE rotate_gth_projectors

! **************************************************************************************************
!> \brief Contract each density projection immediately with the requested overlaps.
!> \param p AO density block.
!> \param row_overlap Row projector overlaps and their three derivatives.
!> \param col_overlap Column projector overlaps and their three derivatives.
!> \param row_weighted Row overlaps multiplied by the projector interaction.
!> \param col_weighted Column overlaps multiplied by the projector interaction.
!> \param fa Derivative on the row AO center.
!> \param fb Derivative on the column AO center.
!> \param energy Contribution to the energy of the projector center.
! **************************************************************************************************
   SUBROUTINE contract_projector_force(p, row_overlap, col_overlap, row_weighted, col_weighted, fa, fb, energy)
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: p(:, :)
      REAL(dp), INTENT(IN)                               :: row_overlap(:, :, :), &
                                                            col_overlap(:, :, :)
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: row_weighted(:, :)
      REAL(dp), INTENT(IN)                               :: col_weighted(:, :)
      REAL(dp), INTENT(OUT)                              :: fa(3), fb(3)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: energy

      INTEGER                                            :: i, j, k, nrow
      REAL(dp) :: projection, weight, row_projection(SIZE(row_overlap, 1))

      nrow = SIZE(row_overlap, 1)
      fa = 0.0_dp
      fb = 0.0_dp
      IF (PRESENT(energy)) energy = 0.0_dp
      DO k = 1, SIZE(row_overlap, 2)
         row_projection(:) = 0.0_dp
         ! Reuse each column of the density for both projections.
         DO j = 1, SIZE(col_overlap, 1)
            weight = col_weighted(j, k)
            projection = 0.0_dp
!$OMP SIMD REDUCTION(+:projection)
            DO i = 1, nrow
               row_projection(i) = row_projection(i) + p(i, j)*weight
               projection = projection + p(i, j)*row_weighted(i, k)
            END DO
            fb(1) = fb(1) + projection*col_overlap(j, k, 2)
            fb(2) = fb(2) + projection*col_overlap(j, k, 3)
            fb(3) = fb(3) + projection*col_overlap(j, k, 4)
            IF (PRESENT(energy)) energy = energy + projection*col_overlap(j, k, 1)
         END DO
         DO i = 1, nrow
            projection = row_projection(i)
            fa(1) = fa(1) + projection*row_overlap(i, k, 2)
            fa(2) = fa(2) + projection*row_overlap(i, k, 3)
            fa(3) = fa(3) + projection*row_overlap(i, k, 4)
         END DO
      END DO
   END SUBROUTINE contract_projector_force

! **************************************************************************************************
!> \brief Contract the atomic energy when the forces are not requested.
!> \param p AO density block.
!> \param row_weighted Row projector overlaps multiplied by the interaction.
!> \param col_overlap Column projector overlaps.
!> \return Contribution to the energy of the projector center.
! **************************************************************************************************
   FUNCTION projector_atomic_energy(p, row_weighted, col_overlap) RESULT(energy)
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: p(:, :), row_weighted(:, :)
      REAL(dp), INTENT(IN)                               :: col_overlap(:, :)
      REAL(dp)                                           :: energy

      INTEGER                                            :: j, k, nrow

      nrow = SIZE(row_weighted, 1)
      energy = 0.0_dp
      DO k = 1, SIZE(col_overlap, 2)
         DO j = 1, SIZE(col_overlap, 1)
            energy = energy + DOT_PRODUCT(p(:nrow, j), row_weighted(:, k))*col_overlap(j, k)
         END DO
      END DO
   END FUNCTION projector_atomic_energy

END MODULE core_ppnl
