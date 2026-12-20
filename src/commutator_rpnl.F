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
! **************************************************************************************************
MODULE commutator_rpnl
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE block_p_types,                   ONLY: block_p_type
   USE cell_types,                      ONLY: cell_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_block_p,&
                                              dbcsr_p_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE particle_types,                  ONLY: particle_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_neighbor_list_types,          ONLY: get_neighbor_list_set_p,&
                                              neighbor_list_set_p_type
   USE sap_kind_types,                  ONLY: alist_type,&
                                              build_sap_ints,&
                                              get_alist,&
                                              ppnl_negligible,&
                                              release_sap_int,&
                                              sap_int_type,&
                                              sap_sort

!$ USE OMP_LIB, ONLY: omp_lock_kind, &
!$                    omp_init_lock, omp_set_lock, &
!$                    omp_unset_lock, omp_destroy_lock

#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'commutator_rpnl'

   ! Each product <a|r^m|p> h <p|r^n|b> can contribute to several operators.
   TYPE moment_plan_type
      INTEGER :: nproducts = 0
      INTEGER :: pair(2, 100) = 0
      INTEGER :: first(101) = 1
      INTEGER :: target(114) = 0
   END TYPE moment_plan_type

   PUBLIC :: build_com_mom_nl, build_com_nl_mag, build_com_vnl_giao

CONTAINS

! **************************************************************************************************
!> \brief Calculate [r,Vnl] (matrix_rv), r x [r,Vnl] (matrix_rxrv)
!>        or [rr,Vnl] (matrix_rrv) in AO basis.
!>        Reference point is required for the two latter options
!>        Update: Calculate rxVnlxr (matrix_rvr) and rxrxVnl + Vnlxrxr (matrix_rrv_vrr)
!>        in AO basis. Added in the first place for current correction in
!>        the VG formalism (first order wrt vector potential).
!> \param qs_kind_set ...
!> \param sab_all ...
!> \param sap_ppnl ...
!> \param eps_ppnl ...
!> \param particle_set ...
!> \param cell ...
!> \param matrix_rv ...
!> \param matrix_rxrv ...
!> \param matrix_rrv ...
!> \param matrix_rvr ...
!> \param matrix_rrv_vrr ...
!> \param matrix_r_rxvr ...
!> \param matrix_rxvr_r ...
!> \param matrix_r_doublecom ...
!> \param pseudoatom ...
!> \param ref_point ...
! **************************************************************************************************
   SUBROUTINE build_com_mom_nl(qs_kind_set, sab_all, sap_ppnl, eps_ppnl, particle_set, cell, matrix_rv, matrix_rxrv, &
                    matrix_rrv, matrix_rvr, matrix_rrv_vrr, matrix_r_rxvr, matrix_rxvr_r, matrix_r_doublecom, pseudoatom, ref_point)

      TYPE(qs_kind_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: qs_kind_set
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         INTENT(IN), POINTER                             :: sab_all, sap_ppnl
      REAL(KIND=dp), INTENT(IN)                          :: eps_ppnl
      TYPE(particle_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: particle_set
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: matrix_rv, matrix_rxrv, matrix_rrv, &
                                                            matrix_rvr, matrix_rrv_vrr
      TYPE(dbcsr_p_type), DIMENSION(:, :), &
         INTENT(INOUT), OPTIONAL                         :: matrix_r_rxvr, matrix_rxvr_r, &
                                                            matrix_r_doublecom
      INTEGER, INTENT(IN), OPTIONAL                      :: pseudoatom
      REAL(KIND=dp), DIMENSION(3), INTENT(IN), OPTIONAL  :: ref_point

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_com_mom_nl'

      INTEGER                                            :: handle, i, iac, iatom, ibc, icol, ikind, &
                                                            ind, irow, jatom, jkind, kac, kbc, &
                                                            kkind, natom, nkind, order, &
                                                            plan_index, slot
      INTEGER, DIMENSION(3)                              :: cell_b
      LOGICAL :: active(8), do_symmetric, go, my_r_doublecom, my_r_rxvr, my_ref, my_rrv, &
         my_rrv_vrr, my_rv, my_rvr, my_rxrv, my_rxvr_r, periodic, ppnl_present, reverse(8)
      REAL(KIND=dp), DIMENSION(3)                        :: rf
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: achint, acint, bchint, bcint
      TYPE(alist_type), POINTER                          :: alist_ac, alist_bc
      TYPE(block_p_type)                                 :: blocks(51)
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: basis_set
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(moment_plan_type)                             :: plans(2, 3)
      TYPE(sap_int_type), DIMENSION(:), POINTER          :: sap_int

!$    INTEGER(kind=omp_lock_kind), &
!$       ALLOCATABLE, DIMENSION(:) :: locks
!$    INTEGER                                            :: lock_num, hash
!$    INTEGER, PARAMETER                                 :: nlock = 501

      ppnl_present = ASSOCIATED(sap_ppnl)
      IF (.NOT. ppnl_present) RETURN

      CALL timeset(routineN, handle)

      my_r_doublecom = .FALSE.
      my_r_rxvr = .FALSE.
      my_rxvr_r = .FALSE.
      my_rxrv = .FALSE.
      my_rrv = .FALSE.
      my_rv = .FALSE.
      my_rvr = .FALSE.
      my_rrv_vrr = .FALSE.
      IF (PRESENT(matrix_r_doublecom)) my_r_doublecom = .TRUE.
      IF (PRESENT(matrix_r_rxvr)) my_r_rxvr = .TRUE.
      IF (PRESENT(matrix_rxvr_r)) my_rxvr_r = .TRUE.
      IF (PRESENT(matrix_rxrv)) my_rxrv = .TRUE.
      IF (PRESENT(matrix_rrv)) my_rrv = .TRUE.
      IF (PRESENT(matrix_rv)) my_rv = .TRUE.
      IF (PRESENT(matrix_rvr)) my_rvr = .TRUE.
      IF (PRESENT(matrix_rrv_vrr)) my_rrv_vrr = .TRUE.
      IF (.NOT. (my_rv .OR. my_rxrv .OR. my_rrv .OR. my_rvr .OR. my_rrv_vrr .OR. my_r_rxvr .OR. my_rxvr_r .OR. my_r_doublecom)) THEN
         CPABORT('No dbcsr matrix provided for commutator calculation!')
      END IF

      natom = SIZE(particle_set)

      IF (my_rxrv .OR. my_rrv .OR. my_r_rxvr .OR. my_rxvr_r .OR. my_r_doublecom) THEN
         CPASSERT(PRESENT(ref_point)) ! need reference point for r x [r,Vnl] and [rr,Vnl]
      END IF

      ! Only products with two coordinates on the same side need second-order SAP moments.
      order = 1
      IF (my_rrv .OR. my_rrv_vrr .OR. my_r_rxvr .OR. my_rxvr_r .OR. my_r_doublecom) order = 2

      ! When we want the double commutator [[Vnl, r], r], we also want to fix the pseudoatom
      IF (my_r_doublecom) THEN
         CPASSERT(PRESENT(pseudoatom))
      END IF

      periodic = ANY(cell%perd > 0)
      my_ref = .FALSE.
      IF (PRESENT(ref_point)) THEN
         IF (.NOT. periodic) THEN
            rf = ref_point
            my_ref = .TRUE.
         ELSE ! use my_ref = False in periodic case, corresponds to distributed ref point
            ! Reference-point diagnostics depend on the operator, not the SAP moment order.
            IF (order > 1 .OR. my_rxrv .OR. my_rvr) THEN
               CPWARN("Not clear how to define reference point for order > 1 in periodic cells.")
            END IF
         END IF
      END IF

      nkind = SIZE(qs_kind_set)

      !sap_int needs to be shared as multiple threads need to access this
      NULLIFY (sap_int)
      ALLOCATE (sap_int(nkind*nkind))
      DO i = 1, nkind*nkind
         NULLIFY (sap_int(i)%alist, sap_int(i)%asort, sap_int(i)%aindex)
         sap_int(i)%nalist = 0
      END DO

      IF (my_ref) THEN
         ! calculate integrals <a|x^n|p>
         CALL build_sap_ints(sap_int, sap_ppnl, qs_kind_set, order, moment_mode=.TRUE., refpoint=rf, &
                             particle_set=particle_set, cell=cell)
      ELSE
         CALL build_sap_ints(sap_int, sap_ppnl, qs_kind_set, order, moment_mode=.TRUE.)
      END IF

      ! *** Set up a sorting index
      CALL sap_sort(sap_int)

      ALLOCATE (basis_set(nkind))
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
         IF (ASSOCIATED(orb_basis_set)) THEN
            basis_set(ikind)%gto_basis_set => orb_basis_set
         ELSE
            NULLIFY (basis_set(ikind)%gto_basis_set)
         END IF
      END DO

      ! *** All integrals needed have been calculated and stored in sap_int
      ! *** We now calculate the commutator matrix elements
      CALL get_neighbor_list_set_p(neighbor_list_sets=sab_all, symmetric=do_symmetric)

      ! Preserve the original orientation of each operator, including the ordered cross terms.
      active = [my_rv, my_rxrv, my_rrv, my_rvr, my_rrv_vrr, my_r_rxvr, my_rxvr_r, my_r_doublecom]
      DO i = 1, 3
         reverse = .FALSE.
         IF (i == 2) reverse(1:5) = .TRUE. ! reversed symmetric block
         IF (i == 3) reverse(2:5) = .TRUE. ! reversed ordered block
         CALL make_moment_plan(plans(1, i), active .AND. .NOT. reverse)
         CALL make_moment_plan(plans(2, i), active .AND. reverse)
      END DO

!$OMP PARALLEL &
!$OMP DEFAULT (NONE) &
!$OMP SHARED  (basis_set, matrix_rv, matrix_rxrv, matrix_rrv, &
!$OMP          matrix_rvr, matrix_rrv_vrr, matrix_r_doublecom, &
!$OMP          sap_int, natom, nkind, eps_ppnl, locks, sab_all, &
!$OMP          my_rv, my_rxrv, my_rrv, my_rvr, my_rrv_vrr, &
!$OMP          my_r_doublecom, &
!$OMP          matrix_r_rxvr, matrix_rxvr_r, my_r_rxvr, my_rxvr_r, &
!$OMP          pseudoatom, do_symmetric, plans) &
!$OMP PRIVATE (ikind, jkind, iatom, jatom, cell_b, ind, plan_index, &
!$OMP          irow, icol, lock_num, blocks, iac, ibc, alist_ac, alist_bc, &
!$OMP          kkind, kac, kbc, go, hash, acint, achint, bcint, bchint)

!$OMP SINGLE
!$    ALLOCATE (locks(nlock))
!$OMP END SINGLE

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_init_lock(locks(lock_num))
!$    END DO
!$OMP END DO

!$OMP DO SCHEDULE(GUIDED)

      DO slot = 1, sab_all(1)%nl_size

         ikind = sab_all(1)%nlist_task(slot)%ikind
         jkind = sab_all(1)%nlist_task(slot)%jkind
         iatom = sab_all(1)%nlist_task(slot)%iatom
         jatom = sab_all(1)%nlist_task(slot)%jatom
         cell_b(:) = sab_all(1)%nlist_task(slot)%cell(:)

         IF (.NOT. ASSOCIATED(basis_set(ikind)%gto_basis_set)) CYCLE
         IF (.NOT. ASSOCIATED(basis_set(jkind)%gto_basis_set)) CYCLE

         IF (do_symmetric) THEN
            IF (iatom <= jatom) THEN
               irow = iatom
               icol = jatom
            ELSE
               irow = jatom
               icol = iatom
            END IF
         ELSE
            irow = iatom
            icol = jatom
         END IF
         plan_index = 1
         IF (iatom > jatom) THEN
            IF (do_symmetric) THEN
               plan_index = 2
            ELSE
               plan_index = 3
            END IF
         END IF

         go = .TRUE.
         IF (my_rv) CALL get_moment_blocks(matrix_rv, blocks(1:3), irow, icol, .FALSE., go)
         IF (my_rxrv) CALL get_moment_blocks(matrix_rxrv, blocks(4:6), irow, icol, .TRUE., go)
         IF (my_rrv) CALL get_moment_blocks(matrix_rrv, blocks(7:12), irow, icol, .FALSE., go)
         IF (my_rvr) CALL get_moment_blocks(matrix_rvr, blocks(13:18), irow, icol, .FALSE., go)
         IF (my_rrv_vrr) CALL get_moment_blocks(matrix_rrv_vrr, blocks(19:24), irow, icol, .FALSE., go)
         DO ind = 1, 3
            IF (my_r_rxvr) CALL get_moment_blocks(matrix_r_rxvr(:, ind), &
                                                  blocks(22 + 3*ind:24 + 3*ind), irow, icol, .TRUE., go)
            IF (my_rxvr_r) CALL get_moment_blocks(matrix_rxvr_r(:, ind), &
                                                  blocks(31 + 3*ind:33 + 3*ind), irow, icol, .TRUE., go)
            IF (my_r_doublecom) CALL get_moment_blocks(matrix_r_doublecom(:, ind), &
                                                       blocks(40 + 3*ind:42 + 3*ind), irow, icol, .TRUE., go)
         END DO

         ! loop over all kinds for projector atom
         ! < iatom | katom > h < katom | jatom >
         IF (go) THEN
            DO kkind = 1, nkind
               iac = ikind + nkind*(kkind - 1)
               ibc = jkind + nkind*(kkind - 1)
               IF (.NOT. ASSOCIATED(sap_int(iac)%alist)) CYCLE
               IF (.NOT. ASSOCIATED(sap_int(ibc)%alist)) CYCLE
               CALL get_alist(sap_int(iac), alist_ac, iatom)
               CALL get_alist(sap_int(ibc), alist_bc, jatom)
               IF (.NOT. ASSOCIATED(alist_ac)) CYCLE
               IF (.NOT. ASSOCIATED(alist_bc)) CYCLE
               DO kac = 1, alist_ac%nclist
                  DO kbc = 1, alist_bc%nclist
                     IF (alist_ac%clist(kac)%catom /= alist_bc%clist(kbc)%catom) CYCLE
                     IF (PRESENT(pseudoatom)) THEN
                        IF (alist_ac%clist(kac)%catom /= pseudoatom) CYCLE
                     END IF

                     IF (ALL(cell_b + alist_bc%clist(kbc)%cell - alist_ac%clist(kac)%cell == 0)) THEN
                        IF (ppnl_negligible(alist_ac%clist(kac), alist_bc%clist(kbc), eps_ppnl)) CYCLE
                        acint => alist_ac%clist(kac)%acint
                        bcint => alist_bc%clist(kbc)%acint
                        achint => alist_ac%clist(kac)%achint
                        bchint => alist_bc%clist(kbc)%achint
!$                      hash = INT(MOD(INT(irow - 1, int_8)*INT(natom, int_8) + INT(icol, int_8), INT(nlock, int_8))) + 1
!$                      CALL omp_set_lock(locks(hash))
                        IF (plans(1, plan_index)%nproducts > 0) THEN
                           CALL contract_moments(achint, bcint, blocks, plans(1, plan_index))
                        END IF
                        IF (plans(2, plan_index)%nproducts > 0) THEN
                           CALL contract_moments(bchint, acint, blocks, plans(2, plan_index))
                        END IF
!$                      CALL omp_unset_lock(locks(hash))
                        EXIT ! We have found a match and there can be only one single match
                     END IF
                  END DO
               END DO
            END DO
         END IF
      END DO

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_destroy_lock(locks(lock_num))
!$    END DO
!$OMP END DO

!$OMP SINGLE
!$    DEALLOCATE (locks)
!$OMP END SINGLE NOWAIT

!$OMP END PARALLEL

      CALL release_sap_int(sap_int)

      DEALLOCATE (basis_set)

      CALL timestop(handle)

   END SUBROUTINE build_com_mom_nl

! **************************************************************************************************
!> \brief calculate \sum_R_ps (R_ps - R_nu) x [V_nl, r] summing over all pseudized atoms R
!> \param qs_kind_set ...
!> \param sab_all ...
!> \param sap_ppnl ...
!> \param eps_ppnl ...
!> \param particle_set ...
!> \param matrix_mag_nl ...
!> \param refpoint ...
!> \param cell ...
! **************************************************************************************************
   SUBROUTINE build_com_nl_mag(qs_kind_set, sab_all, sap_ppnl, eps_ppnl, particle_set, matrix_mag_nl, refpoint, cell)

      TYPE(qs_kind_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: qs_kind_set
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         INTENT(IN), POINTER                             :: sab_all, sap_ppnl
      REAL(KIND=dp), INTENT(IN)                          :: eps_ppnl
      TYPE(particle_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: particle_set
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: matrix_mag_nl
      REAL(KIND=dp), DIMENSION(3), INTENT(IN), OPTIONAL  :: refpoint
      TYPE(cell_type), INTENT(IN), OPTIONAL, POINTER     :: cell

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_com_nl_mag'

      INTEGER                                            :: handle, iac, iatom, ibc, icol, ikind, &
                                                            ind, irow, jatom, jkind, kac, kbc, &
                                                            kkind, natom, nkind, order, slot
      INTEGER, DIMENSION(3)                              :: cell_b
      LOGICAL                                            :: found, go, my_ref, ppnl_present
      REAL(KIND=dp), DIMENSION(3)                        :: r_b, r_ps
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: achint, acint, bchint, bcint
      TYPE(alist_type), POINTER                          :: alist_ac, alist_bc
      TYPE(block_p_type)                                 :: blocks_mag(3)
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: basis_set
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(sap_int_type), DIMENSION(:), POINTER          :: sap_int

!$    INTEGER(kind=omp_lock_kind), &
!$       ALLOCATABLE, DIMENSION(:) :: locks
!$    INTEGER                                            :: lock_num, hash
!$    INTEGER, PARAMETER                                 :: nlock = 501

      ppnl_present = ASSOCIATED(sap_ppnl)
      IF (.NOT. ppnl_present) RETURN

      CALL timeset(routineN, handle)

      my_ref = .FALSE.
      IF (PRESENT(refpoint)) THEN
         my_ref = .TRUE.
         CPASSERT(PRESENT(cell))
      END IF

      natom = SIZE(particle_set)
      nkind = SIZE(qs_kind_set)

      ! allocate integral storage
      NULLIFY (sap_int)
      ALLOCATE (sap_int(nkind*nkind))
      DO ind = 1, nkind*nkind
         NULLIFY (sap_int(ind)%alist, sap_int(ind)%asort, sap_int(ind)%aindex)
         sap_int(ind)%nalist = 0
      END DO

      ! build integrals over GTO + projector functions, refpoint actually
      order = 1   ! only need first moments (x, y, z)
      ! refpoint actually does not matter in this case, i. e. (order = 1 .and. commutator)
      IF (my_ref) THEN
         CALL build_sap_ints(sap_int, sap_ppnl, qs_kind_set, order, moment_mode=.TRUE., refpoint=refpoint, &
                             particle_set=particle_set, cell=cell)
      ELSE
         CALL build_sap_ints(sap_int, sap_ppnl, qs_kind_set, order, moment_mode=.TRUE.)
      END IF

      CALL sap_sort(sap_int)

      ! get access to basis sets
      ALLOCATE (basis_set(nkind))
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
         IF (ASSOCIATED(orb_basis_set)) THEN
            basis_set(ikind)%gto_basis_set => orb_basis_set
         ELSE
            NULLIFY (basis_set(ikind)%gto_basis_set)
         END IF
      END DO

!$OMP PARALLEL &
!$OMP DEFAULT (NONE) &
!$OMP SHARED  (basis_set, matrix_mag_nl, sap_int, natom, nkind, eps_ppnl, locks, sab_all, &
!$OMP          particle_set, my_ref, refpoint) &
!$OMP PRIVATE (ikind, jkind, iatom, jatom, cell_b, lock_num, &
!$OMP          irow, icol, blocks_mag, r_ps, r_b, go, hash, &
!$OMP          found, iac, ibc, alist_ac, alist_bc, acint, bcint, &
!$OMP          achint, bchint, kkind, kac, kbc)

!$OMP SINGLE
!$    ALLOCATE (locks(nlock))
!$OMP END SINGLE

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_init_lock(locks(lock_num))
!$    END DO
!$OMP END DO

!$OMP DO SCHEDULE(GUIDED)
      DO slot = 1, sab_all(1)%nl_size
         ! get indices
         ikind = sab_all(1)%nlist_task(slot)%ikind
         jkind = sab_all(1)%nlist_task(slot)%jkind
         iatom = sab_all(1)%nlist_task(slot)%iatom
         jatom = sab_all(1)%nlist_task(slot)%jatom
         cell_b(:) = sab_all(1)%nlist_task(slot)%cell(:)

         IF (.NOT. ASSOCIATED(basis_set(ikind)%gto_basis_set)) CYCLE
         IF (.NOT. ASSOCIATED(basis_set(jkind)%gto_basis_set)) CYCLE

         IF (iatom <= jatom) THEN
            irow = iatom
            icol = jatom
         ELSE
            irow = jatom
            icol = iatom
         END IF

         ! get blocks
         DO ind = 1, 3
            CALL dbcsr_get_block_p(matrix_mag_nl(ind)%matrix, irow, icol, blocks_mag(ind)%block, found)
         END DO

         go = (ASSOCIATED(blocks_mag(1)%block) .AND. ASSOCIATED(blocks_mag(2)%block) .AND. ASSOCIATED(blocks_mag(3)%block))

         IF (go) THEN
            DO kkind = 1, nkind
               iac = ikind + nkind*(kkind - 1)
               ibc = jkind + nkind*(kkind - 1)
               IF (.NOT. ASSOCIATED(sap_int(iac)%alist)) CYCLE
               IF (.NOT. ASSOCIATED(sap_int(ibc)%alist)) CYCLE
               CALL get_alist(sap_int(iac), alist_ac, iatom)
               CALL get_alist(sap_int(ibc), alist_bc, jatom)
               IF (.NOT. ASSOCIATED(alist_ac)) CYCLE
               IF (.NOT. ASSOCIATED(alist_bc)) CYCLE
               DO kac = 1, alist_ac%nclist
                  DO kbc = 1, alist_bc%nclist
                     IF (alist_ac%clist(kac)%catom /= alist_bc%clist(kbc)%catom) CYCLE
                     IF (ALL(cell_b + alist_bc%clist(kbc)%cell - alist_ac%clist(kac)%cell == 0)) THEN
                        IF (ppnl_negligible(alist_ac%clist(kac), alist_bc%clist(kbc), eps_ppnl)) CYCLE

                        acint => alist_ac%clist(kac)%acint
                        bcint => alist_bc%clist(kbc)%acint
                        achint => alist_ac%clist(kac)%achint
                        bchint => alist_bc%clist(kbc)%achint
                        ! Position of the pseudized atom
                        r_ps = particle_set(alist_ac%clist(kac)%catom)%r
                        r_b = refpoint

!$                      hash = INT(MOD(INT(irow - 1, int_8)*INT(natom, int_8) + INT(icol, int_8), INT(nlock, int_8))) + 1
!$                      CALL omp_set_lock(locks(hash))
                        IF (iatom <= jatom) THEN
                           CALL contract_mag(achint, bcint, blocks_mag, r_ps - r_b)
                        ELSE
                           CALL contract_mag(bchint, acint, blocks_mag, r_ps - r_b)
                        END IF
!$                      CALL omp_unset_lock(locks(hash))
                        EXIT ! We have found a match and there can be only one single match
                     END IF
                  END DO
               END DO
            END DO
         END IF

         DO ind = 1, 3
            NULLIFY (blocks_mag(ind)%block)
         END DO
      END DO

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_destroy_lock(locks(lock_num))
!$    END DO
!$OMP END DO

!$OMP SINGLE
!$    DEALLOCATE (locks)
!$OMP END SINGLE NOWAIT

!$OMP END PARALLEL

      DEALLOCATE (basis_set)
      CALL release_sap_int(sap_int)

      CALL timestop(handle)

   END SUBROUTINE build_com_nl_mag

! **************************************************************************************************
!> \brief Calculate matrix_rv(gamma, delta) = < R^eta_gamma * Vnl * r_delta > for GIAOs
!> \param qs_kind_set ...
!> \param sab_all ...
!> \param sap_ppnl ...
!> \param eps_ppnl ...
!> \param particle_set ...
!> \param matrix_rv ...
!> \param ref_point ...
!> \param cell ...
!> \param direction_Or If set to true: calculate Vnl * r_delta
!>                     Otherwise       calculate r_delta * Vnl
! **************************************************************************************************
   SUBROUTINE build_com_vnl_giao(qs_kind_set, sab_all, sap_ppnl, eps_ppnl, particle_set, &
                                 matrix_rv, ref_point, cell, direction_Or)

      TYPE(qs_kind_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: qs_kind_set
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         INTENT(IN), POINTER                             :: sab_all, sap_ppnl
      REAL(KIND=dp), INTENT(IN)                          :: eps_ppnl
      TYPE(particle_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: particle_set
      TYPE(dbcsr_p_type), DIMENSION(:, :), &
         INTENT(INOUT), OPTIONAL, POINTER                :: matrix_rv
      REAL(KIND=dp), DIMENSION(3), INTENT(IN), OPTIONAL  :: ref_point
      TYPE(cell_type), INTENT(IN), OPTIONAL, POINTER     :: cell
      LOGICAL                                            :: direction_Or

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_com_vnl_giao'

      INTEGER                                            :: delta, gamma, handle, i, iac, iatom, &
                                                            ibc, icol, ikind, irow, j, jatom, &
                                                            jkind, kac, kbc, kkind, natom, nkind, &
                                                            order, slot
      INTEGER, DIMENSION(3)                              :: cell_b
      LOGICAL                                            :: found, my_ref, ppnl_present
      REAL(KIND=dp), DIMENSION(3)                        :: rf
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: achint, bcint
      TYPE(alist_type), POINTER                          :: alist_ac, alist_bc
      TYPE(block_p_type)                                 :: blocks_rv(3, 3)
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: basis_set
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(sap_int_type), DIMENSION(:), POINTER          :: sap_int

!$    INTEGER(kind=omp_lock_kind), &
!$       ALLOCATABLE, DIMENSION(:) :: locks
!$    INTEGER                                            :: lock_num, hash
!$    INTEGER, PARAMETER                                 :: nlock = 501

      ppnl_present = ASSOCIATED(sap_ppnl)
      IF (.NOT. ppnl_present) RETURN

      CALL timeset(routineN, handle)

      natom = SIZE(particle_set)

      my_ref = .FALSE.
      IF (PRESENT(ref_point)) THEN
         CPASSERT(PRESENT(cell)) ! need cell as well if refpoint is provided
         rf = ref_point
         my_ref = .TRUE.
      END IF

      nkind = SIZE(qs_kind_set)

      ! sap_int needs to be shared as multiple threads need to access this
      NULLIFY (sap_int)
      ALLOCATE (sap_int(nkind*nkind))
      DO i = 1, nkind*nkind
         NULLIFY (sap_int(i)%alist, sap_int(i)%asort, sap_int(i)%aindex)
         sap_int(i)%nalist = 0
      END DO

      order = 1
      IF (my_ref) THEN
         ! calculate integrals <a|x^n|p>
         CALL build_sap_ints(sap_int, sap_ppnl, qs_kind_set, order, moment_mode=.TRUE., refpoint=rf, &
                             particle_set=particle_set, cell=cell)
      ELSE
         CALL build_sap_ints(sap_int, sap_ppnl, qs_kind_set, order, moment_mode=.TRUE.)
      END IF

      ! *** Set up a sorting index
      CALL sap_sort(sap_int)

      ALLOCATE (basis_set(nkind))
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
         IF (ASSOCIATED(orb_basis_set)) THEN
            basis_set(ikind)%gto_basis_set => orb_basis_set
         ELSE
            NULLIFY (basis_set(ikind)%gto_basis_set)
         END IF
      END DO

      CALL get_neighbor_list_set_p(neighbor_list_sets=sab_all)
      ! *** All integrals needed have been calculated and stored in sap_int
      ! *** We now calculate the commutator matrix elements

!$OMP PARALLEL &
!$OMP DEFAULT (NONE) &
!$OMP SHARED  (basis_set, matrix_rv, &
!$OMP          sap_int, natom, nkind, eps_ppnl, locks, sab_all, &
!$OMP          particle_set, direction_Or) &
!$OMP PRIVATE (ikind, jkind, iatom, jatom, cell_b, &
!$OMP          irow, icol, blocks_rv, &
!$OMP          found, iac, ibc, alist_ac, alist_bc, &
!$OMP          kkind, kac, kbc, i, lock_num, &
!$OMP          hash, delta, gamma, achint, bcint, j)

!$OMP SINGLE
!$    ALLOCATE (locks(nlock))
!$OMP END SINGLE

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_init_lock(locks(lock_num))
!$    END DO
!$OMP END DO

!$OMP DO SCHEDULE(GUIDED)

      DO slot = 1, sab_all(1)%nl_size

         ikind = sab_all(1)%nlist_task(slot)%ikind
         jkind = sab_all(1)%nlist_task(slot)%jkind
         iatom = sab_all(1)%nlist_task(slot)%iatom
         jatom = sab_all(1)%nlist_task(slot)%jatom
         cell_b(:) = sab_all(1)%nlist_task(slot)%cell(:)

         IF (.NOT. ASSOCIATED(basis_set(ikind)%gto_basis_set)) CYCLE
         IF (.NOT. ASSOCIATED(basis_set(jkind)%gto_basis_set)) CYCLE

         irow = iatom
         icol = jatom

         ! get blocks
         DO i = 1, 3
            DO j = 1, 3
               CALL dbcsr_get_block_p(matrix_rv(i, j)%matrix, irow, icol, &
                                      blocks_rv(i, j)%block, found)
               blocks_rv(i, j)%block(:, :) = 0.0_dp
               CPASSERT(found)
            END DO
         END DO

         ! loop over all kinds for projector atom
         ! < iatom | katom > h < katom | jatom >
         DO kkind = 1, nkind
            iac = ikind + nkind*(kkind - 1)
            ibc = jkind + nkind*(kkind - 1)
            IF (.NOT. ASSOCIATED(sap_int(iac)%alist)) CYCLE
            IF (.NOT. ASSOCIATED(sap_int(ibc)%alist)) CYCLE
            CALL get_alist(sap_int(iac), alist_ac, iatom)
            CALL get_alist(sap_int(ibc), alist_bc, jatom)
            IF (.NOT. ASSOCIATED(alist_ac)) CYCLE
            IF (.NOT. ASSOCIATED(alist_bc)) CYCLE
            DO kac = 1, alist_ac%nclist
               DO kbc = 1, alist_bc%nclist
                  IF (alist_ac%clist(kac)%catom /= alist_bc%clist(kbc)%catom) CYCLE

                  IF (ALL(cell_b + alist_bc%clist(kbc)%cell - alist_ac%clist(kac)%cell == 0)) THEN
                     IF (ppnl_negligible(alist_ac%clist(kac), alist_bc%clist(kbc), eps_ppnl)) CYCLE
                     bcint => alist_bc%clist(kbc)%acint
                     achint => alist_ac%clist(kac)%achint
!$                   hash = INT(MOD(INT(irow - 1, int_8)*INT(natom, int_8) + INT(icol, int_8), INT(nlock, int_8))) + 1
!$                   CALL omp_set_lock(locks(hash))

                     CALL contract_giao(achint, bcint, blocks_rv, &
                                        particle_set(alist_ac%clist(kac)%catom)%r - particle_set(jatom)%r, &
                                        direction_Or)

!$                   CALL omp_unset_lock(locks(hash))
                     EXIT ! We have found a match and there can be only one single match
                  END IF
               END DO
            END DO
         END DO
         DO delta = 1, 3
            DO gamma = 1, 3
               NULLIFY (blocks_rv(gamma, delta)%block)
            END DO
         END DO
      END DO

!$OMP DO
!$    DO lock_num = 1, nlock
!$       call omp_destroy_lock(locks(lock_num))
!$    END DO
!$OMP END DO

!$OMP SINGLE
!$    DEALLOCATE (locks)
!$OMP END SINGLE NOWAIT

!$OMP END PARALLEL

      CALL release_sap_int(sap_int)

      DEALLOCATE (basis_set)

      CALL timestop(handle)

   END SUBROUTINE build_com_vnl_giao

! **************************************************************************************************
!> \brief Fetch AO blocks, retaining the initialization convention of each operator.
!> \param matrix ...
!> \param blocks ...
!> \param irow ...
!> \param icol ...
!> \param reset ...
!> \param go ...
! **************************************************************************************************
   SUBROUTINE get_moment_blocks(matrix, blocks, irow, icol, reset, go)
      TYPE(dbcsr_p_type), INTENT(IN)                     :: matrix(:)
      TYPE(block_p_type), INTENT(INOUT)                  :: blocks(:)
      INTEGER, INTENT(IN)                                :: irow, icol
      LOGICAL, INTENT(IN)                                :: reset
      LOGICAL, INTENT(INOUT)                             :: go

      INTEGER                                            :: i
      LOGICAL                                            :: found

      DO i = 1, SIZE(blocks)
         NULLIFY (blocks(i)%block)
         CALL dbcsr_get_block_p(matrix(i)%matrix, irow, icol, blocks(i)%block, found)
         go = go .AND. ASSOCIATED(blocks(i)%block)
         IF (reset .AND. ASSOCIATED(blocks(i)%block)) blocks(i)%block = 0.0_dp
      END DO
   END SUBROUTINE get_moment_blocks

! **************************************************************************************************
!> \brief Build a grouped list of moment pairs and signed destination blocks.
!>        Moment order: 1, x, y, z, xx, xy, xz, yy, yz, zz.
!> \param plan ...
!> \param active ...
! **************************************************************************************************
   SUBROUTINE make_moment_plan(plan, active)
      TYPE(moment_plan_type), INTENT(OUT)                :: plan
      LOGICAL, INTENT(IN)                                :: active(8)

      INTEGER, PARAMETER :: quad(3, 3) = RESHAPE([5, 6, 7, 6, 8, 9, 7, 9, 10], [3, 3])

      INTEGER                                            :: a, b, c, coeff(51, 10, 10), d, i, j, m, &
                                                            n, nt, o, q

      coeff = 0
      DO a = 1, 3
         b = MOD(a, 3) + 1
         c = MOD(b, 3) + 1
         ! [r_a,V] and (r x [r,V])_a
         IF (active(1)) THEN
            coeff(a, a + 1, 1) = 1
            coeff(a, 1, a + 1) = -1
         END IF
         IF (active(2)) THEN
            coeff(3 + a, b + 1, c + 1) = -1
            coeff(3 + a, c + 1, b + 1) = 1
         END IF
         DO d = a, 3
            q = quad(a, d)
            ! [r_a r_d,V], r_a V r_d, and {r_a r_d,V}
            IF (active(3)) THEN
               coeff(q + 2, q, 1) = 1
               coeff(q + 2, 1, q) = -1
            END IF
            IF (active(4)) coeff(q + 8, a + 1, d + 1) = 1
            IF (active(5)) THEN
               coeff(q + 14, q, 1) = 1
               coeff(q + 14, 1, q) = 1
            END IF
         END DO
         DO d = 1, 3
            o = a + 3*(d - 1)
            ! r_d (r x V r)_a and (r x V r)_a r_d
            IF (active(6)) THEN
               coeff(24 + o, quad(d, b), c + 1) = 1
               coeff(24 + o, quad(d, c), b + 1) = -1
            END IF
            IF (active(7)) THEN
               coeff(33 + o, b + 1, quad(d, c)) = 1
               coeff(33 + o, c + 1, quad(d, b)) = -1
            END IF
            ! Double commutator: right-coordinate product minus left-coordinate product.
            IF (active(8)) THEN
               coeff(42 + o, b + 1, quad(d, c)) = 1
               coeff(42 + o, c + 1, quad(d, b)) = -1
               coeff(42 + o, quad(d, b), c + 1) = -1
               coeff(42 + o, quad(d, c), b + 1) = 1
            END IF
         END DO
      END DO

      nt = 0
      plan%nproducts = 0
      DO n = 1, 10
         DO m = 1, 10
            j = nt + 1
            DO i = 1, 51
               IF (coeff(i, m, n) == 0) CYCLE
               nt = nt + 1
               plan%target(nt) = coeff(i, m, n)*i
            END DO
            IF (nt < j) CYCLE
            plan%nproducts = plan%nproducts + 1
            plan%pair(:, plan%nproducts) = [m, n]
            plan%first(plan%nproducts) = j
         END DO
      END DO
      plan%first(plan%nproducts + 1) = nt + 1
   END SUBROUTINE make_moment_plan

! **************************************************************************************************
!> \brief Contract each required moment pair once. Write directly into the destination
!>        for single-use products, otherwise reuse one temporary for all destinations.
!> \param a ...
!> \param b ...
!> \param blocks ...
!> \param plan ...
! **************************************************************************************************
   SUBROUTINE contract_moments(a, b, blocks, plan)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: a(:, :, :), b(:, :, :)
      TYPE(block_p_type), INTENT(IN)                     :: blocks(:)
      TYPE(moment_plan_type), INTENT(IN)                 :: plan

      INTEGER                                            :: first, i, j, last, m, n, na, nb, np, o
      REAL(KIND=dp)                                      :: alpha, tmp(SIZE(a, 1), SIZE(b, 1))

      na = SIZE(a, 1)
      nb = SIZE(b, 1)
      np = SIZE(a, 2)
      DO i = 1, plan%nproducts
         m = plan%pair(1, i)
         n = plan%pair(2, i)
         first = plan%first(i)
         last = plan%first(i + 1) - 1
         IF (first == last) THEN
            o = ABS(plan%target(first))
            alpha = REAL(SIGN(1, plan%target(first)), dp)
            CALL dgemm('N', 'T', na, nb, np, alpha, a(:, :, m), na, b(:, :, n), nb, &
                       1.0_dp, blocks(o)%block, SIZE(blocks(o)%block, 1))
         ELSE
            CALL dgemm('N', 'T', na, nb, np, 1.0_dp, a(:, :, m), na, b(:, :, n), nb, 0.0_dp, tmp, na)
            DO j = first, last
               o = ABS(plan%target(j))
               IF (plan%target(j) > 0) THEN
                  blocks(o)%block(1:na, 1:nb) = blocks(o)%block(1:na, 1:nb) + tmp
               ELSE
                  blocks(o)%block(1:na, 1:nb) = blocks(o)%block(1:na, 1:nb) - tmp
               END IF
            END DO
         END IF
      END DO
   END SUBROUTINE contract_moments

! **************************************************************************************************
!> \brief Accumulate R x [V,r] using three commutator blocks.
!> \param a ...
!> \param b ...
!> \param blocks ...
!> \param r ...
! **************************************************************************************************
   SUBROUTINE contract_mag(a, b, blocks, r)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: a(:, :, :), b(:, :, :)
      TYPE(block_p_type), INTENT(IN)                     :: blocks(3)
      REAL(KIND=dp), INTENT(IN)                          :: r(3)

      INTEGER                                            :: i, j, k, na, nb, np
      REAL(KIND=dp)                                      :: tmp(SIZE(a, 1), SIZE(b, 1))

      na = SIZE(a, 1)
      nb = SIZE(b, 1)
      np = SIZE(a, 2)
      DO i = 1, 3
         CALL dgemm('N', 'T', na, nb, np, 1.0_dp, a(:, :, 1), na, b(:, :, i + 1), nb, 0.0_dp, tmp, na)
         CALL dgemm('N', 'T', na, nb, np, -1.0_dp, a(:, :, i + 1), na, b(:, :, 1), nb, 1.0_dp, tmp, na)
         j = MOD(i, 3) + 1
         k = MOD(j, 3) + 1
         blocks(j)%block(1:na, 1:nb) = blocks(j)%block(1:na, 1:nb) + r(k)*tmp
         blocks(k)%block(1:na, 1:nb) = blocks(k)%block(1:na, 1:nb) - r(j)*tmp
      END DO
   END SUBROUTINE contract_mag

! **************************************************************************************************
!> \brief Accumulate R_gamma V r_delta or R_gamma r_delta V, reusing each moment product.
!> \param a ...
!> \param b ...
!> \param blocks ...
!> \param r ...
!> \param direction_Or ...
! **************************************************************************************************
   SUBROUTINE contract_giao(a, b, blocks, r, direction_Or)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: a(:, :, :), b(:, :, :)
      TYPE(block_p_type), INTENT(IN)                     :: blocks(3, 3)
      REAL(KIND=dp), INTENT(IN)                          :: r(3)
      LOGICAL, INTENT(IN)                                :: direction_Or

      INTEGER                                            :: delta, gamma, m, n, na, nb, np
      REAL(KIND=dp)                                      :: tmp(SIZE(a, 1), SIZE(b, 1))

      na = SIZE(a, 1)
      nb = SIZE(b, 1)
      np = SIZE(a, 2)
      DO delta = 1, 3
         m = 1
         n = 1
         IF (direction_Or) THEN
            n = delta + 1
         ELSE
            m = delta + 1
         END IF
         CALL dgemm('N', 'T', na, nb, np, 1.0_dp, a(:, :, m), na, b(:, :, n), nb, 0.0_dp, tmp, na)
         DO gamma = 1, 3
            blocks(gamma, delta)%block(1:na, 1:nb) = blocks(gamma, delta)%block(1:na, 1:nb) + r(gamma)*tmp
         END DO
      END DO
   END SUBROUTINE contract_giao

END MODULE commutator_rpnl
