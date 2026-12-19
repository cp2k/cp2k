!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Three-centre integrals (μν|P) and their derivatives for one atom triple, with a context
!>        shared by all threads and a workspace of each thread.
! **************************************************************************************************
MODULE ri_rs_three_centre_integrals
   USE ai_contraction,                  ONLY: abc_contract_xsmm
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell,&
                                              pbc
   USE coulomb_integral_interface,      ONLY: compute_coulomb_3c,&
                                              compute_coulomb_3c_derivs,&
                                              coulomb_integral_cleanup,&
                                              coulomb_integral_init
   USE input_constants,                 ONLY: do_potential_coulomb,&
                                              do_potential_id,&
                                              do_potential_short,&
                                              do_potential_truncated
   USE integral_library_types,          ONLY: coulomb_operator_type,&
                                              cutoff_screen_factor,&
                                              library_libint
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: ncoset
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE r12_fundamentals,                ONLY: r12_fundamentals_init
   USE ri_rs_types,                     ONLY: three_centre_context_type,&
                                              three_centre_workspace_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_three_centre_integrals'

   PUBLIC :: three_centre_integrals_of_atom_triple, three_centre_integrals_of_atom_triple_images, &
             three_centre_integral_derivatives_of_atom_triple, three_centre_context_create, &
             three_centre_context_release, three_centre_workspace_create, &
             three_centre_workspace_release, &
             build_3c_integral_block

CONTAINS

! **************************************************************************************************
!> \brief Build screening and contraction data shared by repeated 3c-integral block evaluations.
!> \param ctx ...
!> \param potential_parameter ...
!> \param basis_j ...
!> \param basis_k ...
!> \param basis_i ...
!> \param atomic_kind_set ...
!> \param cell ...
!> \param natom ...
!> \param para_env ...
!> \param particle_set ...
! **************************************************************************************************
   SUBROUTINE three_centre_context_create(ctx, potential_parameter, basis_j, basis_k, basis_i, &
                                          atomic_kind_set, cell, natom, para_env, particle_set)
      TYPE(three_centre_context_type), INTENT(OUT)       :: ctx
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      TYPE(gto_basis_set_p_type), DIMENSION(:)           :: basis_j, basis_k, basis_i
      TYPE(atomic_kind_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: atomic_kind_set
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      INTEGER, INTENT(IN)                                :: natom
      TYPE(mp_para_env_type), INTENT(IN), POINTER        :: para_env
      TYPE(particle_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: particle_set

      CHARACTER(LEN=*), PARAMETER :: routineN = 'three_centre_context_create'

      INTEGER                                            :: egfi, handle, ibasis, ilist, imax, iset, &
                                                            jset, kset, l, nbasis, ncoi, npgf_l, &
                                                            sgfi
      INTEGER, DIMENSION(:), POINTER                     :: lmax_i, lmin_i, npgfi, npgfj, npgfk, &
                                                            nsgfi, nsgfj, nsgfk
      TYPE(gto_basis_set_type), POINTER                  :: basis_set

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(atomic_kind_set))
      CPASSERT(ASSOCIATED(cell))
      CPASSERT(ASSOCIATED(para_env))
      CPASSERT(ASSOCIATED(particle_set))

      ctx%potential_parameter = potential_parameter
      ctx%op_ij = potential_parameter%potential_type
      ctx%op_jk = do_potential_id

      IF (ctx%op_ij == do_potential_truncated .OR. ctx%op_ij == do_potential_short) THEN
         ctx%dr_ij = potential_parameter%cutoff_radius*cutoff_screen_factor
         ctx%dr_ik = potential_parameter%cutoff_radius*cutoff_screen_factor
      ELSE IF (ctx%op_ij == do_potential_coulomb) THEN
         ctx%dr_ij = 1000000.0_dp
         ctx%dr_ik = 1000000.0_dp
      END IF

      ctx%cell => cell
      ctx%natom = natom
      ctx%particle_set => particle_set
      CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, kind_of=ctx%kind_of)
      CALL get_cell(cell=ctx%cell, h=ctx%hmat)

      ctx%basis_i = basis_i
      ctx%basis_j = basis_j
      ctx%basis_k = basis_k

      ! max l per basis for libint; max nset/nco/nsgf for the LIBXSMM contraction buffers
      nbasis = SIZE(basis_i)
      DO ibasis = 1, nbasis
         CALL get_gto_basis_set(gto_basis_set=basis_i(ibasis)%gto_basis_set, maxl=imax, &
                                lmax=lmax_i, lmin=lmin_i, nset=iset, nsgf_set=nsgfi, npgf=npgfi)
         ctx%maxli = MAX(ctx%maxli, imax)
         ctx%max_nset = MAX(ctx%max_nset, iset)
         ctx%max_nsgfi = MAX(ctx%max_nsgfi, MAXVAL(nsgfi))
         ctx%max_ncoi = MAX(ctx%max_ncoi, MAXVAL(npgfi)*ncoset(ctx%maxli))
         DO l = 0, imax
            npgf_l = 0
            DO jset = 1, iset
               IF (lmin_i(jset) == l .AND. lmax_i(jset) == l) npgf_l = npgf_l + npgfi(jset)
            END DO
            ctx%max_ncoi = MAX(ctx%max_ncoi, npgf_l*ncoset(l))
         END DO
      END DO
      DO ibasis = 1, nbasis
         CALL get_gto_basis_set(gto_basis_set=basis_j(ibasis)%gto_basis_set, maxl=imax, &
                                nset=jset, nsgf_set=nsgfj, npgf=npgfj)
         ctx%maxlj = MAX(ctx%maxlj, imax)
         ctx%max_nset = MAX(ctx%max_nset, jset)
         ctx%max_nsgfj = MAX(ctx%max_nsgfj, MAXVAL(nsgfj))
         ctx%max_ncoj = MAX(ctx%max_ncoj, MAXVAL(npgfj)*ncoset(ctx%maxlj))
      END DO
      DO ibasis = 1, nbasis
         CALL get_gto_basis_set(gto_basis_set=basis_k(ibasis)%gto_basis_set, maxl=imax, &
                                nset=kset, nsgf_set=nsgfk, npgf=npgfk)
         ctx%maxlk = MAX(ctx%maxlk, imax)
         ctx%max_nset = MAX(ctx%max_nset, kset)
         ctx%max_nsgfk = MAX(ctx%max_nsgfk, MAXVAL(nsgfk))
         ctx%max_ncok = MAX(ctx%max_ncok, MAXVAL(npgfk)*ncoset(ctx%maxlk))
      END DO
      ctx%m_max = ctx%maxli + ctx%maxlj + ctx%maxlk
      ctx%max_am = MAX(ctx%maxli, ctx%maxlj, ctx%maxlk)

      ! contiguous (and for j transposed) sphi copies, shared read-only across threads
      ALLOCATE (ctx%spi(ctx%max_nset, nbasis), ctx%tspj(ctx%max_nset, nbasis), &
                ctx%spk(ctx%max_nset, nbasis))
      DO ibasis = 1, nbasis
         DO iset = 1, ctx%max_nset
            NULLIFY (ctx%spi(iset, ibasis)%array)
            NULLIFY (ctx%tspj(iset, ibasis)%array)
            NULLIFY (ctx%spk(iset, ibasis)%array)
         END DO
      END DO
      DO ilist = 1, 3
         DO ibasis = 1, nbasis
            IF (ilist == 1) basis_set => basis_i(ibasis)%gto_basis_set
            IF (ilist == 2) basis_set => basis_j(ibasis)%gto_basis_set
            IF (ilist == 3) basis_set => basis_k(ibasis)%gto_basis_set
            DO iset = 1, basis_set%nset
               ncoi = basis_set%npgf(iset)*ncoset(basis_set%lmax(iset))
               sgfi = basis_set%first_sgf(1, iset)
               egfi = sgfi + basis_set%nsgf_set(iset) - 1
               IF (ilist == 1) THEN
                  ALLOCATE (ctx%spi(iset, ibasis)%array(ncoi, basis_set%nsgf_set(iset)))
                  ctx%spi(iset, ibasis)%array(:, :) = basis_set%sphi(1:ncoi, sgfi:egfi)
               ELSE IF (ilist == 2) THEN
                  ALLOCATE (ctx%tspj(iset, ibasis)%array(basis_set%nsgf_set(iset), ncoi))
                  ctx%tspj(iset, ibasis)%array(:, :) = TRANSPOSE(basis_set%sphi(1:ncoi, sgfi:egfi))
               ELSE
                  ALLOCATE (ctx%spk(iset, ibasis)%array(ncoi, basis_set%nsgf_set(iset)))
                  ctx%spk(iset, ibasis)%array(:, :) = basis_set%sphi(1:ncoi, sgfi:egfi)
               END IF
            END DO
         END DO
      END DO

      ! MPI-collective table preparation stays outside the per-thread workspace lifecycle.
      CALL r12_fundamentals_init(ctx%m_max, potential_parameter, para_env)

      CALL timestop(handle)

   END SUBROUTINE three_centre_context_create

! **************************************************************************************************
!> \brief Releases the shared 3c-integral context.
!> \param ctx ...
! **************************************************************************************************
   SUBROUTINE three_centre_context_release(ctx)

      TYPE(three_centre_context_type), INTENT(INOUT)     :: ctx

      INTEGER                                            :: ibasis, iset

      DO iset = 1, SIZE(ctx%spi, 1)
         DO ibasis = 1, SIZE(ctx%spi, 2)
            IF (ASSOCIATED(ctx%spi(iset, ibasis)%array)) DEALLOCATE (ctx%spi(iset, ibasis)%array)
            IF (ASSOCIATED(ctx%tspj(iset, ibasis)%array)) DEALLOCATE (ctx%tspj(iset, ibasis)%array)
            IF (ASSOCIATED(ctx%spk(iset, ibasis)%array)) DEALLOCATE (ctx%spk(iset, ibasis)%array)
         END DO
      END DO
      DEALLOCATE (ctx%spi, ctx%tspj, ctx%spk)
      NULLIFY (ctx%spi, ctx%tspj, ctx%spk, ctx%particle_set, ctx%cell)
      IF (ALLOCATED(ctx%kind_of)) DEALLOCATE (ctx%kind_of)
      IF (ALLOCATED(ctx%basis_i)) DEALLOCATE (ctx%basis_i)
      IF (ALLOCATED(ctx%basis_j)) DEALLOCATE (ctx%basis_j)
      IF (ALLOCATED(ctx%basis_k)) DEALLOCATE (ctx%basis_k)

   END SUBROUTINE three_centre_context_release

! **************************************************************************************************
!> \brief Creates a per-thread 3c workspace: libint object + LIBXSMM contraction buffers.
!> \param ws per-thread workspace, created here
!> \param ctx shared context from three_centre_context_create
!> \param derivative_order 1 for three_centre_integral_derivatives_of_atom_triple, default 0
! **************************************************************************************************
   SUBROUTINE three_centre_workspace_create(ws, ctx, derivative_order)

      TYPE(three_centre_workspace_type), INTENT(OUT)     :: ws
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      INTEGER, INTENT(IN), OPTIONAL                      :: derivative_order

      INTEGER                                            :: my_derivative_order

      my_derivative_order = 0
      IF (PRESENT(derivative_order)) my_derivative_order = derivative_order
      CALL coulomb_integral_init(ws%integrals, max_am_3c=ctx%max_am, &
                                 derivative_order=my_derivative_order, library=library_libint)
      ALLOCATE (ws%cpp_buffer(ctx%max_nsgfj*ctx%max_ncok), &
                ws%ccp_buffer(ctx%max_nsgfj*ctx%max_nsgfk*ctx%max_ncoi))

   END SUBROUTINE three_centre_workspace_create

! **************************************************************************************************
!> \brief Releases a per-thread 3c workspace.
!> \param ws ...
! **************************************************************************************************
   SUBROUTINE three_centre_workspace_release(ws)

      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws

      CALL coulomb_integral_cleanup(ws%integrals)
      DEALLOCATE (ws%cpp_buffer, ws%ccp_buffer)

   END SUBROUTINE three_centre_workspace_release

! **************************************************************************************************
!> \brief Computes the 3c integral block (μ(atom_j) ν(atom_k) | P(atom_i)) for ONE atom triple,
!>        accumulating into the caller-zeroed int_3c at the given block offsets.
!>        Thread-safe: reads the frozen ctx + read-only module tables, mutates only its arguments
!>        and the per-thread ws.
!> \param int_3c pre-zeroed target; the triple's contribution is accumulated in place
!> \param ctx shared context from three_centre_context_create
!> \param ws per-thread workspace from three_centre_workspace_create
!> \param atom_j atom of the AO function mu
!> \param atom_k atom of the AO function nu
!> \param atom_i atom of the RI function P
!> \param cell_j cell of atom_j (default the reference cell)
!> \param cell_k cell of atom_k (default the reference cell)
!> \param cell_i cell of atom_i (default the reference cell)
!> \param j_offset block offset of atom_j's first sgf in int_3c dim 1 (default 0)
!> \param k_offset block offset of atom_k's first sgf in int_3c dim 2 (default 0)
!> \param i_offset block offset of atom_i's first RI sgf in int_3c dim 3 (default 0)
!> \param screened .TRUE. if the kind-radius screens killed the whole triple (int_3c untouched)
!> \param i_sets only the RI sets i_sets(1), ..., i_sets(2) of atom_i are computed
!>        (default all sets)
! **************************************************************************************************
   SUBROUTINE three_centre_integrals_of_atom_triple(int_3c, ctx, ws, atom_j, atom_k, atom_i, &
                                                    cell_j, cell_k, cell_i, &
                                                    j_offset, k_offset, i_offset, screened, i_sets)

      REAL(KIND=dp), DIMENSION(:, :, :)                  :: int_3c
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws
      INTEGER, INTENT(IN)                                :: atom_j, atom_k, atom_i
      INTEGER, DIMENSION(3), INTENT(IN), OPTIONAL        :: cell_j, cell_k, cell_i
      INTEGER, INTENT(IN), OPTIONAL                      :: j_offset, k_offset, i_offset
      LOGICAL, INTENT(OUT), OPTIONAL                     :: screened
      INTEGER, DIMENSION(2), INTENT(IN), OPTIONAL        :: i_sets

      INTEGER                                            :: my_i_offset, my_j_offset, my_k_offset
      INTEGER, DIMENSION(3)                              :: my_cell_i, my_cell_j, my_cell_k
      REAL(KIND=dp)                                      :: dij, dik, djk, kind_radius_i, &
                                                            kind_radius_j, kind_radius_k
      REAL(KIND=dp), DIMENSION(3)                        :: ri, rij, rik, rj, rjk, rk
      REAL(KIND=dp), DIMENSION(3, 1)                     :: img_dist, img_rj, img_rk

      IF (PRESENT(screened)) screened = .FALSE.

      my_cell_i(1:3) = 0
      IF (PRESENT(cell_i)) my_cell_i(1:3) = cell_i(1:3)
      my_cell_j(1:3) = 0
      IF (PRESENT(cell_j)) my_cell_j(1:3) = cell_j(1:3)
      my_cell_k(1:3) = 0
      IF (PRESENT(cell_k)) my_cell_k(1:3) = cell_k(1:3)
      my_i_offset = 0
      IF (PRESENT(i_offset)) my_i_offset = i_offset
      my_j_offset = 0
      IF (PRESENT(j_offset)) my_j_offset = j_offset
      my_k_offset = 0
      IF (PRESENT(k_offset)) my_k_offset = k_offset

      ri = pbc(ctx%particle_set(atom_i)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(my_cell_i, dp))
      rj = pbc(ctx%particle_set(atom_j)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(my_cell_j, dp))
      rk = pbc(ctx%particle_set(atom_k)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(my_cell_k, dp))

      rjk(1:3) = rk(1:3) - rj(1:3)
      rij(1:3) = rj(1:3) - ri(1:3)
      rik(1:3) = rk(1:3) - ri(1:3)

      djk = NORM2(rjk)
      dij = NORM2(rij)
      dik = NORM2(rik)

      kind_radius_i = ctx%basis_i(ctx%kind_of(atom_i))%gto_basis_set%kind_radius
      kind_radius_j = ctx%basis_j(ctx%kind_of(atom_j))%gto_basis_set%kind_radius
      kind_radius_k = ctx%basis_k(ctx%kind_of(atom_k))%gto_basis_set%kind_radius

      IF (kind_radius_j + kind_radius_i + ctx%dr_ij < dij .OR. &
          kind_radius_j + kind_radius_k + ctx%dr_jk < djk .OR. &
          kind_radius_k + kind_radius_i + ctx%dr_ik < dik) THEN
         IF (PRESENT(screened)) screened = .TRUE.
         RETURN
      END IF

      img_rj(:, 1) = rj
      img_rk(:, 1) = rk
      img_dist(:, 1) = [djk, dij, dik]
      CALL build_3c_set_triples(int_3c, ctx, ws, atom_j, atom_k, atom_i, ri, img_rj, img_rk, &
                                img_dist, 1, .FALSE., my_j_offset, my_k_offset, my_i_offset, i_sets)

   END SUBROUTINE three_centre_integrals_of_atom_triple

! **************************************************************************************************
!> \brief Image-summed 3c integral block for one atom triple, accumulated into int_3c,
!>          (μ ν|P) = Σ_{R,S} (μ(atom_j, R) ν(atom_k, S) | P(atom_i, 0)),
!>        R and S in [-image_extent, image_extent]. Screening and thread safety as in
!>        three_centre_integrals_of_atom_triple.
!> \param int_3c accumulated target (atom_j sgf, atom_k sgf, atom_i RI sgf)
!> \param ctx shared context from three_centre_context_create
!> \param ws per-thread workspace from three_centre_workspace_create
!> \param atom_j ...
!> \param atom_k ...
!> \param atom_i ...
!> \param image_extent largest image cell index of the AO atoms per direction
!> \param any_kept .TRUE. if an image triple passed the kind-radius screen
! **************************************************************************************************
   SUBROUTINE three_centre_integrals_of_atom_triple_images(int_3c, ctx, ws, atom_j, atom_k, &
                                                           atom_i, image_extent, any_kept)

      REAL(KIND=dp), DIMENSION(:, :, :)                  :: int_3c
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws
      INTEGER, INTENT(IN)                                :: atom_j, atom_k, atom_i
      INTEGER, DIMENSION(3), INTENT(IN)                  :: image_extent
      LOGICAL, INTENT(OUT)                               :: any_kept

      INTEGER                                            :: ix_R, ix_S, iy_R, iy_S, iz_R, iz_S, n_img
      REAL(KIND=dp)                                      :: dij, dik, djk, kind_radius_i, &
                                                            kind_radius_j, kind_radius_k
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: img_dist, img_rj, img_rk
      REAL(KIND=dp), DIMENSION(3)                        :: ri, rj, rj0, rk, rk0

      kind_radius_i = ctx%basis_i(ctx%kind_of(atom_i))%gto_basis_set%kind_radius
      kind_radius_j = ctx%basis_j(ctx%kind_of(atom_j))%gto_basis_set%kind_radius
      kind_radius_k = ctx%basis_k(ctx%kind_of(atom_k))%gto_basis_set%kind_radius

      ! Image triples that pass the kind-radius triangle screen, in the loop order R, S.
      ri = pbc(ctx%particle_set(atom_i)%r(1:3), ctx%cell)
      rj0 = pbc(ctx%particle_set(atom_j)%r(1:3), ctx%cell)
      rk0 = pbc(ctx%particle_set(atom_k)%r(1:3), ctx%cell)
      n_img = PRODUCT(2*image_extent + 1)**2
      ALLOCATE (img_rj(3, n_img), img_rk(3, n_img), img_dist(3, n_img))
      n_img = 0
      DO ix_R = -image_extent(1), image_extent(1)
      DO iy_R = -image_extent(2), image_extent(2)
      DO iz_R = -image_extent(3), image_extent(3)
         rj = rj0 + MATMUL(ctx%hmat, REAL([ix_R, iy_R, iz_R], dp))
         dij = NORM2(rj - ri)
         IF (kind_radius_j + kind_radius_i + ctx%dr_ij < dij) CYCLE
         DO ix_S = -image_extent(1), image_extent(1)
         DO iy_S = -image_extent(2), image_extent(2)
         DO iz_S = -image_extent(3), image_extent(3)
            rk = rk0 + MATMUL(ctx%hmat, REAL([ix_S, iy_S, iz_S], dp))
            djk = NORM2(rk - rj)
            dik = NORM2(rk - ri)
            IF (kind_radius_j + kind_radius_k + ctx%dr_jk < djk .OR. &
                kind_radius_k + kind_radius_i + ctx%dr_ik < dik) CYCLE
            n_img = n_img + 1
            img_rj(:, n_img) = rj
            img_rk(:, n_img) = rk
            img_dist(:, n_img) = [djk, dij, dik]
         END DO
         END DO
         END DO
      END DO
      END DO
      END DO
      any_kept = n_img > 0

      CALL build_3c_set_triples(int_3c, ctx, ws, atom_j, atom_k, atom_i, ri, img_rj, img_rk, &
                                img_dist, n_img, .TRUE., 0, 0, 0)

      DEALLOCATE (img_rj, img_rk, img_dist)

   END SUBROUTINE three_centre_integrals_of_atom_triple_images

! **************************************************************************************************
!> \brief Set-triple loop shared by the 3c block builders: for every (iset, jset, kset)
!>          int_3c(j, k, i) += Σ_img C_j C_k C_i (j(r_j^img) k(r_k^img) | i(r_i)),
!>        primitive integrals of the images that pass the set-radius screens summed first
!>        (sum_images) or, for one image, contracted directly.
!> \param int_3c accumulated target
!> \param ctx shared context from three_centre_context_create
!> \param ws per-thread workspace from three_centre_workspace_create
!> \param atom_j ...
!> \param atom_k ...
!> \param atom_i ...
!> \param ri position of the RI atom
!> \param img_rj positions of the AO atom j per image
!> \param img_rk positions of the AO atom k per image
!> \param img_dist distances |r_k - r_j|, |r_j - r_i|, |r_k - r_i| per image
!> \param n_img number of images
!> \param sum_images .TRUE.: sum the primitive integrals over the images; .FALSE.: n_img = 1
!> \param j_offset block offset in int_3c dim 1
!> \param k_offset block offset in int_3c dim 2
!> \param i_offset block offset in int_3c dim 3
!> \param i_sets only the RI sets i_sets(1), ..., i_sets(2) of atom_i (default all sets)
! **************************************************************************************************
   SUBROUTINE build_3c_set_triples(int_3c, ctx, ws, atom_j, atom_k, atom_i, ri, img_rj, img_rk, &
                                   img_dist, n_img, sum_images, j_offset, k_offset, i_offset, i_sets)

      REAL(KIND=dp), DIMENSION(:, :, :)                  :: int_3c
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws
      INTEGER, INTENT(IN)                                :: atom_j, atom_k, atom_i
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: ri
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: img_rj, img_rk, img_dist
      INTEGER, INTENT(IN)                                :: n_img
      LOGICAL, INTENT(IN)                                :: sum_images
      INTEGER, INTENT(IN)                                :: j_offset, k_offset, i_offset
      INTEGER, DIMENSION(2), INTENT(IN), OPTIONAL        :: i_sets

      INTEGER :: block_end_i, block_end_j, block_end_k, block_start_i, block_start_j, &
         block_start_k, first_iset, ikind, img, iset, jkind, jset, kkind, kset, last_iset, n_used, &
         ncoi, ncoj, ncok, nseti, nsetj, nsetk, sgfi, sgfj, sgfk
      INTEGER, DIMENSION(:), POINTER                     :: lmax_i, lmax_j, lmax_k, lmin_i, lmin_j, &
                                                            lmin_k, npgfi, npgfj, npgfk, nsgfi, &
                                                            nsgfj, nsgfk
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf_i, first_sgf_j, first_sgf_k
      REAL(KIND=dp)                                      :: dij, dik, djk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: sijk, sijk_contr, sijk_sum
      REAL(KIND=dp), DIMENSION(:), POINTER               :: set_radius_i, set_radius_j, set_radius_k
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rpgf_i, rpgf_j, rpgf_k, zeti, zetj, zetk

      ikind = ctx%kind_of(atom_i)
      jkind = ctx%kind_of(atom_j)
      kkind = ctx%kind_of(atom_k)

      CALL get_gto_basis_set(ctx%basis_i(ikind)%gto_basis_set, first_sgf=first_sgf_i, &
                             lmax=lmax_i, lmin=lmin_i, npgf=npgfi, nset=nseti, &
                             nsgf_set=nsgfi, pgf_radius=rpgf_i, set_radius=set_radius_i, zet=zeti)
      CALL get_gto_basis_set(ctx%basis_j(jkind)%gto_basis_set, first_sgf=first_sgf_j, &
                             lmax=lmax_j, lmin=lmin_j, npgf=npgfj, nset=nsetj, &
                             nsgf_set=nsgfj, pgf_radius=rpgf_j, set_radius=set_radius_j, zet=zetj)
      CALL get_gto_basis_set(ctx%basis_k(kkind)%gto_basis_set, first_sgf=first_sgf_k, &
                             lmax=lmax_k, lmin=lmin_k, npgf=npgfk, nset=nsetk, &
                             nsgf_set=nsgfk, pgf_radius=rpgf_k, set_radius=set_radius_k, zet=zetk)

      first_iset = 1
      last_iset = nseti
      IF (PRESENT(i_sets)) THEN
         first_iset = i_sets(1)
         last_iset = i_sets(2)
      END IF
      DO iset = first_iset, last_iset
         DO jset = 1, nsetj
            DO kset = 1, nsetk
               ncoi = npgfi(iset)*ncoset(lmax_i(iset))
               ncoj = npgfj(jset)*ncoset(lmax_j(jset))
               ncok = npgfk(kset)*ncoset(lmax_k(kset))
               IF (ncoj*ncok*ncoi <= 0) CYCLE

               ! Σ over the images of the primitive integrals of this set triple
               n_used = 0
               DO img = 1, n_img
                  djk = img_dist(1, img)
                  dij = img_dist(2, img)
                  dik = img_dist(3, img)
                  IF (set_radius_j(jset) + set_radius_i(iset) + ctx%dr_ij < dij) CYCLE
                  IF (set_radius_j(jset) + set_radius_k(kset) + ctx%dr_jk < djk) CYCLE
                  IF (set_radius_k(kset) + set_radius_i(iset) + ctx%dr_ik < dik) CYCLE
                  IF (n_used == 0) THEN
                     ALLOCATE (sijk(ncoj, ncok, ncoi))
                     IF (sum_images) THEN
                        ALLOCATE (sijk_sum(ncoj, ncok, ncoi))
                        sijk_sum(:, :, :) = 0.0_dp
                     END IF
                  END IF
                  n_used = n_used + 1
                  ! compute_coulomb_3c writes only the primitives that pass its own screen
                  sijk(:, :, :) = 0.0_dp
                  CALL compute_coulomb_3c(ws%integrals, lmin_j(jset), lmax_j(jset), lmin_k(kset), lmax_k(kset), &
                                          lmin_i(iset), lmax_i(iset), npgfj(jset), npgfk(kset), npgfi(iset), &
                                          zetj(:, jset), zetk(:, kset), zeti(:, iset), rpgf_j(:, jset), &
                                          rpgf_k(:, kset), rpgf_i(:, iset), img_rj(:, img), img_rk(:, img), ri, &
                                          sijk, ctx%potential_parameter, dab=djk, dac=dij, dbc=dik)
                  IF (sum_images) sijk_sum(:, :, :) = sijk_sum(:, :, :) + sijk(:, :, :)
               END DO
               IF (n_used == 0) CYCLE
               IF (.NOT. sum_images) CALL MOVE_ALLOC(sijk, sijk_sum)

               ALLOCATE (sijk_contr(nsgfj(jset), nsgfk(kset), nsgfi(iset)))
               CALL abc_contract_xsmm(sijk_contr, sijk_sum, ctx%tspj(jset, jkind)%array, &
                                      ctx%spk(kset, kkind)%array, ctx%spi(iset, ikind)%array, &
                                      ncoj, ncok, ncoi, nsgfj(jset), nsgfk(kset), &
                                      nsgfi(iset), ws%cpp_buffer, ws%ccp_buffer)
               IF (ALLOCATED(sijk)) DEALLOCATE (sijk)
               DEALLOCATE (sijk_sum)

               sgfi = first_sgf_i(1, iset)
               sgfj = first_sgf_j(1, jset)
               sgfk = first_sgf_k(1, kset)
               block_start_j = sgfj + j_offset
               block_end_j = sgfj + nsgfj(jset) - 1 + j_offset
               block_start_k = sgfk + k_offset
               block_end_k = sgfk + nsgfk(kset) - 1 + k_offset
               block_start_i = sgfi + i_offset
               block_end_i = sgfi + nsgfi(iset) - 1 + i_offset

               int_3c(block_start_j:block_end_j, &
                      block_start_k:block_end_k, &
                      block_start_i:block_end_i) = &
                  int_3c(block_start_j:block_end_j, &
                         block_start_k:block_end_k, &
                         block_start_i:block_end_i) + &
                  sijk_contr(:, :, :)
               DEALLOCATE (sijk_contr)
            END DO
         END DO
      END DO

   END SUBROUTINE build_3c_set_triples

! **************************************************************************************************
!> \brief Values and derivatives of the 3c integrals (μ(atom_j) ν(atom_k) | P(atom_i)) of ONE atom triple
!>        with respect to the centres R_j of atom_j and R_k of atom_k; the derivative with respect
!>        to the centre of atom_i is minus their sum. The screening is the same as in
!>        three_centre_integrals_of_atom_triple.
!> \param deriv derivatives on j (1:3) and k (4:6) of the retained set triples
!> \param der_index linear index in int_3c of each column of deriv
!> \param n_der number of columns written
!> \param ctx shared context from three_centre_context_create
!> \param ws per-thread workspace from three_centre_workspace_create with derivative_order = 1
!> \param atom_j atom of the AO function μ
!> \param atom_k atom of the AO function ν
!> \param atom_i atom of the RI function P
!> \param cell_j cell of atom_j
!> \param cell_k cell of atom_k
!> \param cell_i cell of atom_i
!> \param i_sets only the RI sets i_sets(1), ..., i_sets(2) of atom_i, stored from the first
!>        function of set i_sets(1) on (default all sets)
!> \param int_3c values of the same block, indexed (μ, ν, P)
!> \param value_ws per-thread workspace for the values, with derivative_order = 0
!> \param screened whether the atom triple is outside the kind radii
!> \param block_max largest absolute value or derivative in the block
!> \param squares sum of squares over P and all seven components for each AO pair, if not screened
! **************************************************************************************************
   SUBROUTINE three_centre_integral_derivatives_of_atom_triple(deriv, der_index, n_der, ctx, ws, &
                                                               atom_j, atom_k, atom_i, cell_j, &
                                                               cell_k, cell_i, i_sets, int_3c, &
                                                               value_ws, screened, block_max, squares)

      INTEGER, INTENT(OUT)                               :: n_der
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT), &
         TARGET                                          :: ws
      INTEGER, INTENT(IN)                                :: atom_j, atom_k, atom_i
      INTEGER, DIMENSION(3), INTENT(IN)                  :: cell_j, cell_k, cell_i
      INTEGER, DIMENSION(2), INTENT(IN), OPTIONAL        :: i_sets
      REAL(dp), INTENT(OUT)                              :: int_3c(:, :, :)
      INTEGER, INTENT(OUT)                               :: der_index(SIZE(int_3c))
      REAL(dp), INTENT(OUT)                              :: deriv(6, SIZE(int_3c))
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: value_ws
      LOGICAL, INTENT(OUT)                               :: screened
      REAL(dp), INTENT(OUT)                              :: block_max
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: squares(:, :)

      INTEGER, PARAMETER                                 :: ncomp = 7

      INTEGER :: first_i, first_iset, ikind, iset, j, jkind, jset, k, kkind, kset, last_iset, &
         ncoi, ncoj, ncok, ni, nj, nk, nseti, nsetj, nsetk, p, sgfi, sgfj, sgfk
      INTEGER(int_8)                                     :: n_ccp, n_cpp
      INTEGER, DIMENSION(:), POINTER                     :: lmax_i, lmax_j, lmax_k, lmin_i, lmin_j, &
                                                            lmin_k, npgfi, npgfj, npgfk, nsgfi, &
                                                            nsgfj, nsgfk
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf_i, first_sgf_j, first_sgf_k
      REAL(dp)                                           :: rmin_i, rmin_j, rmin_k
      REAL(dp), ALLOCATABLE                              :: sums(:, :, :)
      REAL(dp), CONTIGUOUS, POINTER                      :: contracted(:, :, :, :), dijk(:, :, :, :)
      REAL(KIND=dp)                                      :: dij, dik, djk, kind_radius_i, &
                                                            kind_radius_j, kind_radius_k
      REAL(KIND=dp), DIMENSION(3)                        :: ri, rj, rk
      REAL(KIND=dp), DIMENSION(:), POINTER               :: set_radius_i, set_radius_j, set_radius_k
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rpgf_i, rpgf_j, rpgf_k, scon_i, scon_j, &
                                                            scon_k, zeti, zetj, zetk

      block_max = 0.0_dp
      int_3c = 0.0_dp
      n_der = 0
      ri = pbc(ctx%particle_set(atom_i)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(cell_i, dp))
      rj = pbc(ctx%particle_set(atom_j)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(cell_j, dp))
      rk = pbc(ctx%particle_set(atom_k)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(cell_k, dp))
      djk = NORM2(rk - rj)
      dij = NORM2(rj - ri)
      dik = NORM2(rk - ri)

      ikind = ctx%kind_of(atom_i)
      jkind = ctx%kind_of(atom_j)
      kkind = ctx%kind_of(atom_k)
      CALL get_gto_basis_set(ctx%basis_i(ikind)%gto_basis_set, first_sgf=first_sgf_i, &
                             lmax=lmax_i, lmin=lmin_i, npgf=npgfi, nset=nseti, &
                             nsgf_set=nsgfi, pgf_radius=rpgf_i, set_radius=set_radius_i, &
                             scon=scon_i, zet=zeti, kind_radius=kind_radius_i)
      CALL get_gto_basis_set(ctx%basis_j(jkind)%gto_basis_set, first_sgf=first_sgf_j, &
                             lmax=lmax_j, lmin=lmin_j, npgf=npgfj, nset=nsetj, &
                             nsgf_set=nsgfj, pgf_radius=rpgf_j, set_radius=set_radius_j, &
                             scon=scon_j, zet=zetj, kind_radius=kind_radius_j)
      CALL get_gto_basis_set(ctx%basis_k(kkind)%gto_basis_set, first_sgf=first_sgf_k, &
                             lmax=lmax_k, lmin=lmin_k, npgf=npgfk, nset=nsetk, &
                             nsgf_set=nsgfk, pgf_radius=rpgf_k, set_radius=set_radius_k, &
                             scon=scon_k, zet=zetk, kind_radius=kind_radius_k)
      screened = kind_radius_j + kind_radius_i + ctx%dr_ij < dij .OR. &
                 kind_radius_j + kind_radius_k + ctx%dr_jk < djk .OR. &
                 kind_radius_k + kind_radius_i + ctx%dr_ik < dik
      IF (screened) RETURN

      ! Keep separate sums over P for the value and the two gradient norms.
      ALLOCATE (sums(3, SIZE(int_3c, 1), SIZE(int_3c, 2)), SOURCE=0.0_dp)
      first_iset = 1
      last_iset = nseti
      IF (PRESENT(i_sets)) THEN
         first_iset = i_sets(1)
         last_iset = i_sets(2)
      END IF
      DO iset = first_iset, last_iset
         rmin_i = MINVAL(rpgf_i(1:npgfi(iset), iset))
         DO jset = 1, nsetj
            IF (set_radius_j(jset) + set_radius_i(iset) + ctx%dr_ij < dij) CYCLE
            rmin_j = MINVAL(rpgf_j(1:npgfj(jset), jset))
            DO kset = 1, nsetk
               IF (set_radius_j(jset) + set_radius_k(kset) + ctx%dr_jk < djk) CYCLE
               IF (set_radius_k(kset) + set_radius_i(iset) + ctx%dr_ik < dik) CYCLE
               ! Match the compact primitive layout of scon for all seven components.
               ncoi = npgfi(iset)*(ncoset(lmax_i(iset)) - ncoset(lmin_i(iset) - 1))
               ncoj = npgfj(jset)*(ncoset(lmax_j(jset)) - ncoset(lmin_j(jset) - 1))
               ncok = npgfk(kset)*(ncoset(lmax_k(kset)) - ncoset(lmin_k(kset) - 1))
               IF (MIN(ncoj, ncok, ncoi) <= 0) CYCLE
               first_i = first_sgf_i(1, iset)
               sgfi = first_i - first_sgf_i(1, first_iset) + 1
               sgfj = first_sgf_j(1, jset)
               sgfk = first_sgf_k(1, kset)
               ! Components 1:3 and 4:6 are the derivatives on j and k. The last is the value.
               nj = nsgfj(jset)
               nk = nsgfk(kset)
               ni = nsgfi(iset)
               ! Alternate the two thread buffers through the three contractions. The second
               ! product can overwrite dijk and the last can overwrite the first product.
               n_ccp = INT(ncomp, int_8)*ncoi*MAX(ncoj*ncok, nj*nk)
               n_cpp = INT(ncomp, int_8)*nj*MAX(ncok*ncoi, nk*ni)
               IF (SIZE(ws%ccp_buffer, KIND=int_8) < n_ccp) THEN
                  DEALLOCATE (ws%ccp_buffer)
                  ALLOCATE (ws%ccp_buffer(n_ccp))
               END IF
               IF (SIZE(ws%cpp_buffer, KIND=int_8) < n_cpp) THEN
                  DEALLOCATE (ws%cpp_buffer)
                  ALLOCATE (ws%cpp_buffer(n_cpp))
               END IF
               dijk(1:ncoj, 1:ncok, 1:ncoi, 1:ncomp) => ws%ccp_buffer
               ! In compact layout Libint fills every entry unless a primitive pair is screened.
               rmin_k = MINVAL(rpgf_k(1:npgfk(kset), kset))
               IF (rmin_j + rmin_k <= djk .OR. rmin_j + rmin_i + ctx%dr_ij <= dij .OR. &
                   rmin_k + rmin_i + ctx%dr_ik <= dik) dijk = 0.0_dp
               CALL compute_coulomb_3c(value_ws%integrals, lmin_j(jset), lmax_j(jset), &
                                       lmin_k(kset), lmax_k(kset), lmin_i(iset), lmax_i(iset), &
                                       npgfj(jset), npgfk(kset), npgfi(iset), zetj(:, jset), &
                                       zetk(:, kset), zeti(:, iset), rpgf_j(:, jset), &
                                       rpgf_k(:, kset), rpgf_i(:, iset), rj, rk, ri, &
                                       dijk(:, :, :, ncomp), ctx%potential_parameter, &
                                       dab=djk, dac=dij, dbc=dik, compact=.TRUE.)
               CALL compute_coulomb_3c_derivs(dijk(:, :, :, 1:3), dijk(:, :, :, 4:6), &
                                              lmin_j(jset), lmax_j(jset), npgfj(jset), &
                                              zetj(:, jset), rpgf_j(:, jset), rj, &
                                              lmin_k(kset), lmax_k(kset), npgfk(kset), &
                                              zetk(:, kset), rpgf_k(:, kset), rk, &
                                              lmin_i(iset), lmax_i(iset), npgfi(iset), &
                                              zeti(:, iset), rpgf_i(:, iset), ri, &
                                              djk, dij, dik, ws%integrals, ctx%potential_parameter, compact=.TRUE.)
               ! Contract the integral and its six derivatives together. Moving the contracted
               ! index to the end leaves the next primitive index contiguous for the next DGEMM.
               CALL dgemm('T', 'N', ncok*ncoi*ncomp, nj, ncoj, 1.0_dp, dijk, ncoj, &
                          scon_j(:, sgfj:sgfj + nj - 1), SIZE(scon_j, 1), 0.0_dp, ws%cpp_buffer, ncok*ncoi*ncomp)
               CALL dgemm('T', 'N', ncoi*ncomp*nj, nk, ncok, 1.0_dp, ws%cpp_buffer, ncok, &
                          scon_k(:, sgfk:sgfk + nk - 1), SIZE(scon_k, 1), 0.0_dp, ws%ccp_buffer, ncoi*ncomp*nj)
               contracted(1:ncomp, sgfj:sgfj + nj - 1, sgfk:sgfk + nk - 1, sgfi:sgfi + ni - 1) => ws%cpp_buffer
               CALL dgemm('T', 'N', ncomp*nj*nk, ni, ncoi, 1.0_dp, ws%ccp_buffer, ncoi, &
                          scon_i(:, first_i:first_i + ni - 1), SIZE(scon_i, 1), 0.0_dp, contracted, ncomp*nj*nk)
               ! AO products need random access to the values. The six derivatives only enter
               ! a weighted sum, so append the disjoint set triples without padding with zeros.
               DO p = sgfi, sgfi + ni - 1
                  DO k = sgfk, sgfk + nk - 1
                     DO j = sgfj, sgfj + nj - 1
                        ASSOCIATE (v => contracted(:, j, k, p))
                           int_3c(j, k, p) = v(ncomp)
                           n_der = n_der + 1
                           der_index(n_der) = j + SIZE(int_3c, 1)*(k - 1 + SIZE(int_3c, 2)*(p - 1))
                           deriv(:, n_der) = v(1:6)
                           block_max = MAX(block_max, MAXVAL(ABS(v)))
                           sums(1, j, k) = sums(1, j, k) + v(ncomp)**2
                           sums(2, j, k) = sums(2, j, k) + SUM(v(1:3)**2)
                           sums(3, j, k) = sums(3, j, k) + SUM(v(4:6)**2)
                        END ASSOCIATE
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
      ALLOCATE (squares, SOURCE=sums(1, :, :) + sums(2, :, :) + sums(3, :, :))

   END SUBROUTINE three_centre_integral_derivatives_of_atom_triple

! **************************************************************************************************
!> \brief Three-centre integrals (jk|i) of all atom triples, or of the triples of the given atoms,
!>        with the basis functions j, k (AO) and i (RI) in the given cells.
!> \param int_3c integrals, indexed (j, k, i)
!> \param qs_env atoms and cell
!> \param potential_parameter operator of the integrals
!> \param basis_j basis sets of the functions j
!> \param basis_k basis sets of the functions k
!> \param basis_i basis sets of the functions i
!> \param cell_j cell of the functions j
!> \param cell_k cell of the functions k
!> \param cell_i cell of the functions i
!> \param atom_j only the functions j of this atom, numbered from 1
!> \param atom_k only the functions k of this atom, numbered from 1
!> \param atom_i only the functions i of this atom, numbered from 1
!> \param j_bf_start_from_atom first function j of every atom, needed without atom_j
!> \param k_bf_start_from_atom first function k of every atom, needed without atom_k
!> \param i_bf_start_from_atom first function i of every atom, needed without atom_i
! **************************************************************************************************
   SUBROUTINE build_3c_integral_block(int_3c, qs_env, potential_parameter, &
                                      basis_j, basis_k, basis_i, &
                                      cell_j, cell_k, cell_i, atom_j, atom_k, atom_i, &
                                      j_bf_start_from_atom, k_bf_start_from_atom, &
                                      i_bf_start_from_atom)

      REAL(KIND=dp), DIMENSION(:, :, :)                  :: int_3c
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      TYPE(gto_basis_set_p_type), DIMENSION(:)           :: basis_j, basis_k, basis_i
      INTEGER, DIMENSION(3), INTENT(IN), OPTIONAL        :: cell_j, cell_k, cell_i
      INTEGER, INTENT(IN), OPTIONAL                      :: atom_j, atom_k, atom_i
      INTEGER, DIMENSION(:), OPTIONAL                    :: j_bf_start_from_atom, &
                                                            k_bf_start_from_atom, &
                                                            i_bf_start_from_atom

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_3c_integral_block'

      INTEGER                                            :: at_i, at_j, at_k, handle, my_i_offset, &
                                                            my_j_offset, my_k_offset, natom
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(three_centre_context_type)                    :: ctx
      TYPE(three_centre_workspace_type)                  :: ws

      CALL timeset(routineN, handle)

      NULLIFY (atomic_kind_set, cell, para_env, particle_set)
      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, cell=cell, natom=natom, &
                      para_env=para_env, particle_set=particle_set)
      CALL three_centre_context_create(ctx, potential_parameter, basis_j, basis_k, basis_i, &
                                       atomic_kind_set, cell, natom, para_env, particle_set)
      CALL three_centre_workspace_create(ws, ctx)

      int_3c(:, :, :) = 0.0_dp

      ! loop over all RI atoms
      DO at_i = 1, ctx%natom
         ! loop over all AO atoms
         DO at_j = 1, ctx%natom
            ! loop over all AO atoms
            DO at_k = 1, ctx%natom

               IF (PRESENT(atom_i)) THEN
                  IF (at_i /= atom_i) CYCLE
               END IF
               IF (PRESENT(atom_j)) THEN
                  IF (at_j /= atom_j) CYCLE
               END IF
               IF (PRESENT(atom_k)) THEN
                  IF (at_k /= atom_k) CYCLE
               END IF

               IF (PRESENT(atom_j)) THEN
                  my_j_offset = 0
               ELSE
                  CPASSERT(PRESENT(j_bf_start_from_atom))
                  my_j_offset = j_bf_start_from_atom(at_j) - 1
               END IF
               IF (PRESENT(atom_k)) THEN
                  my_k_offset = 0
               ELSE
                  CPASSERT(PRESENT(k_bf_start_from_atom))
                  my_k_offset = k_bf_start_from_atom(at_k) - 1
               END IF
               IF (PRESENT(atom_i)) THEN
                  my_i_offset = 0
               ELSE
                  CPASSERT(PRESENT(i_bf_start_from_atom))
                  my_i_offset = i_bf_start_from_atom(at_i) - 1
               END IF

               CALL three_centre_integrals_of_atom_triple(int_3c, ctx, ws, at_j, at_k, at_i, &
                                                          cell_j=cell_j, cell_k=cell_k, cell_i=cell_i, &
                                                          j_offset=my_j_offset, k_offset=my_k_offset, &
                                                          i_offset=my_i_offset)

            END DO ! atom_k (AO)
         END DO ! atom_j (AO)
      END DO ! atom_i (RI)

      CALL three_centre_workspace_release(ws)
      CALL three_centre_context_release(ctx)

      CALL timestop(handle)

   END SUBROUTINE build_3c_integral_block

END MODULE ri_rs_three_centre_integrals
