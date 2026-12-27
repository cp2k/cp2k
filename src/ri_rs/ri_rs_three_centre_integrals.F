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
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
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
   USE ri_rs_ao_on_grid,                ONLY: lattice_images_in_range
   USE ri_rs_types,                     ONLY: three_centre_context_type,&
                                              three_centre_workspace_type
   USE virial_methods,                  ONLY: virial_pair_force
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_three_centre_integrals'

   ! Number of primitive integrals (ab|c) contracted in one step (cache size); a single RI set may
   ! have more
   INTEGER, PARAMETER, PRIVATE :: max_primitive_integrals = 500000

   ! Image pairs of two AO atoms are left out if the estimate of (μν|m|P) ϕ_μ(r_l) ϕ_ν(r_l) relative
   ! to its largest value is smaller
   REAL(KIND=dp), PARAMETER, PRIVATE :: image_pair_threshold = 1.0E-16_dp

   PUBLIC :: add_three_centre_derivatives_times_density, three_centre_integrals_of_atom_triple, &
             three_centre_integrals_of_atom_triple_images, &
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
!> \param derivative_order Highest derivative order needed by any workspace, default 0
! **************************************************************************************************
   SUBROUTINE three_centre_context_create(ctx, potential_parameter, basis_j, basis_k, basis_i, &
                                          atomic_kind_set, cell, natom, para_env, particle_set, derivative_order)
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
      INTEGER, INTENT(IN), OPTIONAL                      :: derivative_order

      CHARACTER(LEN=*), PARAMETER :: routineN = 'three_centre_context_create'

      INTEGER                                            :: handle, ibasis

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

      ! largest l of the basis functions; an element may have no functions i and k (steep parts of
      ! all-electron basis sets)
      DO ibasis = 1, SIZE(basis_i)
         ctx%maxlj = MAX(ctx%maxlj, MAXVAL(basis_j(ibasis)%gto_basis_set%lmax))
         IF (.NOT. ASSOCIATED(basis_i(ibasis)%gto_basis_set)) CYCLE
         ctx%maxli = MAX(ctx%maxli, MAXVAL(basis_i(ibasis)%gto_basis_set%lmax))
         ctx%maxlk = MAX(ctx%maxlk, MAXVAL(basis_k(ibasis)%gto_basis_set%lmax))
      END DO
      ! Grow the shared Boys table before any OpenMP thread can read it.
      ctx%m_max = ctx%maxli + ctx%maxlj + ctx%maxlk
      IF (PRESENT(derivative_order)) ctx%m_max = ctx%m_max + derivative_order
      ctx%max_am = MAX(ctx%maxli, ctx%maxlj, ctx%maxlk)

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

      NULLIFY (ctx%particle_set, ctx%cell)
      IF (ALLOCATED(ctx%kind_of)) DEALLOCATE (ctx%kind_of)
      IF (ALLOCATED(ctx%basis_i)) DEALLOCATE (ctx%basis_i)
      IF (ALLOCATED(ctx%basis_j)) DEALLOCATE (ctx%basis_j)
      IF (ALLOCATED(ctx%basis_k)) DEALLOCATE (ctx%basis_k)

   END SUBROUTINE three_centre_context_release

! **************************************************************************************************
!> \brief Creates a per-thread 3c workspace: libint object and contraction buffers.
!> \param ws per-thread workspace, created here
!> \param ctx shared context from three_centre_context_create
!> \param derivative_order 1 for three_centre_integral_derivatives_of_atom_triple, default 0
! **************************************************************************************************
   SUBROUTINE three_centre_workspace_create(ws, ctx, derivative_order)

      TYPE(three_centre_workspace_type), INTENT(OUT)     :: ws
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      INTEGER, INTENT(IN), OPTIONAL                      :: derivative_order

      INTEGER                                            :: my_derivative_order, required_order

      my_derivative_order = 0
      IF (PRESENT(derivative_order)) my_derivative_order = derivative_order
      required_order = ctx%maxli + ctx%maxlj + ctx%maxlk + my_derivative_order
      CPASSERT(ctx%m_max >= required_order)
      CALL coulomb_integral_init(ws%integrals, max_am_3c=ctx%max_am, &
                                 derivative_order=my_derivative_order, library=library_libint)
      ALLOCATE (ws%cpp_buffer(0), ws%ccp_buffer(0))

   END SUBROUTINE three_centre_workspace_create

! **************************************************************************************************
!> \brief Releases a per-thread 3c workspace.
!> \param ws ...
! **************************************************************************************************
   SUBROUTINE three_centre_workspace_release(ws)

      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws

      CALL coulomb_integral_cleanup(ws%integrals)
      DEALLOCATE (ws%cpp_buffer, ws%ccp_buffer)
      IF (ALLOCATED(ws%r_j)) DEALLOCATE (ws%r_j, ws%d_ij)
      IF (ALLOCATED(ws%r_k)) DEALLOCATE (ws%r_k, ws%d_ik)
      IF (ALLOCATED(ws%img_rj)) DEALLOCATE (ws%img_rj, ws%img_rk, ws%img_dist)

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
                                img_dist, 1, 0.0_dp, my_j_offset, my_k_offset, my_i_offset, i_sets)

   END SUBROUTINE three_centre_integrals_of_atom_triple

! **************************************************************************************************
!> \brief Image-summed 3c integral block for one atom triple, accumulated into int_3c,
!>          (μ ν|P) = Σ_{R,S} (μ(atom_j, R) ν(atom_k, S) | P(atom_i, 0)),
!>        over all R, S of the periodic axes that pass the kind-radius triangle screen.
!> \param int_3c accumulated target (atom_j sgf, atom_k sgf, atom_i RI sgf)
!> \param ctx shared context from three_centre_context_create
!> \param ws per-thread workspace from three_centre_workspace_create
!> \param atom_j ...
!> \param atom_k ...
!> \param atom_i ...
!> \param any_kept .TRUE. if an image triple passed the kind-radius screen
! **************************************************************************************************
   SUBROUTINE three_centre_integrals_of_atom_triple_images(int_3c, ctx, ws, atom_j, atom_k, &
                                                           atom_i, any_kept)

      REAL(KIND=dp), DIMENSION(:, :, :)                  :: int_3c
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws
      INTEGER, INTENT(IN)                                :: atom_j, atom_k, atom_i
      LOGICAL, INTENT(OUT)                               :: any_kept

      REAL(KIND=dp), DIMENSION(3)                        :: ri

      IF (ctx%op_ij == do_potential_coulomb .AND. ANY(ctx%cell%perd /= 0)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Image sums of three-centre integrals need an operator of finite range")
      END IF
      CALL image_pairs_of_atom_triple(ctx, ws, atom_j, atom_k, atom_i, ri)
      any_kept = ws%n_img > 0
      IF (.NOT. any_kept) RETURN

      CALL build_3c_set_triples(int_3c, ctx, ws, atom_j, atom_k, atom_i, ri, &
                                ws%img_rj(:, 1:ws%n_img), ws%img_rk(:, 1:ws%n_img), &
                                ws%img_dist(:, 1:ws%n_img), ws%n_img, ws%djk_min, 0, 0, 0)

   END SUBROUTINE three_centre_integrals_of_atom_triple_images

! **************************************************************************************************
!> \brief Positions r_j + R and r_k + S of the image pairs (R, S) of the atoms j and k that pass the
!>        kind-radius triangle screen with the RI atom i, stored in ws%img_rj, ws%img_rk and
!>        ws%img_dist; ws%n_img is their number
!> \param ctx shared context from three_centre_context_create
!> \param ws per-thread workspace from three_centre_workspace_create
!> \param atom_j atom of the AO function μ
!> \param atom_k atom of the AO function ν
!> \param atom_i atom of the RI function P
!> \param ri position of atom_i
! **************************************************************************************************
   SUBROUTINE image_pairs_of_atom_triple(ctx, ws, atom_j, atom_k, atom_i, ri)
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws
      INTEGER, INTENT(IN)                                :: atom_j, atom_k, atom_i
      REAL(KIND=dp), DIMENSION(3), INTENT(OUT)           :: ri

      INTEGER                                            :: i_R, i_S, n_R, n_S
      REAL(KIND=dp)                                      :: a, b, c, djk, kind_radius_i, &
                                                            kind_radius_j, kind_radius_k, radius_jk

      kind_radius_i = ctx%basis_i(ctx%kind_of(atom_i))%gto_basis_set%kind_radius
      kind_radius_j = ctx%basis_j(ctx%kind_of(atom_j))%gto_basis_set%kind_radius
      kind_radius_k = ctx%basis_k(ctx%kind_of(atom_k))%gto_basis_set%kind_radius

      ! The R with |R_j + R − R_i| ≤ r_j + r_i + dr_ij and the S with |R_k + S − R_i| ≤ r_k + r_i + dr_ik
      ri = pbc(ctx%particle_set(atom_i)%r(1:3), ctx%cell)
      CALL collect_atom_images(ctx, pbc(ctx%particle_set(atom_j)%r(1:3), ctx%cell), ri, &
                               kind_radius_j + kind_radius_i + ctx%dr_ij, ws%r_j, ws%d_ij, n_R)
      CALL collect_atom_images(ctx, pbc(ctx%particle_set(atom_k)%r(1:3), ctx%cell), ri, &
                               kind_radius_k + kind_radius_i + ctx%dr_ik, ws%r_k, ws%d_ik, n_S)

      ! Pair arrays with room for all n_R n_S pairs
      IF (ALLOCATED(ws%img_dist)) THEN
         IF (SIZE(ws%img_dist, 2) < n_R*n_S) DEALLOCATE (ws%img_rj, ws%img_rk, ws%img_dist)
      END IF
      IF (.NOT. ALLOCATED(ws%img_dist)) THEN
         ALLOCATE (ws%img_rj(3, n_R*n_S), ws%img_rk(3, n_R*n_S), ws%img_dist(3, n_R*n_S))
      END IF

      ! The pairs (R, S) that also pass |R_k + S − R_j − R| ≤ r_j + r_k + dr_jk, R outer, S inner
      radius_jk = kind_radius_j + kind_radius_k + ctx%dr_jk
      ws%n_img = 0
      IF (n_R == 0 .OR. n_S == 0) RETURN
      ws%djk_min = NORM2(pbc(ctx%particle_set(atom_j)%r, ctx%particle_set(atom_k)%r, ctx%cell))
      DO i_R = 1, n_R
         DO i_S = 1, n_S
            ws%djk_min = MIN(ws%djk_min, NORM2(ws%r_k(:, i_S) - ws%r_j(:, i_R)))
         END DO
      END DO
      a = smallest_exponent(ctx%basis_j(ctx%kind_of(atom_j))%gto_basis_set)
      b = smallest_exponent(ctx%basis_k(ctx%kind_of(atom_k))%gto_basis_set)
      c = smallest_exponent(ctx%basis_i(ctx%kind_of(atom_i))%gto_basis_set)
      DO i_R = 1, n_R
         DO i_S = 1, n_S
            djk = NORM2(ws%r_k(:, i_S) - ws%r_j(:, i_R))
            IF (radius_jk < djk) CYCLE
            IF (image_pair_is_negligible(ctx, a, b, c, ws%r_j(:, i_R), ws%r_k(:, i_S), ri, djk, &
                                         ws%djk_min)) CYCLE
            ws%n_img = ws%n_img + 1
            ws%img_rj(:, ws%n_img) = ws%r_j(:, i_R)
            ws%img_rk(:, ws%n_img) = ws%r_k(:, i_S)
            ws%img_dist(:, ws%n_img) = [djk, ws%d_ij(i_R), ws%d_ik(i_S)]
         END DO
      END DO

   END SUBROUTINE image_pairs_of_atom_triple

! **************************************************************************************************
!> \brief Smallest exponent of the Gaussians of a basis set
!> \param basis basis set of an atom
!> \return smallest exponent
! **************************************************************************************************
   PURE FUNCTION smallest_exponent(basis) RESULT(exponent)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      REAL(KIND=dp)                                      :: exponent

      INTEGER                                            :: iset

      exponent = HUGE(1.0_dp)
      DO iset = 1, basis%nset
         exponent = MIN(exponent, MINVAL(basis%zet(1:basis%npgf(iset), iset)))
      END DO

   END FUNCTION smallest_exponent

! **************************************************************************************************
!> \brief Whether the integrals (μν|m|P) of an image pair of the AO atoms j and k can be left out.
!>        With the smallest exponents a, b, c of the Gaussians of μ, ν and P, their size and the
!>        size of the products ϕ_μ(r_l) ϕ_ν(r_l), with which they are multiplied, are at most about
!>
!>          exp[-ab/(a+b) |R_jk|² - θ |R_P - (a R_j + b R_k)/(a+b)|²]   and   exp[-ab/(a+b) d²],
!>          1/θ = 1/(a+b) + 1/c + 1/ω²
!>
!>        with the shortest distance d of the images of j and k and the RI metric m = erfc(ω r)/r
!>        (θ = 0 for another metric).
!> \param ctx shared context from three_centre_context_create
!> \param a smallest exponent of μ
!> \param b smallest exponent of ν
!> \param c smallest exponent of P
!> \param rj position of the image of atom j
!> \param rk position of the image of atom k
!> \param ri position of the RI atom
!> \param djk distance of the two images
!> \param djk_min shortest distance of the images of j and k
!> \return .TRUE. if the product of the two estimates is below the threshold
! **************************************************************************************************
   PURE FUNCTION image_pair_is_negligible(ctx, a, b, c, rj, rk, ri, djk, djk_min) RESULT(negligible)
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      REAL(KIND=dp), INTENT(IN)                          :: a, b, c, rj(3), rk(3), ri(3), djk, &
                                                            djk_min
      LOGICAL                                            :: negligible

      REAL(KIND=dp)                                      :: exponent

      exponent = a*b/(a + b)*(djk**2 + djk_min**2)
      IF (ctx%op_ij == do_potential_short) THEN
         exponent = exponent + NORM2(ri - (a*rj + b*rk)/(a + b))**2/ &
                    (1.0_dp/(a + b) + 1.0_dp/c + 1.0_dp/ctx%potential_parameter%omega**2)
      END IF
      negligible = exponent > -LOG(image_pair_threshold)

   END FUNCTION image_pair_is_negligible

! **************************************************************************************************
!> \brief Lattice images r_0 + h n of an atom within a radius of the RI atom, n in x-y-z loop order
!>        over the periodic axes:  |r_0 + h n − r_i| ≤ radius.
!> \param ctx shared context (cell)
!> \param r0 position of the atom in the cell
!> \param ri position of the RI atom
!> \param radius screening radius
!> \param r_img positions of the images, grown when needed
!> \param d_img distances |r_img − r_i|, grown when needed
!> \param n_img number of images
! **************************************************************************************************
   SUBROUTINE collect_atom_images(ctx, r0, ri, radius, r_img, d_img, n_img)

      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: r0, ri
      REAL(KIND=dp), INTENT(IN)                          :: radius
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: r_img
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: d_img
      INTEGER, INTENT(OUT)                               :: n_img

      INTEGER                                            :: ix, iy, iz, n_box
      INTEGER, DIMENSION(3)                              :: n_hi, n_lo
      REAL(KIND=dp)                                      :: d
      REAL(KIND=dp), DIMENSION(3)                        :: r

      CALL lattice_images_in_range(ctx%cell, r0 - ri, radius, n_lo, n_hi)
      n_box = PRODUCT(n_hi - n_lo + 1)
      IF (ALLOCATED(r_img)) THEN
         IF (SIZE(r_img, 2) < n_box) DEALLOCATE (r_img, d_img)
      END IF
      IF (.NOT. ALLOCATED(r_img)) ALLOCATE (r_img(3, n_box), d_img(n_box))

      n_img = 0
      DO ix = n_lo(1), n_hi(1)
      DO iy = n_lo(2), n_hi(2)
      DO iz = n_lo(3), n_hi(3)
         r = r0 + MATMUL(ctx%hmat, REAL([ix, iy, iz], dp))
         d = NORM2(r - ri)
         IF (radius < d) CYCLE
         n_img = n_img + 1
         r_img(:, n_img) = r
         d_img(n_img) = d
      END DO
      END DO
      END DO

   END SUBROUTINE collect_atom_images

! **************************************************************************************************
!> \brief (μν|P) of one atom triple, summed over the images of the AO atoms j and k. For the sets of
!>        μ and ν, the integrals (ab|c) of the primitive Cartesian functions a, b, c are computed
!>        for many sets of P and contracted together,
!>
!>          (μν|P) = Σ_abc C_aμ C_bν C_cP (ab|c).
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
!> \param djk_min shortest distance of all images of j and k; 0 if the integrals are not multiplied
!>        with ϕ_μ(r_l) ϕ_ν(r_l) (image_pair_is_negligible)
!> \param j_offset block offset in int_3c dim 1
!> \param k_offset block offset in int_3c dim 2
!> \param i_offset block offset in int_3c dim 3
!> \param i_sets only the RI sets i_sets(1), ..., i_sets(2) of atom_i (default all sets)
! **************************************************************************************************
   SUBROUTINE build_3c_set_triples(int_3c, ctx, ws, atom_j, atom_k, atom_i, ri, img_rj, img_rk, &
                                   img_dist, n_img, djk_min, j_offset, k_offset, i_offset, i_sets)

      REAL(KIND=dp), DIMENSION(:, :, :)                  :: int_3c
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws
      INTEGER, INTENT(IN)                                :: atom_j, atom_k, atom_i
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: ri
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: img_rj, img_rk, img_dist
      INTEGER, INTENT(IN)                                :: n_img
      REAL(KIND=dp), INTENT(IN)                          :: djk_min
      INTEGER, INTENT(IN)                                :: j_offset, k_offset, i_offset
      INTEGER, DIMENSION(2), INTENT(IN), OPTIONAL        :: i_sets

      INTEGER                                            :: first_iset, i_set, img, iset, jset, &
                                                            kset, last_iset, n_c, n_c_max, n_jk, &
                                                            n_sets, ncoi, ncoj, ncok, ni, nj, nk, &
                                                            sgfi, sgfj, sgfk
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_c, n_c_of_set, sets
      LOGICAL                                            :: first_image
      REAL(KIND=dp)                                      :: a, b, dij, dik, djk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: I_bc_mu, I_c_munu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: I_munuP
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         TARGET                                          :: I_abc, I_image
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         POINTER                                         :: I_one_image
      TYPE(gto_basis_set_type), POINTER                  :: basis_i, basis_j, basis_k

      basis_i => ctx%basis_i(ctx%kind_of(atom_i))%gto_basis_set
      basis_j => ctx%basis_j(ctx%kind_of(atom_j))%gto_basis_set
      basis_k => ctx%basis_k(ctx%kind_of(atom_k))%gto_basis_set
      first_iset = 1
      last_iset = basis_i%nset
      IF (PRESENT(i_sets)) THEN
         first_iset = i_sets(1)
         last_iset = i_sets(2)
      END IF
      ! number of primitive Cartesian functions c of the RI sets
      ALLOCATE (n_c_of_set(basis_i%nset), sets(basis_i%nset), first_c(basis_i%nset))
      DO iset = 1, basis_i%nset
         n_c_of_set(iset) = basis_i%npgf(iset)*(ncoset(basis_i%lmax(iset)) - &
                                                ncoset(basis_i%lmin(iset) - 1))
      END DO

      ! smallest exponents of the sets
      ALLOCATE (c(basis_i%nset))
      DO iset = 1, basis_i%nset
         c(iset) = MINVAL(basis_i%zet(1:basis_i%npgf(iset), iset))
      END DO
      DO jset = 1, basis_j%nset
         a = MINVAL(basis_j%zet(1:basis_j%npgf(jset), jset))
         ncoj = basis_j%npgf(jset)*(ncoset(basis_j%lmax(jset)) - ncoset(basis_j%lmin(jset) - 1))
         sgfj = basis_j%first_sgf(1, jset)
         nj = basis_j%nsgf_set(jset)
         DO kset = 1, basis_k%nset
            b = MINVAL(basis_k%zet(1:basis_k%npgf(kset), kset))
            ncok = basis_k%npgf(kset)*(ncoset(basis_k%lmax(kset)) - ncoset(basis_k%lmin(kset) - 1))
            sgfk = basis_k%first_sgf(1, kset)
            nk = basis_k%nsgf_set(kset)
            n_jk = nj*nk
            IF (n_jk == 0) CYCLE
            n_c_max = MAX(MAXVAL(n_c_of_set), &
                          MIN(SUM(n_c_of_set(first_iset:last_iset)), &
                              max_primitive_integrals/(ncoj*ncok)))

            n_c = 0
            n_sets = 0
            DO iset = first_iset, last_iset
               ncoi = n_c_of_set(iset)

               ! 1. (ab|c) of the primitive Cartesian functions, summed over the images, for the RI
               !    sets one after the other
               first_image = .TRUE.
               DO img = 1, n_img
                  djk = img_dist(1, img)
                  dij = img_dist(2, img)
                  dik = img_dist(3, img)
                  IF (basis_j%set_radius(jset) + basis_i%set_radius(iset) + ctx%dr_ij < dij) CYCLE
                  IF (basis_j%set_radius(jset) + basis_k%set_radius(kset) + ctx%dr_jk < djk) CYCLE
                  IF (basis_k%set_radius(kset) + basis_i%set_radius(iset) + ctx%dr_ik < dik) CYCLE
                  IF (image_pair_is_negligible(ctx, a, b, c(iset), img_rj(:, img), img_rk(:, img), &
                                               ri, djk, djk_min)) CYCLE
                  IF (.NOT. ALLOCATED(I_abc)) THEN
                     ALLOCATE (I_abc(ncoj, ncok, n_c_max), I_image(ncoj, ncok, MAXVAL(n_c_of_set)))
                  END IF
                  IF (first_image) THEN
                     n_sets = n_sets + 1
                     sets(n_sets) = iset
                     first_c(n_sets) = n_c + 1
                     n_c = n_c + ncoi
                     ! the first image directly into the sum over the images
                     I_one_image => I_abc(:, :, first_c(n_sets):n_c)
                  ELSE
                     I_one_image => I_image(:, :, 1:ncoi)
                  END IF
                  ! compute_coulomb_3c writes only the primitives that pass its own screen
                  I_one_image(:, :, :) = 0.0_dp
                  CALL compute_coulomb_3c( &
                     ws%integrals, basis_j%lmin(jset), basis_j%lmax(jset), basis_k%lmin(kset), &
                     basis_k%lmax(kset), basis_i%lmin(iset), basis_i%lmax(iset), &
                     basis_j%npgf(jset), basis_k%npgf(kset), basis_i%npgf(iset), &
                     basis_j%zet(:, jset), basis_k%zet(:, kset), basis_i%zet(:, iset), &
                     basis_j%pgf_radius(:, jset), basis_k%pgf_radius(:, kset), &
                     basis_i%pgf_radius(:, iset), img_rj(:, img), img_rk(:, img), ri, I_one_image, &
                     ctx%potential_parameter, dab=djk, dac=dij, dbc=dik, compact=.TRUE.)
                  IF (.NOT. first_image) THEN
                     I_abc(:, :, first_c(n_sets):n_c) = I_abc(:, :, first_c(n_sets):n_c) + &
                                                        I_image(:, :, 1:ncoi)
                  END IF
                  first_image = .FALSE.
               END DO

               ! more RI sets fit into the block
               IF (n_sets == 0) CYCLE
               IF (iset < last_iset) THEN
                  IF (n_c + n_c_of_set(iset + 1) <= n_c_max) CYCLE
               END IF

               ! 2. (μb|c) = Σ_a C_aμ (ab|c) and (μν|c) = Σ_b C_bν (μb|c)
               ALLOCATE (I_bc_mu(ncok*n_c, nj), I_c_munu(n_c, n_jk))
               CALL dgemm("T", "N", ncok*n_c, nj, ncoj, 1.0_dp, I_abc, ncoj, &
                          basis_j%scon(:, sgfj:sgfj + nj - 1), SIZE(basis_j%scon, 1), 0.0_dp, &
                          I_bc_mu, ncok*n_c)
               CALL dgemm("T", "N", n_c*nj, nk, ncok, 1.0_dp, I_bc_mu, ncok, &
                          basis_k%scon(:, sgfk:sgfk + nk - 1), SIZE(basis_k%scon, 1), 0.0_dp, &
                          I_c_munu, n_c*nj)

               ! 3. (μν|P) = Σ_c C_cP (μν|c)
               DO i_set = 1, n_sets
                  sgfi = basis_i%first_sgf(1, sets(i_set))
                  ni = basis_i%nsgf_set(sets(i_set))
                  ALLOCATE (I_munuP(nj, nk, ni))
                  CALL dgemm("T", "N", n_jk, ni, n_c_of_set(sets(i_set)), 1.0_dp, &
                             I_c_munu(first_c(i_set), 1), n_c, &
                             basis_i%scon(:, sgfi:sgfi + ni - 1), SIZE(basis_i%scon, 1), 0.0_dp, &
                             I_munuP, n_jk)
                  int_3c(j_offset + sgfj:j_offset + sgfj + nj - 1, &
                         k_offset + sgfk:k_offset + sgfk + nk - 1, &
                         i_offset + sgfi:i_offset + sgfi + ni - 1) = &
                     int_3c(j_offset + sgfj:j_offset + sgfj + nj - 1, &
                            k_offset + sgfk:k_offset + sgfk + nk - 1, &
                            i_offset + sgfi:i_offset + sgfi + ni - 1) + I_munuP
                  DEALLOCATE (I_munuP)
               END DO
               DEALLOCATE (I_bc_mu, I_c_munu)
               n_c = 0
               n_sets = 0
            END DO
            IF (ALLOCATED(I_abc)) DEALLOCATE (I_abc, I_image)
         END DO
      END DO

   END SUBROUTINE build_3c_set_triples

! **************************************************************************************************
!> \brief Evaluate (μ_j ν_k | P_i) and its derivatives for one atom triple.
!>        The derivative on the RI centre i is minus the sum of the derivatives on j and k.
!>        The screening follows three_centre_integrals_of_atom_triple.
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

      INTEGER                                            :: first_i, first_iset, iset, j, jset, k, &
                                                            kset, last_iset, ncoi, ncoj, ncok, ni, &
                                                            nj, nk, p, sgfi, sgfj, sgfk
      INTEGER(int_8)                                     :: n_ccp, n_cpp
      REAL(dp)                                           :: dij, dik, djk, ri(3), rj(3), rk(3), &
                                                            rmin_i, rmin_j, rmin_k
      REAL(dp), ALLOCATABLE                              :: sums(:, :, :)
      REAL(dp), CONTIGUOUS, POINTER                      :: contracted(:, :, :, :), dijk(:, :, :, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis_i, basis_j, basis_k

      block_max = 0.0_dp
      int_3c = 0.0_dp
      n_der = 0
      ri = pbc(ctx%particle_set(atom_i)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(cell_i, dp))
      rj = pbc(ctx%particle_set(atom_j)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(cell_j, dp))
      rk = pbc(ctx%particle_set(atom_k)%r(1:3), ctx%cell) + MATMUL(ctx%hmat, REAL(cell_k, dp))
      djk = NORM2(rk - rj)
      dij = NORM2(rj - ri)
      dik = NORM2(rk - ri)

      basis_i => ctx%basis_i(ctx%kind_of(atom_i))%gto_basis_set
      basis_j => ctx%basis_j(ctx%kind_of(atom_j))%gto_basis_set
      basis_k => ctx%basis_k(ctx%kind_of(atom_k))%gto_basis_set
      screened = basis_j%kind_radius + basis_i%kind_radius + ctx%dr_ij < dij .OR. &
                 basis_j%kind_radius + basis_k%kind_radius + ctx%dr_jk < djk .OR. &
                 basis_k%kind_radius + basis_i%kind_radius + ctx%dr_ik < dik
      IF (screened) RETURN

      ! Keep separate sums over P for the value and the two gradient norms.
      ALLOCATE (sums(3, SIZE(int_3c, 1), SIZE(int_3c, 2)), SOURCE=0.0_dp)
      first_iset = 1
      last_iset = basis_i%nset
      IF (PRESENT(i_sets)) THEN
         first_iset = i_sets(1)
         last_iset = i_sets(2)
      END IF

      ! The primitive indices use the compact Cartesian layout of scon. Only the RI
      ! index is shifted in the output when this rank owns a subset of the RI sets.
      DO iset = first_iset, last_iset
         ncoi = basis_i%npgf(iset)*(ncoset(basis_i%lmax(iset)) - ncoset(basis_i%lmin(iset) - 1))
         IF (ncoi <= 0) CYCLE
         first_i = basis_i%first_sgf(1, iset)
         sgfi = first_i - basis_i%first_sgf(1, first_iset) + 1
         ni = basis_i%nsgf_set(iset)
         rmin_i = MINVAL(basis_i%pgf_radius(1:basis_i%npgf(iset), iset))
         DO jset = 1, basis_j%nset
            IF (basis_j%set_radius(jset) + basis_i%set_radius(iset) + ctx%dr_ij < dij) CYCLE
            ncoj = basis_j%npgf(jset)*(ncoset(basis_j%lmax(jset)) - ncoset(basis_j%lmin(jset) - 1))
            IF (ncoj <= 0) CYCLE
            sgfj = basis_j%first_sgf(1, jset)
            nj = basis_j%nsgf_set(jset)
            rmin_j = MINVAL(basis_j%pgf_radius(1:basis_j%npgf(jset), jset))
            DO kset = 1, basis_k%nset
               IF (basis_j%set_radius(jset) + basis_k%set_radius(kset) + ctx%dr_jk < djk) CYCLE
               IF (basis_k%set_radius(kset) + basis_i%set_radius(iset) + ctx%dr_ik < dik) CYCLE
               ncok = basis_k%npgf(kset)*(ncoset(basis_k%lmax(kset)) - ncoset(basis_k%lmin(kset) - 1))
               IF (ncok <= 0) CYCLE
               sgfk = basis_k%first_sgf(1, kset)
               nk = basis_k%nsgf_set(kset)
               rmin_k = MINVAL(basis_k%pgf_radius(1:basis_k%npgf(kset), kset))

               ! The primitive block and the second contraction share one buffer.
               ! The first and final contractions share the other.
               n_ccp = MAX(INT(ncoj, int_8)*ncok, INT(nj, int_8)*nk)*ncoi*ncomp
               n_cpp = MAX(INT(ncok, int_8)*ncoi, INT(nk, int_8)*ni)*nj*ncomp
               IF (SIZE(ws%ccp_buffer, KIND=int_8) < n_ccp) THEN
                  DEALLOCATE (ws%ccp_buffer)
                  ALLOCATE (ws%ccp_buffer(n_ccp))
               END IF
               IF (SIZE(ws%cpp_buffer, KIND=int_8) < n_cpp) THEN
                  DEALLOCATE (ws%cpp_buffer)
                  ALLOCATE (ws%cpp_buffer(n_cpp))
               END IF
               ! Libint writes the full block unless a primitive pair is screened.
               ! Components 1:3 and 4:6 hold the derivatives on j and k, followed by the value.
               dijk(1:ncoj, 1:ncok, 1:ncoi, 1:ncomp) => ws%ccp_buffer
               IF (rmin_j + rmin_k <= djk .OR. rmin_j + rmin_i + ctx%dr_ij <= dij .OR. &
                   rmin_k + rmin_i + ctx%dr_ik <= dik) dijk = 0.0_dp
               CALL compute_coulomb_3c(value_ws%integrals, basis_j%lmin(jset), basis_j%lmax(jset), &
                                       basis_k%lmin(kset), basis_k%lmax(kset), basis_i%lmin(iset), basis_i%lmax(iset), &
                                       basis_j%npgf(jset), basis_k%npgf(kset), basis_i%npgf(iset), &
                                       basis_j%zet(:, jset), basis_k%zet(:, kset), basis_i%zet(:, iset), &
                                       basis_j%pgf_radius(:, jset), basis_k%pgf_radius(:, kset), basis_i%pgf_radius(:, iset), &
                                       rj, rk, ri, dijk(:, :, :, ncomp), ctx%potential_parameter, &
                                       dab=djk, dac=dij, dbc=dik, compact=.TRUE.)
               CALL compute_coulomb_3c_derivs(dijk(:, :, :, 1:3), dijk(:, :, :, 4:6), &
                                              basis_j%lmin(jset), basis_j%lmax(jset), basis_j%npgf(jset), &
                                              basis_j%zet(:, jset), basis_j%pgf_radius(:, jset), rj, &
                                              basis_k%lmin(kset), basis_k%lmax(kset), basis_k%npgf(kset), &
                                              basis_k%zet(:, kset), basis_k%pgf_radius(:, kset), rk, &
                                              basis_i%lmin(iset), basis_i%lmax(iset), basis_i%npgf(iset), &
                                              basis_i%zet(:, iset), basis_i%pgf_radius(:, iset), ri, &
                                              djk, dij, dik, ws%integrals, ctx%potential_parameter, compact=.TRUE.)

               ! Each contraction moves its index to the end so the next one is contiguous.
               CALL dgemm('T', 'N', ncok*ncoi*ncomp, nj, ncoj, 1.0_dp, dijk, ncoj, &
                          basis_j%scon(:, sgfj:sgfj + nj - 1), SIZE(basis_j%scon, 1), 0.0_dp, ws%cpp_buffer, ncok*ncoi*ncomp)
               CALL dgemm('T', 'N', ncoi*ncomp*nj, nk, ncok, 1.0_dp, ws%cpp_buffer, ncok, &
                          basis_k%scon(:, sgfk:sgfk + nk - 1), SIZE(basis_k%scon, 1), 0.0_dp, ws%ccp_buffer, ncoi*ncomp*nj)
               contracted(1:ncomp, sgfj:sgfj + nj - 1, sgfk:sgfk + nk - 1, sgfi:sgfi + ni - 1) => ws%cpp_buffer
               CALL dgemm('T', 'N', ncomp*nj*nk, ni, ncoi, 1.0_dp, ws%ccp_buffer, ncoi, &
                          basis_i%scon(:, first_i:first_i + ni - 1), SIZE(basis_i%scon, 1), 0.0_dp, contracted, ncomp*nj*nk)

               ! Keep the values dense for AO products. Pack the derivatives with their
               ! linear indices into the corresponding array of pair weights.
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

! **************************************************************************************************
!> \brief Forces and virial Σ_μνP N_μνP d(μν|P) of one atom triple, summed over the images of atom_j
!>        and atom_k. N_μνP is transformed to the primitive Cartesian functions a, b, c once for all
!>        images,
!>
!>          N_abc = Σ_μνP C_aμ C_bν C_cP N_μνP,
!>
!>        and multiplied with the derivatives of the primitive integrals (ab|c).
!> \param density N_μνP, indexed (μ, ν, P)
!> \param ctx shared context from three_centre_context_create
!> \param ws per-thread workspace from three_centre_workspace_create with derivative_order = 1
!> \param image_ws workspace of three_centre_integrals_of_atom_triple_images, which has to be called
!>        for the same atom triple directly before: it stores the list of the images
!> \param atom_j atom of μ
!> \param atom_k atom of ν
!> \param atom_i atom of P
!> \param dE_dR dE/dR_A
!> \param virial -dE/dε_ij
! **************************************************************************************************
   SUBROUTINE add_three_centre_derivatives_times_density(density, ctx, ws, image_ws, atom_j, &
                                                         atom_k, atom_i, dE_dR, virial)
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: density
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: ws
      TYPE(three_centre_workspace_type), INTENT(IN)      :: image_ws
      INTEGER, INTENT(IN)                                :: atom_j, atom_k, atom_i
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: dE_dR
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT)      :: virial

      INTEGER                                            :: first_i, first_j, first_k, i, img, iset, &
                                                            jset, kset, last_i, last_j, last_k, &
                                                            ncoi, ncoj, ncok, ni, nj, nk, P
      LOGICAL                                            :: transformed
      REAL(KIND=dp)                                      :: a, b, c, dij, dik, djk, rmin_i, rmin_j, &
                                                            rmin_k
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: N_abc, N_abP, N_anuP
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: derivatives
      REAL(KIND=dp), DIMENSION(3)                        :: ri
      REAL(KIND=dp), DIMENSION(6)                        :: term
      TYPE(gto_basis_set_type), POINTER                  :: basis_i, basis_j, basis_k

      basis_i => ctx%basis_i(ctx%kind_of(atom_i))%gto_basis_set
      basis_j => ctx%basis_j(ctx%kind_of(atom_j))%gto_basis_set
      basis_k => ctx%basis_k(ctx%kind_of(atom_k))%gto_basis_set
      ri = pbc(ctx%particle_set(atom_i)%r(1:3), ctx%cell)

      DO iset = 1, basis_i%nset
         ncoi = basis_i%npgf(iset)*(ncoset(basis_i%lmax(iset)) - ncoset(basis_i%lmin(iset) - 1))
         first_i = basis_i%first_sgf(1, iset)
         ni = basis_i%nsgf_set(iset)
         last_i = first_i + ni - 1
         rmin_i = MINVAL(basis_i%pgf_radius(1:basis_i%npgf(iset), iset))
         c = MINVAL(basis_i%zet(1:basis_i%npgf(iset), iset))
         DO jset = 1, basis_j%nset
            ncoj = basis_j%npgf(jset)*(ncoset(basis_j%lmax(jset)) - ncoset(basis_j%lmin(jset) - 1))
            first_j = basis_j%first_sgf(1, jset)
            nj = basis_j%nsgf_set(jset)
            last_j = first_j + nj - 1
            rmin_j = MINVAL(basis_j%pgf_radius(1:basis_j%npgf(jset), jset))
            a = MINVAL(basis_j%zet(1:basis_j%npgf(jset), jset))
            DO kset = 1, basis_k%nset
               ncok = basis_k%npgf(kset)* &
                      (ncoset(basis_k%lmax(kset)) - ncoset(basis_k%lmin(kset) - 1))
               first_k = basis_k%first_sgf(1, kset)
               nk = basis_k%nsgf_set(kset)
               last_k = first_k + nk - 1
               rmin_k = MINVAL(basis_k%pgf_radius(1:basis_k%npgf(kset), kset))
               b = MINVAL(basis_k%zet(1:basis_k%npgf(kset), kset))

               transformed = .FALSE.
               DO img = 1, image_ws%n_img
                  djk = image_ws%img_dist(1, img)
                  dij = image_ws%img_dist(2, img)
                  dik = image_ws%img_dist(3, img)
                  IF (basis_j%set_radius(jset) + basis_i%set_radius(iset) + ctx%dr_ij < dij) CYCLE
                  IF (basis_j%set_radius(jset) + basis_k%set_radius(kset) + ctx%dr_jk < djk) CYCLE
                  IF (basis_k%set_radius(kset) + basis_i%set_radius(iset) + ctx%dr_ik < dik) CYCLE
                  IF (image_pair_is_negligible(ctx, a, b, c, image_ws%img_rj(:, img), &
                                               image_ws%img_rk(:, img), ri, djk, &
                                               image_ws%djk_min)) CYCLE
                  IF (.NOT. transformed) THEN
                     ALLOCATE (N_anuP(ncoj, nk, ni), N_abP(ncoj, ncok, ni), &
                               N_abc(ncoj, ncok, ncoi), derivatives(ncoj, ncok, ncoi, 6))
                     CALL dgemm("N", "N", ncoj, nk*ni, nj, 1.0_dp, &
                                basis_j%scon(:, first_j:last_j), SIZE(basis_j%scon, 1), &
                                density(first_j:last_j, first_k:last_k, first_i:last_i), nj, &
                                0.0_dp, N_anuP, ncoj)
                     DO P = 1, ni
                        CALL dgemm("N", "T", ncoj, ncok, nk, 1.0_dp, N_anuP(1, 1, P), ncoj, &
                                   basis_k%scon(:, first_k:last_k), SIZE(basis_k%scon, 1), 0.0_dp, &
                                   N_abP(1, 1, P), ncoj)
                     END DO
                     CALL dgemm("N", "T", ncoj*ncok, ncoi, ni, 1.0_dp, N_abP, ncoj*ncok, &
                                basis_i%scon(:, first_i:last_i), SIZE(basis_i%scon, 1), 0.0_dp, &
                                N_abc, ncoj*ncok)
                     transformed = .TRUE.
                  END IF

                  ! compute_coulomb_3c_derivs writes only the primitives that pass its own screen
                  IF (rmin_j + rmin_k <= djk .OR. rmin_j + rmin_i + ctx%dr_ij <= dij .OR. &
                      rmin_k + rmin_i + ctx%dr_ik <= dik) derivatives(:, :, :, :) = 0.0_dp
                  CALL compute_coulomb_3c_derivs( &
                     derivatives(:, :, :, 1:3), derivatives(:, :, :, 4:6), basis_j%lmin(jset), &
                     basis_j%lmax(jset), basis_j%npgf(jset), basis_j%zet(:, jset), &
                     basis_j%pgf_radius(:, jset), image_ws%img_rj(:, img), basis_k%lmin(kset), &
                     basis_k%lmax(kset), basis_k%npgf(kset), basis_k%zet(:, kset), &
                     basis_k%pgf_radius(:, kset), image_ws%img_rk(:, img), basis_i%lmin(iset), &
                     basis_i%lmax(iset), basis_i%npgf(iset), basis_i%zet(:, iset), &
                     basis_i%pgf_radius(:, iset), ri, djk, dij, dik, ws%integrals, &
                     ctx%potential_parameter, compact=.TRUE.)

                  ! derivatives with respect to the positions of μ and ν; P moves against both
                  DO i = 1, 6
                     term(i) = SUM(N_abc*derivatives(:, :, :, i))
                  END DO
                  dE_dR(:, atom_j) = dE_dR(:, atom_j) + term(1:3)
                  dE_dR(:, atom_k) = dE_dR(:, atom_k) + term(4:6)
                  dE_dR(:, atom_i) = dE_dR(:, atom_i) - term(1:3) - term(4:6)
                  CALL virial_pair_force(virial, -1.0_dp, term(1:3), image_ws%img_rj(:, img) - ri)
                  CALL virial_pair_force(virial, -1.0_dp, term(4:6), image_ws%img_rk(:, img) - ri)
               END DO
               IF (transformed) DEALLOCATE (N_anuP, N_abP, N_abc, derivatives)
            END DO
         END DO
      END DO

   END SUBROUTINE add_three_centre_derivatives_times_density

END MODULE ri_rs_three_centre_integrals
