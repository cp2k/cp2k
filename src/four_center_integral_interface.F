!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Four-center integral evaluation with an encapsulated Libint backend.
!> \par History
!>      11.2006 created [Manuel Guidon]
!>      11.2019 Fixed potential_id initial values (A. Bussy)
!> \author Manuel Guidon
! **************************************************************************************************
MODULE four_center_integral_interface

   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              real_to_scaled
   USE four_center_integral_derivatives,ONLY: eri4_hermite_batch_type,&
                                              eri4_hermite_density_type,&
                                              eri4_pair_transform_type,&
                                              hermite_max_am,&
                                              prepare_hermite_derivatives,&
                                              prepare_hermite_eris
   USE four_center_integral_preparation,ONLY: min_image_gap_sq,&
                                              prepare_eri4_pair,&
                                              prepare_eri4_primitive,&
                                              prepare_eri4_product
   USE four_center_integral_types,      ONLY: eri4_cell_type,&
                                              eri4_image_group_type,&
                                              eri4_pgf_image_type,&
                                              eri4_pgf_pair_type
   USE hfx_contraction_methods,         ONLY: contract
   USE input_constants,                 ONLY: do_potential_id,&
                                              do_potential_mix_cl_trunc,&
                                              do_potential_short,&
                                              do_potential_truncated
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE libint_wrapper,                  ONLY: &
        cp_libint_cleanup_eri, cp_libint_cleanup_eri1, cp_libint_eri_work_bytes, &
        cp_libint_get_derivs, cp_libint_get_eris, cp_libint_get_image_derivs, &
        cp_libint_get_image_eris, cp_libint_image_workspace_type, cp_libint_init_eri, &
        cp_libint_init_eri1, cp_libint_set_contrdepth, cp_libint_set_params_eri, cp_libint_t, &
        eri_primitive_data_type, get_eri_permutation, libint_can_contract_images, reorder_eri_block
   USE orbital_pointers,                ONLY: nco,&
                                              ncoset
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: four_center_integral_init, four_center_integral_cleanup, prepare_four_center_batch, &
             prepare_hermite_batch, evaluate_eri, evaluate_deriv_eri, evaluate_eri_screen, &
             hermite_supported, prepare_hermite_energy_batch, four_center_work_bytes, &
             prepare_four_center_image, contract_image_derivatives

!> \brief Context owning the energy and first-derivative backend workspaces.
!> \note Each thread owns its context. Pass it directly without intrinsic copying.
   TYPE, PUBLIC :: four_center_integral_context_type
      PRIVATE
      TYPE(cp_libint_t) :: eri, deriv
      TYPE(cp_libint_image_workspace_type), ALLOCATABLE :: image_workspace
      TYPE(eri_primitive_data_type), ALLOCATABLE :: products(:)
      TYPE(eri4_image_group_type), ALLOCATABLE :: image_groups(:)
      TYPE(eri4_hermite_batch_type), ALLOCATABLE :: hermite
      INTEGER :: nproducts = 0, nimage_groups = 0
   END TYPE four_center_integral_context_type

CONTAINS

! **************************************************************************************************
!> \brief Select image-resolved quartets and prepare their backend cache before angular traversal.
!> \param context owning per-thread geometry and backend workspace
!> \param list1 bra primitive pair with image topology and screening bounds
!> \param list2 ket primitive pair with image topology and screening bounds
!> \param nproducts number of retained image quartets
!> \param log10_pmax logarithmic density bound
!> \param log10_eps_schwarz logarithmic integral screening threshold
!> \param neighbor_cells periodic image translations
!> \param cell simulation cell
!> \param potential_parameter physical radial operator
!> \param m_max maximum radial order including any derivative increment
!> \param do_periodic whether to enumerate periodic translations
!> \param group_images whether the caller can use Libint-contracted groups
!> \param force_image_groups whether the caller needs the groups independently of Libint support
! **************************************************************************************************
   SUBROUTINE prepare_four_center_batch(context, list1, list2, nproducts, &
                                        log10_pmax, log10_eps_schwarz, neighbor_cells, &
                                        cell, potential_parameter, m_max, do_periodic, group_images, force_image_groups)

      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      TYPE(eri4_pgf_pair_type), INTENT(IN)               :: list1, list2
      INTEGER, INTENT(OUT)                               :: nproducts
      REAL(dp), INTENT(IN)                               :: log10_pmax, log10_eps_schwarz
      TYPE(eri4_cell_type), DIMENSION(:), POINTER        :: neighbor_cells
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: potential_parameter
      INTEGER, INTENT(IN)                                :: m_max
      LOGICAL, INTENT(IN)                                :: do_periodic, group_images
      LOGICAL, INTENT(IN), OPTIONAL                      :: force_image_groups

      REAL(dp), PARAMETER                                :: r_cutoff_eps = 1.0E-12_dp

      INTEGER                                            :: first, i, j, k, k_max, nimages1, &
                                                            nimages2, tmp_i4
      LOGICAL                                            :: collect_groups, has_r_cutoff
      REAL(dp) :: C11(3), EtaInv, min_img_delta, P(3), pgf_max_1, pgf_max_2, PQ(3), pq2, Q(3), R1, &
         R2, r_cutoff_sq, r_cutoff_sq_guard, rc(3), rcut_eff, rd(3), rpq2, S1234, S1234a, S1234b, &
         shift(3), temp(3), temp_CC(3), temp_DD(3), tmp_D(3), Zeta_C, Zeta_D
      TYPE(eri4_image_group_type), ALLOCATABLE           :: tmp_groups(:)
      TYPE(eri4_pgf_image_type)                          :: shifted_image
      TYPE(eri_primitive_data_type)                      :: product
      TYPE(eri_primitive_data_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: tmp_product_list

      nimages1 = list1%nimages
      nimages2 = list2%nimages
      nproducts = 0
      context%nproducts = 0
      context%nimage_groups = 0
      IF (nimages1 == 0 .OR. nimages2 == 0) RETURN
      collect_groups = libint_can_contract_images .AND. group_images
      IF (PRESENT(force_image_groups)) collect_groups = collect_groups .OR. force_image_groups
      CALL prepare_eri4_product(list1, list2, m_max, product)
      EtaInv = list2%ZetaInv
      Zeta_C = list2%zeta
      Zeta_D = list2%zetb
      temp_CC = 0.0_dp
      temp_DD = 0.0_dp
      r_cutoff_sq = 0.0_dp
      r_cutoff_sq_guard = 0.0_dp
      SELECT CASE (potential_parameter%potential_type)
      CASE (do_potential_truncated, do_potential_short, do_potential_mix_cl_trunc)
         has_r_cutoff = .TRUE.
         rcut_eff = potential_parameter%cutoff_radius
      CASE DEFAULT
         has_r_cutoff = .FALSE.
         rcut_eff = 0.0_dp
      END SELECT
      DO i = 1, nimages1
         P = list1%image_list(i)%P
         R1 = list1%image_list(i)%R
         S1234a = list1%image_list(i)%S1234
         pgf_max_1 = list1%image_list(i)%pgf_max
         DO j = 1, nimages2
            pgf_max_2 = list2%image_list(j)%pgf_max
            IF (pgf_max_1 + pgf_max_2 + log10_pmax < log10_eps_schwarz) CYCLE
            Q = list2%image_list(j)%P
            R2 = list2%image_list(j)%R
            S1234b = list2%image_list(j)%S1234
            rc = list2%image_list(j)%ra
            rd = list2%image_list(j)%rb

            IF (has_r_cutoff) THEN
               r_cutoff_sq = (R1 + R2 + rcut_eff)**2
               r_cutoff_sq_guard = r_cutoff_sq*(1.0_dp + r_cutoff_eps)
            END IF
            k_max = SIZE(neighbor_cells)
            IF (do_periodic) THEN
               temp = P - Q
               PQ = pbc(temp, cell)
               IF (has_r_cutoff .AND. cell%orthorhombic .AND. ALL(cell%perd == 1) .AND. k_max >= 1) THEN
                  IF (ALL(neighbor_cells(1)%cell_r == 0.0_dp)) THEN
                     pq2 = PQ(1)**2 + PQ(2)**2 + PQ(3)**2
                     IF (pq2 > r_cutoff_sq_guard) CYCLE
                     min_img_delta = min_image_gap_sq(PQ, cell%hmat)
                     IF (min_img_delta >= 0.0_dp .AND. pq2 + min_img_delta > r_cutoff_sq_guard) k_max = 1
                  END IF
               END IF
               shift = -PQ + temp
               temp_CC = rc + shift
               temp_DD = rd + shift
            END IF

            S1234 = EXP(S1234a + S1234b)
            first = nproducts + 1

            DO k = 1, k_max
               IF (do_periodic) THEN
                  IF (has_r_cutoff .AND. k_max > 1) THEN
                     IF ((PQ(1) - neighbor_cells(k)%cell_r(1))**2 + &
                         (PQ(2) - neighbor_cells(k)%cell_r(2))**2 + &
                         (PQ(3) - neighbor_cells(k)%cell_r(3))**2 > r_cutoff_sq_guard) CYCLE
                  END IF
                  C11 = temp_CC + neighbor_cells(k)%cell_r(:)
                  tmp_D = temp_DD + neighbor_cells(k)%cell_r(:)
               ELSE
                  C11 = rc
                  tmp_D = rd
               END IF
               Q = (Zeta_C*C11 + Zeta_D*tmp_D)*EtaInv
               rpq2 = (P(1) - Q(1))**2 + (P(2) - Q(2))**2 + (P(3) - Q(3))**2
               IF (has_r_cutoff) THEN
                  IF (rpq2 > r_cutoff_sq) CYCLE
               END IF
               nproducts = nproducts + 1

               ! Retain the enlarged buffer in this thread's owning context.
               IF (nproducts > SIZE(context%products)) THEN
                  tmp_i4 = (3*nproducts + 1)/2
                  ALLOCATE (tmp_product_list(tmp_i4))
                  tmp_product_list(1:SIZE(context%products)) = context%products
                  CALL MOVE_ALLOC(tmp_product_list, context%products)
               END IF

               shifted_image%ra = C11
               shifted_image%rb = tmp_D
               shifted_image%P = Q
               CALL prepare_eri4_primitive(product, list1%image_list(i), shifted_image, S1234, rpq2, potential_parameter, &
                                           context%products(nproducts))
            END DO

            IF (collect_groups .AND. do_periodic .AND. nproducts > first) THEN
               IF (.NOT. ALLOCATED(context%image_groups)) ALLOCATE (context%image_groups(16))
               IF (context%nimage_groups == SIZE(context%image_groups)) THEN
                  ALLOCATE (tmp_groups((3*context%nimage_groups + 2)/2))
                  tmp_groups(1:context%nimage_groups) = context%image_groups
                  CALL MOVE_ALLOC(tmp_groups, context%image_groups)
               END IF
               context%nimage_groups = context%nimage_groups + 1
               ASSOCIATE (group => context%image_groups(context%nimage_groups))
                  group%first = first
                  group%last = nproducts
                  group%displacements(:, 1) = list1%image_list(i)%ra - list1%image_list(i)%rb
                  group%displacements(:, 2) = rc - rd
               END ASSOCIATE
            END IF
         END DO
      END DO

      context%nproducts = nproducts
   END SUBROUTINE prepare_four_center_batch

! **************************************************************************************************
!> \brief Prepare a screened pair of Gaussian products whose ket geometry is relative to C.
!> \param context thread-local integral workspace
!> \param bra primitive exponents on A and B
!> \param ket primitive exponents on C and D
!> \param ab product data relative to A
!> \param cd product data relative to C
!> \param rc displacement from A to C
!> \param pq2 squared distance between the translated product centers
!> \param potential_parameter radial operator
!> \param max_l maximum radial order
! **************************************************************************************************
   SUBROUTINE prepare_four_center_image(context, bra, ket, ab, cd, rc, pq2, potential_parameter, max_l)
      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      TYPE(eri4_pgf_pair_type), INTENT(IN)               :: bra, ket
      TYPE(eri4_pgf_image_type), INTENT(IN)              :: ab, cd
      REAL(dp), INTENT(IN)                               :: rc(3), pq2
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      INTEGER, INTENT(IN)                                :: max_l

      TYPE(eri4_pgf_image_type)                          :: shifted
      TYPE(eri_primitive_data_type)                      :: product

      shifted%ra = rc
      shifted%rb = rc + cd%rb
      shifted%P = rc + cd%P
      CALL prepare_eri4_product(bra, ket, max_l, product)
      CALL prepare_eri4_primitive(product, ab, shifted, EXP(ab%S1234 + cd%S1234), pq2, potential_parameter, context%products(1))
      context%nproducts = 1
      context%nimage_groups = 0
   END SUBROUTINE prepare_four_center_image

! **************************************************************************************************
!> \brief Contract the first derivatives of a single image product with two Cartesian densities.
!> \param context thread-local integral engine with one prepared image quartet
!> \param lmin lowest angular momentum on each center
!> \param lmax highest angular momentum on each center
!> \param pgf primitive indices in the four shell sets
!> \param pac AC density in the primitive Cartesian basis by spin
!> \param pbd BD density in the primitive Cartesian basis by spin
!> \param gradient accumulated Cartesian derivatives in the original A,B,C,D order
!> \param work contiguous thread-local storage for twelve derivatives and one density product
! **************************************************************************************************
   SUBROUTINE contract_image_derivatives(context, lmin, lmax, pgf, pac, pbd, gradient, work)
      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      INTEGER, INTENT(IN)                                :: lmin(4), lmax(4), pgf(4)
      REAL(dp), INTENT(IN)                               :: pac(:, :, :), pbd(:, :, :)
      REAL(dp), INTENT(INOUT)                            :: gradient(3, 4)
      REAL(dp), CONTIGUOUS, INTENT(OUT), TARGET          :: work(:)

      INTEGER                                            :: axis, center, extent(4), l(4), la, lb, &
                                                            lc, ld, p(4), primitive(4), size_block
      REAL(dp), CONTIGUOUS, POINTER                      :: deriv(:, :), weight(:)

      CPASSERT(context%nproducts == 1)
      primitive = (pgf - 1)*ncoset(lmax)
      DO la = lmin(1), lmax(1)
         DO lb = lmin(2), lmax(2)
            DO lc = lmin(3), lmax(3)
               DO ld = lmin(4), lmax(4)
                  l = [la, lb, lc, ld]
                  CALL get_eri_permutation(la, lb, lc, ld, p)
                  extent = nco(l(p))
                  size_block = PRODUCT(extent)
                  deriv(1:size_block, 1:12) => work(1:12*size_block)
                  weight => work(12*size_block + 1:13*size_block)
                  CALL pack_density_product(pac, pbd, p, extent, primitive + ncoset(l - 1), weight)
                  IF (ALL(weight == 0.0_dp)) CYCLE
                  CALL cp_libint_get_derivs(context%deriv, l(p), context%products(1), p, deriv)
                  ! Contract every evaluated block. Small derivatives can add coherently across images.
                  DO center = 1, 4
                     DO axis = 1, 3
                        gradient(axis, p(center)) = gradient(axis, p(center)) + &
                                                    DOT_PRODUCT(weight, deriv(:, 3*(center - 1) + axis))
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE contract_image_derivatives

! **************************************************************************************************
!> \brief Pack the spin-summed density product in the order of the Libint angular quartet.
!> \param pac first Cartesian density block
!> \param pbd second Cartesian density block
!> \param p original center index for each Libint center
!> \param extent angular shell sizes in Libint order
!> \param offset first Cartesian index minus one on each original center
!> \param weight density weights shared by all twelve derivatives
! **************************************************************************************************
   PURE SUBROUTINE pack_density_product(pac, pbd, p, extent, offset, weight)
      REAL(dp), INTENT(IN)                               :: pac(:, :, :), pbd(:, :, :)
      INTEGER, INTENT(IN)                                :: p(4), extent(4), offset(4)
      REAL(dp), INTENT(OUT)                              :: weight(:)

      INTEGER                                            :: i, idx(4), j, k, m, n, spin

      weight = 0.0_dp
      DO spin = 1, SIZE(pac, 3)
         n = 0
         DO i = 1, extent(1)
            idx(p(1)) = offset(p(1)) + i
            DO j = 1, extent(2)
               idx(p(2)) = offset(p(2)) + j
               DO k = 1, extent(3)
                  idx(p(3)) = offset(p(3)) + k
                  DO m = 1, extent(4)
                     idx(p(4)) = offset(p(4)) + m
                     n = n + 1
                     weight(n) = weight(n) + pac(idx(1), idx(3), spin)*pbd(idx(2), idx(4), spin)
                  END DO
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE pack_density_product

! **************************************************************************************************
!> \brief Check the angular and radial support shared by the Hermite kernels.
!> \param upper maximum angular momentum at each center
!> \param potential_type radial operator
!> \return whether the shell-set quartet is supported
! **************************************************************************************************
   PURE LOGICAL FUNCTION hermite_supported(upper, potential_type)
      INTEGER, INTENT(IN)                                :: upper(4), potential_type

      hermite_supported = MAXVAL(upper) <= hermite_max_am .AND. potential_type /= do_potential_id
   END FUNCTION hermite_supported

! **************************************************************************************************
!> \brief Evaluate a prepared energy batch with Hermite.
!> \param context prepared image quartets and output workspace
!> \param lower minimum angular momentum at each center
!> \param upper maximum angular momentum at each center
!> \param ket ket basis transform
!> \param pair ket primitive indices
!> \param scale Cartesian screening multiplier
!> \param eps screening threshold
!> \param estimate largest scaled Cartesian integral
!> \param intermediate partial sum over ket primitives
!> \param started whether this bra already has a contribution
! **************************************************************************************************
   SUBROUTINE prepare_hermite_energy_batch(context, lower, upper, ket, pair, scale, eps, estimate, intermediate, started)
      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      INTEGER, INTENT(IN)                                :: lower(4), upper(4)
      TYPE(eri4_pair_transform_type), INTENT(IN)         :: ket
      INTEGER, INTENT(IN)                                :: pair(2)
      REAL(dp), INTENT(IN)                               :: scale, eps
      REAL(dp), INTENT(INOUT)                            :: estimate
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: intermediate(:)
      LOGICAL, INTENT(INOUT)                             :: started

      CALL prepare_hermite_eris(context%hermite, context%products(:context%nproducts), context%image_groups, &
                                context%nimage_groups, lower, upper, ket, pair, scale, eps, estimate, intermediate, started)
   END SUBROUTINE prepare_hermite_energy_batch

! **************************************************************************************************
!> \brief Evaluate the prepared Hermite batch for the selected angular range.
!> \param context prepared image quartets and output workspace
!> \param lower minimum angular momentum for each center
!> \param upper maximum angular momentum for each center
!> \param symmetric_strain select the all-s specialization
!> \param cell simulation cell
!> \param use_virial whether to include cell derivatives
!> \param density transformed primitive density and screening budget
!> \param virial density-weighted cell derivative
!> \param all_s independent all-s force and strain derivatives
!> \param density_force accumulated density-weighted forces
! **************************************************************************************************
   SUBROUTINE prepare_hermite_batch(context, lower, upper, symmetric_strain, cell, use_virial, density, virial, all_s, &
                                    density_force)
      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      INTEGER, INTENT(IN)                                :: lower(4), upper(4)
      LOGICAL, INTENT(IN)                                :: symmetric_strain
      TYPE(cell_type), POINTER                           :: cell
      LOGICAL, INTENT(IN)                                :: use_virial
      TYPE(eri4_hermite_density_type), INTENT(INOUT)     :: density
      REAL(dp), INTENT(INOUT)                            :: virial(3, 3)
      REAL(dp), INTENT(OUT)                              :: all_s(15)
      REAL(dp), INTENT(INOUT)                            :: density_force(12)

      CALL prepare_hermite_derivatives(context%hermite, context%products(:context%nproducts), context%image_groups, &
                                       context%nimage_groups, lower, upper, symmetric_strain, cell, &
                                       use_virial, density, virial, all_s, density_force)
   END SUBROUTINE prepare_hermite_batch

! **************************************************************************************************
!> \brief Initialize the four-center energy and first-derivative workspaces.
!> \param context owning context; global backend initialization is provided by init_cp2k
!> \param max_am maximum angular momentum on any center
! **************************************************************************************************
   SUBROUTINE four_center_integral_init(context, max_am)
      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      INTEGER, INTENT(IN)                                :: max_am

      CALL cp_libint_init_eri(context%eri, max_am)
      CALL cp_libint_init_eri1(context%deriv, max_am)
      CALL cp_libint_set_contrdepth(context%eri, 1)
      CALL cp_libint_set_contrdepth(context%deriv, 1)
      ALLOCATE (context%products(128))
      IF (libint_can_contract_images) ALLOCATE (context%image_workspace, context%image_groups(16))
   END SUBROUTINE four_center_integral_init

! **************************************************************************************************
!> \brief Account for the dynamic storage owned by one thread's four-center integral context.
!> \param context integral context
!> \param max_am angular momentum used at initialization
!> \return workspace size in bytes
! **************************************************************************************************
   FUNCTION four_center_work_bytes(context, max_am) RESULT(bytes)
      TYPE(four_center_integral_context_type), &
         INTENT(IN)                                      :: context
      INTEGER, INTENT(IN)                                :: max_am
      INTEGER(int_8)                                     :: bytes

      bytes = cp_libint_eri_work_bytes(max_am, context%image_workspace)
      bytes = bytes + SIZE(context%products, KIND=int_8)*(STORAGE_SIZE(context%products)/8)
      IF (ALLOCATED(context%image_groups)) THEN
         bytes = bytes + SIZE(context%image_groups, KIND=int_8)*(STORAGE_SIZE(context%image_groups)/8)
      END IF
      IF (ALLOCATED(context%image_workspace)) bytes = bytes + STORAGE_SIZE(context%image_workspace)/8
   END FUNCTION four_center_work_bytes

! **************************************************************************************************
!> \brief Release the workspaces of an owning four-center context.
!> \param context original initialized owner
! **************************************************************************************************
   SUBROUTINE four_center_integral_cleanup(context)
      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context

      IF (ALLOCATED(context%image_workspace)) DEALLOCATE (context%image_workspace)
      IF (ALLOCATED(context%image_groups)) DEALLOCATE (context%image_groups)
      IF (ALLOCATED(context%hermite)) DEALLOCATE (context%hermite)
      CALL cp_libint_cleanup_eri(context%eri)
      CALL cp_libint_cleanup_eri1(context%deriv)
      DEALLOCATE (context%products)
      context%nproducts = 0
      context%nimage_groups = 0
   END SUBROUTINE four_center_integral_cleanup

! **************************************************************************************************
!> \brief Evaluates derivatives of electron repulsion integrals for a primitive quartet
!> \param context four-center integral context
!> \param n_a ...
!> \param n_b ...
!> \param n_c ...
!> \param n_d ...
!> \param ncoa ...
!> \param ncob ...
!> \param ncoc ...
!> \param ncod ...
!> \param nsgfa ...
!> \param nsgfb ...
!> \param nsgfc ...
!> \param nsgfd ...
!> \param primitives ...
!> \param max_contraction ...
!> \param tmp_max_all ...
!> \param eps_schwarz ...
!> \param neris ...
!> \param s_offset_a ...
!> \param s_offset_b ...
!> \param s_offset_c ...
!> \param s_offset_d ...
!> \param nl_a ...
!> \param nl_b ...
!> \param nl_c ...
!> \param nl_d ...
!> \param nsoa ...
!> \param nsob ...
!> \param nsoc ...
!> \param nsod ...
!> \param angular_a ...
!> \param angular_b ...
!> \param angular_c ...
!> \param angular_d ...
!> \param weight_a radial weights of the selected primitive on A
!> \param weight_b radial weights of the selected primitive on B
!> \param weight_c radial weights of the selected primitive on C
!> \param weight_d radial weights of the selected primitive on D
!> \param work ...
!> \param work2 ...
!> \param work_forces ...
!> \param buffer1 ...
!> \param buffer2 ...
!> \param use_virial ...
!> \param work_virial ...
!> \param work2_virial ...
!> \param primitives_virial ...
!> \param cell ...
!> \param tmp_max_all_virial ...
!> \par History
!>      03.2007 created [Manuel Guidon]
!>      08.2007 refactured permutation part [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE evaluate_deriv_eri(context, &
                                 n_a, n_b, n_c, n_d, &
                                 ncoa, ncob, ncoc, ncod, &
                                 nsgfa, nsgfb, nsgfc, nsgfd, &
                                 primitives, max_contraction, tmp_max_all, &
                                 eps_schwarz, neris, &
                                 s_offset_a, s_offset_b, s_offset_c, s_offset_d, &
                                 nl_a, nl_b, nl_c, nl_d, nsoa, nsob, nsoc, nsod, &
                                 angular_a, angular_b, angular_c, angular_d, &
                                 weight_a, weight_b, weight_c, weight_d, &
                                 work, work2, work_forces, buffer1, buffer2, &
                                 use_virial, work_virial, work2_virial, &
                                 primitives_virial, cell, tmp_max_all_virial)

      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      INTEGER, INTENT(IN)                                :: n_a, n_b, n_c, n_d, ncoa, ncob, ncoc, &
                                                            ncod, nsgfa, nsgfb, nsgfc, nsgfd
      REAL(dp), &
         DIMENSION(nsgfa, nsgfb, nsgfc, nsgfd, 12)       :: primitives
      REAL(dp)                                           :: max_contraction, tmp_max_all, eps_schwarz
      INTEGER(int_8)                                     :: neris
      INTEGER                                            :: s_offset_a, s_offset_b, s_offset_c, &
                                                            s_offset_d, nl_a, nl_b, nl_c, nl_d, &
                                                            nsoa, nsob, nsoc, nsod
      REAL(dp), DIMENSION(ncoa, nsoa), INTENT(IN)        :: angular_a
      REAL(dp), DIMENSION(ncob, nsob), INTENT(IN)        :: angular_b
      REAL(dp), DIMENSION(ncoc, nsoc), INTENT(IN)        :: angular_c
      REAL(dp), DIMENSION(ncod, nsod), INTENT(IN)        :: angular_d
      REAL(dp), INTENT(IN)                               :: weight_a(nl_a), weight_b(nl_b), &
                                                            weight_c(nl_c), weight_d(nl_d)
      REAL(dp), DIMENSION(ncoa*ncob*ncoc*ncod, 12)       :: work, work2, work_forces
      REAL(dp), DIMENSION(ncoa*ncob*ncoc*ncod)           :: buffer1, buffer2
      LOGICAL, INTENT(IN)                                :: use_virial
      REAL(dp) :: work_virial(ncoa*ncob*ncoc*ncod, 3, 3), work2_virial(ncoa*ncob*ncoc*ncod, 3, 3)
      REAL(dp), &
         DIMENSION(nsgfa, nsgfb, nsgfc, nsgfd, 3, 3)     :: primitives_virial
      TYPE(cell_type), POINTER                           :: cell
      REAL(dp)                                           :: tmp_max_all_virial

      INTEGER                                            :: angular_momenta(4), group_index, i, j, &
                                                            k, m, mysize, next_group, &
                                                            permutation(4)
      REAL(dp)                                           :: force_max, origin(3), relative(3, 3), &
                                                            stress_max

      mysize = ncoa*ncob*ncoc*ncod

      work = 0.0_dp

      IF (use_virial) THEN
         work_virial = 0.0_dp
      END IF

      CALL get_eri_permutation(n_a, n_b, n_c, n_d, permutation)
      angular_momenta = [n_a, n_b, n_c, n_d]
      angular_momenta = angular_momenta(permutation)

      i = 1
      group_index = 1
      next_group = 0
      IF (libint_can_contract_images .AND. .NOT. use_virial .AND. context%nimage_groups > 0) THEN
         next_group = context%image_groups(1)%first
      END IF
      DO WHILE (i <= context%nproducts)
         IF (i == next_group) THEN
            ASSOCIATE (group => context%image_groups(group_index))
               CALL cp_libint_get_image_derivs(context%deriv, context%image_workspace, angular_momenta, &
                                               context%products(i:group%last), &
                                               permutation, group%displacements, work_forces)
               i = group%last
            END ASSOCIATE
            group_index = group_index + 1
            next_group = 0
            IF (group_index <= context%nimage_groups) next_group = context%image_groups(group_index)%first
         ELSE
            CALL cp_libint_get_derivs(context%deriv, angular_momenta, context%products(i), permutation, work_forces)
         END IF
         DO k = 1, 12
            DO j = 1, mysize
               work(j, k) = work(j, k) + work_forces(j, k)
            END DO
         END DO
         IF (use_virial) THEN
            ! The four center derivatives sum to zero. Use the canonical second center as the origin.
            ASSOCIATE (centers => context%products(i)%centers)
               origin = centers(:, permutation(2))
               CALL real_to_scaled(relative(:, 1), centers(:, permutation(1)) - origin, cell)
               CALL real_to_scaled(relative(:, 2), centers(:, permutation(3)) - origin, cell)
               CALL real_to_scaled(relative(:, 3), centers(:, permutation(4)) - origin, cell)
            END ASSOCIATE
            DO m = 1, 3
               DO k = 1, 3
                  DO j = 1, mysize
                     work_virial(j, k, m) = work_virial(j, k, m) + work_forces(j, k)*relative(m, 1) + &
                                            work_forces(j, k + 6)*relative(m, 2) + work_forces(j, k + 9)*relative(m, 3)
                  END DO
               END DO
            END DO
         END IF
         i = i + 1
      END DO

      force_max = MAXVAL(ABS(work))
      IF (use_virial) stress_max = MAXVAL(ABS(work_virial))
      tmp_max_all = MAX(tmp_max_all, max_contraction*force_max)
      IF (use_virial) tmp_max_all_virial = MAX(tmp_max_all_virial, max_contraction*stress_max)
      neris = neris + INT(context%nproducts, int_8)*12*mysize

      IF (tmp_max_all >= eps_schwarz) THEN
         CALL reorder_eri_block(work, work2, [ncoa, ncob, ncoc, ncod], permutation, 12, 1)
         DO i = 1, 12
            IF (i >= 4 .AND. i <= 6) CYCLE
            CALL contract(ncoa, ncob, ncoc, ncod, nsoa, nsob, nsoc, nsod, &
                          n_a, n_b, n_c, n_d, nl_a, nl_b, nl_c, nl_d, work2(1, i), &
                          angular_a, angular_b, angular_c, angular_d, &
                          weight_a, weight_b, weight_c, weight_d, nsgfa, nsgfb, nsgfc, &
                          primitives(s_offset_a + 1, s_offset_b + 1, s_offset_c + 1, s_offset_d + 1, i), &
                          buffer1, buffer2)
         END DO
      END IF

      IF (use_virial .AND. tmp_max_all_virial >= eps_schwarz) THEN
         CALL reorder_eri_block(work_virial, work2_virial, [ncoa, ncob, ncoc, ncod], permutation, 3, 3)
         DO i = 1, 3
            DO m = 1, 3
               CALL contract(ncoa, ncob, ncoc, ncod, nsoa, nsob, nsoc, nsod, &
                             n_a, n_b, n_c, n_d, nl_a, nl_b, nl_c, nl_d, work2_virial(1, i, m), &
                             angular_a, angular_b, angular_c, angular_d, &
                             weight_a, weight_b, weight_c, weight_d, nsgfa, nsgfb, nsgfc, &
                             primitives_virial(s_offset_a + 1, s_offset_b + 1, s_offset_c + 1, s_offset_d + 1, i, m), &
                             buffer1, buffer2)
            END DO
         END DO
      END IF

   END SUBROUTINE evaluate_deriv_eri

! **************************************************************************************************
!> \brief Evaluates max-abs values of  electron repulsion integrals for a primitive quartet
!> \param context four-center integral context
!> \param A ...
!> \param B ...
!> \param C ...
!> \param D ...
!> \param Zeta_A ...
!> \param Zeta_B ...
!> \param Zeta_C ...
!> \param Zeta_D ...
!> \param n_a ...
!> \param n_b ...
!> \param n_c ...
!> \param n_d ...
!> \param max_val ...
!> \param potential_parameter ...
!> \param R1 ...
!> \param R2 ...
!> \par History
!>      03.2007 created [Manuel Guidon]
!>      08.2007 refactured permutation part [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE evaluate_eri_screen(context, A, B, C, D, Zeta_A, Zeta_B, Zeta_C, Zeta_D, &
                                  n_a, n_b, n_c, n_d, &
                                  max_val, potential_parameter, R1, R2)

      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      REAL(dp), INTENT(IN)                               :: A(3), B(3), C(3), D(3), Zeta_A, Zeta_B, &
                                                            Zeta_C, Zeta_D
      INTEGER, INTENT(IN)                                :: n_a, n_b, n_c, n_d
      REAL(dp), INTENT(INOUT)                            :: max_val
      TYPE(coulomb_operator_type)                        :: potential_parameter
      REAL(dp)                                           :: R1, R2

      INTEGER                                            :: angular_momenta(4), i, m_max, mysize, &
                                                            permutation(4)
      REAL(dp)                                           :: centers(3, 4), exponents(4), PQ(3), PQ2, &
                                                            S1234
      REAL(dp), POINTER                                  :: p_work(:)
      TYPE(eri4_pgf_image_type)                          :: image_a, image_b
      TYPE(eri4_pgf_pair_type)                           :: pair_a, pair_b
      TYPE(eri_primitive_data_type)                      :: product

      m_max = n_a + n_b + n_c + n_d
      mysize = nco(n_a)*nco(n_b)*nco(n_c)*nco(n_d)

      angular_momenta = [n_a, n_b, n_c, n_d]
      centers(:, 1) = A
      centers(:, 2) = B
      centers(:, 3) = C
      centers(:, 4) = D
      exponents = [Zeta_A, Zeta_B, Zeta_C, Zeta_D]

      CALL get_eri_permutation(n_a, n_b, n_c, n_d, permutation)
      angular_momenta = angular_momenta(permutation)
      centers = centers(:, permutation)
      exponents = exponents(permutation)

      PQ = centers(:, 1) - centers(:, 2)
      CALL prepare_eri4_pair(centers(:, 1), centers(:, 2), exponents(1), exponents(2), &
                             DOT_PRODUCT(PQ, PQ), pair_a, image_a)
      PQ = centers(:, 3) - centers(:, 4)
      CALL prepare_eri4_pair(centers(:, 3), centers(:, 4), exponents(3), exponents(4), &
                             DOT_PRODUCT(PQ, PQ), pair_b, image_b)
      PQ = image_a%P - image_b%P
      PQ2 = DOT_PRODUCT(PQ, PQ)
      SELECT CASE (potential_parameter%potential_type)
      CASE (do_potential_truncated, do_potential_short, do_potential_mix_cl_trunc)
         IF (PQ2 > (R1 + R2 + potential_parameter%cutoff_radius)**2) RETURN
      END SELECT

      CALL prepare_eri4_product(pair_a, pair_b, m_max, product)
      S1234 = EXP(image_a%S1234 + image_b%S1234)
      CALL prepare_eri4_primitive(product, image_a, image_b, S1234, PQ2, potential_parameter, context%products(1))
      IF (m_max == 0) THEN
         max_val = ABS(context%products(1)%Fm(1))
      ELSE
         CALL cp_libint_set_params_eri(context%eri, context%products(1), [1, 2, 3, 4], m_max)
         CALL cp_libint_get_eris(angular_momenta(4), angular_momenta(3), angular_momenta(2), &
                                 angular_momenta(1), context%eri, p_work)
         DO i = 1, mysize
            max_val = MAX(max_val, ABS(p_work(i)))
         END DO
      END IF

   END SUBROUTINE evaluate_eri_screen

! **************************************************************************************************
!> \brief Evaluate electron repulsion integrals for a primitive quartet
!> \param context four-center integral context
!> \param n_a ...
!> \param n_b ...
!> \param n_c ...
!> \param n_d ...
!> \param ncoa ...
!> \param ncob ...
!> \param ncoc ...
!> \param ncod ...
!> \param nsgfa ...
!> \param nsgfb ...
!> \param nsgfc ...
!> \param nsgfd ...
!> \param primitives ...
!> \param max_contraction ...
!> \param tmp_max ...
!> \param eps_schwarz ...
!> \param neris ...
!> \param s_offset_a ...
!> \param s_offset_b ...
!> \param s_offset_c ...
!> \param s_offset_d ...
!> \param nl_a ...
!> \param nl_b ...
!> \param nl_c ...
!> \param nl_d ...
!> \param nsoa ...
!> \param nsob ...
!> \param nsoc ...
!> \param nsod ...
!> \param angular_a ...
!> \param angular_b ...
!> \param angular_c ...
!> \param angular_d ...
!> \param weight_a radial weights of the selected primitive on A
!> \param weight_b radial weights of the selected primitive on B
!> \param weight_c radial weights of the selected primitive on C
!> \param weight_d radial weights of the selected primitive on D
!> \param work2 ...
!> \param buffer1 ...
!> \param buffer2 ...
!> \par History
!>      11.2006 created [Manuel Guidon]
!>      08.2007 refactured permutation part [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE evaluate_eri(context, &
                           n_a, n_b, n_c, n_d, &
                           ncoa, ncob, ncoc, ncod, &
                           nsgfa, nsgfb, nsgfc, nsgfd, &
                           primitives, max_contraction, tmp_max, &
                           eps_schwarz, neris, &
                           s_offset_a, s_offset_b, s_offset_c, s_offset_d, &
                           nl_a, nl_b, nl_c, nl_d, nsoa, nsob, nsoc, nsod, &
                           angular_a, angular_b, angular_c, angular_d, &
                           weight_a, weight_b, weight_c, weight_d, work2, buffer1, buffer2)

      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      INTEGER, INTENT(IN)                                :: n_a, n_b, n_c, n_d, ncoa, ncob, ncoc, &
                                                            ncod, nsgfa, nsgfb, nsgfc, nsgfd
      REAL(dp), DIMENSION(nsgfa, nsgfb, nsgfc, nsgfd)    :: primitives
      REAL(dp)                                           :: max_contraction, tmp_max, eps_schwarz
      INTEGER(int_8)                                     :: neris
      INTEGER                                            :: s_offset_a, s_offset_b, s_offset_c, &
                                                            s_offset_d, nl_a, nl_b, nl_c, nl_d, &
                                                            nsoa, nsob, nsoc, nsod
      REAL(dp), DIMENSION(ncoa, nsoa), INTENT(IN)        :: angular_a
      REAL(dp), DIMENSION(ncob, nsob), INTENT(IN)        :: angular_b
      REAL(dp), DIMENSION(ncoc, nsoc), INTENT(IN)        :: angular_c
      REAL(dp), DIMENSION(ncod, nsod), INTENT(IN)        :: angular_d
      REAL(dp), INTENT(IN)                               :: weight_a(nl_a), weight_b(nl_b), &
                                                            weight_c(nl_c), weight_d(nl_d)
      REAL(dp)                                           :: work2(ncoa, ncob, ncoc, ncod)
      REAL(dp), DIMENSION(ncoa*ncob*ncoc*ncod), TARGET   :: buffer1
      REAL(dp), DIMENSION(ncoa*ncob*ncoc*ncod)           :: buffer2

      INTEGER                                            :: angular_momenta(4), group_index, i, &
                                                            m_max, mysize, next_group, &
                                                            permutation(4)
      REAL(dp), POINTER                                  :: p_work(:)

      IF (context%nproducts == 0) RETURN
      mysize = ncoa*ncob*ncoc*ncod
      m_max = n_a + n_b + n_c + n_d
      IF (m_max == 0) THEN
         work2 = 0.0_dp
         DO i = 1, context%nproducts
            work2(1, 1, 1, 1) = work2(1, 1, 1, 1) + context%products(i)%Fm(1)
         END DO
         tmp_max = MAX(tmp_max, ABS(work2(1, 1, 1, 1)))
      ELSE
         CALL get_eri_permutation(n_a, n_b, n_c, n_d, permutation)
         angular_momenta = [n_a, n_b, n_c, n_d]
         angular_momenta = angular_momenta(permutation)
         IF (context%nproducts > 1) buffer1 = 0.0_dp
         i = 1
         group_index = 1
         next_group = 0
         IF (libint_can_contract_images .AND. context%nimage_groups > 0) next_group = context%image_groups(1)%first
         DO WHILE (i <= context%nproducts)
            IF (i == next_group) THEN
               ASSOCIATE (group => context%image_groups(group_index))
                  CALL cp_libint_get_image_eris(context%eri, context%image_workspace, angular_momenta, &
                                                context%products(i:group%last), &
                                                permutation, group%displacements, p_work)
                  i = group%last
               END ASSOCIATE
               group_index = group_index + 1
               next_group = 0
               IF (group_index <= context%nimage_groups) next_group = context%image_groups(group_index)%first
            ELSE
               CALL cp_libint_set_params_eri(context%eri, context%products(i), permutation, m_max)
               CALL cp_libint_get_eris(angular_momenta(4), angular_momenta(3), angular_momenta(2), &
                                       angular_momenta(1), context%eri, p_work)
            END IF
            IF (context%nproducts > 1) buffer1 = buffer1 + p_work(1:mysize)
            i = i + 1
         END DO
         IF (context%nproducts > 1) p_work => buffer1
         tmp_max = MAX(tmp_max, MAXVAL(ABS(p_work)))
      END IF
      neris = neris + INT(context%nproducts, int_8)*mysize
      tmp_max = tmp_max*max_contraction
      IF (tmp_max < eps_schwarz) RETURN
      IF (m_max /= 0) THEN
         CALL reorder_eri_block(p_work, work2, [ncoa, ncob, ncoc, ncod], permutation, 1, 1)
      END IF

      CALL contract(ncoa, ncob, ncoc, ncod, nsoa, nsob, nsoc, nsod, &
                    n_a, n_b, n_c, n_d, nl_a, nl_b, nl_c, nl_d, work2, &
                    angular_a, angular_b, angular_c, angular_d, &
                    weight_a, weight_b, weight_c, weight_d, nsgfa, nsgfb, nsgfc, &
                    primitives(s_offset_a + 1, s_offset_b + 1, s_offset_c + 1, s_offset_d + 1), &
                    buffer1, buffer2)

   END SUBROUTINE evaluate_eri

END MODULE four_center_integral_interface
