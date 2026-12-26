!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Integrals and derivatives from image sums of prepared radial fundamentals.
! **************************************************************************************************
#:include "four_center_hermite_shapes.fypp"
#:set low_order_max = 4

MODULE four_center_integral_derivatives
   USE cell_types,                      ONLY: cell_type,&
                                              real_to_scaled
   USE four_center_hermite_common,      ONLY: hermite_max_am

   #:for direction in ('forward','reverse')
      #:set stem = 'project' if direction == 'forward' else 'reverse'
      #:for group, shapes in enumerate(projection_groups)
      USE four_center_hermite_${direction}$_${group}$, ONLY: &
$: ',&\n'.join('      '+stem+'_'+stage+'_'+shape_name(shape) for shape in shapes for stage in ('first','second'))
      #:endfor
   #:endfor
         USE four_center_integral_types, ONLY:eri4_contraction_type, &
         eri4_density_type, &
         eri4_image_group_type
      USE kinds, ONLY: dp, int_8
      USE libint_wrapper, ONLY: eri_primitive_data_type
      USE orbital_pointers, ONLY: nco, &
                                  ncoset, &
                                  nso
#include "./base/base_uses.f90"

      IMPLICIT NONE
      PRIVATE

      PUBLIC :: prepare_hermite_derivatives, strain_to_cell_derivative, &
                prepare_hermite_density, select_hermite_density, prepare_pair_transform, &
                prepare_hermite_eris, contract_hermite_bra

      PUBLIC :: hermite_max_am
      INTEGER, PARAMETER :: low_order_limit = ${low_order_max}$
      ! A first center derivative raises the total order by one, and a coordinate moment raises it again.
      INTEGER, PARAMETER :: max_order = 4*hermite_max_am + 1
      INTEGER, PARAMETER :: max_hermites = (max_order + 1)*(max_order + 2)*(max_order + 3)/6
      INTEGER, PARAMETER :: max_monomials = (max_order + 2)*(max_order + 3)*(max_order + 4)/6
      #:include "four_center_hermite_tables.fypp"

!> \brief Reusable projection buffers for one angular range.
      TYPE :: eri4_hermite_workspace_type
         PRIVATE
         INTEGER :: lower(4) = -1, upper(4) = -1, order = 0, nherm = 0, nshift = 0
         LOGICAL :: bra_first = .FALSE.
         LOGICAL :: virial = .FALSE., image_moments = .FALSE.
         REAL(dp), ALLOCATABLE :: auxiliary(:), intermediate(:), projection(:), adjoint_radial(:)
      END TYPE eri4_hermite_workspace_type

!> \brief Projection workspace and Cartesian energy integrals for a primitive quartet.
      TYPE, PUBLIC :: eri4_hermite_batch_type
         PRIVATE
         TYPE(eri4_hermite_workspace_type), ALLOCATABLE :: workspace
         REAL(dp), ALLOCATABLE :: cartesian(:)
      END TYPE eri4_hermite_batch_type

!> \brief Nonzero entries of the two-center basis transform, grouped by primitive pair.
      TYPE, PUBLIC :: eri4_pair_transform_type
         PRIVATE
         INTEGER :: kinds(2) = 0, nc = 0, ns = 0, np = 0
         INTEGER, ALLOCATABLE :: offset(:), cart(:), ao(:)
         REAL(dp), ALLOCATABLE :: coeff(:)
         ! The transform is basis dependent. Its application to the density is atom dependent.
         INTEGER(int_8) :: epoch = -1
         REAL(dp), ALLOCATABLE :: values(:, :, :, :)
      END TYPE eri4_pair_transform_type

      TYPE :: eri4_hermite_density_block
         REAL(dp), CONTIGUOUS, POINTER :: values(:, :, :, :) => NULL()
      END TYPE eri4_hermite_density_block

      TYPE, PUBLIC :: eri4_hermite_density_type
         PRIVATE
         TYPE(eri4_hermite_density_block) :: pair(4)
         INTEGER :: nweight = 0, nterms = 0, lhs(6) = 0, rhs(6) = 0
         REAL(dp) :: factor = 0.0_dp, force_remaining = 0.0_dp, virial_remaining = 0.0_dp
         REAL(dp), ALLOCATABLE :: weight(:)
      END TYPE eri4_hermite_density_type

   CONTAINS

! **************************************************************************************************
!> \brief Accumulate the retained displacement groups with the Hermite or all-s kernel.
!> \param batch reusable derivative buffers
!> \param records prepared quartet images
!> \param groups ranges and displacements of multi-image groups
!> \param ngroups number of active entries in groups
!> \param lower minimum angular momentum per center
!> \param upper maximum angular momentum per center
!> \param symmetric_strain use the all-s specialization and accumulate the lower strain triangle
!> \param cell simulation cell
!> \param use_virial whether to include cell derivatives
!> \param density primitive exchange density and screening budget
!> \param virial density-weighted cell derivative accumulated by Hermite
!> \param all_s independent all-s force and strain derivatives
!> \param density_force accumulated density-weighted forces
! **************************************************************************************************
      SUBROUTINE prepare_hermite_derivatives(batch, records, groups, ngroups, lower, upper, symmetric_strain, &
                                             cell, use_virial, density, virial, all_s, density_force)
         TYPE(eri4_hermite_batch_type), ALLOCATABLE, &
            INTENT(INOUT)                                   :: batch
         TYPE(eri_primitive_data_type), INTENT(IN)          :: records(:)
         TYPE(eri4_image_group_type), ALLOCATABLE, &
            INTENT(IN)                                      :: groups(:)
         INTEGER, INTENT(IN)                                :: ngroups, lower(4), upper(4)
         LOGICAL, INTENT(IN)                                :: symmetric_strain
         TYPE(cell_type), POINTER                           :: cell
         LOGICAL, INTENT(IN)                                :: use_virial
         TYPE(eri4_hermite_density_type), INTENT(INOUT)     :: density
         REAL(dp), INTENT(INOUT)                            :: virial(3, 3)
         REAL(dp), INTENT(OUT)                              :: all_s(15)
         REAL(dp), INTENT(INOUT)                            :: density_force(12)

         INTEGER                                            :: group, i, j
         REAL(dp)                                           :: abcd(3, 2)

         IF (symmetric_strain) THEN
            all_s = 0.0_dp
         ELSE
            IF (ALL(density%weight(:density%nweight) == 0.0_dp)) RETURN
            CALL prepare_hermite_batch_storage(batch)
            CALL prepare_hermite_workspace(batch%workspace, lower, upper, 1, use_virial, use_virial .AND. ngroups > 0)
         END IF

         i = 1
         group = 1
         DO WHILE (i <= SIZE(records))
            CALL get_hermite_image_group(records(i), groups, ngroups, i, group, j, abcd)
            IF (symmetric_strain) THEN
               CALL add_ssss_derivatives(records(i:j), abcd, use_virial, all_s)
            ELSE
               CALL add_hermite_derivatives(batch%workspace, records(i:j), abcd, cell, density, virial, density_force)
            END IF
            i = j + 1
         END DO
      END SUBROUTINE prepare_hermite_derivatives

! **************************************************************************************************
!> \brief Sum image-resolved ERIs and contract the ket into the current bra accumulator.
!> \param batch reusable integral buffers
!> \param records prepared quartet images
!> \param groups ranges and displacements of multi-image groups
!> \param ngroups number of active entries in groups
!> \param lower minimum angular momentum per center
!> \param upper maximum angular momentum per center
!> \param ket ket basis transform
!> \param pair ket primitive indices
!> \param scale Cartesian screening multiplier
!> \param eps screening threshold
!> \param estimate largest scaled Cartesian integral
!> \param intermediate partial sum over ket primitives
!> \param started whether this bra already has a contribution
! **************************************************************************************************
      SUBROUTINE prepare_hermite_eris(batch, records, groups, ngroups, lower, upper, ket, pair, scale, eps, &
                                      estimate, intermediate, started)
         TYPE(eri4_hermite_batch_type), ALLOCATABLE, &
            INTENT(INOUT)                                   :: batch
         TYPE(eri_primitive_data_type), INTENT(IN)          :: records(:)
         TYPE(eri4_image_group_type), ALLOCATABLE, &
            INTENT(IN)                                      :: groups(:)
         INTEGER, INTENT(IN)                                :: ngroups, lower(4), upper(4)

         TYPE(eri4_pair_transform_type), INTENT(IN) :: ket
         INTEGER, INTENT(IN) :: pair(2)
         REAL(dp), INTENT(IN) :: scale, eps
         REAL(dp), INTENT(INOUT) :: estimate
         REAL(dp), ALLOCATABLE, INTENT(INOUT) :: intermediate(:)
         LOGICAL, INTENT(INOUT) :: started

         INTEGER :: group, i, j, k, na, nb, p, row, col
         LOGICAL :: fused, transposed
         REAL(dp) :: abcd(3, 2), peak

         na = PRODUCT(ncoset(upper(1:2)) - ncoset(lower(1:2) - 1))
         nb = ket%nc
         CALL prepare_hermite_batch_storage(batch, na*nb)
         transposed = .FALSE.
         IF (ALL(upper == 0)) THEN
            batch%cartesian(1) = SUM(records%Fm(1))
         ELSE
            fused = use_fused_projection(lower, upper)
            IF (.NOT. fused) THEN
               CALL prepare_hermite_workspace(batch%workspace, lower, upper, 0, .FALSE., .FALSE.)
               transposed = batch%workspace%bra_first
            END IF
            i = 1
            group = 1
            DO WHILE (i <= SIZE(records))
               CALL get_hermite_image_group(records(i), groups, ngroups, i, group, j, abcd)
               IF (fused) THEN
                  CALL add_fused_eris(upper, records(i:j), abcd, batch%cartesian)
               ELSE
                  CALL add_hermite_eris(batch%workspace, records(i:j), abcd, na, nb, batch%cartesian)
               END IF
               i = j + 1
            END DO
         END IF

         ! A single maximum conservatively retains all angular blocks of this primitive quartet.
         peak = MAXVAL(ABS(batch%cartesian(:na*nb)))*scale
         estimate = MAX(estimate, peak)
         IF (peak < eps) RETURN
         IF (.NOT. started) THEN
            CALL reserve_pair_buffer(intermediate, na*ket%ns)
            intermediate(:na*ket%ns) = 0.0_dp
            started = .TRUE.
         END IF
         p = pair(1) + (pair(2) - 1)*ket%np
         DO k = ket%offset(p), ket%offset(p + 1) - 1
            col = (ket%ao(k) - 1)*na
            row = ket%cart(k)
            IF (transposed) THEN
               DO i = 1, na
                  intermediate(col + i) = intermediate(col + i) + ket%coeff(k)*batch%cartesian(row + (i - 1)*nb)
               END DO
            ELSE
               DO i = 1, na
                  intermediate(col + i) = intermediate(col + i) + ket%coeff(k)*batch%cartesian(i + (row - 1)*na)
               END DO
            END IF
         END DO
      END SUBROUTINE prepare_hermite_eris

! **************************************************************************************************
!> \brief Reserve the shared workspace and, for energy, the Cartesian ERI block.
!> \param batch reusable buffers
!> \param ncart number of Cartesian quartets
! **************************************************************************************************
      SUBROUTINE prepare_hermite_batch_storage(batch, ncart)
         TYPE(eri4_hermite_batch_type), ALLOCATABLE, &
            INTENT(INOUT)                                   :: batch
         INTEGER, INTENT(IN), OPTIONAL                      :: ncart

         IF (.NOT. ALLOCATED(batch)) ALLOCATE (batch)
         IF (.NOT. ALLOCATED(batch%workspace)) ALLOCATE (batch%workspace)
         IF (PRESENT(ncart)) THEN
            CALL reserve_pair_buffer(batch%cartesian, ncart)
            batch%cartesian(:ncart) = 0.0_dp
         END IF
      END SUBROUTINE prepare_hermite_batch_storage

! **************************************************************************************************
!> \brief Find the last image and pair displacements for an image group or singleton.
!> \param record first image of the current group
!> \param groups ranges and displacements of multi-image groups
!> \param ngroups number of active entries in groups
!> \param first index of the first image
!> \param group next multi-image group
!> \param last index of the last image
!> \param abcd shared bra and ket displacements
! **************************************************************************************************
      SUBROUTINE get_hermite_image_group(record, groups, ngroups, first, group, last, abcd)
         TYPE(eri_primitive_data_type), INTENT(IN)          :: record
         TYPE(eri4_image_group_type), ALLOCATABLE, &
            INTENT(IN)                                      :: groups(:)
         INTEGER, INTENT(IN)                                :: ngroups, first
         INTEGER, INTENT(INOUT)                             :: group
         INTEGER, INTENT(OUT)                               :: last
         REAL(dp), INTENT(OUT)                              :: abcd(3, 2)

         IF (group <= ngroups) THEN
            IF (first == groups(group)%first) THEN
               last = groups(group)%last
               abcd = groups(group)%displacements
               group = group + 1
               RETURN
            END IF
         END IF
         last = first
         abcd(:, 1) = record%centers(:, 1) - record%centers(:, 2)
         abcd(:, 2) = record%centers(:, 3) - record%centers(:, 4)
      END SUBROUTINE get_hermite_image_group

! **************************************************************************************************
!> \brief Accumulate forces on A, C, and D and the lower triangle of the all-s strain derivative.
!> \param records prepared quartets with common exponents and internal pair displacements
!> \param abcd fixed internal bra and ket displacements
!> \param virial whether to accumulate strain components
!> \param derivatives Cartesian force derivatives for A, C, D followed by the strain lower triangle
! **************************************************************************************************
      SUBROUTINE add_ssss_derivatives(records, abcd, virial, derivatives)
         TYPE(eri_primitive_data_type), INTENT(IN)          :: records(:)
         REAL(dp), INTENT(IN)                               :: abcd(3, 2)
         LOGICAL, INTENT(IN)                                :: virial
         REAL(dp), INTENT(INOUT)                            :: derivatives(15)

         INTEGER                                            :: component, i, j
         REAL(dp)                                           :: ab(3), cd(3), d1(3), f0, f1(3), frac(4), &
                                                               moment(3, 3), rel(3), rho2, x(3)

         CPASSERT(records(1)%prepared_max_order >= 1)
         x = records(1)%P - records(1)%Q
         f0 = records(1)%Fm(1)
         f1 = x*records(1)%Fm(2)
         IF (virial) THEN
            ! Only the product-center separation varies within a displacement group.
            DO j = 1, 3
               moment(j:3, j) = f1(j:3)*x(j)
            END DO
            DO i = 2, SIZE(records)
               ASSOCIATE (p => records(i))
                  x = p%P - p%Q
                  d1 = x*p%Fm(2)
                  f0 = f0 + p%Fm(1)
                  f1 = f1 + d1
                  DO j = 1, 3
                     moment(j:3, j) = moment(j:3, j) + d1(j:3)*x(j)
                  END DO
               END ASSOCIATE
            END DO
         ELSE
            DO i = 2, SIZE(records)
               ASSOCIATE (p => records(i))
                  d1 = (p%P - p%Q)*p%Fm(2)
                  f0 = f0 + p%Fm(1)
                  f1 = f1 + d1
               END ASSOCIATE
            END DO
         END IF

         ASSOCIATE (p => records(1))
            frac = p%exponents*[p%ZetaInv, p%ZetaInv, p%EtaInv, p%EtaInv]
            ab = (-2.0_dp*p%exponents(1)*frac(2))*abcd(:, 1)
            cd = (-2.0_dp*p%exponents(3)*frac(4))*abcd(:, 2)
            rho2 = -2.0_dp*p%Rho
            rel = rho2*f1
            derivatives(1:3) = derivatives(1:3) + (ab*f0 + frac(1)*rel)
            derivatives(4:6) = derivatives(4:6) + (cd*f0 - frac(3)*rel)
            derivatives(7:9) = derivatives(7:9) + (-cd*f0 - frac(4)*rel)

            IF (virial) THEN
               component = 9
               DO j = 1, 3
                  DO i = j, 3
                     component = component + 1
                     derivatives(component) = derivatives(component) + &
                                              (f0*(ab(i)*abcd(j, 1) + cd(i)*abcd(j, 2)) + rho2*moment(i, j))
                  END DO
               END DO
            END IF
         END ASSOCIATE
      END SUBROUTINE add_ssss_derivatives

! **************************************************************************************************
!> \brief Transform the symmetric strain derivative to a cell derivative.
!> \param strain lower strain triangle on input, full cell derivative on output
!> \param cell simulation cell
! **************************************************************************************************
      SUBROUTINE strain_to_cell_derivative(strain, cell)
         REAL(dp), INTENT(INOUT)                            :: strain(3, 3)
         TYPE(cell_type), INTENT(IN)                        :: cell

         strain(1, 2) = strain(2, 1)
         strain(1, 3) = strain(3, 1)
         strain(2, 3) = strain(3, 2)
         strain = MATMUL(strain, TRANSPOSE(cell%h_inv))
      END SUBROUTINE strain_to_cell_derivative

! **************************************************************************************************
!> \brief Prepare the projection buffers and Cartesian layout for the current shell ranges.
!> \param work context-owned workspace reused between primitive quartets
!> \param lower minimum angular momentum per center
!> \param upper maximum angular momentum per center
!> \param derivative_order zero for energy and one for derivatives
!> \param virial whether to compute the virial
!> \param image_moments whether any displacement group contains multiple images
! **************************************************************************************************
      SUBROUTINE prepare_hermite_workspace(work, lower, upper, derivative_order, virial, image_moments)
         TYPE(eri4_hermite_workspace_type), INTENT(INOUT)   :: work
         INTEGER, INTENT(IN)                                :: lower(4), upper(4), derivative_order
         LOGICAL, INTENT(IN)                                :: virial, image_moments

         INTEGER :: a, b, cost_a, cost_b, dims(4), ha, hb, l, na, nb, nh, nwork

         l = SUM(upper) + derivative_order
         IF (ALL(lower == work%lower) .AND. ALL(upper == work%upper) .AND. l == work%order) THEN
            IF (virial .EQV. work%virial) THEN
               ! A workspace with image moments also covers single-image groups.
               IF (work%image_moments .OR. .NOT. image_moments) RETURN
            END IF
         END IF
         work%lower = lower
         work%upper = upper
         work%virial = virial
         work%image_moments = image_moments
         work%order = l
         ! Degrees of the ordinary radial derivatives and the shifted auxiliaries.
         work%nherm = (l + 1)*(l + 2)*(l + 3)/6
         nh = l + MERGE(1, 0, image_moments)
         work%nshift = (nh + 1)*(nh + 2)*(nh + 3)/6

         ! The fused reverse graph reads the radial auxiliaries directly.
         IF (derivative_order > 0 .AND. use_fused_projection(lower, upper)) RETURN

         a = SUM(upper(1:2))
         b = SUM(upper(3:4))
         ha = (a + 1)*(a + 2)*(a + 3)/6
         hb = (b + 1)*(b + 2)*(b + 3)/6
         dims = ncoset(upper) - ncoset(lower - 1)
         na = PRODUCT(dims(1:2))
         nb = PRODUCT(dims(3:4))
         CALL hermite_projection_work(lower(1:2), upper(1:2), cost_a)
         CALL hermite_projection_work(lower(3:4), upper(3:4), cost_b)
         CPASSERT(MIN(cost_a, cost_b) >= 0)
         work%bra_first = hb*cost_a + na*cost_b < ha*cost_b + nb*cost_a
         nwork = MERGE(hb*na, ha*nb, work%bra_first)
         IF (derivative_order > 0) THEN
            CALL reserve_pair_buffer(work%projection, nwork)
            CALL reserve_pair_buffer(work%adjoint_radial, ha*hb)
         END IF

         ! Use packed rectangles so switching bra and ket never grows both dimensions.
         CALL reserve_pair_buffer(work%auxiliary, ha*hb)
         CALL reserve_pair_buffer(work%intermediate, nwork)
      END SUBROUTINE prepare_hermite_workspace

! **************************************************************************************************
!> \brief Grow a packed Hermite scratch buffer without retaining old values.
!> \param buffer reusable storage
!> \param n number of elements needed for the current projection
! **************************************************************************************************
      SUBROUTINE reserve_pair_buffer(buffer, n)
         REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: buffer(:)
         INTEGER, INTENT(IN)                                :: n

         IF (ALLOCATED(buffer)) THEN
            IF (SIZE(buffer) >= n) RETURN
            DEALLOCATE (buffer)
         END IF
         ALLOCATE (buffer(n))
      END SUBROUTINE reserve_pair_buffer

! **************************************************************************************************
!> \brief Form the radial auxiliaries from the retained fundamentals of one displacement group.
!> \param work radial order and required moment ranges
!> \param records prepared images of the group
!> \param radial image-summed radial moments
!> \param auxiliaries ordinary Hermite auxiliaries
! **************************************************************************************************
      SUBROUTINE sum_hermite_radial_auxiliaries(work, records, radial, auxiliaries)
         TYPE(eri4_hermite_workspace_type), INTENT(IN)      :: work
         TYPE(eri_primitive_data_type), INTENT(IN)          :: records(:)
         REAL(dp), INTENT(OUT)                              :: radial(max_radial_moments), &
                                                               auxiliaries(max_hermites)

         INTEGER                                            :: first, i, j, last, m, offset, t
         REAL(dp)                                           :: delta(3), f, mono(max_monomials), &
                                                               rho_power(0:max_order)

         radial(:radial_base(work%order + 1)) = 0.0_dp
         rho_power(0) = 1.0_dp
         DO m = 1, work%order
            rho_power(m) = (-2.0_dp*records(1)%Rho)*rho_power(m - 1)
         END DO
         DO i = 1, SIZE(records)
            delta = records(i)%P - records(i)%Q
            mono(1) = 1.0_dp
            DO j = 2, work%nshift
               mono(j) = delta(monomial_axis(j))*mono(monomial_parent(j))
            END DO
            DO m = 0, work%order
               f = rho_power(m)*records(i)%Fm(m + 1)
               ! Only degrees max(0, 2*m-order) through m are needed for ordinary
               ! traces. Image moments also use degree m+1.
               first = degree_end(MAX(0, 2*m - work%order) - 1) + 1
               last = degree_end(m + MERGE(1, 0, work%image_moments))
               offset = radial_base(m)
               DO j = first, last
                  radial(offset + j) = radial(offset + j) + f*mono(j)
               END DO
            END DO
         END DO

         DO j = 1, work%nherm
            auxiliaries(j) = 0.0_dp
            DO t = term_offset(j), term_offset(j + 1) - 1
               auxiliaries(j) = auxiliaries(j) + term_factor(t)*radial(term_index(t))
            END DO
         END DO

      END SUBROUTINE sum_hermite_radial_auxiliaries

! **************************************************************************************************
!> \brief Contract a displacement group's radial auxiliaries with its Gaussian pair expansions.
!> \param work angular ranges and reusable pair matrices
!> \param records prepared images of the group
!> \param abcd signed displacements within the two Gaussian pairs
!> \param na number of bra Cartesian pairs
!> \param nb number of ket Cartesian pairs
!> \param integrals accumulated Cartesian integral block in flattened bra-ket order
! **************************************************************************************************
      SUBROUTINE add_hermite_eris(work, records, abcd, na, nb, integrals)
         TYPE(eri4_hermite_workspace_type), INTENT(INOUT)   :: work
         TYPE(eri_primitive_data_type), INTENT(IN)          :: records(:)
         REAL(dp), INTENT(IN)                               :: abcd(3, 2)
         INTEGER, INTENT(IN)                                :: na, nb
         REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: integrals(:)

         INTEGER                                            :: a, b, ha, hb, i, j
         REAL(dp)                                           :: auxiliaries(max_hermites), &
                                                               radial(max_radial_moments)

         IF (work%order >= 1 .AND. work%order <= low_order_limit) THEN
            CALL sum_low_order_radial(work%order, records, auxiliaries)
         ELSE
            CALL sum_hermite_radial_auxiliaries(work, records, radial, auxiliaries)
         END IF
         a = SUM(work%upper(1:2))
         b = SUM(work%upper(3:4))
         ha = (a + 1)*(a + 2)*(a + 3)/6
         hb = (b + 1)*(b + 2)*(b + 3)/6
         IF (work%bra_first) THEN
            DO i = 1, ha
               DO j = 1, hb
                  work%auxiliary(j + (i - 1)*hb) = ket_sign(j)*auxiliaries(pair_index(i, j))
               END DO
            END DO
            CALL project_hermite_first(work%lower(1:2), work%upper(1:2), records(1)%exponents(1:2), abcd(:, 1), &
                                       hb, hb, hb, work%auxiliary, work%intermediate)
            CALL project_hermite_second(work%lower(3:4), work%upper(3:4), records(1)%exponents(3:4), abcd(:, 2), &
                                        na, hb, nb, work%intermediate, integrals)
         ELSE
            DO j = 1, hb
               DO i = 1, ha
                  work%auxiliary(i + (j - 1)*ha) = ket_sign(j)*auxiliaries(pair_index(i, j))
               END DO
            END DO
            CALL project_hermite_first(work%lower(3:4), work%upper(3:4), records(1)%exponents(3:4), abcd(:, 2), &
                                       ha, ha, ha, work%auxiliary, work%intermediate)
            CALL project_hermite_second(work%lower(1:2), work%upper(1:2), records(1)%exponents(1:2), abcd(:, 1), &
                                        nb, ha, na, work%intermediate, integrals)
         END IF
      END SUBROUTINE add_hermite_eris

      #:include "four_center_hermite_plans.fypp"
      #:include "four_center_hermite_fused.fypp"

! **************************************************************************************************
!> \brief Count operations to choose the order of the two Hermite pair projections.
!> \param lower minimum angular momentum at each center
!> \param upper maximum angular momentum at each center
!> \param cost operations per input vector, or -1 for an unsupported range
! **************************************************************************************************
      PURE SUBROUTINE hermite_projection_work(lower, upper, cost)
         INTEGER, INTENT(IN)                                :: lower(2), upper(2)
         INTEGER, INTENT(OUT)                               :: cost

         SELECT CASE (lower(1) + ${shape_base}$*upper(1) + ${shape_base**2}$*lower(2) + ${shape_base**3}$*upper(2))
            #:for shape in projection_pair_ranges
               CASE (${shape_index(shape)}$)
               cost = ${projection_plans[shape][0]}$
            #:endfor
         CASE DEFAULT
            cost = -1
         END SELECT
      END SUBROUTINE hermite_projection_work

      #:for stage in ('first','second')
! **************************************************************************************************
!> \brief Apply the sparse ${stage}$ Hermite expansion for an energy shell pair.
!> \param lower minimum angular momentum on each center
!> \param upper maximum angular momentum on each center
!> \param exponents Gaussian exponents on the two centers
!> \param displacement signed separation of the two centers
!> \param nvec number of vectors to transform
!> \param ld_in leading dimension of the input matrix
!> \param ld_out leading dimension of the output matrix
!> \param input matrix to project
!> \param output projected matrix
! **************************************************************************************************
         SUBROUTINE project_hermite_${stage}$ (lower, upper, exponents, displacement, nvec, ld_in, ld_out, input, output)
            INTEGER, INTENT(IN)                                :: lower(2), upper(2), nvec, ld_in, &
                                                                  ld_out
            REAL(dp), INTENT(IN)                               :: exponents(2), displacement(3), &
                                                                  input(ld_in, *)
            #:if stage == 'first'
               REAL(dp), INTENT(OUT)                              :: output(ld_out, *)
            #:else
               REAL(dp), INTENT(INOUT)                            :: output(ld_out, *)
            #:endif

            SELECT CASE (lower(1) + ${shape_base}$*upper(1) + ${shape_base**2}$*lower(2) + ${shape_base**3}$*upper(2))
               #:for shape in projection_pair_ranges
                  CASE (${shape_index(shape)}$)
                  CALL project_${stage}$_${shape_name(shape)}$ (exponents, displacement, nvec, ld_in, ld_out, input, output)
               #:endfor
            CASE DEFAULT
               CPABORT("Unsupported angular range for Hermite energy")
            END SELECT
         END SUBROUTINE project_hermite_${stage}$
      #:endfor

      #:for orient in ('first','second')
         ! **************************************************************************************************
         !> \brief Apply the transpose of a pair projection and contract its relative-coordinate derivatives.
         !> \param lower minimum angular momentum at each center
         !> \param upper maximum angular momentum at each center
         !> \param exponents Gaussian exponents on the two centers
         !> \param displacement signed separation of the two centers
         !> \param nvec number of vectors to transform
         !> \param ld_in leading dimension of the input
         !> \param ld_out leading dimension of the adjoint
         !> \param lane_stride spacing between seed vectors
         !> \param column_stride spacing between Cartesian columns of the seed
         !> \param input ordinary Hermite vectors
         !> \param seed Cartesian adjoints
         !> \param adjoint Hermite adjoints
         !> \param gradient density-contracted derivatives at fixed product center
         ! **************************************************************************************************
         SUBROUTINE reverse_hermite_${orient}$ (lower, upper, exponents, displacement, nvec, ld_in, ld_out, &
                                                lane_stride, column_stride, input, seed, adjoint, gradient)
            INTEGER, INTENT(IN)                                :: lower(2), upper(2), nvec, ld_in, ld_out, &
                                                                  lane_stride, column_stride
            REAL(dp), INTENT(IN)                               :: exponents(2), displacement(3), &
                                                                  input(ld_in, *), seed(*)
            REAL(dp), INTENT(OUT)                              :: adjoint(ld_out, *), gradient(3)

            SELECT CASE (lower(1) + ${shape_base}$*upper(1) + ${shape_base**2}$*lower(2) + ${shape_base**3}$*upper(2))
               #:for shape in projection_pair_ranges
                  CASE (${shape_index(shape)}$)
                  CALL reverse_${orient}$_${shape_name(shape)}$ (exponents, displacement, nvec, ld_in, ld_out, &
                                                                 lane_stride, column_stride, input, seed, adjoint, gradient)
               #:endfor
            CASE DEFAULT
               CPABORT("Unsupported angular range for Hermite reverse projection")
            END SELECT
         END SUBROUTINE reverse_hermite_${orient}$
      #:endfor

! **************************************************************************************************
!> \brief Accumulate density-contracted derivatives of one displacement group.
!> \param work prepared reusable workspace
!> \param records prepared quartets with common exponents and pair displacements
!> \param abcd fixed pair displacements
!> \param cell cell for fractional-coordinate virial weighting
!> \param density primitive exchange density and screening budget
!> \param virial accumulated density-weighted cell derivative
!> \param density_force accumulated density-weighted forces
! **************************************************************************************************
      SUBROUTINE add_hermite_derivatives(work, records, abcd, cell, density, virial, density_force)
         TYPE(eri4_hermite_workspace_type), INTENT(INOUT)   :: work
         TYPE(eri_primitive_data_type), INTENT(IN)          :: records(:)
         REAL(dp), INTENT(IN)                               :: abcd(3, 2)
         TYPE(cell_type), POINTER                           :: cell
         TYPE(eri4_hermite_density_type), INTENT(INOUT)     :: density
         REAL(dp), INTENT(INOUT)                            :: virial(3, 3)
         REAL(dp), INTENT(INOUT)                            :: density_force(12)

         INTEGER :: a, b, dims(4), ha, hb, j, k, na, nb, p, t
         LOGICAL :: singleton
         REAL(dp) :: bound, c_minus_b(3), delta(3), force(3, 3), image_virial(3, 3), ket_force(3), &
                     moments(3, max_hermites), projected(max_hermites), radial(max_radial_moments), &
                     reference(3), relative(3, 2), shifted(max_monomials), zero(max_hermites)

         singleton = SIZE(records) == 1

         ! Only a multi-image virial needs the unreconstructed polynomial moments.
         IF (work%order <= low_order_limit .AND. (singleton .OR. .NOT. work%virial)) THEN
            CALL sum_low_order_radial(work%order, records, zero)
         ELSE
            CALL sum_hermite_radial_auxiliaries(work, records, radial, zero)
         END IF
         IF (work%virial .AND. .NOT. singleton) THEN
            DO j = 2, work%nshift
               shifted(j) = 0.0_dp
               DO t = term_offset(j), term_offset(j + 1) - 1
                  shifted(j) = shifted(j) + term_factor(t)*radial(moment_index(t))
               END DO
            END DO
            ! Weight the ket translation by C-B for every image, including the reference image.
            reference = (records(1)%P - records(1)%Q) + (records(1)%centers(:, 3) - records(1)%centers(:, 2))
            DO j = 1, work%nherm
               ! Multiplying a Hermite derivative by P-Q raises its auxiliary order
               ! and subtracts the derivative of the coordinate factor.
               delta = reference*zero(j) + &
                       hermite_power(:, j)*zero(lower_index(:, j)) - shifted(upper_index(:, j))
               CALL real_to_scaled(moments(:, j), delta, cell)
            END DO
         END IF

         a = SUM(work%upper(1:2))
         b = SUM(work%upper(3:4))
         ha = (a + 1)*(a + 2)*(a + 3)/6
         hb = (b + 1)*(b + 2)*(b + 3)/6
         dims = ncoset(work%upper) - ncoset(work%lower - 1)
         na = dims(1)*dims(2)
         nb = dims(3)*dims(4)

         CALL contract_hermite_forces(work, density%weight, ha, hb, na, nb, records(1), abcd, zero, projected, force)
         ! Bound all four centers, including B reconstructed by translation invariance.
         bound = MAX(MAXVAL(ABS(force)), MAXVAL(ABS(SUM(force, DIM=2))))*(1.0_dp + 1.0E-12_dp)
         IF (bound <= density%force_remaining) THEN
            density%force_remaining = density%force_remaining - bound
         ELSE
            density_force(1:3) = density_force(1:3) + force(:, 1)
            density_force(7:9) = density_force(7:9) + force(:, 2)
            density_force(10:12) = density_force(10:12) + force(:, 3)
         END IF
         IF (.NOT. work%virial) RETURN
         CALL real_to_scaled(relative(:, 1), abcd(:, 1), cell)
         CALL real_to_scaled(relative(:, 2), -abcd(:, 2), cell)
         IF (singleton) THEN
            ket_force = force(:, 2) + force(:, 3)
            CALL real_to_scaled(c_minus_b, records(1)%centers(:, 3) - records(1)%centers(:, 2), cell)
         END IF
         DO k = 1, 3
            image_virial(k, :) = force(k, 1)*relative(:, 1) + force(k, 3)*relative(:, 2)
            IF (singleton) image_virial(k, :) = image_virial(k, :) + ket_force(k)*c_minus_b
         END DO

         IF (.NOT. singleton) THEN
            ! Both ket centers translate together, so the ket derivative is an index shift.
            p = work%order*(work%order + 1)*(work%order + 2)/6
            DO k = 1, 3
               DO j = 1, p
                  image_virial(k, :) = image_virial(k, :) + projected(j)*moments(:, upper_index(k, j))
               END DO
            END DO
         END IF
         bound = MAXVAL(ABS(image_virial))*(1.0_dp + 1.0E-12_dp)
         IF (bound <= density%virial_remaining) THEN
            density%virial_remaining = density%virial_remaining - bound
            RETURN
         END IF
         virial = virial + image_virial
      END SUBROUTINE add_hermite_derivatives

! **************************************************************************************************
!> \brief Contract internal relative-coordinate derivatives and the pair translation.
!> \param work pair expansions and image-summed radial auxiliary matrix
!> \param weight Cartesian exchange density for this primitive quartet
!> \param ha ordinary bra Hermite dimension
!> \param hb ordinary ket Hermite dimension
!> \param na Cartesian bra pair dimension
!> \param nb Cartesian ket pair dimension
!> \param record first member of the displacement group
!> \param displacement internal pair displacements
!> \param zero radial auxiliaries including one derivative order
!> \param projected negative signed contraction grouped by the total Hermite index
!> \param force density-weighted derivatives on centers A, C and D
! **************************************************************************************************
      SUBROUTINE contract_hermite_forces(work, weight, ha, hb, na, nb, record, displacement, zero, projected, force)
         TYPE(eri4_hermite_workspace_type), INTENT(INOUT)   :: work
         REAL(dp), INTENT(IN)                               :: weight(*)
         INTEGER, INTENT(IN)                                :: ha, hb, na, nb
         TYPE(eri_primitive_data_type), INTENT(IN)          :: record
         REAL(dp), INTENT(IN)                               :: displacement(3, 2), zero(max_hermites)
         REAL(dp), INTENT(OUT)                              :: projected(max_hermites), force(3, 3)

         INTEGER                                            :: k, p
         REAL(dp)                                           :: energy, exponent_fraction(4), &
                                                               internal(3, 2), translation(3)

         exponent_fraction = record%exponents*[record%ZetaInv, record%ZetaInv, record%EtaInv, record%EtaInv]
         IF (use_fused_projection(work%lower, work%upper)) THEN
            CALL reverse_fused_projection(work%upper, record, displacement, exponent_fraction, weight, zero, projected, internal)
         ELSE
            CALL contract_reverse_projection(work, weight, ha, hb, na, nb, record%exponents, displacement, zero, &
                                             projected, internal)
         END IF
         ! Stress and product-center translation use the same radial adjoints.
         p = work%order*(work%order + 1)*(work%order + 2)/6
         energy = -DOT_PRODUCT(projected(:p), zero(:p))
         DO k = 1, 3
            translation(k) = -DOT_PRODUCT(projected(:p), zero(upper_index(k, :p)))
         END DO

         ! The angular derivatives hold P and Q fixed. Add Gaussian attenuation and translate each pair.
         internal(:, 1) = internal(:, 1) - (2.0_dp*record%exponents(1)*exponent_fraction(2)*energy)*displacement(:, 1)
         internal(:, 2) = internal(:, 2) - (2.0_dp*record%exponents(3)*exponent_fraction(4)*energy)*displacement(:, 2)
         force(:, 1) = internal(:, 1) + exponent_fraction(1)*translation
         force(:, 2) = internal(:, 2) - exponent_fraction(3)*translation
         force(:, 3) = -internal(:, 2) - exponent_fraction(4)*translation
      END SUBROUTINE contract_hermite_forces

! **************************************************************************************************
!> \brief Reverse a density-weighted pair projection and collect the total Hermite adjoints.
!> \param work projection and radial work buffers
!> \param weight Cartesian exchange weights
!> \param ha bra Hermite dimension
!> \param hb ket Hermite dimension
!> \param na Cartesian bra dimension
!> \param nb Cartesian ket dimension
!> \param exponents primitive exponents in center order
!> \param displacement bra and ket center differences
!> \param zero ordinary radial auxiliaries
!> \param projected negative signed radial adjoints grouped by total Hermite index
!> \param internal relative-coordinate derivatives at fixed product centers
! **************************************************************************************************
      SUBROUTINE contract_reverse_projection(work, weight, ha, hb, na, nb, exponents, displacement, zero, projected, internal)
         TYPE(eri4_hermite_workspace_type), INTENT(INOUT)   :: work
         REAL(dp), INTENT(IN)                               :: weight(*)
         INTEGER, INTENT(IN)                                :: ha, hb, na, nb
         REAL(dp), INTENT(IN)                               :: exponents(4), displacement(3, 2), &
                                                               zero(max_hermites)
         REAL(dp), INTENT(OUT)                              :: projected(max_hermites), internal(3, 2)

         INTEGER                                            :: i, j, p, t

         p = work%order*(work%order + 1)*(work%order + 2)/6
         projected(:p) = 0.0_dp
         IF (work%bra_first) THEN
            DO i = 1, ha
               DO j = 1, hb
                  work%auxiliary(j + (i - 1)*hb) = ket_sign(j)*zero(pair_index(i, j))
               END DO
            END DO
            CALL project_hermite_first(work%lower(1:2), work%upper(1:2), exponents(1:2), displacement(:, 1), &
                                       hb, hb, hb, work%auxiliary, work%intermediate)
            CALL reverse_hermite_second(work%lower(3:4), work%upper(3:4), exponents(3:4), displacement(:, 2), &
                                        na, hb, hb, 1, na, work%intermediate, weight, work%projection, internal(:, 2))
            CALL reverse_hermite_first(work%lower(1:2), work%upper(1:2), exponents(1:2), displacement(:, 1), &
                                       hb, hb, hb, 1, hb, work%auxiliary, work%projection, work%adjoint_radial, internal(:, 1))
            DO j = 1, hb
               DO i = 1, ha
                  t = pair_index(i, j)
                  projected(t) = projected(t) - ket_sign(j)*work%adjoint_radial(j + (i - 1)*hb)
               END DO
            END DO
         ELSE
            DO j = 1, hb
               DO i = 1, ha
                  work%auxiliary(i + (j - 1)*ha) = ket_sign(j)*zero(pair_index(i, j))
               END DO
            END DO
            CALL project_hermite_first(work%lower(3:4), work%upper(3:4), exponents(3:4), displacement(:, 2), &
                                       ha, ha, ha, work%auxiliary, work%intermediate)
            CALL reverse_hermite_second(work%lower(1:2), work%upper(1:2), exponents(1:2), displacement(:, 1), &
                                        nb, ha, ha, na, 1, work%intermediate, weight, work%projection, internal(:, 1))
            CALL reverse_hermite_first(work%lower(3:4), work%upper(3:4), exponents(3:4), displacement(:, 2), &
                                       ha, ha, ha, 1, ha, work%auxiliary, work%projection, work%adjoint_radial, internal(:, 2))
            DO j = 1, hb
               DO i = 1, ha
                  t = pair_index(i, j)
                  projected(t) = projected(t) - ket_sign(j)*work%adjoint_radial(i + (j - 1)*ha)
               END DO
            END DO
         END IF
      END SUBROUTINE contract_reverse_projection

! **************************************************************************************************
!> \brief Apply the bra transform once after summing over all ket primitives.
!> \param bra bra basis transform
!> \param pair bra primitive indices
!> \param nket number of ket AO pairs
!> \param intermediate contracted ket for this bra
!> \param integrals AO integrals in original center order
! **************************************************************************************************
      SUBROUTINE contract_hermite_bra(bra, pair, nket, intermediate, integrals)
         TYPE(eri4_pair_transform_type), INTENT(IN) :: bra
         INTEGER, INTENT(IN) :: pair(2), nket
         REAL(dp), INTENT(IN) :: intermediate(bra%nc, nket)
         REAL(dp), INTENT(INOUT) :: integrals(bra%ns, nket)

         INTEGER :: j, k, p

         p = pair(1) + (pair(2) - 1)*bra%np
         DO j = 1, nket
            DO k = bra%offset(p), bra%offset(p + 1) - 1
               integrals(bra%ao(k), j) = integrals(bra%ao(k), j) + bra%coeff(k)*intermediate(bra%cart(k), j)
            END DO
         END DO
      END SUBROUTINE contract_hermite_bra

! **************************************************************************************************
!> \brief Pack nonzero products of two basis transforms, with the first center varying fastest.
!> \param map transform for this ordered pair of set indices
!> \param kinds atom kinds identifying the basis in the current HFX calculation
!> \param lower minimum angular momenta
!> \param upper maximum angular momenta
!> \param np primitive counts
!> \param ns AO counts
!> \param ca first basis
!> \param cb second basis
! **************************************************************************************************
      SUBROUTINE prepare_pair_transform(map, kinds, lower, upper, np, ns, ca, cb)
         TYPE(eri4_pair_transform_type), INTENT(INOUT) :: map
         INTEGER, INTENT(IN) :: kinds(2), lower(2), upper(2), np(2), ns(2)
         TYPE(eri4_contraction_type), INTENT(IN) :: ca(0:), cb(0:)

         INTEGER :: a, b, i, j, k, n, nc(2), p, q
         REAL(dp), ALLOCATABLE :: u(:, :, :), v(:, :, :)

         IF (ALL(map%kinds == kinds)) RETURN
         IF (ALLOCATED(map%offset)) DEALLOCATE (map%offset, map%cart, map%ao, map%coeff)
         IF (ALLOCATED(map%values)) DEALLOCATE (map%values)
         map%kinds = kinds
         nc = ncoset(upper) - ncoset(lower - 1)
         map%nc = PRODUCT(nc)
         map%ns = PRODUCT(ns)
         map%np = np(1)
         ALLOCATE (u(nc(1), np(1), ns(1)), v(nc(2), np(2), ns(2)))
         CALL pack_hermite_basis(lower(1), upper(1), np(1), ca, u)
         CALL pack_hermite_basis(lower(2), upper(2), np(2), cb, v)
         n = COUNT(u /= 0.0_dp)*COUNT(v /= 0.0_dp)
         ALLOCATE (map%offset(PRODUCT(np) + 1), map%cart(n), map%ao(n), map%coeff(n))
         k = 0
         DO q = 1, np(2)
            DO p = 1, np(1)
               map%offset(p + (q - 1)*np(1)) = k + 1
               DO j = 1, ns(2)
                  DO b = 1, nc(2)
                     IF (v(b, q, j) == 0.0_dp) CYCLE
                     DO i = 1, ns(1)
                        DO a = 1, nc(1)
                           IF (u(a, p, i) == 0.0_dp) CYCLE
                           k = k + 1
                           map%cart(k) = a + (b - 1)*nc(1)
                           map%ao(k) = i + (j - 1)*ns(1)
                           map%coeff(k) = u(a, p, i)*v(b, q, j)
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO
         map%offset(PRODUCT(np) + 1) = k + 1
      END SUBROUTINE prepare_pair_transform

! **************************************************************************************************
!> \brief Assemble the angular and radial coefficients in Cartesian, primitive, AO order.
!> \param lower minimum angular momentum
!> \param upper maximum angular momentum
!> \param np primitive count
!> \param contraction angular transforms and radial weights
!> \param basis combined coefficients
! **************************************************************************************************
      SUBROUTINE pack_hermite_basis(lower, upper, np, contraction, basis)
         INTEGER, INTENT(IN) :: lower, upper, np
         TYPE(eri4_contraction_type), INTENT(IN) :: contraction(0:)
         REAL(dp), INTENT(OUT) :: basis(:, :, :)

         INTEGER :: cfirst, l, nc, ns, p, q, sfirst

         basis = 0.0_dp
         sfirst = 1
         DO l = lower, upper
            nc = nco(l)
            ns = nso(l)
            cfirst = ncoset(l - 1) - ncoset(lower - 1) + 1
            ASSOCIATE (shell => contraction(l))
               DO q = 1, SIZE(shell%weights, 1)
                  DO p = 1, np
                     basis(cfirst:cfirst + nc - 1, p, sfirst:sfirst + ns - 1) = shell%weights(q, p)*shell%angular
                  END DO
                  sfirst = sfirst + ns
               END DO
            END ASSOCIATE
         END DO
      END SUBROUTINE pack_hermite_basis

! **************************************************************************************************
!> \brief Apply the transpose of the pair transform once per atomic quartet and spin channel.
!> \param density primitive density views and exchange terms for this shell quartet
!> \param ao AO blocks in BD, BC, AD and AC order
!> \param factor exchange and symmetry factor
!> \param lower minimum angular momenta
!> \param upper maximum angular momenta
!> \param np primitive counts
!> \param ns AO counts
!> \param ca first basis
!> \param cb second basis
!> \param cc third basis
!> \param cd fourth basis
!> \param maps thread-local ordered pair transforms
!> \param epoch current atomic quartet
!> \param kinds atom kinds
!> \param sets shell sets
! **************************************************************************************************
      SUBROUTINE prepare_hermite_density(density, ao, factor, lower, upper, np, ns, ca, cb, cc, cd, maps, epoch, kinds, sets)
         TYPE(eri4_hermite_density_type), INTENT(INOUT) :: density
         TYPE(eri4_density_type), INTENT(IN) :: ao
         REAL(dp), INTENT(IN) :: factor
         INTEGER, INTENT(IN) :: lower(4), upper(4), np(4), ns(4), kinds(4), sets(4)
         TYPE(eri4_contraction_type), INTENT(IN) :: ca(0:), cb(0:), cc(0:), cd(0:)
         TYPE(eri4_pair_transform_type), INTENT(INOUT), TARGET :: maps(:, :, :)
         INTEGER(int_8), INTENT(IN) :: epoch

         INTEGER :: ndens, spin, t

         ndens = SIZE(ao%blocks, 3)
         density%nterms = 0
         density%factor = factor
         DO spin = 1, ao%nspins
            t = density%nterms
            IF (.NOT. ao%response_only .OR. ndens == ao%nspins) THEN
               t = t + 1
               density%lhs(t) = spin
               density%rhs(t) = spin
            END IF
            IF (ndens > ao%nspins) THEN
               density%lhs(t + 1:t + 2) = [spin, spin + ao%nspins]
               density%rhs(t + 1:t + 2) = [spin + ao%nspins, spin]
               t = t + 2
            END IF
            density%nterms = t
         END DO
         CALL transform_block(1, [2, 4], cb, cd)
         CALL transform_block(2, [2, 3], cb, cc)
         CALL transform_block(3, [1, 4], ca, cd)
         CALL transform_block(4, [1, 3], ca, cc)
         density%nweight = PRODUCT(ncoset(upper) - ncoset(lower - 1))
         CALL reserve_pair_buffer(density%weight, density%nweight)

      CONTAINS

! **************************************************************************************************
!> \brief Form a primitive density block on first use and reuse it for other partner sets.
!> \param block density block number
!> \param ab center indices
!> \param left first contraction
!> \param right second contraction
! **************************************************************************************************
         SUBROUTINE transform_block(block, ab, left, right)
            INTEGER, INTENT(IN) :: block, ab(2)
            TYPE(eri4_contraction_type), INTENT(IN) :: left(0:), right(0:)

            INTEGER :: c, i, j, k, p, q, channel

            i = ab(1)
            j = ab(2)
            ASSOCIATE (map => maps(sets(i), sets(j), block))
               IF (map%epoch /= epoch) THEN
                  CALL prepare_pair_transform(map, kinds(ab), lower(ab), upper(ab), np(ab), ns(ab), left, right)
                  IF (.NOT. ALLOCATED(map%values)) ALLOCATE (map%values(map%nc, np(i), np(j), ndens))
                  map%values = 0.0_dp
                  DO channel = 1, ndens
                     DO q = 1, np(j)
                        DO p = 1, np(i)
                           c = p + (q - 1)*np(i)
                           DO k = map%offset(c), map%offset(c + 1) - 1
                              map%values(map%cart(k), p, q, channel) = map%values(map%cart(k), p, q, channel) + &
                                                                       map%coeff(k)*ao%blocks(map%ao(k), block, channel)
                           END DO
                        END DO
                     END DO
                  END DO
                  map%epoch = epoch
               END IF
            END ASSOCIATE
            density%pair(block)%values => maps(sets(i), sets(j), block)%values
         END SUBROUTINE transform_block
      END SUBROUTINE prepare_hermite_density

! **************************************************************************************************
!> \brief Form exchange weights from contiguous Cartesian density blocks.
!> \param density transformed density and primitive weights
!> \param primitive primitive quartet indices
!> \param ncart Cartesian dimensions
!> \param force_budget absolute force error budget
!> \param virial_budget absolute cell derivative error budget
!> \param scalar first weight used by the all-s kernel
! **************************************************************************************************
      SUBROUTINE select_hermite_density(density, primitive, ncart, force_budget, virial_budget, scalar)
         TYPE(eri4_hermite_density_type), INTENT(INOUT) :: density
         INTEGER, INTENT(IN) :: primitive(4), ncart(4)
         REAL(dp), INTENT(IN) :: force_budget, virial_budget
         REAL(dp), INTENT(OUT) :: scalar

         INTEGER :: i, j, k, l, r, s, t

         density%force_remaining = force_budget
         density%virial_remaining = virial_budget
         i = primitive(1)
         j = primitive(2)
         k = primitive(3)
         l = primitive(4)
         DO t = 1, density%nterms
            r = density%lhs(t)
            s = density%rhs(t)
            CALL exchange_weights(ncart(1), ncart(2), ncart(3), ncart(4), density%pair(1)%values(:, j, l, s), &
                                  density%pair(2)%values(:, j, k, s), density%pair(3)%values(:, i, l, r), &
                                  density%pair(4)%values(:, i, k, r), density%factor, t > 1, density%weight)
         END DO
         scalar = density%weight(1)
      END SUBROUTINE select_hermite_density

! **************************************************************************************************
!> \brief Contract one spin or response term in Cartesian order.
!> \param na Cartesian functions on A
!> \param nb Cartesian functions on B
!> \param nc Cartesian functions on C
!> \param nd Cartesian functions on D
!> \param bd BD density
!> \param bc BC density
!> \param ad AD density
!> \param ac AC density
!> \param factor exchange and symmetry factor
!> \param add accumulate a subsequent term
!> \param weight primitive quartet weights
! **************************************************************************************************
      SUBROUTINE exchange_weights(na, nb, nc, nd, bd, bc, ad, ac, factor, add, weight)
         INTEGER, INTENT(IN) :: na, nb, nc, nd
         REAL(dp), INTENT(IN) :: bd(nb, nd), bc(nb, nc), ad(na, nd), ac(na, nc), factor
         LOGICAL, INTENT(IN) :: add
         REAL(dp), INTENT(INOUT) :: weight(na, nb, nc, nd)

         INTEGER :: b, c, d

         DO d = 1, nd
            DO c = 1, nc
               DO b = 1, nb
                  IF (add) THEN
                     weight(:, b, c, d) = weight(:, b, c, d) + factor*(bd(b, d)*ac(:, c) + bc(b, c)*ad(:, d))
                  ELSE
                     weight(:, b, c, d) = factor*(bd(b, d)*ac(:, c) + bc(b, c)*ad(:, d))
                  END IF
               END DO
            END DO
         END DO
      END SUBROUTINE exchange_weights

   END MODULE four_center_integral_derivatives
