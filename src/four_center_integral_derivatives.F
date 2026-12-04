!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Integrals and derivatives from image sums of prepared radial fundamentals.
! **************************************************************************************************
MODULE four_center_integral_derivatives
   USE cell_types,                      ONLY: cell_type,&
                                              real_to_scaled
   USE four_center_integral_types,      ONLY: eri4_contraction_type,&
                                              eri4_density_type,&
                                              eri4_image_group_type
   USE kinds,                           ONLY: dp
   USE libint_wrapper,                  ONLY: eri_primitive_data_type
   USE orbital_pointers,                ONLY: indco,&
                                              nco,&
                                              ncoset,&
                                              nso
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: prepare_hermite_derivatives, extract_hermite_derivatives, strain_to_cell_derivative, &
             prepare_hermite_density, select_hermite_density, ssss_density_weight, &
             prepare_hermite_eris, extract_hermite_eris, hermite_projection_work

   #:set hermite_max_am = 3
   INTEGER, PARAMETER, PUBLIC :: hermite_max_am = ${hermite_max_am}$
   ! A first center derivative raises the total order by one, and a coordinate moment raises it again.
   INTEGER, PARAMETER :: max_order = 4*hermite_max_am + 1
   INTEGER, PARAMETER :: max_hermites = (max_order + 1)*(max_order + 2)*(max_order + 3)/6
   INTEGER, PARAMETER :: max_monomials = (max_order + 2)*(max_order + 3)*(max_order + 4)/6
   INTEGER, PARAMETER :: max_radial_moments = (max_order + 1)*max_monomials

!> \brief Reusable polynomial, basis transform and gather data for one angular range.
   TYPE :: eri4_hermite_workspace_type
      PRIVATE
      INTEGER :: lower(4) = -1, upper(4) = -1, order = 0, nherm = 0, nshift = 0, nradial = 0
      LOGICAL :: bra_first = .FALSE.
      LOGICAL :: virial = .FALSE., image_moments = .FALSE., direct_force = .FALSE.
      INTEGER :: powers(3, max_monomials) = 0
      INTEGER :: parent(max_monomials) = 0, axis(max_monomials) = 0
      INTEGER :: monomial_start(0:max_order) = 0, radial_offset(0:max_order + 1) = 0
      INTEGER :: term_offset(max_hermites + max_monomials + 1) = 0
      INTEGER, ALLOCATABLE :: term_index(:)
      REAL(dp), ALLOCATABLE :: term_factor(:)
      INTEGER :: lower_index(3, max_hermites) = 0, upper_index(3, max_hermites) = 0
      INTEGER, ALLOCATABLE :: pair_index(:, :)
      INTEGER :: moment_count(max_hermites) = 0
      REAL(dp), ALLOCATABLE :: ket_sign(:)
      INTEGER :: block_start(0:hermite_max_am, 0:hermite_max_am, 0:hermite_max_am, 0:hermite_max_am) = 0
      INTEGER, ALLOCATABLE :: cartesian_index(:)
      REAL(dp), ALLOCATABLE :: bra(:, :, :), ket(:, :, :), auxiliary(:, :), intermediate(:)
      REAL(dp), ALLOCATABLE :: force(:, :), projection(:, :), adjoint_radial(:, :)
   END TYPE eri4_hermite_workspace_type

!> \brief Integral or derivative blocks for a prepared primitive quartet.
   TYPE, PUBLIC :: eri4_hermite_batch_type
      PRIVATE
      TYPE(eri4_hermite_workspace_type), ALLOCATABLE :: workspace
      REAL(dp), ALLOCATABLE :: cartesian(:, :)
   END TYPE eri4_hermite_batch_type

!> \brief Density for a shell quartet, transformed once and reused across primitive quartets.
   TYPE :: eri4_hermite_density_block
      REAL(dp), ALLOCATABLE :: values(:, :, :), norms(:, :, :)
   END TYPE eri4_hermite_density_block

   TYPE :: eri4_density_basis_type
      REAL(dp), ALLOCATABLE :: values(:, :)
      REAL(dp), CONTIGUOUS, POINTER :: radial(:, :) => NULL()
   END TYPE eri4_density_basis_type

   TYPE, PUBLIC :: eri4_hermite_density_type
      PRIVATE
      TYPE(eri4_hermite_density_block) :: pair(4)
      INTEGER :: nterms = 0, lhs(6) = 0, rhs(6) = 0, offset(4) = 0
      REAL(dp) :: factor = 0.0_dp, norm = 0.0_dp, force_remaining = 0.0_dp, virial_remaining = 0.0_dp
      REAL(dp), ALLOCATABLE :: weight(:), ssss(:, :, :, :)
      LOGICAL :: weights_ready = .FALSE.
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
!> \param direct_force contract Hermite forces with the density
!> \param density_force accumulated density-weighted forces
! **************************************************************************************************
   SUBROUTINE prepare_hermite_derivatives(batch, records, groups, ngroups, lower, upper, symmetric_strain, &
                                          cell, use_virial, density, virial, all_s, direct_force, density_force)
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
      LOGICAL, INTENT(IN)                                :: direct_force
      REAL(dp), INTENT(INOUT)                            :: density_force(12)

      INTEGER                                            :: group, i, j, ncart
      REAL(dp)                                           :: abcd(3, 2)

      IF (symmetric_strain) THEN
         all_s = 0.0_dp
      ELSE
         ncart = PRODUCT(ncoset(upper) - ncoset(lower - 1))
         CALL prepare_hermite_batch_storage(batch, ncart, MERGE(0, 12, direct_force))
         CALL prepare_hermite_workspace(batch%workspace, lower, upper, 1, use_virial, &
                                        use_virial .AND. ngroups > 0, direct_force)
      END IF

      i = 1
      group = 1
      DO WHILE (i <= SIZE(records))
         CALL get_hermite_image_group(records(i), groups, ngroups, i, group, j, abcd)
         IF (symmetric_strain) THEN
            CALL add_ssss_derivatives(records(i:j), abcd, use_virial, all_s)
         ELSE
            CALL add_hermite_derivatives(batch%workspace, records(i:j), abcd, cell, batch%cartesian, &
                                         ncart, density, virial, direct_force, density_force)
         END IF
         i = j + 1
      END DO
   END SUBROUTINE prepare_hermite_derivatives

! **************************************************************************************************
!> \brief Sum image-resolved ERIs over a complete shell-set quartet.
!> \param batch reusable integral buffers
!> \param records prepared quartet images
!> \param groups ranges and displacements of multi-image groups
!> \param ngroups number of active entries in groups
!> \param lower minimum angular momentum per center
!> \param upper maximum angular momentum per center
! **************************************************************************************************
   SUBROUTINE prepare_hermite_eris(batch, records, groups, ngroups, lower, upper)
      TYPE(eri4_hermite_batch_type), ALLOCATABLE, &
         INTENT(INOUT)                                   :: batch
      TYPE(eri_primitive_data_type), INTENT(IN)          :: records(:)
      TYPE(eri4_image_group_type), ALLOCATABLE, &
         INTENT(IN)                                      :: groups(:)
      INTEGER, INTENT(IN)                                :: ngroups, lower(4), upper(4)

      INTEGER                                            :: dims(4), group, i, j, na, nb
      REAL(dp)                                           :: abcd(3, 2)

      dims = ncoset(upper) - ncoset(lower - 1)
      na = PRODUCT(dims(1:2))
      nb = PRODUCT(dims(3:4))
      CALL prepare_hermite_batch_storage(batch, na*nb, 1)
      CALL prepare_hermite_workspace(batch%workspace, lower, upper, 0, .FALSE., .FALSE., .FALSE.)
      i = 1
      group = 1
      DO WHILE (i <= SIZE(records))
         CALL get_hermite_image_group(records(i), groups, ngroups, i, group, j, abcd)
         CALL add_hermite_eris(batch%workspace, records(i:j), abcd, na, nb, batch%cartesian)
         i = j + 1
      END DO
   END SUBROUTINE prepare_hermite_eris

! **************************************************************************************************
!> \brief Allocate reusable integral or derivative storage for a shell-set quartet.
!> \param batch reusable buffers
!> \param ncart number of Cartesian quartets
!> \param ncomponents number of Cartesian components to accumulate
! **************************************************************************************************
   SUBROUTINE prepare_hermite_batch_storage(batch, ncart, ncomponents)
      TYPE(eri4_hermite_batch_type), ALLOCATABLE, &
         INTENT(INOUT)                                   :: batch
      INTEGER, INTENT(IN)                                :: ncart, ncomponents

      IF (.NOT. ALLOCATED(batch)) ALLOCATE (batch)
      IF (.NOT. ALLOCATED(batch%workspace)) ALLOCATE (batch%workspace)
      IF (ncomponents == 0) RETURN
      IF (ALLOCATED(batch%cartesian)) THEN
         IF (SIZE(batch%cartesian, 1) < ncart .OR. SIZE(batch%cartesian, 2) < ncomponents) DEALLOCATE (batch%cartesian)
      END IF
      IF (.NOT. ALLOCATED(batch%cartesian)) ALLOCATE (batch%cartesian(ncart, ncomponents))
      batch%cartesian(:ncart, :ncomponents) = 0.0_dp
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
!> \brief Initialize angular and polynomial lookup tables for the current shell ranges.
!> \param work context-owned workspace reused between primitive quartets
!> \param lower minimum angular momentum per center
!> \param upper maximum angular momentum per center
!> \param virial whether to compute the virial
!> \param image_moments whether any displacement group contains multiple images
!> \param direct_force whether to omit the Cartesian derivative blocks
! **************************************************************************************************
   SUBROUTINE prepare_hermite_workspace(work, lower, upper, derivative_order, virial, image_moments, direct_force)
      TYPE(eri4_hermite_workspace_type), INTENT(INOUT)   :: work
      INTEGER, INTENT(IN)                                :: lower(4), upper(4), derivative_order
      LOGICAL, INTENT(IN)                                :: virial, image_moments, direct_force

      INTEGER :: a, aa, axis, b, bb, c, cc, cost_a, cost_b, d, dc, degree, dims(4), dst, h, ha, &
         hb, i, index, j, k, l, ld, lookup(0:max_order + 1, 0:max_order + 1, 0:max_order + 1), m, &
         max_degree, min_degree, na, nb, nc, nh, nslot, nt, nterms, pair_cols, pair_degree, &
         start(4), stride(4), t(3), u(3), x, y, z
      LOGICAL                                            :: count_moments, dense_pairs
      REAL(dp) :: coefficient(0:max_order + 1, 0:(max_order + 1)/2)

      l = SUM(upper) + derivative_order
      IF (ALL(lower == work%lower) .AND. ALL(upper == work%upper) .AND. l == work%order .AND. &
          (direct_force .EQV. work%direct_force)) THEN
         IF (virial .EQV. work%virial) THEN
            ! A workspace with image moments also covers single-image groups.
            IF (work%image_moments .OR. .NOT. image_moments) RETURN
         END IF
      END IF
      work%lower = lower
      work%upper = upper
      work%virial = virial
      work%image_moments = image_moments
      work%direct_force = direct_force
      work%order = l
      ! Degrees of the ordinary radial derivatives and the shifted auxiliaries.
      work%nherm = (l + 1)*(l + 2)*(l + 3)/6
      nh = l + MERGE(1, 0, image_moments)
      work%nshift = (nh + 1)*(nh + 2)*(nh + 3)/6

      i = 0
      DO l = 0, nh
         DO x = l, 0, -1
            DO y = l - x, 0, -1
               z = l - x - y
               i = i + 1
               work%powers(:, i) = [x, y, z]
               lookup(x, y, z) = i
               IF (i > 1) THEN
                  t = [x, y, z]
                  axis = FINDLOC(t > 0, .TRUE., DIM=1)
                  t(axis) = t(axis) - 1
                  work%axis(i) = axis
                  work%parent(i) = lookup(t(1), t(2), t(3))
               END IF
            END DO
         END DO
         coefficient(l, 0) = 1.0_dp
         DO j = 1, l/2
            coefficient(l, j) = coefficient(l, j - 1)*REAL((l - 2*j + 2)*(l - 2*j + 1), dp)/REAL(2*j, dp)
         END DO
      END DO

      nslot = 0
      DO m = 0, work%order
         ! At radial order m, trace terms give all degrees from MAX(0, 2*m - order) to m.
         ! The shifted virial auxiliary also needs degree m + 1. Degrees are stored consecutively.
         min_degree = MAX(0, 2*m - work%order)
         max_degree = m + MERGE(1, 0, image_moments)
         work%monomial_start(m) = 1 + min_degree*(min_degree + 1)*(min_degree + 2)/6
         work%radial_offset(m) = nslot + 1
         nslot = nslot + (max_degree + 1)*(max_degree + 2)*(max_degree + 3)/6 - work%monomial_start(m) + 1
      END DO
      work%radial_offset(work%order + 1) = nslot + 1
      work%nradial = nslot

      ! Each monomial contributes one term per combination of its three trace orders.
      nt = SUM(PRODUCT(work%powers(:, :work%nherm)/2 + 1, DIM=1))
      IF (image_moments) nt = nt + SUM(PRODUCT(work%powers(:, 2:work%nshift)/2 + 1, DIM=1))
      IF (ALLOCATED(work%term_index)) THEN
         IF (SIZE(work%term_index) < nt) DEALLOCATE (work%term_index, work%term_factor)
      END IF
      IF (.NOT. ALLOCATED(work%term_index)) ALLOCATE (work%term_index(nt), work%term_factor(nt))
      nterms = 0
      DO k = 0, MERGE(1, 0, image_moments)
         nt = MERGE(work%nshift, work%nherm, k == 1)
         DO i = k + 1, nt
            h = i + k*work%nherm
            work%term_offset(h) = nterms + 1
            t = work%powers(:, i)
            degree = SUM(t)
            DO z = 0, t(3)/2
               DO y = 0, t(2)/2
                  DO x = 0, t(1)/2
                     u = t - 2*[x, y, z]
                     j = lookup(u(1), u(2), u(3))
                     m = degree - x - y - z - k
                     nterms = nterms + 1
                     work%term_index(nterms) = work%radial_offset(m) + j - work%monomial_start(m)
                     work%term_factor(nterms) = coefficient(t(1), x)*coefficient(t(2), y)*coefficient(t(3), z)
                  END DO
               END DO
            END DO
            work%term_offset(h + 1) = nterms + 1
         END DO
      END DO
      a = SUM(upper(1:2))
      b = SUM(upper(3:4))
      dims = ncoset(upper) - ncoset(lower - 1)
      work%bra_first = .FALSE.
      IF (derivative_order == 0 .OR. direct_force) THEN
         ha = (a + 1)*(a + 2)*(a + 3)/6
         hb = (b + 1)*(b + 2)*(b + 3)/6
         na = PRODUCT(dims(1:2))
         nb = PRODUCT(dims(3:4))
         CALL hermite_projection_work(lower(1:2), upper(1:2), cost_a)
         CALL hermite_projection_work(lower(3:4), upper(3:4), cost_b)
         CPASSERT(MIN(cost_a, cost_b) >= 0)
         work%bra_first = hb*cost_a + na*cost_b < ha*cost_b + nb*cost_a
      END IF
      dense_pairs = derivative_order > 0 .AND. .NOT. direct_force
      IF (dense_pairs) THEN
         a = a + derivative_order
         b = b + derivative_order
      END IF

      IF (image_moments .OR. direct_force) THEN
         nt = work%nherm
         IF (.NOT. image_moments) nt = work%order*(work%order + 1)*(work%order + 2)/6
         DO j = 1, nt
            DO axis = 1, 3
               t = work%powers(:, j)
               t(axis) = t(axis) + 1
               work%upper_index(axis, j) = lookup(t(1), t(2), t(3))
               IF (image_moments) THEN
                  t(axis) = MAX(0, t(axis) - 2)
                  work%lower_index(axis, j) = lookup(t(1), t(2), t(3))
               END IF
            END DO
         END DO
      END IF

      pair_degree = MAX(a, b)
      ld = (pair_degree + 1)*(pair_degree + 2)*(pair_degree + 3)/6
      pair_cols = MAX(PRODUCT(dims(1:2)), PRODUCT(dims(3:4)))
      IF (ALLOCATED(work%auxiliary)) THEN
         IF (SIZE(work%auxiliary, 1) < ld .OR. SIZE(work%projection, 2) < pair_cols) THEN
            ld = MAX(ld, SIZE(work%auxiliary, 1))
            pair_cols = MAX(pair_cols, SIZE(work%projection, 2))
            DEALLOCATE (work%auxiliary, work%intermediate, work%pair_index, work%ket_sign, work%projection)
         END IF
      END IF
      IF (.NOT. ALLOCATED(work%auxiliary)) THEN
         ALLOCATE (work%auxiliary(ld, ld), work%intermediate(ld*pair_cols), work%pair_index(ld, ld), &
                   work%ket_sign(ld), work%projection(ld, pair_cols))
      END IF

      ! Match the shared leading dimension only for paths that consume dense pair matrices.
      ld = SIZE(work%auxiliary, 1)
      IF (dense_pairs) THEN
         IF (ALLOCATED(work%bra)) THEN
            IF (SIZE(work%bra, 1) /= ld .OR. SIZE(work%bra, 2) < pair_cols) THEN
               pair_cols = MAX(pair_cols, SIZE(work%bra, 2))
               DEALLOCATE (work%bra, work%ket)
            END IF
         END IF
         IF (.NOT. ALLOCATED(work%bra)) THEN
            ALLOCATE (work%bra(ld, pair_cols, 0:3), work%ket(ld, pair_cols, 0:6))
         END IF
      END IF

      IF (direct_force) THEN
         IF (ALLOCATED(work%adjoint_radial)) THEN
            IF (SIZE(work%adjoint_radial, 1) < ld) DEALLOCATE (work%adjoint_radial)
         END IF
         IF (.NOT. ALLOCATED(work%adjoint_radial)) ALLOCATE (work%adjoint_radial(ld, ld))
      END IF

      count_moments = image_moments .AND. .NOT. direct_force
      IF (count_moments) work%moment_count(:work%nherm) = 0
      DO j = 1, (b + 1)*(b + 2)*(b + 3)/6
         work%ket_sign(j) = REAL((-1)**SUM(work%powers(:, j)), dp)
         DO i = 1, (a + 1)*(a + 2)*(a + 3)/6
            t = work%powers(:, i) + work%powers(:, j)
            IF (SUM(t) > work%order) CYCLE
            work%pair_index(i, j) = lookup(t(1), t(2), t(3))
            IF (count_moments .AND. i <= a*(a + 1)*(a + 2)/6) THEN
               dst = work%pair_index(i, j)
               work%moment_count(dst) = work%moment_count(dst) + 1
            END IF
         END DO
      END DO

      IF (direct_force) RETURN
      nc = PRODUCT(dims)
      IF (ALLOCATED(work%cartesian_index)) THEN
         IF (SIZE(work%cartesian_index) < nc) DEALLOCATE (work%cartesian_index)
      END IF
      IF (.NOT. ALLOCATED(work%cartesian_index)) ALLOCATE (work%cartesian_index(nc))
      IF (derivative_order > 0) THEN
         IF (ALLOCATED(work%force)) THEN
            IF (SIZE(work%force, 1) < nc) DEALLOCATE (work%force)
         END IF
         IF (.NOT. ALLOCATED(work%force)) ALLOCATE (work%force(nc, 12))
      END IF
      stride = [1, dims(1), dims(1)*dims(2), dims(1)*dims(2)*dims(3)]
      dst = 1
      DO d = lower(4), upper(4)
         DO c = lower(3), upper(3)
            DO b = lower(2), upper(2)
               DO a = lower(1), upper(1)
                  start = ncoset([a, b, c, d] - 1) - ncoset(lower - 1)
                  work%block_start(a, b, c, d) = dst
                  DO dc = 0, nco(d) - 1
                     DO cc = 0, nco(c) - 1
                        DO bb = 0, nco(b) - 1
                           DO aa = 1, nco(a)
                              work%cartesian_index(dst) = SUM((start + [aa, bb, cc, dc])*stride)
                              dst = dst + 1
                           END DO
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO

      ! Bra-first group sums are stored as (ket Cartesian, bra Cartesian).
      IF (work%bra_first) THEN
         na = PRODUCT(dims(1:2))
         nb = PRODUCT(dims(3:4))
         DO i = 1, nc
            index = work%cartesian_index(i) - 1
            work%cartesian_index(i) = 1 + index/na + MOD(index, na)*nb
         END DO
      END IF
   END SUBROUTINE prepare_hermite_workspace

! **************************************************************************************************
!> \brief Form the radial auxiliaries from the retained fundamentals of one displacement group.
!> \param work precomputed polynomial indices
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

      radial(:work%nradial) = 0.0_dp
      rho_power(0) = 1.0_dp
      DO m = 1, work%order
         rho_power(m) = (-2.0_dp*records(1)%Rho)*rho_power(m - 1)
      END DO
      DO i = 1, SIZE(records)
         delta = records(i)%P - records(i)%Q
         mono(1) = 1.0_dp
         DO j = 2, work%nshift
            mono(j) = delta(work%axis(j))*mono(work%parent(j))
         END DO
         DO m = 0, work%order
            f = rho_power(m)*records(i)%Fm(m + 1)
            first = work%radial_offset(m)
            last = work%radial_offset(m + 1) - first - 1
            offset = work%monomial_start(m)
            DO j = 0, last
               radial(first + j) = radial(first + j) + f*mono(offset + j)
            END DO
         END DO
      END DO

      DO j = 1, work%nherm
         auxiliaries(j) = 0.0_dp
         DO t = work%term_offset(j), work%term_offset(j + 1) - 1
            auxiliaries(j) = auxiliaries(j) + work%term_factor(t)*radial(work%term_index(t))
         END DO
      END DO

   END SUBROUTINE sum_hermite_radial_auxiliaries

! **************************************************************************************************
!> \brief Contract a displacement group's radial auxiliaries with its Gaussian pair expansions.
!> \param work precomputed lookup tables and reusable pair matrices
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
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: integrals(:, :)

      INTEGER                                            :: a, b, ha, hb, i, j, ld
      REAL(dp)                                           :: auxiliaries(max_hermites), &
                                                            radial(max_radial_moments)

      CALL sum_hermite_radial_auxiliaries(work, records, radial, auxiliaries)
      a = SUM(work%upper(1:2))
      b = SUM(work%upper(3:4))
      ha = (a + 1)*(a + 2)*(a + 3)/6
      hb = (b + 1)*(b + 2)*(b + 3)/6
      ld = SIZE(work%auxiliary, 1)
      IF (work%bra_first) THEN
         DO i = 1, ha
            DO j = 1, hb
               work%auxiliary(j, i) = work%ket_sign(j)*auxiliaries(work%pair_index(i, j))
            END DO
         END DO
         CALL project_hermite_first(work%lower(1:2), work%upper(1:2), records(1)%exponents(1:2), abcd(:, 1), &
                                    hb, ld, hb, work%auxiliary, work%intermediate)
         CALL project_hermite_second(work%lower(3:4), work%upper(3:4), records(1)%exponents(3:4), abcd(:, 2), &
                                     na, hb, nb, work%intermediate, integrals)
      ELSE
         DO j = 1, hb
            DO i = 1, ha
               work%auxiliary(i, j) = work%ket_sign(j)*auxiliaries(work%pair_index(i, j))
            END DO
         END DO
         CALL project_hermite_first(work%lower(3:4), work%upper(3:4), records(1)%exponents(3:4), abcd(:, 2), &
                                    ha, ld, ha, work%auxiliary, work%intermediate)
         CALL project_hermite_second(work%lower(1:2), work%upper(1:2), records(1)%exponents(1:2), abcd(:, 1), &
                                     nb, ha, na, work%intermediate, integrals)
      END IF
   END SUBROUTINE add_hermite_eris

! **************************************************************************************************
!> \brief Compute the one-dimensional coefficients along each axis.
!> \param upper maximum powers needed on each center
!> \param exponent_fraction fractions of the pair exponent contributed by each center
!> \param u inverse sum of Gaussian exponents
!> \param displacement signed center separation
!> \param coeff ordinary Hermite coefficients
! **************************************************************************************************
   SUBROUTINE pair_axis_coefficients(upper, exponent_fraction, u, displacement, coeff)
      INTEGER, INTENT(IN)                                :: upper(2)
      REAL(dp), INTENT(IN)                               :: exponent_fraction(2), u, displacement(3)
      REAL(dp), INTENT(OUT) :: coeff(-1:SUM(upper) + 1, -1:upper(1), -1:upper(2), 3)

      INTEGER                                            :: a, b, j, t
      REAL(dp)                                           :: prefac

      coeff = 0.0_dp
      ! The Gaussian attenuation is already included in the radial seeds.
      coeff(0, 0, 0, :) = 1.0_dp
      DO j = 1, 3
         DO b = 0, upper(2)
            DO a = 0, upper(1)
               IF (a > 0) THEN
                  prefac = -exponent_fraction(2)*displacement(j)
                  DO t = 0, a + b
                     coeff(t, a, b, j) = 0.5_dp*u*coeff(t - 1, a - 1, b, j) + &
                                         prefac*coeff(t, a - 1, b, j) + (t + 1)*coeff(t + 1, a - 1, b, j)
                  END DO
               ELSE IF (b > 0) THEN
                  prefac = exponent_fraction(1)*displacement(j)
                  DO t = 0, b
                     coeff(t, a, b, j) = 0.5_dp*u*coeff(t - 1, a, b - 1, j) + &
                                         prefac*coeff(t, a, b - 1, j) + (t + 1)*coeff(t + 1, a, b - 1, j)
                  END DO
               END IF
            END DO
         END DO
      END DO
   END SUBROUTINE pair_axis_coefficients

   #! A shell set can contain any contiguous angular range through f.
   #:set angular_ranges = [(lo,hi) for lo in range(hermite_max_am+1) for hi in range(lo,hermite_max_am+1)]
   #:set projection_pair_ranges = [a + b for a in angular_ranges for b in angular_ranges]
   #:set shape_base = hermite_max_am+1
   #:set shape_index = lambda shape: sum(l*shape_base**i for i,l in enumerate(shape))
   #:set shape_name = lambda shape: ''.join(str(l) for l in shape)
   #:set cartesian_powers = lambda lo,hi: [(x,y,l-x-y) for l in range(lo,hi+1) for x in range(l,-1,-1) for y in range(l-x,-1,-1)]

   #! E(t,a,b) is structurally zero when any component of t exceeds a+b.
   #:set packed_support = lambda rows,a,b: [(i,t) for i,t in rows if all(x<=y+z for x,y,z in zip(t,a,b))]

   #! Each node is an ordered sum of edges (predecessor, sign, coefficient factors).
   #! Positive indices address earlier nodes and negative indices address Hermite inputs.
   #:set axis_coefficient = lambda axis,a,b,t: f'coeff({t}, {a}, {b}, {axis+1})'
   #:set signed_value = lambda sign,value: value if sign>0 else f'(-{value})'

   #:def hermite_node(key, nodes, node_id)
      #:if key not in node_id
         #:set _ = nodes.append(key)
         #:set _ = node_id.setdefault(key, len(nodes))
      #:endif
      ${node_id[key]}$
   #:enddef

   #:def hermite_axis_dot(axis, a, b, t, rows, nodes, node_id)
      #:if axis == 3
         ${-rows[t]}$
      #:else
         #:set inputs = tuple(int(hermite_axis_dot(axis+1,a,b,t+(i,),rows,nodes,node_id)) for i in range(a[axis]+b[axis]+1))
         #:if len(inputs) == 1
            ${inputs[0]}$
         #:else
            #:set edges = tuple((child,1,(axis_coefficient(axis,a[axis],b[axis],i),)) for i,child in enumerate(inputs))
            ${hermite_node(edges,nodes,node_id)}$
         #:endif
      #:endif
   #:enddef

   #! (x-B) = (x-A) + (A-B). Leave the Gaussian exponents on their original centers.
   #:def hermite_translate(a, b, move_b, rows, nodes, node_id, memo)
      #:if (a,b) not in memo
         #:if not any(b)
            #:set zero = (0,0,0)
            #:set value = int(hermite_axis_dot(0,a if move_b else zero,zero if move_b else a,(),rows,nodes,node_id))
         #:else
            #:set axis = next(i for i,n in enumerate(b) if n)
            #:set raised = tuple(n+(i==axis) for i,n in enumerate(a))
            #:set lowered = tuple(n-(i==axis) for i,n in enumerate(b))
            #:set inputs = tuple(int(hermite_translate(p,lowered,move_b,rows,nodes,node_id,memo)) for p in (raised,a))
            #:set edges = ((inputs[0],1,()), (inputs[1],1 if move_b else -1,(f'displacement({axis+1})',)))
            #:set value = int(hermite_node(edges,nodes,node_id))
         #:endif
         #:set _ = memo.setdefault((a,b),value)
      #:endif
      ${memo[a,b]}$
   #:enddef

   #:def projection_column(a,b,packed,top,rows,nodes,node_id,memo)
      #:if packed
         #:if not any(a+b)
            ${-rows[(0,0,0)]}$
         #:else
            #:set edges = []
            #:for i,power in packed_support(((i,t) for t,i in rows.items()),a,b)
               #:set weight = tuple(axis_coefficient(axis,x,y,t) for axis,(x,y,t) in enumerate(zip(a,b,power)) if x+y>0)
               #:set _ = edges.append((-i,1,weight))
            #:endfor
            ${hermite_node(tuple(edges),nodes,node_id)}$
         #:endif
      #:else
         #:set move_b = top[1]==0
         ${hermite_translate(a if move_b else b,b if move_b else a,move_b,rows,nodes,node_id,memo)}$
      #:endif
   #:enddef

   #! Choose the least expensive ordered graph for each pair. Coefficients are formed
   #! once per geometry, so the cost counts only operations with Hermite input values.
   #:set projection_plans = {}
   #:for shape in projection_pair_ranges
      #:set lo_a, hi_a, lo_b, hi_b = shape
      #:set degree = hi_a+hi_b
      #:set rows = {t:i for i,t in enumerate(cartesian_powers(0,degree),1)}
      #:set columns = [(a,b) for b in cartesian_powers(lo_b,hi_b) for a in cartesian_powers(lo_a,hi_a)]
      #:set best = None
      #:for packed,top in ((False,(degree,0)), (False,(0,degree)), (True,(hi_a,hi_b)))
         #:set nodes = []
         #:set node_id = {}
         #:set memo = {}
         #:set outputs = [int(projection_column(a,b,packed,top,rows,nodes,node_id,memo)) for a,b in columns]
         #:set cost = sum(len(edges)-1+sum(bool(weight) for child,sign,weight in edges) for edges in nodes)
         #:if best is None or cost < best[0]
            #:set best = cost, packed, top, nodes, outputs
         #:endif
      #:endfor
      #:set _ = projection_plans.setdefault(shape,(*best,rows,columns))
   #:endfor

! **************************************************************************************************
!> \brief Estimate the work of a generated Hermite pair projection.
!> \param lower minimum angular momentum at each center
!> \param upper maximum angular momentum at each center
!> \param cost operations per input vector, or -1 for an unsupported range
!> \param setup operations to prepare the projection coefficients
! **************************************************************************************************
   PURE SUBROUTINE hermite_projection_work(lower, upper, cost, setup)
      INTEGER, INTENT(IN)                                :: lower(2), upper(2)
      INTEGER, INTENT(OUT)                               :: cost
      INTEGER, INTENT(OUT), OPTIONAL                     :: setup

      IF (PRESENT(setup)) setup = 0
      SELECT CASE (lower(1) + ${shape_base}$*upper(1) + ${shape_base**2}$*lower(2) + ${shape_base**3}$*upper(2))
         #:for shape in projection_pair_ranges
            #:set cost, _, top, nodes = projection_plans[shape][:4]
            #:set a,b = top
            #:set axis_work = 3*sum(1+5*(i+j+1) for i in range(a+1) for j in range(b+1) if i+j)
            #:set products = {w for edges in nodes for c,s,w in edges if len(w)>1}
            CASE (${shape_index(shape)}$)
            cost = ${cost}$
            IF (PRESENT(setup)) setup = ${axis_work+sum(len(w)-1 for w in products)}$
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
      SUBROUTINE project_hermite_${stage}$(lower, upper, exponents, displacement, nvec, ld_in, ld_out, input, output)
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
               CALL project_${stage}$_${shape_name(shape)}$(exponents, displacement, nvec, ld_in, ld_out, input, output)
            #:endfor
         CASE DEFAULT
            CPABORT("Unsupported angular range for Hermite energy")
         END SELECT
      END SUBROUTINE project_hermite_${stage}$
   #:endfor

   #! Cartesian and Hermite indices use the same order as orbital_pointers and prepare_hermite_workspace.
   #:for shape in projection_pair_ranges
      #:set name = shape_name(shape)
      #:set _, packed, top, nodes, outputs = projection_plans[shape][:5]
      #:set a, b = top
      #:if packed
         #:set packed_columns = [nodes[i-1] if i>0 else ((i,1,()),) for i in outputs]
         #:set counts = [len(column) for column in packed_columns]
         #:set offsets = [1+sum(counts[:i]) for i in range(len(counts))]
         #:set npacked = sum(counts)
! **************************************************************************************************
!> \brief Pack only the structurally nonzero Hermite coefficients of a shell pair.
!> \param exponents Gaussian exponents on the two centers
!> \param displacement signed separation of the two centers
!> \param packed packed expansion coefficients in Cartesian pair order
! **************************************************************************************************
         SUBROUTINE pack_hermite_pair_${name}$(exponents, displacement, packed)
            REAL(dp), INTENT(IN)                               :: exponents(2), displacement(3)
            REAL(dp), INTENT(OUT)                              :: packed(${npacked}$)

            REAL(dp) :: coeff(-1:${a+b+1}$, -1:${a}$, -1:${b}$, 3), u

            u = 1.0_dp/SUM(exponents)
            CALL pair_axis_coefficients([${a}$, ${b}$], exponents*u, u, displacement, coeff)
            #:for j,edge in enumerate((edge for column in packed_columns for edge in column),1)
               #:set predecessor,sign,factors = edge
               packed(${j}$) = ${signed_value(sign,'*'.join(factors) or '1.0_dp')}$
            #:endfor
         END SUBROUTINE pack_hermite_pair_${name}$
      #:endif

      #:for stage in ('first','second')
! **************************************************************************************************
!> \brief Project one pair with shared axial dots and horizontal recurrence.
!> \param exponents Gaussian exponents on the two centers
!> \param displacement signed separation of the two centers
!> \param nvec number of vectors to transform
!> \param ld_in leading dimension of the input matrix
!> \param ld_out leading dimension of the output matrix
!> \param input matrix to project
!> \param output projected matrix
! **************************************************************************************************
         SUBROUTINE project_${stage}$_${name}$(exponents, displacement, nvec, ld_in, ld_out, input, output)
            INTEGER, INTENT(IN)                                :: nvec, ld_in, ld_out
            REAL(dp), INTENT(IN)                               :: exponents(2), displacement(3), &
                                                                  input(ld_in, *)
            #:if stage == 'first'
               REAL(dp), INTENT(OUT)                              :: output(ld_out, *)
            #:else
               REAL(dp), INTENT(INOUT)                            :: output(ld_out, *)
            #:endif

            #:if packed
               INTEGER                                            :: lane
               REAL(dp)                                           :: packed(${npacked}$)

               CALL pack_hermite_pair_${name}$(exponents, displacement, packed)
               #:if stage == 'first'
                  #:for col, entry in enumerate(zip(packed_columns,offsets),1)
                     #:set column, offset = entry
!$OMP SIMD
                     DO lane = 1, nvec
                        output(lane, ${col}$) = &
                  ${' + &\n            '.join(f'packed({j})*input(lane, {-i})' for j,(i,sign,factors) in enumerate(column,offset))}$
                     END DO
                  #:endfor
               #:else
                  DO lane = 1, nvec
                     #:for col, entry in enumerate(zip(packed_columns,offsets),1)
                        #:set column, offset = entry
                        output(${col}$, lane) = output(${col}$, lane) + ( &
                 ${' + &\n            '.join(f'packed({j})*input({-i}, lane)' for j,(i,sign,factors) in enumerate(column,offset))}$)
                     #:endfor
                  END DO
               #:endif
            #:else
               #:set used = {value for edges in nodes for value,sign,factors in edges}
               #:set targets = {value:i for i,value in enumerate(outputs,1) if value>0 and value not in used and outputs.count(value)==1}
               #:set slots = {value:i for i,value in enumerate((j for j in range(1,len(nodes)+1) if j not in targets),1)}
               #:set ref = lambda i: f'tmp({slots[i]})' if i>0 else (f'input(lane, {-i})' if stage=='first' else f'input({-i}, lane)')
               #:set out = lambda i: f'output(lane, {i})' if stage=='first' else f'output({i}, lane)'
               INTEGER                                            :: lane
               REAL(dp)                                           :: coeff(-1:${a+b+1}$, -1:${a}$, -1:${b}$, 3), u
               #:if slots
                  REAL(dp)                                           :: tmp(${len(slots)}$)
               #:endif

               u = 1.0_dp/SUM(exponents)
               CALL pair_axis_coefficients([${a}$, ${b}$], exponents*u, u, displacement, coeff)
               #:if stage == 'first'
!$OMP SIMD${' PRIVATE(tmp)' if slots else ''}$
               #:endif
               DO lane = 1, nvec
                  #:for i, node in enumerate(nodes,1)
                     #:set lhs = out(targets[i]) if i in targets else ref(i)
                     #:set terms = ['*'.join((*weight,ref(child))) for child,sign,weight in node]
                     #:set continuation = ' &\n            ' if node[0][2] else ' '
                     #:set signs = [' +' if sign>0 else ' -' for child,sign,weight in node[1:]]
                     #:set rhs = signed_value(node[0][1],terms[0])+''.join(sign+continuation+term for sign,term in zip(signs,terms[1:]))
                     #:if i in targets and stage == 'second'
                        #:set rhs = f'{lhs} + ({rhs})'
                     #:endif
                     ${lhs}$ = ${rhs}$
                  #:endfor
                  #:for i,value in enumerate(outputs,1)
                     #:if value not in targets
                        #:set lhs = out(i)
                        ${lhs}$ = ${lhs+' + ' if stage=='second' else ''}$${ref(value)}$
                     #:endif
                  #:endfor
               END DO
            #:endif
         END SUBROUTINE project_${stage}$_${name}$
      #:endfor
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
      SUBROUTINE reverse_hermite_${orient}$(lower, upper, exponents, displacement, nvec, ld_in, ld_out, &
                                            lane_stride, column_stride, input, seed, adjoint, gradient)
         INTEGER, INTENT(IN)                                :: lower(2), upper(2), nvec, ld_in, ld_out, &
                                                               lane_stride, column_stride
         REAL(dp), INTENT(IN)                               :: exponents(2), displacement(3), &
                                                               input(ld_in, *), seed(*)
         REAL(dp), INTENT(OUT)                              :: adjoint(ld_out, *), gradient(3)

         SELECT CASE (lower(1) + ${shape_base}$*upper(1) + ${shape_base**2}$*lower(2) + ${shape_base**3}$*upper(2))
            #:for shape in projection_pair_ranges
               CASE (${shape_index(shape)}$)
               CALL reverse_${orient}$_${shape_name(shape)}$(exponents, displacement, nvec, ld_in, ld_out, &
                                                             lane_stride, column_stride, input, seed, adjoint, gradient)
            #:endfor
         CASE DEFAULT
            CPABORT("Unsupported angular range for Hermite reverse projection")
         END SELECT
      END SUBROUTINE reverse_hermite_${orient}$
   #:endfor

   #:for shape in projection_pair_ranges
      #:set _, packed, top, forward_nodes, outputs, rows, columns = projection_plans[shape]
      #:set top_a,top_b = top
      #:set degree = top_a+top_b
      #:set nodes = forward_nodes[:]
      #:set node_id = {key:i for i,key in enumerate(nodes,1)}
      #:set nbase = len(nodes)
      #:set decrement = lambda p,k: tuple(n-(i==k) for i,n in enumerate(p))
      #:set lowering = [{},{},{}]
      #:set memo = {}
      #:for k in range(3)
         #:for col,column in enumerate(columns,1)
            #:set a,b = column
            #:if a[k]
               #:set value = int(projection_column(decrement(a,k),b,packed,top,rows,nodes,node_id,memo))
               #:set _ = lowering[k].setdefault(value,[]).append((col,-a[k],2))
            #:endif
            #:if b[k]
               #:set value = int(projection_column(a,decrement(b,k),packed,top,rows,nodes,node_id,memo))
               #:set _ = lowering[k].setdefault(value,[]).append((col,b[k],1))
            #:endif
         #:endfor
      #:endfor
      #! A node only reads predecessors, so one descending sweep closes the set.
      #:set needed = {node for group in lowering for node in group if node > 0}
      #:for node in range(len(nodes),0,-1)
         #:if node in needed
            #:set _ = needed.update(child for child,sign,weight in nodes[node-1] if child > 0)
         #:endif
      #:endfor

      #! Emit the transpose as gathers in reverse topological order.
      #:set incoming = {}
      #:for index,terms in enumerate(forward_nodes,1)
         #:for child,sign,weight in terms
            #:set _ = incoming.setdefault(child,[]).append((index,sign,weight))
         #:endfor
      #:endfor
      #:set seed_columns = {}
      #:for col,node in enumerate(outputs,1)
         #:set _ = seed_columns.setdefault(node,[]).append(col)
      #:endfor
      #:set products = {}
      #:for i in list(range(1,nbase+1)) + sorted(needed)
         #:for child,sign,weight in nodes[i-1]
            #:if len(weight)>1
               #:set _ = products.setdefault(weight,len(products)+1)
            #:endif
         #:endfor
      #:endfor
      #:set multiplier = lambda weight: f'product({products[weight]})' if len(weight)>1 else weight[0]
      #:set weighted_value = lambda ref,child,sign,weight: signed_value(sign,multiplier(weight))+'*'+ref(child) if weight else signed_value(sign,ref(child))
      #:set seed = lambda i: f'seed(1+(lane-1)*lane_stride+{i-1}*column_stride)'
      #:for orient in ('first','second')
         #:set first = orient=='first'
         #:set input_ref = lambda i: f'input(lane, {-i})' if first else f'input({-i}, lane)'
         #:set value = lambda i: f'primal({i})' if i>0 else input_ref(i)
         #:set adjoint = lambda i: f'bar({i})' if i>0 else (f'adjoint(lane, {-i})' if first else f'adjoint({-i}, lane)')
         SUBROUTINE reverse_${orient}$_${shape_name(shape)}$(exponents, displacement, nvec, ld_in, ld_out, &
                                                             lane_stride, column_stride, input, seed, adjoint, gradient)
            INTEGER, INTENT(IN)                                :: nvec, ld_in, ld_out, &
                                                                  lane_stride, column_stride
            REAL(dp), INTENT(IN)                               :: exponents(2), displacement(3), &
                                                                  input(ld_in, *), seed(*)
            REAL(dp), INTENT(OUT)                              :: adjoint(ld_out, *), gradient(3)

            INTEGER                                            :: lane
            #:if degree
       REAL(dp)                                    :: coeff(-1:${degree+1}$, -1:${top_a}$, -1:${top_b}$, 3), exponent_fraction(2), u
            #:endif
            #:if nbase
               REAL(dp)                                    :: bar(${nbase}$)
            #:endif
            #:if needed
               REAL(dp)                                    :: primal(${max(needed)}$)
            #:endif
            #:if products
               REAL(dp)                                    :: product(${len(products)}$)
            #:endif
            REAL(dp)                                       :: gx, gy, gz
            #:if first
               REAL(dp)                                    :: lane_gradient(nvec, 3)
            #:endif

            #:if not degree
               MARK_USED(exponents)
               MARK_USED(displacement)
               MARK_USED(input(1, 1))
            #:endif
            #:if degree
               u = 1.0_dp/SUM(exponents)
               exponent_fraction = exponents*u
               CALL pair_axis_coefficients([${top_a}$, ${top_b}$], exponent_fraction, u, displacement, coeff)
            #:endif
            #:for factors,index in products.items()
               PRODUCT(${index}$) = ${'*'.join(factors)}$
            #:endfor

            #:if first
               #:set private = ['gx','gy','gz'] + (['bar'] if nbase else []) + (['primal'] if needed else [])
!$OMP SIMD PRIVATE(${', '.join(private)}$)
            #:else
               gx = 0.0_dp
               gy = 0.0_dp
               gz = 0.0_dp
            #:endif
            DO lane = 1, nvec
               #:if first
                  gx = 0.0_dp
                  gy = 0.0_dp
                  gz = 0.0_dp
               #:endif
               #:for node in list(range(nbase,0,-1)) + list(range(-1,-len(rows)-1,-1))
                  #:set terms = [weighted_value(adjoint,p,sign,w) for p,sign,w in incoming.get(node,[])] + [seed(col) for col in seed_columns.get(node,[])]
                  ${adjoint(node)}$ = ${' + &\n                  '.join(terms) or '0.0_dp'}$
               #:endfor
               #:for node in sorted(needed)
                 ${value(node)}$ = ${' + &\n                  '.join(weighted_value(value,p,sign,w) for p,sign,w in nodes[node-1])}$
               #:endfor
               #:for k,g in enumerate(('gx','gy','gz'))
                  #:for node,parents in lowering[k].items()
                     #:set terms = [f'({n}.0_dp*exponent_fraction({f}))*{seed(col)}' for col,n,f in parents]
                     ${g}$ = ${g}$ + ${value(node)}$*(${' + &\n                  '.join(terms)}$)
                  #:endfor
               #:endfor
               #:if first
                  lane_gradient(lane, 1) = gx
                  lane_gradient(lane, 2) = gy
                  lane_gradient(lane, 3) = gz
               #:endif
            END DO
            #:if first
               gradient = SUM(lane_gradient, DIM=1)
            #:else
               gradient = [gx, gy, gz]
            #:endif
         END SUBROUTINE reverse_${orient}$_${shape_name(shape)}$
      #:endfor
   #:endfor

! **************************************************************************************************
!> \brief Construct Hermite expansions of the pair and its Gaussian-center derivatives.
!> \param powers Hermite multi-indices
!> \param lower minimum angular momentum at each center
!> \param upper maximum angular momentum at each center
!> \param exponents the pair's two Gaussian exponents
!> \param displacement displacement from the second center to the first
!> \param expansion pair expansion matrices with the undifferentiated matrix first
! **************************************************************************************************
   SUBROUTINE pair_derivative_expansions(powers, lower, upper, exponents, displacement, expansion)
      INTEGER, INTENT(IN)                                :: powers(3, max_monomials), lower(2), &
                                                            upper(2)
      REAL(dp), INTENT(IN)                               :: exponents(2), displacement(3)
      REAL(dp), CONTIGUOUS, INTENT(OUT)                  :: expansion(:, :, 0:)

      INTEGER                                            :: h, i, j, jcart, kcart, last(2), n, pair, &
                                                            start(2), t, x, y
      REAL(dp) :: aa, bb, coeff(-1:SUM(upper) + 3, -1:upper(1) + 1, -1:upper(2) + 1, 3), &
         factors(3), product, u

      start = ncoset(lower - 1) + 1
      last = ncoset(upper)
      aa = exponents(1)
      bb = exponents(2)
      u = 1.0_dp/(aa + bb)
      CALL pair_axis_coefficients(upper + 1, exponents*u, u, displacement, coeff)

      n = SUM(upper) + 1
      h = (n + 1)*(n + 2)*(n + 3)/6
      pair = 0
      DO kcart = start(2), last(2)
         DO jcart = start(1), last(1)
            pair = pair + 1
            DO i = 1, h
               DO j = 1, 3
                  factors(j) = coeff(powers(j, i), indco(j, jcart), indco(j, kcart), j)
               END DO
               expansion(i, pair, 0) = factors(1)*factors(2)*factors(3)
               DO j = 1, 3
                  t = powers(j, i)
                  x = indco(j, jcart)
                  y = indco(j, kcart)
                  product = factors(MOD(j, 3) + 1)*factors(MOD(j + 1, 3) + 1)
                  expansion(i, pair, j) = product*(2.0_dp*aa*coeff(t, x + 1, y, j) - x*coeff(t, x - 1, y, j))
                  IF (UBOUND(expansion, 3) == 6) THEN
                     expansion(i, pair, j + 3) = product*(2.0_dp*bb*coeff(t, x, y + 1, j) - y*coeff(t, x, y - 1, j))
                  END IF
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE pair_derivative_expansions

! **************************************************************************************************
!> \brief Accumulate all Cartesian angular blocks of one displacement group.
!> \param work prepared reusable workspace
!> \param records prepared quartets with common exponents and pair displacements
!> \param abcd fixed pair displacements
!> \param cell cell for fractional-coordinate virial weighting
!> \param derivatives Cartesian center derivatives
!> \param nc active rows in the reusable derivatives buffer
!> \param density primitive exchange density and screening budget
!> \param virial accumulated density-weighted cell derivative
!> \param direct_force contract Hermite forces with the density
!> \param density_force accumulated density-weighted forces
! **************************************************************************************************
   SUBROUTINE add_hermite_derivatives(work, records, abcd, cell, derivatives, nc, density, virial, direct_force, density_force)
      TYPE(eri4_hermite_workspace_type), INTENT(INOUT)   :: work
      TYPE(eri_primitive_data_type), INTENT(IN)          :: records(:)
      REAL(dp), INTENT(IN)                               :: abcd(3, 2)
      TYPE(cell_type), POINTER                           :: cell
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: derivatives(:, :)
      INTEGER, INTENT(IN)                                :: nc
      TYPE(eri4_hermite_density_type), INTENT(INOUT)     :: density
      REAL(dp), INTENT(INOUT)                            :: virial(3, 3)
      LOGICAL, INTENT(IN)                                :: direct_force
      REAL(dp), INTENT(INOUT)                            :: density_force(12)

      INTEGER                                            :: a, b, dha, dhb, dims(4), ha, hb, i, j, &
                                                            k, ld, m, na, nb, p, t
      LOGICAL                                            :: singleton
      REAL(dp) :: bound, bra_norm, c_minus_b(3), delta(3), f_norm(3, 2), force(3, 3), &
         image_virial(3, 3), ket_force(3), ket_norm, moment_norm(3), moments(3, max_hermites), &
         projected(max_hermites), radial(max_radial_moments), ref_norm(3, 3), reference(3), &
         relative(3, 2), shifted(max_monomials), zero(max_hermites)

      IF (direct_force .AND. density%norm == 0.0_dp) RETURN
      singleton = SIZE(records) == 1

      CALL sum_hermite_radial_auxiliaries(work, records, radial, zero)
      IF (work%virial .AND. .NOT. singleton) THEN
         DO j = 2, work%nshift
            p = j + work%nherm
            shifted(j) = 0.0_dp
            DO t = work%term_offset(p), work%term_offset(p + 1) - 1
               shifted(j) = shifted(j) + work%term_factor(t)*radial(work%term_index(t))
            END DO
         END DO
         ! Weight the ket translation by C-B for every image, including the reference image.
         reference = (records(1)%P - records(1)%Q) + (records(1)%centers(:, 3) - records(1)%centers(:, 2))
         DO j = 1, work%nherm
            ! Multiplying a Hermite derivative by P-Q raises its auxiliary order
            ! and subtracts the derivative of the coordinate factor.
            delta = reference*zero(j) + &
                    work%powers(:, j)*zero(work%lower_index(:, j)) - shifted(work%upper_index(:, j))
            CALL real_to_scaled(moments(:, j), delta, cell)
         END DO
         CALL real_to_scaled(relative(:, 1), abcd(:, 1), cell)
         CALL real_to_scaled(relative(:, 2), -abcd(:, 2), cell)
      END IF

      IF (.NOT. direct_force) THEN
         CALL pair_derivative_expansions(work%powers, work%lower(1:2), work%upper(1:2), records(1)%exponents(1:2), &
                                         abcd(:, 1), work%bra)
         CALL pair_derivative_expansions(work%powers, work%lower(3:4), work%upper(3:4), records(1)%exponents(3:4), &
                                         abcd(:, 2), work%ket)
      END IF
      a = SUM(work%upper(1:2))
      b = SUM(work%upper(3:4))
      ha = (a + 1)*(a + 2)*(a + 3)/6
      hb = (b + 1)*(b + 2)*(b + 3)/6
      dims = ncoset(work%upper) - ncoset(work%lower - 1)
      na = dims(1)*dims(2)
      nb = dims(3)*dims(4)

      ld = SIZE(work%auxiliary, 1)
      IF (direct_force) THEN
         IF (.NOT. density%weights_ready) CALL form_hermite_weights(density, dims)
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
         IF (singleton) ket_force = force(:, 2) + force(:, 3)
      ELSE
         dha = (a + 2)*(a + 3)*(a + 4)/6
         dhb = (b + 2)*(b + 3)*(b + 4)/6
         ! Both projections use the ordinary block and one derivative extension.
         DO j = 1, dhb
            DO i = 1, MERGE(dha, ha, j <= hb)
               work%auxiliary(i, j) = work%ket_sign(j)*zero(work%pair_index(i, j))
            END DO
         END DO

         CALL DGEMM('N', 'N', dha, nb, hb, 1.0_dp, work%auxiliary, ld, work%ket(1, 1, 0), &
                    ld, 0.0_dp, work%intermediate, dha)
         DO k = 1, 3
            CALL DGEMM('T', 'N', na, nb, dha, 1.0_dp, work%bra(1, 1, k), ld, work%intermediate, &
                       dha, 0.0_dp, work%force(1, k), na)
         END DO

         CALL DGEMM('T', 'N', na, dhb, ha, 1.0_dp, work%bra(1, 1, 0), ld, work%auxiliary, &
                    ld, 0.0_dp, work%intermediate, na)
         DO k = 1, 6
            CALL DGEMM('N', 'N', na, nb, dhb, 1.0_dp, work%intermediate, na, work%ket(1, 1, k), &
                       ld, 0.0_dp, work%force(1, 6 + k), na)
         END DO
         DO k = 1, 3
            work%force(:nc, k + 3) = -(work%force(:nc, k) + work%force(:nc, k + 6) + work%force(:nc, k + 9))
         END DO
         derivatives(:nc, :12) = derivatives(:nc, :12) + work%force(:nc, :)

         IF (.NOT. work%virial .OR. density%norm == 0.0_dp) RETURN

         IF (.NOT. singleton .AND. density%virial_remaining > 0.0_dp) THEN
            DO k = 1, 3
               f_norm(k, 1) = NORM2(work%force(:nc, k))
               f_norm(k, 2) = NORM2(work%force(:nc, k + 9))
            END DO
            ref_norm = MATMUL(f_norm, TRANSPOSE(ABS(relative)))
            moment_norm = 0.0_dp
            DO j = 1, work%nherm
               moment_norm = moment_norm + work%moment_count(j)*moments(:, j)**2
            END DO
            moment_norm = SQRT(moment_norm)
            bra_norm = NORM2(work%bra(:ha, :na, 0))
            ! A translation shifts the ket expansion into distinct rows and preserves its norm.
            ket_norm = NORM2(work%ket(:hb, :nb, 0))
            DO m = 1, 3
               ref_norm(:, m) = ref_norm(:, m) + (bra_norm*ket_norm)*moment_norm(m)
            END DO
            bound = MAXVAL(ref_norm)
            ! Include roundoff in the componentwise bound before charging it to the budget.
            bound = bound*density%norm*(1.0_dp + 1.0E-12_dp)
            IF (bound <= density%virial_remaining) THEN
               density%virial_remaining = density%virial_remaining - bound
               RETURN
            END IF
         END IF
         IF (.NOT. density%weights_ready) CALL form_hermite_weights(density, dims)
         DO k = 1, 3
            force(k, 1) = DOT_PRODUCT(density%weight(:nc), work%force(:nc, k))
            force(k, 3) = DOT_PRODUCT(density%weight(:nc), work%force(:nc, k + 9))
            IF (singleton) THEN
               ket_force(k) = DOT_PRODUCT(density%weight(:nc), work%force(:nc, k + 6) + work%force(:nc, k + 9))
            END IF
         END DO
      END IF

      IF (singleton) THEN
         CALL real_to_scaled(relative(:, 1), abcd(:, 1), cell)
         CALL real_to_scaled(relative(:, 2), -abcd(:, 2), cell)
         CALL real_to_scaled(c_minus_b, records(1)%centers(:, 3) - records(1)%centers(:, 2), cell)
      END IF
      DO k = 1, 3
         image_virial(k, :) = force(k, 1)*relative(:, 1) + force(k, 3)*relative(:, 2)
         IF (singleton) image_virial(k, :) = image_virial(k, :) + ket_force(k)*c_minus_b
      END DO

      IF (.NOT. singleton) THEN
         ! Both ket centers translate together, so the ket derivative is an index shift.
         IF (.NOT. direct_force) THEN
            CALL DGEMM('N', 'N', ha, nb, na, 1.0_dp, work%bra(1, 1, 0), ld, &
                       density%weight, na, 0.0_dp, work%intermediate, ha)
            CALL project_hermite_virial(work, ha, hb, nb, projected)
         END IF
         p = work%order*(work%order + 1)*(work%order + 2)/6
         DO k = 1, 3
            DO j = 1, p
               image_virial(k, :) = image_virial(k, :) + projected(j)*moments(:, work%upper_index(k, j))
            END DO
         END DO
      END IF
      IF (direct_force .OR. singleton) THEN
         bound = MAXVAL(ABS(image_virial))*(1.0_dp + 1.0E-12_dp)
         IF (bound <= density%virial_remaining) THEN
            density%virial_remaining = density%virial_remaining - bound
            RETURN
         END IF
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
      CALL contract_reverse_projection(work, weight, ha, hb, na, nb, record%exponents, displacement, zero, &
                                       projected, internal)
      ! Stress and product-center translation use the same radial adjoints.
      p = work%order*(work%order + 1)*(work%order + 2)/6
      energy = -DOT_PRODUCT(projected(:p), zero(:p))
      DO k = 1, 3
         translation(k) = -DOT_PRODUCT(projected(:p), zero(work%upper_index(k, :p)))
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

      INTEGER                                            :: i, j, ld, ld_adjoint, p, t

      ld = SIZE(work%auxiliary, 1)
      ld_adjoint = SIZE(work%adjoint_radial, 1)
      p = work%order*(work%order + 1)*(work%order + 2)/6
      projected(:p) = 0.0_dp
      IF (work%bra_first) THEN
         DO i = 1, ha
            DO j = 1, hb
               work%auxiliary(j, i) = work%ket_sign(j)*zero(work%pair_index(i, j))
            END DO
         END DO
         CALL project_hermite_first(work%lower(1:2), work%upper(1:2), exponents(1:2), displacement(:, 1), &
                                    hb, ld, hb, work%auxiliary, work%intermediate)
         CALL reverse_hermite_second(work%lower(3:4), work%upper(3:4), exponents(3:4), displacement(:, 2), &
                                     na, hb, ld, 1, na, work%intermediate, weight, work%projection, internal(:, 2))
         CALL reverse_hermite_first(work%lower(1:2), work%upper(1:2), exponents(1:2), displacement(:, 1), &
                                    hb, ld, ld_adjoint, 1, ld, work%auxiliary, work%projection, work%adjoint_radial, internal(:, 1))
         DO j = 1, hb
            DO i = 1, ha
               t = work%pair_index(i, j)
               projected(t) = projected(t) - work%ket_sign(j)*work%adjoint_radial(j, i)
            END DO
         END DO
      ELSE
         DO j = 1, hb
            DO i = 1, ha
               work%auxiliary(i, j) = work%ket_sign(j)*zero(work%pair_index(i, j))
            END DO
         END DO
         CALL project_hermite_first(work%lower(3:4), work%upper(3:4), exponents(3:4), displacement(:, 2), &
                                    ha, ld, ha, work%auxiliary, work%intermediate)
         CALL reverse_hermite_second(work%lower(1:2), work%upper(1:2), exponents(1:2), displacement(:, 1), &
                                     nb, ha, ld, na, 1, work%intermediate, weight, work%projection, internal(:, 1))
         CALL reverse_hermite_first(work%lower(3:4), work%upper(3:4), exponents(3:4), displacement(:, 2), &
                                    ha, ld, ld_adjoint, 1, ld, work%auxiliary, work%projection, work%adjoint_radial, internal(:, 2))
         DO j = 1, hb
            DO i = 1, ha
               t = work%pair_index(i, j)
               projected(t) = projected(t) - work%ket_sign(j)*work%adjoint_radial(i, j)
            END DO
         END DO
      END IF
   END SUBROUTINE contract_reverse_projection

! **************************************************************************************************
!> \brief Project the density into signed sums over the total Hermite index.
!> \param work workspace with the intermediate bra density projection
!> \param ha ordinary bra Hermite dimension
!> \param hb ordinary ket Hermite dimension
!> \param nb Cartesian ket pair dimension
!> \param projected negative signed contraction grouped by the total Hermite index
! **************************************************************************************************
   SUBROUTINE project_hermite_virial(work, ha, hb, nb, projected)
      TYPE(eri4_hermite_workspace_type), INTENT(INOUT)   :: work
      INTEGER, INTENT(IN)                                :: ha, hb, nb
      REAL(dp), INTENT(OUT)                              :: projected(max_hermites)

      INTEGER                                            :: i, j, ld, p, t

      ld = SIZE(work%auxiliary, 1)
      CALL DGEMM('N', 'T', ha, hb, nb, 1.0_dp, work%intermediate, ha, work%ket(1, 1, 0), &
                 ld, 0.0_dp, work%auxiliary, ld)
      ! Raising the ket index flips its parity.
      p = work%order*(work%order + 1)*(work%order + 2)/6
      projected(:p) = 0.0_dp
      DO j = 1, hb
         DO i = 1, ha
            t = work%pair_index(i, j)
            projected(t) = projected(t) - work%ket_sign(j)*work%auxiliary(i, j)
         END DO
      END DO
   END SUBROUTINE project_hermite_virial

! **************************************************************************************************
!> \brief Gather one angular block of image-summed integrals and its screening maximum.
!> \param batch the accumulated Cartesian integrals
!> \param l angular momenta in original center order
!> \param ncart size of the angular block
!> \param eris the block in the contraction kernel order
!> \param eri_max maximum absolute value for Cartesian screening
! **************************************************************************************************
   SUBROUTINE extract_hermite_eris(batch, l, ncart, eris, eri_max)
      TYPE(eri4_hermite_batch_type), INTENT(IN)          :: batch
      INTEGER, INTENT(IN)                                :: l(4), ncart
      REAL(dp), INTENT(OUT)                              :: eris(ncart), eri_max

      INTEGER                                            :: i, start
      REAL(dp)                                           :: value

      start = batch%workspace%block_start(l(1), l(2), l(3), l(4)) - 1
      eri_max = 0.0_dp
!$OMP SIMD REDUCTION(MAX:eri_max)
      DO i = 1, ncart
         value = batch%cartesian(batch%workspace%cartesian_index(start + i), 1)
         eris(i) = value
         eri_max = MAX(eri_max, ABS(value))
      END DO
   END SUBROUTINE extract_hermite_eris

! **************************************************************************************************
!> \brief Extract one angular block and its screening maxima from the group sums.
!> \param batch the accumulated derivative blocks
!> \param l angular momenta in original center order
!> \param forces force block for the angular quartet
!> \param force_max force maximum for Cartesian screening
! **************************************************************************************************
   SUBROUTINE extract_hermite_derivatives(batch, l, forces, force_max)
      TYPE(eri4_hermite_batch_type), INTENT(IN)          :: batch
      INTEGER, INTENT(IN)                                :: l(4)
      REAL(dp), INTENT(OUT)                              :: forces(:, :), force_max

      INTEGER                                            :: i, k, ncart, start
      REAL(dp)                                           :: value

      IF (ALL(l == 0)) THEN
         forces(1, :) = batch%cartesian(1, :12)
         force_max = MAXVAL(ABS(forces))
         RETURN
      END IF

      ncart = SIZE(forces, 1)
      start = batch%workspace%block_start(l(1), l(2), l(3), l(4)) - 1
      force_max = 0.0_dp
      DO k = 1, 12
!$OMP SIMD REDUCTION(MAX:force_max)
         DO i = 1, ncart
            value = batch%cartesian(batch%workspace%cartesian_index(start + i), k)
            forces(i, k) = value
            force_max = MAX(force_max, ABS(value))
         END DO
      END DO
   END SUBROUTINE extract_hermite_derivatives

! **************************************************************************************************
!> \brief Backtransform each AO density block across the full shell-set angular range.
!> \param density transformed densities and exchange product terms
!> \param ao AO density in BD, BC, AD and AC order
!> \param factor exchange coefficient including quartet symmetry
!> \param lower first angular momentum of each shell set
!> \param upper last angular momentum of each shell set
!> \param np number of primitives per center
!> \param ns number of spherical functions per center
!> \param ca contraction data for A
!> \param cb contraction data for B
!> \param cc contraction data for C
!> \param cd contraction data for D
! **************************************************************************************************
   SUBROUTINE prepare_hermite_density(density, ao, factor, lower, upper, np, ns, ca, cb, cc, cd)
      TYPE(eri4_hermite_density_type), INTENT(OUT)       :: density
      TYPE(eri4_density_type), INTENT(IN)                :: ao
      REAL(dp), INTENT(IN)                               :: factor
      INTEGER, INTENT(IN)                                :: lower(4), upper(4), np(4), ns(4)
      TYPE(eri4_contraction_type), INTENT(IN), TARGET    :: ca(0:), cb(0:), cc(0:), cd(0:)

      INTEGER, PARAMETER                                 :: left(4) = [2, 2, 1, 1], &
                                                            right(4) = [4, 3, 4, 3]

      INTEGER                                            :: a, b, block, ip, jp, nc(4), ncol, ndens, &
                                                            nr, spin, t
      LOGICAL                                            :: all_s
      TYPE(eri4_density_basis_type)                      :: basis(4)

      all_s = ALL(upper == 0)
      nc = ncoset(upper) - ncoset(lower - 1)
      ndens = SIZE(ao%blocks, 3)
      IF (all_s) THEN
         ! The angular transform of a normalized s orbital is the identity.
         basis(1)%radial => ca(0)%weights
         basis(2)%radial => cb(0)%weights
         basis(3)%radial => cc(0)%weights
         basis(4)%radial => cd(0)%weights
         ALLOCATE (density%ssss(MAXVAL(np), MAXVAL(np), 4, ndens))
      ELSE
         ALLOCATE (basis(1)%values(nc(1)*np(1), ns(1)), basis(2)%values(nc(2)*np(2), ns(2)), &
                   basis(3)%values(nc(3)*np(3), ns(3)), basis(4)%values(nc(4)*np(4), ns(4)))
         CALL pack_hermite_basis(lower(1), upper(1), np(1), ca, basis(1)%values)
         CALL pack_hermite_basis(lower(2), upper(2), np(2), cb, basis(2)%values)
         CALL pack_hermite_basis(lower(3), upper(3), np(3), cc, basis(3)%values)
         CALL pack_hermite_basis(lower(4), upper(4), np(4), cd, basis(4)%values)
      END IF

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

      DO block = 1, 4
         a = left(block)
         b = right(block)
         IF (all_s) THEN
            DO t = 1, ndens
               CALL backtransform_ssss_density(ns(a), ns(b), np(a), np(b), basis(a)%radial, basis(b)%radial, &
                                               ao%blocks(:, block, t), density%ssss(:, :, block, t))
            END DO
            CYCLE
         END IF
         nr = nc(a)*np(a)
         ncol = nc(b)*np(b)
         ASSOCIATE (pair => density%pair(block))
            ALLOCATE (pair%values(nr, ncol, ndens), pair%norms(np(a), np(b), ndens))
            DO t = 1, ndens
               pair%values(:, :, t) = MATMUL(MATMUL(basis(a)%values, &
                                                    RESHAPE(ao%blocks(:ns(a)*ns(b), block, t), [ns(a), ns(b)])), &
                                             TRANSPOSE(basis(b)%values))
               DO jp = 1, np(b)
                  DO ip = 1, np(a)
                     pair%norms(ip, jp, t) = NORM2(pair%values((ip - 1)*nc(a) + 1:ip*nc(a), &
                                                               (jp - 1)*nc(b) + 1:jp*nc(b), t))
                  END DO
               END DO
            END DO
         END ASSOCIATE
      END DO
      IF (.NOT. all_s) ALLOCATE (density%weight(PRODUCT(nc)))
   END SUBROUTINE prepare_hermite_density

! **************************************************************************************************
!> \brief Pack the separable radial and angular coefficients in primitive Cartesian by AO order.
!> \param lower minimum angular momentum
!> \param upper maximum angular momentum
!> \param np number of primitives
!> \param contraction angular and radial coefficients
!> \param basis packed transform
! **************************************************************************************************
   SUBROUTINE pack_hermite_basis(lower, upper, np, contraction, basis)
      INTEGER, INTENT(IN)                                :: lower, upper, np
      TYPE(eri4_contraction_type), INTENT(IN)            :: contraction(0:)
      REAL(dp), INTENT(OUT)                              :: basis(:, :)

      INTEGER                                            :: cfirst, l, nc, ncart, ns, p, q, sfirst

      ncart = ncoset(upper) - ncoset(lower - 1)
      basis = 0.0_dp
      sfirst = 1
      DO l = lower, upper
         nc = nco(l)
         ns = nso(l)
         ASSOCIATE (shell => contraction(l))
            DO q = 1, SIZE(shell%weights, 1)
               DO p = 1, np
                  cfirst = (p - 1)*ncart + ncoset(l - 1) - ncoset(lower - 1) + 1
                  basis(cfirst:cfirst + nc - 1, sfirst:sfirst + ns - 1) = shell%weights(q, p)*shell%angular
               END DO
               sfirst = sfirst + ns
            END DO
         END ASSOCIATE
      END DO
   END SUBROUTINE pack_hermite_basis

! **************************************************************************************************
!> \brief Select primitive density subblocks and bound the exchange weight norm.
!> \param density prepared shell-set density
!> \param primitive indices of the four primitives
!> \param ncart Cartesian size of each primitive
!> \param force_budget maximum omitted force from this primitive quartet
!> \param virial_budget maximum omitted cell derivative from this primitive quartet
! **************************************************************************************************
   SUBROUTINE select_hermite_density(density, primitive, ncart, force_budget, virial_budget)
      TYPE(eri4_hermite_density_type), INTENT(INOUT)     :: density
      INTEGER, INTENT(IN)                                :: primitive(4), ncart(4)
      REAL(dp), INTENT(IN)                               :: force_budget, virial_budget

      INTEGER                                            :: a, b, c, d, r, s, t

      a = primitive(1)
      b = primitive(2)
      c = primitive(3)
      d = primitive(4)
      density%offset = (primitive - 1)*ncart
      density%force_remaining = force_budget
      density%virial_remaining = virial_budget
      density%weights_ready = .FALSE.
      density%norm = 0.0_dp
      DO t = 1, density%nterms
         r = density%lhs(t)
         s = density%rhs(t)
         density%norm = density%norm + density%pair(4)%norms(a, c, r)*density%pair(1)%norms(b, d, s) + &
                        density%pair(3)%norms(a, d, r)*density%pair(2)%norms(b, c, s)
      END DO
      density%norm = ABS(density%factor)*density%norm
   END SUBROUTINE select_hermite_density

! **************************************************************************************************
!> \brief Build the exchange weights only after a displacement group passes screening.
!> \param density selected primitive density
!> \param dims Cartesian block sizes
! **************************************************************************************************
   SUBROUTINE form_hermite_weights(density, dims)
      TYPE(eri4_hermite_density_type), INTENT(INOUT)     :: density
      INTEGER, INTENT(IN)                                :: dims(4)

      INTEGER                                            :: a, b, c, d, first(4), i, last(4), r, s, t
      REAL(dp)                                           :: weight

      first = density%offset + 1
      last = density%offset + dims
      i = 0
      ASSOCIATE (bd => density%pair(1)%values, bc => density%pair(2)%values, &
                 ad => density%pair(3)%values, ac => density%pair(4)%values)
         DO d = first(4), last(4)
            DO c = first(3), last(3)
               DO b = first(2), last(2)
                  DO a = first(1), last(1)
                     weight = 0.0_dp
                     DO t = 1, density%nterms
                        r = density%lhs(t)
                        s = density%rhs(t)
                        weight = weight + ac(a, c, r)*bd(b, d, s) + ad(a, d, r)*bc(b, c, s)
                     END DO
                     i = i + 1
                     density%weight(i) = density%factor*weight
                  END DO
               END DO
            END DO
         END DO
      END ASSOCIATE
      density%weights_ready = .TRUE.
   END SUBROUTINE form_hermite_weights

! **************************************************************************************************
!> \brief Backtransform a two-center s-shell density block using radial coefficients.
!> \param na left AO count
!> \param nb right AO count
!> \param np left primitive count
!> \param nq right primitive count
!> \param wa left radial coefficients
!> \param wb right radial coefficients
!> \param ao AO density block
!> \param primitive resulting primitive density block
! **************************************************************************************************
   SUBROUTINE backtransform_ssss_density(na, nb, np, nq, wa, wb, ao, primitive)
      INTEGER, INTENT(IN)                                :: na, nb, np, nq
      REAL(dp), INTENT(IN)                               :: wa(na, np), wb(nb, nq), ao(na, nb)
      REAL(dp), INTENT(OUT)                              :: primitive(:, :)

      INTEGER                                            :: a, b, i, j
      REAL(dp)                                           :: intermediate(np, nb)

      DO b = 1, nb
         DO i = 1, np
            intermediate(i, b) = DOT_PRODUCT(wa(:, i), ao(:, b))
         END DO
      END DO
      DO j = 1, nq
         primitive(:np, j) = intermediate(:, 1)*wb(1, j)
         DO a = 2, nb
            primitive(:np, j) = primitive(:np, j) + intermediate(:, a)*wb(a, j)
         END DO
      END DO
   END SUBROUTINE backtransform_ssss_density

! **************************************************************************************************
!> \brief Exchange weight of a single all-s primitive quartet.
!> \param density backtransformed shell-set density
!> \param a primitive index at center A
!> \param b primitive index at center B
!> \param c primitive index at center C
!> \param d primitive index at center D
!> \return exchange weight including the exchange coefficient
! **************************************************************************************************
   PURE FUNCTION ssss_density_weight(density, a, b, c, d) RESULT(weight)
      TYPE(eri4_hermite_density_type), INTENT(IN)        :: density
      INTEGER, INTENT(IN)                                :: a, b, c, d
      REAL(dp)                                           :: weight

      INTEGER                                            :: r, s, t

      weight = 0.0_dp
      ASSOCIATE (p => density%ssss)
         DO t = 1, density%nterms
            r = density%lhs(t)
            s = density%rhs(t)
            weight = weight + p(a, c, 4, r)*p(b, d, 1, s) + p(a, d, 3, r)*p(b, c, 2, s)
         END DO
      END ASSOCIATE
      weight = weight*density%factor
   END FUNCTION ssss_density_weight

END MODULE four_center_integral_derivatives
