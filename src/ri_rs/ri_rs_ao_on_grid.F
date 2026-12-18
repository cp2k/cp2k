!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Values ϕ_μ(r_l) of the atomic orbitals on the RI-RS grid and the support radii of the
!>        AO and RI basis functions that cut them off.
! **************************************************************************************************
MODULE ri_rs_ao_on_grid
   USE atomic_kind_types,               ONLY: get_atomic_kind_set
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell,&
                                              pbc
   USE kinds,                           ONLY: dp
   USE orbital_pointers,                ONLY: indco,&
                                              ncoset
   USE physcon,                         ONLY: angstrom
   USE ri_rs_types,                     ONLY: ri_rs_env
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_ao_on_grid'

   PUBLIC :: evaluate_ao_basis_on_grid, min_screening_exponent, &
             compute_ao_and_ri_support_radii, lattice_images_in_range

CONTAINS

! **************************************************************************************************
!> \brief Evaluate one explicitly supplied contracted Gaussian basis on Cartesian points, and
!>        optionally the grid-coordinate derivatives. For the displacement d = r_l − R_A,
!>          ϕ_μ(r_l) = Σ_(p,c) S_(pc,μ) d_x^lx d_y^ly d_z^lz exp(−ζ_p |d|²),
!>          ∂ϕ_μ(r_l)/∂r_(l,α) = Σ_(p,c) S_(pc,μ) exp(−ζ_p |d|²) [∂P_c/∂d_α − 2 ζ_p d_α P_c],
!>        P_c = d_x^lx d_y^ly d_z^lz.
!> \param phi AO values ϕ_μ(r_l), accumulated into phi(l,μ).
!> \param grid_points Cartesian grid points, indexed (α,l).
!> \param basis Contracted Gaussian basis to evaluate.
!> \param source_position Centre of the basis.
!> \param cell Simulation cell defining minimum-image or image-summed displacements.
!> \param dphi Optional AO derivatives, accumulated into dphi(α,l,μ).
!> \param cutoff_squared Optional squared AO cutoff radius.
!> \param periodic_images Sum all images h n along periodic axes with |d − h n| inside the cutoff
!>        (lattice_images_in_range; cutoff_squared required), only image 0 along other axes.
!> \param minimum_image Wrap displacements into the cell (default true); disable for explicit images.
! **************************************************************************************************
   SUBROUTINE evaluate_ao_basis_on_grid(phi, grid_points, basis, source_position, cell, &
                                        dphi, cutoff_squared, periodic_images, minimum_image)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: phi
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: grid_points
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: source_position
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: dphi
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: cutoff_squared
      LOGICAL, INTENT(IN), OPTIONAL                      :: periodic_images, minimum_image

      INTEGER                                            :: first_sgf, ialpha, ico, iend_co, ipgf, &
                                                            ipoint, irow, iset, isgf, ishell, &
                                                            istart_co, ix, iy, iz, l, last_sgf, &
                                                            lx, ly, lz, n_cart_total
      INTEGER, DIMENSION(3)                              :: n_hi, n_lo
      LOGICAL                                            :: sum_images, use_minimum_image
      REAL(KIND=dp) :: exponent, exponential, hmat(3, 3), polynomial, polynomial_derivative(3), &
         radius2, relative(3), relative_raw(3), weight

      CPASSERT(ASSOCIATED(basis))
      CPASSERT(SIZE(grid_points, 1) == 3)
      CPASSERT(SIZE(phi, 1) == SIZE(grid_points, 2))
      IF (PRESENT(dphi)) THEN
         CPASSERT(SIZE(dphi, 1) == 3)
         CPASSERT(SIZE(dphi, 2) == SIZE(phi, 1))
         CPASSERT(SIZE(dphi, 3) == SIZE(phi, 2))
      END IF

      use_minimum_image = .TRUE.
      IF (PRESENT(minimum_image)) use_minimum_image = minimum_image
      sum_images = .FALSE.
      IF (PRESENT(periodic_images)) sum_images = periodic_images
      hmat = 0.0_dp
      IF (sum_images) THEN
         CPASSERT(PRESENT(cutoff_squared))
         CALL get_cell(cell, h=hmat)
      END IF
      n_lo = 0
      n_hi = 0

      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(phi, dphi, grid_points, cell, basis, source_position, cutoff_squared, ncoset, indco) &
      !$OMP SHARED(sum_images, hmat, use_minimum_image) &
      !$OMP PRIVATE(ipoint, relative, radius2, iset, n_cart_total, ishell, l, istart_co, &
      !$OMP         iend_co, first_sgf, last_sgf, ipgf, exponent, exponential, isgf, ico, &
      !$OMP         irow, weight, lx, ly, lz, polynomial, polynomial_derivative, ialpha, &
      !$OMP         relative_raw, ix, iy, iz) FIRSTPRIVATE(n_lo, n_hi)
      DO ipoint = 1, SIZE(grid_points, 2)
         relative_raw = grid_points(:, ipoint) - source_position
         IF (.NOT. sum_images .AND. use_minimum_image) relative_raw = pbc(relative_raw, cell)
         ! all images d − h n with |d − h n| ≤ r_AO, not only the nearest ones (r_AO > cell)
         IF (sum_images) CALL lattice_images_in_range(cell, -relative_raw, SQRT(cutoff_squared), &
                                                      n_lo, n_hi)
         DO ix = n_lo(1), n_hi(1)
         DO iy = n_lo(2), n_hi(2)
         DO iz = n_lo(3), n_hi(3)
            relative = relative_raw
            IF (sum_images) relative = relative_raw - MATMUL(hmat, REAL([ix, iy, iz], dp))
            radius2 = DOT_PRODUCT(relative, relative)
            IF (PRESENT(cutoff_squared)) THEN
               IF (radius2 > cutoff_squared) CYCLE
            END IF

            DO iset = 1, basis%nset
               n_cart_total = ncoset(basis%lmax(iset))
               DO ishell = 1, basis%nshell(iset)
                  l = basis%l(ishell, iset)
                  istart_co = ncoset(l - 1) + 1
                  iend_co = ncoset(l)
                  first_sgf = basis%first_sgf(ishell, iset)
                  last_sgf = basis%last_sgf(ishell, iset)
                  DO ipgf = 1, basis%npgf(iset)
                     exponent = basis%zet(ipgf, iset)
                     exponential = EXP(-exponent*radius2)
                     DO isgf = first_sgf, last_sgf
                        DO ico = istart_co, iend_co
                           irow = (ipgf - 1)*n_cart_total + ico
                           weight = basis%sphi(irow, isgf)
                           lx = indco(1, ico)
                           ly = indco(2, ico)
                           lz = indco(3, ico)
                           polynomial = relative(1)**lx*relative(2)**ly*relative(3)**lz
                           phi(ipoint, isgf) = phi(ipoint, isgf) + weight*polynomial*exponential

                           IF (PRESENT(dphi)) THEN
                              polynomial_derivative = 0.0_dp
                              IF (lx > 0) polynomial_derivative(1) = REAL(lx, dp)*relative(1)**(lx - 1)* &
                                                                     relative(2)**ly*relative(3)**lz
                              IF (ly > 0) polynomial_derivative(2) = REAL(ly, dp)*relative(1)**lx* &
                                                                     relative(2)**(ly - 1)*relative(3)**lz
                              IF (lz > 0) polynomial_derivative(3) = REAL(lz, dp)*relative(1)**lx* &
                                                                     relative(2)**ly*relative(3)**(lz - 1)
                              DO ialpha = 1, 3
                                 dphi(ialpha, ipoint, isgf) = dphi(ialpha, ipoint, isgf) + weight*exponential* &
                                                              (polynomial_derivative(ialpha) - &
                                                               2.0_dp*exponent*relative(ialpha)*polynomial)
                              END DO
                           END IF
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO
         END DO
         END DO
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE evaluate_ao_basis_on_grid

! **************************************************************************************************
!> \brief Range of the lattice images h n of a vector d within a radius r along the periodic axes,
!>          |d + h n| ≤ r  ⇒  |s_i + n_i| ≤ r |b_i|,   s = h⁻¹ d,  b_i the rows of h⁻¹,
!>        so n_i ∈ [⌊−s_i − r |b_i|⌋, ⌈−s_i + r |b_i|⌉] (a superset; the caller applies its own
!>        distance test) and n_i = 0 along the non-periodic axes. Loops from n_lo to n_hi keep
!>        the ascending order of the nearest-image loops −1..1.
!> \param cell simulation cell
!> \param displacement d (bohr)
!> \param radius r (bohr)
!> \param n_lo smallest n_i
!> \param n_hi largest n_i
! **************************************************************************************************
   SUBROUTINE lattice_images_in_range(cell, displacement, radius, n_lo, n_hi)
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: displacement
      REAL(KIND=dp), INTENT(IN)                          :: radius
      INTEGER, DIMENSION(3), INTENT(OUT)                 :: n_lo, n_hi

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: s, w

      n_lo = 0
      n_hi = 0
      DO i = 1, 3
         IF (cell%perd(i) == 0) CYCLE
         s = DOT_PRODUCT(cell%h_inv(i, :), displacement)
         w = radius*NORM2(cell%h_inv(i, :))
         n_lo(i) = FLOOR(-s - w)
         n_hi(i) = CEILING(-s + w)
      END DO

   END SUBROUTINE lattice_images_in_range

! **************************************************************************************************
!> \brief Compute per-atom AO and RI basis radii from the most diffuse Gaussian
!>        primitive in the AO ("ORB") and RI auxiliary ("RI_AUX") basis sets.
!>        Stores per-atom screening radii in ri_rs and prints a per-kind table.
!>        Radius: r_kind = sqrt(-log(eps_filter)/α_min_kind).
!> \param ri_rs RI-RS geometry references and screening radii
!> \param basis_set_AO AO basis sets, one per atomic kind
!> \param basis_set_RI auxiliary basis sets, one per atomic kind
!> \param eps screening threshold
!> \param unit_nr output unit
! **************************************************************************************************
   SUBROUTINE compute_ao_and_ri_support_radii(ri_rs, basis_set_AO, basis_set_RI, eps, unit_nr)
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:), basis_set_RI(:)
      REAL(KIND=dp), INTENT(IN)                          :: eps
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_ao_and_ri_support_radii'

      INTEGER                                            :: handle, ikind, nkind
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: radius_ao_kind, radius_ri_kind

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(ri_rs%atomic_kind_set))
      CPASSERT(ASSOCIATED(ri_rs%particle_set))
      CPASSERT(0.0_dp < eps .AND. eps < 1.0_dp)
      nkind = SIZE(ri_rs%atomic_kind_set)

      ALLOCATE (radius_ao_kind(nkind), radius_ri_kind(nkind))
      DO ikind = 1, nkind
         radius_ao_kind(ikind) = SQRT(-LOG(eps)/min_screening_exponent(basis_set_AO(ikind)%gto_basis_set%zet))
         radius_ri_kind(ikind) = SQRT(-LOG(eps)/min_screening_exponent(basis_set_RI(ikind)%gto_basis_set%zet))
      END DO

      CALL get_atomic_kind_set(atomic_kind_set=ri_rs%atomic_kind_set, kind_of=kind_of)
      ALLOCATE (ri_rs%radius_ao_per_atom(SIZE(kind_of)), ri_rs%radius_ri_per_atom(SIZE(kind_of)))
      ri_rs%radius_ao_per_atom(:) = radius_ao_kind(kind_of)
      ri_rs%radius_ri_per_atom(:) = radius_ri_kind(kind_of)

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') 'RI-RS basis radii (Å):'
         WRITE (unit_nr, '(T4,A6,2X,A4,2A14)') 'Kind', 'Elem', 'r_AO (Å)', 'r_RI (Å)'
         DO ikind = 1, nkind
            WRITE (unit_nr, '(T4,I6,2X,A4,2F14.4)') &
               ikind, &
               ri_rs%atomic_kind_set(ikind)%element_symbol, &
               radius_ao_kind(ikind)*angstrom, &
               radius_ri_kind(ikind)*angstrom
         END DO
         WRITE (unit_nr, '(A)') ' '
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_ao_and_ri_support_radii

! **************************************************************************************************
!> \brief Smallest Gaussian exponent above the cutoff used to estimate screening radii.
!> \param zet Primitive Gaussian exponents, including unused entries of contracted sets.
!> \return The smallest qualifying exponent, or HUGE if none qualifies.
! **************************************************************************************************
   PURE FUNCTION min_screening_exponent(zet) RESULT(alpha)
      REAL(KIND=dp), INTENT(IN)                          :: zet(:, :)
      REAL(KIND=dp)                                      :: alpha

      alpha = MINVAL(zet, MASK=zet > 1.0E-3_dp)
   END FUNCTION min_screening_exponent

END MODULE ri_rs_ao_on_grid
