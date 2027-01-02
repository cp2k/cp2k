!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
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

   ! vectors for which evaluate_ao_basis_on_grid computes the functions at the same time
   INTEGER, PARAMETER, PRIVATE                          :: n_vectors_per_batch = 64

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
!> \param periodic_images Sum all images within the cutoff along periodic axes (needs cutoff_squared).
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

      INTEGER                                            :: i_batch, ipoint, ix, iy, iz, n_batch, &
                                                            n_points, n_vectors, nsgf
      INTEGER, DIMENSION(3)                              :: n_hi, n_lo
      INTEGER, DIMENSION(n_vectors_per_batch)            :: point_of_vector
      LOGICAL                                            :: sum_images, use_minimum_image
      REAL(KIND=dp)                                      :: hmat(3, 3), radius2_max, relative(3), &
                                                            relative_raw(3)
      REAL(KIND=dp), ALLOCATABLE                         :: dvalues(:, :, :), values(:, :)
      REAL(KIND=dp), DIMENSION(n_vectors_per_batch, 3)   :: vectors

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
      radius2_max = HUGE(0.0_dp)
      IF (PRESENT(cutoff_squared)) radius2_max = cutoff_squared
      hmat = 0.0_dp
      IF (sum_images) THEN
         CPASSERT(PRESENT(cutoff_squared))
         CALL get_cell(cell, h=hmat)
      END IF
      n_lo = 0
      n_hi = 0
      nsgf = basis%nsgf
      n_points = SIZE(grid_points, 2)
      n_batch = (n_points + n_vectors_per_batch - 1)/n_vectors_per_batch

      ! the vectors d inside the cutoff are collected, and the functions are evaluated for
      ! n_vectors_per_batch of them at a time; a thread has the points of a batch for itself
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(basis, cell, dphi, grid_points, hmat, n_batch, n_points, nsgf, phi, radius2_max) &
      !$OMP SHARED(source_position, sum_images, use_minimum_image) &
      !$OMP PRIVATE(dvalues, i_batch, ipoint, ix, iy, iz, n_vectors, point_of_vector) &
      !$OMP PRIVATE(relative, relative_raw, values, vectors) FIRSTPRIVATE(n_hi, n_lo)
      ALLOCATE (values(n_vectors_per_batch, nsgf))
      IF (PRESENT(dphi)) ALLOCATE (dvalues(n_vectors_per_batch, 3, nsgf))
      !$OMP DO SCHEDULE(STATIC)
      DO i_batch = 1, n_batch
         n_vectors = 0
         DO ipoint = (i_batch - 1)*n_vectors_per_batch + 1, MIN(i_batch*n_vectors_per_batch, n_points)
            relative_raw = grid_points(:, ipoint) - source_position
            IF (.NOT. sum_images .AND. use_minimum_image) relative_raw = pbc(relative_raw, cell)
            ! all images d − h n with |d − h n| ≤ r_AO
            IF (sum_images) CALL lattice_images_in_range(cell, -relative_raw, SQRT(radius2_max), &
                                                         n_lo, n_hi)
            DO ix = n_lo(1), n_hi(1)
            DO iy = n_lo(2), n_hi(2)
            DO iz = n_lo(3), n_hi(3)
               relative = relative_raw
               IF (sum_images) relative = relative_raw - MATMUL(hmat, REAL([ix, iy, iz], dp))
               IF (DOT_PRODUCT(relative, relative) > radius2_max) CYCLE
               n_vectors = n_vectors + 1
               vectors(n_vectors, :) = relative
               point_of_vector(n_vectors) = ipoint
               IF (n_vectors == n_vectors_per_batch) THEN
                  CALL add_functions_at_vectors(basis, n_vectors, vectors, point_of_vector, values, &
                                                phi, dvalues, dphi)
                  n_vectors = 0
               END IF
            END DO
            END DO
            END DO
         END DO
         IF (n_vectors > 0) THEN
            CALL add_functions_at_vectors(basis, n_vectors, vectors, point_of_vector, values, &
                                          phi, dvalues, dphi)
         END IF
      END DO
      !$OMP END DO
      !$OMP END PARALLEL
   END SUBROUTINE evaluate_ao_basis_on_grid

! **************************************************************************************************
!> \brief Add the values, and optionally the derivatives, of all functions of a basis for a batch of
!>        vectors d (evaluate_ao_basis_on_grid) to the grid points of the vectors:
!>
!>          ϕ_μ(d) = Σ_c P_c(d) Σ_p S_(pc,μ) exp(−ζ_p |d|²).
!>
!>        Every step is a loop over the vectors of the batch.
!> \param basis contracted Gaussian basis
!> \param n_vectors number of vectors
!> \param vectors d, indexed (vector, α)
!> \param point_of_vector grid point of each vector
!> \param values work array, indexed (vector, μ)
!> \param phi ϕ_μ is added, indexed (point, μ)
!> \param dvalues work array of the derivatives, indexed (vector, α, μ)
!> \param dphi ∂ϕ_μ/∂d_α is added, indexed (α, point, μ)
! **************************************************************************************************
   SUBROUTINE add_functions_at_vectors(basis, n_vectors, vectors, point_of_vector, values, phi, &
                                       dvalues, dphi)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      INTEGER, INTENT(IN)                                :: n_vectors
      REAL(KIND=dp), INTENT(IN) :: vectors(n_vectors_per_batch, 3)
      INTEGER, INTENT(IN) :: point_of_vector(n_vectors_per_batch)
      REAL(KIND=dp), INTENT(INOUT)                       :: values(:, :), phi(:, :)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: dvalues(:, :, :), dphi(:, :, :)

      INTEGER                                            :: i, ialpha, ico, ipgf, irow, iset, isgf, &
                                                            ishell, l, lmax, lxyz(3), n_cart_total
      LOGICAL                                            :: used
      REAL(KIND=dp) :: monomial(n_vectors_per_batch), monomial_derivative(n_vectors_per_batch), &
         radial(n_vectors_per_batch), radial_zeta(n_vectors_per_batch), &
         radius2(n_vectors_per_batch), weight, zeta, &
         powers(n_vectors_per_batch, 3, 0:MAXVAL(basis%lmax)), &
         gaussians(n_vectors_per_batch, MAXVAL(basis%npgf))

      radius2(1:n_vectors) = vectors(1:n_vectors, 1)**2 + vectors(1:n_vectors, 2)**2 + &
                             vectors(1:n_vectors, 3)**2
      lmax = MAXVAL(basis%lmax)
      powers(:, :, 0) = 1.0_dp
      DO l = 1, lmax
         powers(1:n_vectors, :, l) = powers(1:n_vectors, :, l - 1)*vectors(1:n_vectors, :)
      END DO
      values(:, :) = 0.0_dp
      IF (PRESENT(dphi)) dvalues(:, :, :) = 0.0_dp

      DO iset = 1, basis%nset
         n_cart_total = ncoset(basis%lmax(iset))
         DO ipgf = 1, basis%npgf(iset)
            zeta = basis%zet(ipgf, iset)
            DO i = 1, n_vectors
               gaussians(i, ipgf) = EXP(-zeta*radius2(i))
            END DO
         END DO
         DO ishell = 1, basis%nshell(iset)
            l = basis%l(ishell, iset)
            DO isgf = basis%first_sgf(ishell, iset), basis%last_sgf(ishell, iset)
               DO ico = ncoset(l - 1) + 1, ncoset(l)
                  radial(1:n_vectors) = 0.0_dp
                  radial_zeta(1:n_vectors) = 0.0_dp
                  used = .FALSE.
                  DO ipgf = 1, basis%npgf(iset)
                     irow = (ipgf - 1)*n_cart_total + ico
                     weight = basis%sphi(irow, isgf)
                     IF (weight == 0.0_dp) CYCLE
                     used = .TRUE.
                     radial(1:n_vectors) = radial(1:n_vectors) + weight*gaussians(1:n_vectors, ipgf)
                     IF (PRESENT(dphi)) THEN
                        radial_zeta(1:n_vectors) = radial_zeta(1:n_vectors) + &
                                                   2.0_dp*basis%zet(ipgf, iset)*weight* &
                                                   gaussians(1:n_vectors, ipgf)
                     END IF
                  END DO
                  IF (.NOT. used) CYCLE
                  lxyz(:) = indco(:, ico)
                  monomial(1:n_vectors) = powers(1:n_vectors, 1, lxyz(1))* &
                                          powers(1:n_vectors, 2, lxyz(2))* &
                                          powers(1:n_vectors, 3, lxyz(3))
                  values(1:n_vectors, isgf) = values(1:n_vectors, isgf) + &
                                              monomial(1:n_vectors)*radial(1:n_vectors)
                  IF (.NOT. PRESENT(dphi)) CYCLE
                  ! ∂/∂d_α of P_c(d) exp(−ζ_p |d|²)
                  DO ialpha = 1, 3
                     dvalues(1:n_vectors, ialpha, isgf) = dvalues(1:n_vectors, ialpha, isgf) - &
                                                          vectors(1:n_vectors, ialpha)* &
                                                          monomial(1:n_vectors)*radial_zeta(1:n_vectors)
                     lxyz(:) = indco(:, ico)
                     IF (lxyz(ialpha) == 0) CYCLE
                     lxyz(ialpha) = lxyz(ialpha) - 1
                     monomial_derivative(1:n_vectors) = REAL(lxyz(ialpha) + 1, dp)* &
                                                        powers(1:n_vectors, 1, lxyz(1))* &
                                                        powers(1:n_vectors, 2, lxyz(2))* &
                                                        powers(1:n_vectors, 3, lxyz(3))
                     dvalues(1:n_vectors, ialpha, isgf) = dvalues(1:n_vectors, ialpha, isgf) + &
                                                          monomial_derivative(1:n_vectors)* &
                                                          radial(1:n_vectors)
                  END DO
               END DO
            END DO
         END DO
      END DO

      DO isgf = 1, basis%nsgf
         DO i = 1, n_vectors
            phi(point_of_vector(i), isgf) = phi(point_of_vector(i), isgf) + values(i, isgf)
         END DO
         IF (.NOT. PRESENT(dphi)) CYCLE
         DO i = 1, n_vectors
            dphi(:, point_of_vector(i), isgf) = dphi(:, point_of_vector(i), isgf) + dvalues(i, :, isgf)
         END DO
      END DO

   END SUBROUTINE add_functions_at_vectors

! **************************************************************************************************
!> \brief Index range of the lattice images h n with |d + h n| ≤ r (a superset; n_i = 0 along non-periodic axes),
!>          n_i ∈ [⌊−s_i − r |b_i|⌋, ⌈−s_i + r |b_i|⌉],   s = h⁻¹ d,  b_i the rows of h⁻¹.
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
