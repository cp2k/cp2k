!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Atomic orbitals ϕ_μ(r - R) of all lattice images R of the atoms at a few neighbouring
!>        points r, and the sum of products of atomic orbitals
!>
!>          f_l(r_g + S) = Σ_μ Σ_R ϕ_μ(r_l - R) ϕ_μ(r_g + S - R)
!>
!>        with an RI-RS grid point r_l, an integration point r_g of one unit cell and the lattice
!>        translations R and S, as a direct sum over the images. In large unit cells, few images are within the radius of
!>        the atomic orbitals around both points, and the direct sum is faster than the Fourier
!>        transform over the lattice translations in ri_rs_kp_compute_d_lP_fft.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_ao_images
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE kinds,                           ONLY: dp
   USE particle_types,                  ONLY: particle_type
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid,&
                                              lattice_images_in_range
   USE ri_rs_kp_types,                  ONLY: ao_images_type,&
                                              ri_rs_kp_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_ao_images'

   ! |Σ_μ ϕ_μ(r_l - R) ϕ_μ(r_g + S - R)| of an atom is neglected if its product with the bound of
   ! |f_l(r_g + S)|, the sum over all atoms and R, is below this fraction of EPS_FILTER, because
   ! d_lP and its derivative contain f_l quadratically. ϕ_μ(r_l - R) is in units of the norm of all
   ! atomic orbitals at r_l.
   REAL(KIND=dp), PARAMETER :: neglected_fraction = 1.0E-6_dp

   PUBLIC :: add_dE_dphi_of_ao_images, add_gradient_of_ao_images, cells_within_radius, &
             evaluate_ao_images, f_l_from_ao_images, number_of_ao_images

CONTAINS

! **************************************************************************************************
!> \brief Cells R with |displacement - R| <= radius.
!> \param cell simulation cell
!> \param displacement ...
!> \param radius ...
!> \param cells integer cell vectors R in the first n_cells columns
!> \param n_cells number of the cells
! **************************************************************************************************
   SUBROUTINE cells_within_radius(cell, displacement, radius, cells, n_cells)
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), INTENT(IN)                          :: displacement(3), radius
      INTEGER, ALLOCATABLE, INTENT(INOUT)                :: cells(:, :)
      INTEGER, INTENT(OUT)                               :: n_cells

      INTEGER                                            :: first(3), i1, i2, i3, last(3), max_cells

      CALL lattice_images_in_range(cell, -displacement, radius, first, last)
      max_cells = PRODUCT(last - first + 1)
      IF (ALLOCATED(cells)) THEN
         IF (SIZE(cells, 2) < max_cells) DEALLOCATE (cells)
      END IF
      IF (.NOT. ALLOCATED(cells)) ALLOCATE (cells(3, max_cells))
      n_cells = 0
      DO i3 = first(3), last(3)
         DO i2 = first(2), last(2)
            DO i1 = first(1), last(1)
               IF (NORM2(displacement - MATMUL(cell%hmat, REAL([i1, i2, i3], dp))) > radius) CYCLE
               n_cells = n_cells + 1
               cells(:, n_cells) = [i1, i2, i3]
            END DO
         END DO
      END DO

   END SUBROUTINE cells_within_radius

! **************************************************************************************************
!> \brief Number of images of an atom within the radius of its atomic orbitals around a point,
!>        averaged over points at the positions of all atoms.
!> \param ri_rs_kp RI-RS k-point data
!> \param i_atom ...
!> \param radius radius of the atomic orbitals of the atom
!> \return ...
! **************************************************************************************************
   FUNCTION number_of_ao_images(ri_rs_kp, i_atom, radius) RESULT(n_images)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: i_atom
      REAL(KIND=dp), INTENT(IN)                          :: radius
      REAL(KIND=dp)                                      :: n_images

      INTEGER                                            :: j_atom, n_cells
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      cell => ri_rs_kp%ri_rs%cell
      particle_set => ri_rs_kp%ri_rs%particle_set
      n_images = 0.0_dp
      DO j_atom = 1, ri_rs_kp%ri_rs%n_atom
         CALL cells_within_radius(cell, pbc(particle_set(j_atom)%r, cell) - &
                                  pbc(particle_set(i_atom)%r, cell), &
                                  radius, cells, n_cells)
         n_images = n_images + REAL(n_cells, dp)/ri_rs_kp%ri_rs%n_atom
      END DO

   END FUNCTION number_of_ao_images

! **************************************************************************************************
!> \brief ϕ_μ(r - R) of all images R within the radius of the atomic orbitals around the points r.
!> \param ri_rs_kp RI-RS k-point data
!> \param points neighbouring points r, indexed (Cartesian direction, point)
!> \param images ...
!> \param radius distance from every atom beyond which its atomic orbitals are zero
!> \param unit_of_norm unit of the norms in images%largest_norm for every point
! **************************************************************************************************
   SUBROUTINE evaluate_ao_images(ri_rs_kp, points, images, radius, unit_of_norm)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: points(:, :)
      TYPE(ao_images_type), INTENT(OUT)                  :: images
      REAL(KIND=dp), INTENT(IN)                          :: radius(:)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: unit_of_norm(:)

      INTEGER                                            :: first, i_atom, i_cell, i_image, last, &
                                                            n_ao, n_atom, n_cells
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      REAL(KIND=dp)                                      :: center(3), points_center(3), &
                                                            points_radius
      REAL(KIND=dp), ALLOCATABLE                         :: lower(:), norms(:), upper(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      cell => ri_rs_kp%ri_rs%cell
      particle_set => ri_rs_kp%ri_rs%particle_set
      n_atom = ri_rs_kp%ri_rs%n_atom
      ALLOCATE (lower, SOURCE=MINVAL(points, DIM=2))
      ALLOCATE (upper, SOURCE=MAXVAL(points, DIM=2))
      points_center(:) = 0.5_dp*(lower + upper)
      points_radius = 0.5_dp*NORM2(upper - lower)

      ! Images of every atom
      ALLOCATE (images%first_image(n_atom + 1))
      ALLOCATE (images%radius, SOURCE=radius)
      images%first_image(1) = 1
      DO i_atom = 1, n_atom
         center(:) = pbc(particle_set(i_atom)%r, cell)
         CALL cells_within_radius(cell, points_center - center, &
                                  points_radius + radius(i_atom), cells, n_cells)
         images%first_image(i_atom + 1) = images%first_image(i_atom) + n_cells
      END DO
      images%n_images = images%first_image(n_atom + 1) - 1
      ALLOCATE (images%atom(images%n_images), images%cell(3, images%n_images), &
                images%first_ao(images%n_images + 1), images%largest_norm(images%n_images))
      images%first_ao(1) = 1
      DO i_atom = 1, n_atom
         center(:) = pbc(particle_set(i_atom)%r, cell)
         n_ao = ri_rs_kp%i_ao_end_from_atom(i_atom) - ri_rs_kp%i_ao_start_from_atom(i_atom) + 1
         CALL cells_within_radius(cell, points_center - center, &
                                  points_radius + radius(i_atom), cells, n_cells)
         DO i_cell = 1, n_cells
            i_image = images%first_image(i_atom) + i_cell - 1
            images%atom(i_image) = i_atom
            images%cell(:, i_image) = cells(:, i_cell)
            images%first_ao(i_image + 1) = images%first_ao(i_image) + n_ao
         END DO
      END DO

      ! ϕ_μ(r - R)
      ALLOCATE (images%values(SIZE(points, 2), images%first_ao(images%n_images + 1) - 1), &
                SOURCE=0.0_dp)
      ALLOCATE (norms(SIZE(points, 2)))
      DO i_image = 1, images%n_images
         i_atom = images%atom(i_image)
         first = images%first_ao(i_image)
         last = images%first_ao(i_image + 1) - 1
         basis => ri_rs_kp%ri_rs%basis_set_AO(particle_set(i_atom)%atomic_kind%kind_number)% &
                  gto_basis_set
         CALL evaluate_ao_basis_on_grid(images%values(:, first:last), points, basis, &
                                        position_of_image(ri_rs_kp, images, i_image), cell, &
                                        cutoff_squared=radius(i_atom)**2, &
                                        minimum_image=.FALSE.)
         norms(:) = NORM2(images%values(:, first:last), DIM=2)
         IF (PRESENT(unit_of_norm)) norms(:) = norms/unit_of_norm
         images%largest_norm(i_image) = MAXVAL(norms)
      END DO

   END SUBROUTINE evaluate_ao_images

! **************************************************************************************************
!> \brief Position of the atom of an image.
!> \param ri_rs_kp RI-RS k-point data
!> \param images ...
!> \param i_image ...
!> \return ...
! **************************************************************************************************
   FUNCTION position_of_image(ri_rs_kp, images, i_image) RESULT(position)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      TYPE(ao_images_type), INTENT(IN)                   :: images
      INTEGER, INTENT(IN)                                :: i_image
      REAL(KIND=dp)                                      :: position(3)

      position(:) = pbc(ri_rs_kp%ri_rs%particle_set(images%atom(i_image))%r, &
                        ri_rs_kp%ri_rs%cell) + &
                    MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(images%cell(:, i_image), dp))

   END FUNCTION position_of_image

! **************************************************************************************************
!> \brief f_l(r_g + S) = Σ_μ Σ_R ϕ_μ(r_l - R) ϕ_μ(r_g - (R - S)) for all S with a contribution.
!> \param images_l images around the points r_l
!> \param images_g images around the points r_g
!> \param accuracy EPS_FILTER
!> \param pairs image R of images_l, image R - S of images_g and position of S for every product
!> \param translations S, indexed (3, position of S)
!> \param f f_l(r_g + S), indexed (l, g, position of S)
! **************************************************************************************************
   SUBROUTINE f_l_from_ao_images(images_l, images_g, accuracy, pairs, translations, f)
      TYPE(ao_images_type), INTENT(IN)                   :: images_l, images_g
      REAL(KIND=dp), INTENT(IN)                          :: accuracy
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: pairs(:, :), translations(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: f(:, :, :)

      INTEGER                                            :: first(3), i_atom, i_g, i_l, i_pair, &
                                                            last(3), n_ao, n_g, n_l, n_pairs, n_S, &
                                                            pass, S(3)
      INTEGER, ALLOCATABLE                               :: position_of_S(:, :, :)
      REAL(KIND=dp)                                      :: norm_product
      REAL(KIND=dp), ALLOCATABLE                         :: bound_of_f(:, :, :)

      IF (images_l%n_images == 0 .OR. images_g%n_images == 0) THEN
         ALLOCATE (pairs(3, 0), translations(3, 0), &
                   f(SIZE(images_l%values, 1), SIZE(images_g%values, 1), 0))
         RETURN
      END IF
      first(:) = MINVAL(images_l%cell, DIM=2) - MAXVAL(images_g%cell, DIM=2)
      last(:) = MAXVAL(images_l%cell, DIM=2) - MINVAL(images_g%cell, DIM=2)
      ALLOCATE (position_of_S(first(1):last(1), first(2):last(2), first(3):last(3)), SOURCE=0)
      ALLOCATE (bound_of_f(first(1):last(1), first(2):last(2), first(3):last(3)), SOURCE=0.0_dp)
      n_S = 0
      ! Bound of f_l(r_g + S), number of the products, list of the products
      DO pass = 1, 3
         n_pairs = 0
         DO i_atom = 1, SIZE(images_l%first_image) - 1
            DO i_l = images_l%first_image(i_atom), images_l%first_image(i_atom + 1) - 1
               DO i_g = images_g%first_image(i_atom), images_g%first_image(i_atom + 1) - 1
                  norm_product = images_l%largest_norm(i_l)*images_g%largest_norm(i_g)
                  S(:) = images_l%cell(:, i_l) - images_g%cell(:, i_g)
                  IF (pass == 1) bound_of_f(S(1), S(2), S(3)) = bound_of_f(S(1), S(2), S(3)) + &
                                                                norm_product
                  IF (norm_product*bound_of_f(S(1), S(2), S(3)) < &
                      neglected_fraction*accuracy .OR. pass == 1) CYCLE
                  n_pairs = n_pairs + 1
                  IF (position_of_S(S(1), S(2), S(3)) == 0) THEN
                     n_S = n_S + 1
                     position_of_S(S(1), S(2), S(3)) = n_S
                  END IF
                  IF (pass == 2) CYCLE
                  pairs(:, n_pairs) = [i_l, i_g, position_of_S(S(1), S(2), S(3))]
                  translations(:, pairs(3, n_pairs)) = S
               END DO
            END DO
         END DO
         IF (pass == 2) ALLOCATE (pairs(3, n_pairs), translations(3, n_S))
      END DO

      n_l = SIZE(images_l%values, 1)
      n_g = SIZE(images_g%values, 1)
      ALLOCATE (f(n_l, n_g, n_S), SOURCE=0.0_dp)
      DO i_pair = 1, n_pairs
         i_l = pairs(1, i_pair)
         i_g = pairs(2, i_pair)
         n_ao = images_l%first_ao(i_l + 1) - images_l%first_ao(i_l)
         CALL dgemm('N', 'T', n_l, n_g, n_ao, 1.0_dp, &
                    images_l%values(1, images_l%first_ao(i_l)), n_l, &
                    images_g%values(1, images_g%first_ao(i_g)), n_g, 1.0_dp, &
                    f(1, 1, pairs(3, i_pair)), n_l)
      END DO

   END SUBROUTINE f_l_from_ao_images

! **************************************************************************************************
!> \brief Adds dE/dϕ_μ(r_l - R) = Σ_gS G_l(r_g+S) ϕ_μ(r_g + S - R) and
!>        dE/dϕ_μ(r_g - (R - S)) = Σ_l G_l(r_g+S) ϕ_μ(r_l - R).
!> \param images_l images around the points r_l
!> \param images_g images around the points r_g; dE/dϕ_μ(r_g - R') is added to dE_dphi
!> \param pairs see f_l_from_ao_images
!> \param dE_df G_l(r_g + S) = dE/df_l(r_g + S), indexed (l, g, position of S)
!> \param dE_dphi_l dE/dϕ_μ(r_l - R), indexed as images_l%values
! **************************************************************************************************
   SUBROUTINE add_dE_dphi_of_ao_images(images_l, images_g, pairs, dE_df, dE_dphi_l)
      TYPE(ao_images_type), INTENT(IN)                   :: images_l
      TYPE(ao_images_type), INTENT(INOUT)                :: images_g
      INTEGER, INTENT(IN)                                :: pairs(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: dE_df(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: dE_dphi_l(:, :)

      INTEGER                                            :: column_g, column_l, i_pair, n_ao, n_g, &
                                                            n_l

      n_l = SIZE(images_l%values, 1)
      n_g = SIZE(images_g%values, 1)
      DO i_pair = 1, SIZE(pairs, 2)
         column_l = images_l%first_ao(pairs(1, i_pair))
         column_g = images_g%first_ao(pairs(2, i_pair))
         n_ao = images_l%first_ao(pairs(1, i_pair) + 1) - column_l
         CALL dgemm('N', 'N', n_l, n_ao, n_g, 1.0_dp, dE_df(1, 1, pairs(3, i_pair)), n_l, &
                    images_g%values(1, column_g), n_g, 1.0_dp, dE_dphi_l(1, column_l), n_l)
         CALL dgemm('T', 'N', n_g, n_ao, n_l, 1.0_dp, dE_df(1, 1, pairs(3, i_pair)), n_l, &
                    images_l%values(1, column_l), n_l, 1.0_dp, images_g%dE_dphi(1, column_g), n_g)
      END DO

   END SUBROUTINE add_dE_dphi_of_ao_images

! **************************************************************************************************
!> \brief Adds Σ dE/dϕ_μ(r - R) ∇ϕ_μ(r - R) of all images, which depends on r and on the position
!>        of the atom only through their difference, to the forces and the stress.
!> \param ri_rs_kp RI-RS k-point data
!> \param points r, indexed (Cartesian direction, point)
!> \param images dE_dphi is set
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom)
!> \param virial -dE/dε
!> \param l_of_point RI-RS point l of every r if the points are fixed to their atoms; without it,
!>        the points r are integration points, which are fixed in space
! **************************************************************************************************
   SUBROUTINE add_gradient_of_ao_images(ri_rs_kp, points, images, dE_dR, virial, l_of_point)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: points(:, :)
      TYPE(ao_images_type), INTENT(IN)                   :: images
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)
      INTEGER, INTENT(IN), OPTIONAL                      :: l_of_point(:)

      INTEGER                                            :: atom_of_l, column, i, i_atom, i_image, &
                                                            i_mu, i_point, l, n_ao, n_points
      REAL(KIND=dp)                                      :: position(3), separation(3), term(3)
      REAL(KIND=dp), ALLOCATABLE                         :: ao_gradients(:, :, :), ao_values(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      particle_set => ri_rs_kp%ri_rs%particle_set
      n_points = SIZE(points, 2)
      DO i_image = 1, images%n_images
         i_atom = images%atom(i_image)
         column = images%first_ao(i_image)
         n_ao = images%first_ao(i_image + 1) - column
         position(:) = position_of_image(ri_rs_kp, images, i_image)
         ALLOCATE (ao_values(n_points, n_ao), ao_gradients(3, n_points, n_ao), SOURCE=0.0_dp)
         basis => ri_rs_kp%ri_rs%basis_set_AO(particle_set(i_atom)%atomic_kind%kind_number)% &
                  gto_basis_set
         CALL evaluate_ao_basis_on_grid(ao_values, points, basis, position, &
                                        ri_rs_kp%ri_rs%cell, dphi=ao_gradients, &
                                        cutoff_squared=images%radius(i_atom)**2, &
                                        minimum_image=.FALSE.)
         DO i_point = 1, n_points
            term(:) = 0.0_dp
            DO i_mu = 1, n_ao
               term(:) = term + images%dE_dphi(i_point, column + i_mu - 1)* &
                         ao_gradients(:, i_point, i_mu)
            END DO
            separation(:) = points(:, i_point) - position
            IF (PRESENT(l_of_point)) THEN
               l = l_of_point(i_point)
               atom_of_l = ri_rs_kp%ri_rs%grid_point_atom(l)
               dE_dR(:, atom_of_l) = dE_dR(:, atom_of_l) + term
               separation(:) = separation - ri_rs_kp%ri_rs%grid_point_offset(:, l)
            END IF
            dE_dR(:, i_atom) = dE_dR(:, i_atom) - term
            DO i = 1, 3
               virial(:, i) = virial(:, i) - term*separation(i)
            END DO
         END DO
         DEALLOCATE (ao_values, ao_gradients)
      END DO

   END SUBROUTINE add_gradient_of_ao_images

END MODULE ri_rs_kp_ao_images
