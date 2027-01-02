!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Exchange in crystals with the Coulomb interaction of the nearest periodic image.
!>
!>        An N_1 x N_2 x N_3 mesh of q points belongs to a supercell with N_q = N_1 N_2 N_3 cells,
!>        lattice vectors T and volume V. 1/|x| between two points is replaced by the potential of a
!>        charge that is repeated in every supercell, with a uniform background charge,
!>
!>          v_mesh(x) = (4π/V) Σ_(p≠0) e^{ip·x}/p² = 1/|x| + C + O(x²),   p = q + G,
!>
!>        with the reciprocal lattice vectors G of the cell.
!>
!>        C is the Madelung constant of the supercell. Its energy is removed in
!>        add_exchange_energy_singular_correction. The terms O(x²) make the exchange energy
!>        converge as 1/N_q. The correction Δv removes them,
!>
!>          v_mesh(x) + Σ_p Δv(p) e^{ip·x} = 1/|x - T| + C   with the nearest image T,
!>
!>        up to a smoothing at the faces between two images, where 1/|x - T| has a kink. Its length
!>        1/η is at most 1/8 of the distance of the images. The energy is then a smooth function of
!>        the cell (create_nearest_image_correction). The same Δv is added for erf(ω|x|)/|x|, whose
!>        images differ from those of 1/|x| only by the short-ranged erfc(ω|x|)/|x|. In an
!>        insulator, the error from the periodic images then decreases exponentially with the size
!>        of the supercell, like the density matrix, down to the accuracy of the fitted charges of
!>        the RI functions. Without the smoothing, this is the interaction of Sundararaman and Arias
!>        (Sundararaman2013). The Coulomb matrix of the RI functions becomes V_PQ(q) + ΔV_PQ(q),
!>
!>          ΔV_PQ(q) = N_q Σ_(G, q+G≠0) Δv(q+G) f_P(q+G) f_Q(q+G)*,   f_P(p) = ∫ e^{ip·r} φ_P(r) dr.
!>
!>        For p = 0, f_P is the charge of φ_P, and the sum over P gives the charge of the product of
!>        two orbitals. Like the Madelung constant, the term with Δv(0) is therefore computed with
!>        the exact overlap matrix of the AOs (overlap term in hfx_ri_rs_kp).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_nearest_image_exchange
   USE bibliography,                    ONLY: Sundararaman2013,&
                                              cite_reference
   USE cell_methods,                    ONLY: lattice_vectors_within_radius
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE kinds,                           ONLY: dp
   USE kpoint_coulomb_2c,               ONLY: basis_fourier_transforms
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi,&
                                              rootpi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: det_3x3,&
                                              inv_3x3
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_environment_types,            ONLY: qs_environment_type
   USE ri_rs_kp_X_ll_fft,               ONLY: integer_vectors
   USE ri_rs_kp_types,                  ONLY: nearest_image_correction_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_nearest_image_exchange'

   ! Numerical parameters. They change the interaction only near the faces between two images. In an
   ! insulator, the density matrix there decays exponentially with the supercell; in a metal or with
   ! a coarse k mesh, the energy depends on them as on the k mesh.

   ! distance of the images in units of 1/η, the length over which 1/|x| is smoothed
   REAL(KIND=dp), PARAMETER :: eta_times_distance = 8.0_dp
   ! exponent of the smooth minimum over the distances |T| of the images
   INTEGER, PARAMETER :: distance_exponent = 12
   ! largest |T| in this minimum, in units of the shortest of the three supercell vectors
   REAL(KIND=dp), PARAMETER :: lattice_sum_range = 6.0_dp
   ! β/η² of the weights of the images, exp(-β |x - T|²)
   REAL(KIND=dp), PARAMETER :: image_exponent = 0.5_dp
   ! images with a weight below e^{-image_cutoff} of the largest one are left out
   REAL(KIND=dp), PARAMETER :: image_cutoff = 36.0_dp
   ! Δv(p) with p²/(4η²) above this are left out
   REAL(KIND=dp), PARAMETER :: gaussian_exponent_max = 24.0_dp
   ! points of the integration mesh per Fourier coefficient in every direction
   INTEGER, PARAMETER :: mesh_points_per_coefficient = 3
   ! a lattice vector is replaced only if it becomes shorter by this fraction (equal lengths: kept)
   REAL(KIND=dp), PARAMETER :: length_tolerance = 1.0E-6_dp
   ! below this r² the Taylor series of erf(r)/r is used
   REAL(KIND=dp), PARAMETER :: r2_taylor = 1.0E-6_dp
   ! number of vectors p whose f_P(p) are in memory at the same time
   INTEGER, PARAMETER :: p_batch_size = 256
   ! direction c and d of the strain component ε_cd in the order of RESHAPE(ε, [9]), and δ_cd
   INTEGER, PARAMETER :: c_of_strain(9) = [1, 2, 3, 1, 2, 3, 1, 2, 3], &
                         d_of_strain(9) = [1, 1, 1, 2, 2, 2, 3, 3, 3]
   REAL(KIND=dp), PARAMETER :: delta_of_strain(9) = &
                               MERGE(1.0_dp, 0.0_dp, c_of_strain == d_of_strain)

   PUBLIC :: create_nearest_image_correction, add_nearest_image_correction, &
             forces_stress_of_nearest_image_correction

CONTAINS

! **************************************************************************************************
!> \brief Correction Δv(p) for all p of a Γ-centred q mesh and its strain derivatives.
!>
!>        With 1/|x| = erf(η|x|)/|x| + erfc(η|x|)/|x| only the first term is not short-ranged: for
!>        the other images, the second one is below erfc(4)/|x|. The Fourier coefficients of the
!>        first term for the nearest image and for all images give
!>
!>          Δv(p) = e^{-p²/(4η²)} [U(p) - (4π/V) e^{-p²/(4η²)}/p²]   for p ≠ 0,
!>          U(p) = 1/V ∫_V u(x) e^{-ip·x} dx,   u(x) = Σ_T s_T(x) erf(η|x-T|)/|x-T|,
!>
!>        and Δv(0) follows from Σ_p Δv(p) = 0: at x = 0, v_mesh(x) - 1/|x| is C already, and the
!>        correction vanishes. The weights
!>
!>          s_T(x) = e^{-β|x-T|²}/Σ_T' e^{-β|x-T'|²},   β = image_exponent η²,
!>
!>        approach 1 for the nearest image and change smoothly where two images are equally far. The
!>        first factor of Δv(p) averages 1/|x| of the nearest image minus 1/|x| of all images over a
!>        Gaussian of width 1/η. Inside the supercell this difference has a constant Laplacian, and
!>        the average only shifts it by a constant, which is contained in Δv(0).
!>
!>        All lengths are in units of 1/η: Δv̂(p) is computed with η = 1 for the supercell η T, and
!>
!>          Δv = η Δv̂,   ∂Δv/∂ε_cd = η [∂Δv̂/∂ε_cd + (Δv̂ + Σ_a ∂Δv̂/∂ε_aa) ∂ln η/∂ε_cd].
!>
!> \param correction Δv(p) and its strain derivatives
!> \param n_strain 9: with the strain derivatives, for forces and stress; 0: only Δv(p)
!> \param para_env ranks that share the integration mesh
!> \param hmat cell vectors a_i as columns
!> \param nmesh number of q points in every direction
! **************************************************************************************************
   SUBROUTINE create_nearest_image_correction(correction, n_strain, para_env, hmat, nmesh)
      TYPE(nearest_image_correction_type), INTENT(OUT)   :: correction
      INTEGER, INTENT(IN)                                :: n_strain
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3)
      INTEGER, INTENT(IN)                                :: nmesh(3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_nearest_image_correction'

      INTEGER                                            :: handle, i, i_zero, n_p
      INTEGER, ALLOCATABLE                               :: n(:, :)
      REAL(KIND=dp)                                      :: eta, gaussian, ln_eta_strain(9), &
                                                            mesh_term, p(3), p2, p_max, pp(9), &
                                                            reciprocal(3, 3), supercell(3, 3), &
                                                            volume

      CALL timeset(routineN, handle)
      CALL cite_reference(Sundararaman2013)

      correction%is_used = .TRUE.
      ! the short lattice vectors need the smallest integration mesh
      correction%supercell(:, :) = reduced_lattice_vectors(hmat*SPREAD(REAL(nmesh, dp), 1, 3))
      CALL eta_of_image_distance(correction%supercell, eta, ln_eta_strain)

      ! U(p) (column 0) and its strain derivatives (columns 1 to 9), lengths in units of 1/η
      supercell(:, :) = eta*correction%supercell
      volume = ABS(det_3x3(supercell))
      reciprocal(:, :) = twopi*TRANSPOSE(inv_3x3(supercell))
      p_max = 2.0_dp*SQRT(gaussian_exponent_max)
      correction%p_max = eta*p_max
      correction%n_max(:) = CEILING(p_max*NORM2(supercell, DIM=1)/twopi)
      CALL fourier_coefficients_of_nearest_image(para_env, supercell, correction%n_max, n_strain, &
                                                 correction%delta_v)

      ! Δv̂(p) and its strain derivatives in the place of U(p)
      ALLOCATE (n, SOURCE=integer_vectors(correction%n_max))
      n_p = SIZE(n, 2)
      i_zero = (n_p + 1)/2
      ASSOCIATE (delta_v => correction%delta_v)
         DO i = 1, n_p
            p(:) = MATMUL(reciprocal, REAL(n(:, i), dp))
            p2 = SUM(p**2)
            IF (p2 > p_max**2 .OR. i == i_zero) THEN
               delta_v(i, :) = 0.0_dp
               CYCLE
            END IF
            gaussian = EXP(-p2/4.0_dp)
            mesh_term = fourpi/(volume*p2)*gaussian**2
            ! strain at fixed n: dp_c = -Σ_d ε_dc p_d,   dV = V Σ_c ε_cc,   pp = p_c p_d
            pp(:) = p(c_of_strain)*p(d_of_strain)
            delta_v(i, 1:n_strain) = gaussian*(delta_v(i, 1:n_strain) + &
                                               0.5_dp*pp(1:n_strain)*delta_v(i, 0)) - &
                                     mesh_term*(2.0_dp*pp(1:n_strain)/p2 + pp(1:n_strain) - &
                                                delta_of_strain(1:n_strain))
            delta_v(i, 0) = gaussian*delta_v(i, 0) - mesh_term
         END DO
         delta_v(i_zero, :) = -SUM(delta_v, DIM=1)

         ! Δv(p) = η Δv̂(p), the sum over 1, 5, 9 is the trace Σ_a ∂Δv̂/∂ε_aa
         DO i = 1, n_p
            delta_v(i, 1:n_strain) = delta_v(i, 1:n_strain) + ln_eta_strain(1:n_strain)* &
                                     (delta_v(i, 0) + SUM(delta_v(i, 1:n_strain:4)))
            delta_v(i, :) = eta*delta_v(i, :)
         END DO
         correction%delta_v_zero = delta_v(i_zero, 0)
         IF (n_strain == 9) correction%delta_v_zero_strain(:, :) = &
            RESHAPE(delta_v(i_zero, 1:9), [3, 3])
         delta_v(i_zero, :) = 0.0_dp
      END ASSOCIATE

      CALL timestop(handle)

   END SUBROUTINE create_nearest_image_correction

! **************************************************************************************************
!> \brief Short vectors a_i of the same lattice: a_i -> a_i - n a_j with the integer n that makes
!>        a_i shortest, until no vector becomes shorter.
!> \param lattice a_i as columns
!> \return short_vectors a_i as columns
! **************************************************************************************************
   PURE FUNCTION reduced_lattice_vectors(lattice) RESULT(short_vectors)
      REAL(KIND=dp), INTENT(IN)                          :: lattice(3, 3)
      REAL(KIND=dp)                                      :: short_vectors(3, 3)

      INTEGER                                            :: i, j
      LOGICAL                                            :: is_shorter
      REAL(KIND=dp)                                      :: a(3)

      short_vectors(:, :) = lattice
      is_shorter = .TRUE.
      DO WHILE (is_shorter)
         is_shorter = .FALSE.
         DO i = 1, 3
            DO j = 1, 3
               IF (i == j) CYCLE
               a(:) = short_vectors(:, i) - short_vectors(:, j)* &
                      ANINT(DOT_PRODUCT(short_vectors(:, i), short_vectors(:, j))/ &
                            SUM(short_vectors(:, j)**2))
               IF (NORM2(a) < (1.0_dp - length_tolerance)*NORM2(short_vectors(:, i))) THEN
                  short_vectors(:, i) = a
                  is_shorter = .TRUE.
               END IF
            END DO
         END DO
      END DO

   END FUNCTION reduced_lattice_vectors

! **************************************************************************************************
!> \brief η of 1/|x| = erf(η|x|)/|x| + erfc(η|x|)/|x| for the shortest distance of the images,
!>
!>          η = eta_times_distance (Σ_(T≠0) |T|^-m)^(1/m),   m = distance_exponent,
!>
!>        a smooth function of the cell, unlike the shortest distance itself.
!> \param supercell lattice vectors as columns
!> \param eta η
!> \param ln_eta_strain ∂ln η/∂ε_cd for T -> (1 + ε) T
! **************************************************************************************************
   SUBROUTINE eta_of_image_distance(supercell, eta, ln_eta_strain)
      REAL(KIND=dp), INTENT(IN)                          :: supercell(3, 3)
      REAL(KIND=dp), INTENT(OUT)                         :: eta, ln_eta_strain(9)

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: distance, lattice_sum, term
      REAL(KIND=dp), ALLOCATABLE                         :: T(:, :)

      CALL lattice_vectors_within_radius(supercell, 3, &
                                         lattice_sum_range*MINVAL(NORM2(supercell, DIM=1)), T)
      lattice_sum = 0.0_dp
      ln_eta_strain(:) = 0.0_dp
      DO i = 1, SIZE(T, 2)
         distance = NORM2(T(:, i))
         IF (distance <= 0.0_dp) CYCLE
         term = distance**(-distance_exponent)
         lattice_sum = lattice_sum + term
         ln_eta_strain(:) = ln_eta_strain - term*T(c_of_strain, i)*T(d_of_strain, i)/distance**2
      END DO
      eta = eta_times_distance*lattice_sum**(1.0_dp/REAL(distance_exponent, dp))
      ln_eta_strain(:) = ln_eta_strain/lattice_sum

   END SUBROUTINE eta_of_image_distance

! **************************************************************************************************
!> \brief Fourier coefficients U(p) of create_nearest_image_correction for η = 1 and their strain
!>        derivatives at fixed n, p = Σ_i n_i b_i, as sums over a mesh in the supercell.
!>        u(x) = u(-x), so that the planes i and N - i of the mesh give complex conjugates: only
!>        i = 0, ..., N/2 are computed. The planes are distributed over the ranks.
!> \param para_env ranks that share the planes
!> \param supercell lattice vectors as columns
!> \param n_max largest |n_i|
!> \param n_strain 9: with the strain derivatives, 0: only U(p)
!> \param u_and_strain_p U(p), indexed (n in the order of integer_vectors, 0 value or 1 to 9 strain)
! **************************************************************************************************
   SUBROUTINE fourier_coefficients_of_nearest_image(para_env, supercell, n_max, n_strain, &
                                                    u_and_strain_p)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: supercell(3, 3)
      INTEGER, INTENT(IN)                                :: n_max(3), n_strain
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: u_and_strain_p(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phase_1(:, :), phase_2(:, :), &
                                                            phase_3(:, :), plane(:, :), &
                                                            sum_1(:, :), sum_12(:, :)
      INTEGER                                            :: i, i_1, i_2, i_n3, i_plane, n_12, &
                                                            n_coeff(3), n_grid(3), n_image
      REAL(KIND=dp)                                      :: largest_x, plane_weight, &
                                                            u_and_strain(0:9), x(3), x_frac(3)
      REAL(KIND=dp), ALLOCATABLE                         :: image(:, :), u_and_strain_x(:, :, :)

      ! number of coefficients n_i = -n_max, ..., n_max
      n_coeff(:) = 2*n_max + 1
      n_12 = n_coeff(1)*n_coeff(2)
      ! number of mesh points, a multiple of the even number n_coeff + 1 for the plane N/2
      n_grid(:) = mesh_points_per_coefficient*(n_coeff + 1)
      ALLOCATE (phase_1, SOURCE=fourier_phases(n_max(1), n_grid(1)))
      ALLOCATE (phase_2, SOURCE=fourier_phases(n_max(2), n_grid(2)))
      ALLOCATE (phase_3, SOURCE=fourier_phases(n_max(3), n_grid(3)))
      ! x is at most largest_x away from T = 0, so that the nearest image is not farther. An image T
      ! counts if β (|x-T|² - largest_x²) < image_cutoff, and |T| <= |x| + |x-T|
      largest_x = 0.5_dp*MAXVAL(NORM2(MATMUL(supercell, REAL(integer_vectors([1, 1, 1]), dp)), &
                                      DIM=1))
      CALL lattice_vectors_within_radius(supercell, 3, largest_x + &
                                         SQRT(largest_x**2 + image_cutoff/image_exponent), image)
      ! The nearest image is at most |x| away from x. Only the images with
      ! |x-T|² - |x|² = |T|² - 2 x·T < image_cutoff/β for an x = Σ_i f_i a_i, |f_i| <= 1/2, are
      ! needed: in a long cell, very few
      n_image = 0
      DO i = 1, SIZE(image, 2)
         IF (SUM(image(:, i)**2) - SUM(ABS(MATMUL(image(:, i), supercell))) > &
             image_cutoff/image_exponent) CYCLE
         n_image = n_image + 1
         image(:, n_image) = image(:, i)
      END DO
      ALLOCATE (u_and_strain_x(n_grid(1), n_grid(2), 0:n_strain), plane(n_grid(1), n_grid(2)), &
                sum_1(n_coeff(1), n_grid(2)), sum_12(n_coeff(1), n_coeff(2)), &
                u_and_strain_p(PRODUCT(n_coeff), 0:n_strain))
      u_and_strain_p(:, :) = 0.0_dp
      DO i_plane = para_env%mepos, n_grid(3)/2, para_env%num_pe
         plane_weight = MERGE(1.0_dp, 2.0_dp, i_plane == 0 .OR. i_plane == n_grid(3)/2)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) COLLAPSE(2) &
         !$OMP PRIVATE(i_1, i_2, u_and_strain, x, x_frac) &
         !$OMP SHARED(i_plane, image, n_grid, n_image, n_strain, supercell, u_and_strain_x)
         DO i_2 = 1, n_grid(2)
            DO i_1 = 1, n_grid(1)
               x_frac(:) = REAL([i_1 - 1, i_2 - 1, i_plane], dp)/REAL(n_grid, dp)
               x(:) = MATMUL(supercell, x_frac - ANINT(x_frac))
               u_and_strain(:) = smoothed_nearest_image_interaction(x, image(:, 1:n_image))
               u_and_strain_x(i_1, i_2, :) = u_and_strain(0:n_strain)
            END DO
         END DO
         !$OMP END PARALLEL DO
         DO i = 0, n_strain
            plane(:, :) = CMPLX(u_and_strain_x(:, :, i), KIND=dp)
            ! Fourier sum over direction 1 of the mesh, then over direction 2
            CALL zgemm('N', 'N', n_coeff(1), n_grid(2), n_grid(1), z_one, phase_1, n_coeff(1), &
                       plane, n_grid(1), z_zero, sum_1, n_coeff(1))
            CALL zgemm('N', 'T', n_coeff(1), n_coeff(2), n_grid(2), z_one, sum_1, n_coeff(1), &
                       phase_2, n_coeff(2), z_zero, sum_12, n_coeff(1))
            ! the term of this plane in the sum over direction 3
            DO i_n3 = 1, n_coeff(3)
               u_and_strain_p((i_n3 - 1)*n_12 + 1:i_n3*n_12, i) = &
                  u_and_strain_p((i_n3 - 1)*n_12 + 1:i_n3*n_12, i) + plane_weight* &
                  REAL(phase_3(i_n3, i_plane + 1)*RESHAPE(sum_12, [n_12]), dp)
            END DO
         END DO
      END DO
      CALL para_env%sum(u_and_strain_p)
      u_and_strain_p(:, :) = u_and_strain_p/PRODUCT(REAL(n_grid, dp))

   END SUBROUTINE fourier_coefficients_of_nearest_image

! **************************************************************************************************
!> \brief Phases e^{-2πi n j/N} for n = -n_max, ..., n_max and j = 0, ..., N - 1.
!> \param n_max largest |n|
!> \param n_grid N
!> \return phases, indexed (n + n_max + 1, j + 1)
! **************************************************************************************************
   PURE FUNCTION fourier_phases(n_max, n_grid) RESULT(phases)
      INTEGER, INTENT(IN)                                :: n_max, n_grid
      COMPLEX(KIND=dp)                                   :: phases(2*n_max + 1, n_grid)

      INTEGER                                            :: j, n

      DO j = 0, n_grid - 1
         DO n = -n_max, n_max
            phases(n + n_max + 1, j + 1) = EXP(-gaussi*twopi*REAL(MODULO(n*j, n_grid), dp)/ &
                                               REAL(n_grid, dp))
         END DO
      END DO

   END FUNCTION fourier_phases

! **************************************************************************************************
!> \brief u(x) = Σ_T s_T(x) v(x-T), v(d) = erf(|d|)/|d|, of create_nearest_image_correction for
!>        η = 1 and its strain derivatives. For d -> (1 + ε) d,
!>
!>          ∂v/∂ε_cd = [2/√π e^{-|d|²} - v] d_c d_d/|d|²,
!>          ∂e^{-β|d|²}/∂ε_cd = -2β d_c d_d e^{-β|d|²}.
!>
!>        The weights are divided by the largest one, which cancels in s_T(x).
!> \param x point of the integration mesh
!> \param image T, indexed (direction, T)
!> \return u(x) (0) and its strain derivatives (1 to 9)
! **************************************************************************************************
   PURE FUNCTION smoothed_nearest_image_interaction(x, image) RESULT(u_and_strain)
      REAL(KIND=dp), INTENT(IN)                          :: x(3), image(:, :)
      REAL(KIND=dp)                                      :: u_and_strain(0:9)

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: d(3), dd(9), image_weight, r2_min, &
                                                            sum_of_strain(9), sum_of_weights, v, &
                                                            v_strain(9), r2(SIZE(image, 2))

      DO i = 1, SIZE(image, 2)
         d(:) = x - image(:, i)
         r2(i) = DOT_PRODUCT(d, d)
      END DO
      r2_min = MINVAL(r2)
      u_and_strain(:) = 0.0_dp
      sum_of_weights = 0.0_dp
      sum_of_strain(:) = 0.0_dp
      DO i = 1, SIZE(image, 2)
         IF (image_exponent*(r2(i) - r2_min) > image_cutoff) CYCLE
         d(:) = x - image(:, i)
         dd(:) = d(c_of_strain)*d(d_of_strain)
         IF (r2(i) < r2_taylor) THEN
            v = 2.0_dp/rootpi*(1.0_dp - r2(i)/3.0_dp)
            v_strain(:) = -4.0_dp/(3.0_dp*rootpi)*dd
         ELSE
            v = ERF(SQRT(r2(i)))/SQRT(r2(i))
            v_strain(:) = (2.0_dp/rootpi*EXP(-r2(i)) - v)*dd/r2(i)
         END IF
         image_weight = EXP(-image_exponent*(r2(i) - r2_min))
         sum_of_weights = sum_of_weights + image_weight
         sum_of_strain(:) = sum_of_strain - 2.0_dp*image_exponent*image_weight*dd
         u_and_strain(0) = u_and_strain(0) + image_weight*v
         u_and_strain(1:9) = u_and_strain(1:9) + &
                             image_weight*(v_strain - 2.0_dp*image_exponent*v*dd)
      END DO
      u_and_strain(:) = u_and_strain/sum_of_weights
      u_and_strain(1:9) = u_and_strain(1:9) - u_and_strain(0)*sum_of_strain/sum_of_weights

   END FUNCTION smoothed_nearest_image_interaction

! **************************************************************************************************
!> \brief First index of delta_v for p = Σ_i n_i b_i, with the reciprocal lattice vectors b_i of the
!>        supercell and the order of integer_vectors.
!> \param correction supercell and largest |n_i|
!> \param p Cartesian p = q + G
!> \return i_delta_v
! **************************************************************************************************
   PURE FUNCTION index_of_p(correction, p) RESULT(i_delta_v)
      TYPE(nearest_image_correction_type), INTENT(IN)    :: correction
      REAL(KIND=dp), INTENT(IN)                          :: p(3)
      INTEGER                                            :: i_delta_v

      INTEGER                                            :: n(3)

      n(:) = NINT(MATMUL(p, correction%supercell)/twopi) + correction%n_max
      i_delta_v = 1 + n(1) + (2*correction%n_max(1) + 1)*(n(2) + (2*correction%n_max(2) + 1)*n(3))

   END FUNCTION index_of_p

! **************************************************************************************************
!> \brief Adds the correction for the nearest image to the Coulomb matrix of the RI functions,
!>
!>          V_PQ(q) += factor Σ_(G, q+G≠0) Δv(q+G) f_P(q+G) f_Q(q+G)*.
!>
!> \param correction Δv(p)
!> \param h_inv inverse of the matrix of the cell vectors
!> \param qs_env atoms and RI basis set
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param contraction AUTO_RI contraction of every atom, unallocated without AUTO_RI
!> \param factor N_q times the prefactor of 1/r
!> \param coulomb V_PQ(q)
! **************************************************************************************************
   SUBROUTINE add_nearest_image_correction(correction, h_inv, qs_env, q_frac, contraction, factor, &
                                           coulomb)
      TYPE(nearest_image_correction_type), INTENT(IN)    :: correction
      REAL(KIND=dp), INTENT(IN)                          :: h_inv(3, 3)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: q_frac(3)
      TYPE(cp_2d_r_p_type), ALLOCATABLE, INTENT(IN)      :: contraction(:)
      REAL(KIND=dp), INTENT(IN)                          :: factor
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: coulomb(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_nearest_image_correction'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: transform(:, :), weighted(:, :)
      INTEGER                                            :: first, handle, i, i_delta_v, n_p, n_RI
      REAL(KIND=dp), ALLOCATABLE                         :: p(:, :)

      CALL timeset(routineN, handle)

      n_RI = SIZE(coulomb, 1)
      CALL lattice_vectors_within_radius(twopi*TRANSPOSE(h_inv), 3, correction%p_max, p, &
                                         offset=q_frac)
      DO first = 1, SIZE(p, 2), p_batch_size
         n_p = MIN(p_batch_size, SIZE(p, 2) - first + 1)
         CALL basis_fourier_transforms(qs_env, 'RI_AUX', p(:, first:first + n_p - 1), transform, &
                                       contraction)
         ALLOCATE (weighted, MOLD=transform)
         DO i = 1, n_p
            i_delta_v = index_of_p(correction, p(:, first + i - 1))
            weighted(:, i) = factor*correction%delta_v(i_delta_v, 0)*transform(:, i)
         END DO
         CALL zgemm('N', 'C', n_RI, n_RI, n_p, z_one, weighted, n_RI, transform, &
                    n_RI, z_one, coulomb, n_RI)
         DEALLOCATE (transform, weighted)
      END DO

      CALL timestop(handle)

   END SUBROUTINE add_nearest_image_correction

! **************************************************************************************************
!> \brief Forces and stress of E = Re Σ_PQ Γ_PQ ΔV_QP(q) through f_P(p) and Δv(p), with ΔV(q) of
!>        add_nearest_image_correction,
!>
!>          dE = factor Σ_G [dΔv(p) Re Σ_P f_P(p)* g_P(p) + 2 Δv(p) Re Σ_P g_P(p)* df_P(p)],
!>          g_P(p) = Σ_Q Γ_PQ f_Q(p).
!>
!>        The atom positions R_A are in the phases of f_P(p); the strain ε changes p -> (1 - εᵀ) p
!>        and Δv(p), but not p·R_A.
!> \param correction Δv(p)
!> \param h_inv inverse of the matrix of the cell vectors
!> \param qs_env atoms and RI basis set
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param contraction AUTO_RI contraction of every atom, unallocated without AUTO_RI
!> \param factor factor of ΔV(q) times the weight of q in the energy
!> \param gamma_V Γ_PQ, Hermitian
!> \param bf_start first RI function of every atom
!> \param bf_end last RI function of every atom
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), is added
!> \param virial -dE/dε is added
! **************************************************************************************************
   SUBROUTINE forces_stress_of_nearest_image_correction(correction, h_inv, qs_env, q_frac, &
                                                        contraction, factor, gamma_V, bf_start, &
                                                        bf_end, dE_dR, virial)
      TYPE(nearest_image_correction_type), INTENT(IN)    :: correction
      REAL(KIND=dp), INTENT(IN)                          :: h_inv(3, 3)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: q_frac(3)
      TYPE(cp_2d_r_p_type), ALLOCATABLE, INTENT(IN)      :: contraction(:)
      REAL(KIND=dp), INTENT(IN)                          :: factor
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: gamma_V(:, :)
      INTEGER, INTENT(IN)                                :: bf_start(:), bf_end(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_of_nearest_image_correction'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: gamma_f(:, :), gradient(:, :, :), &
                                                            transform(:, :)
      INTEGER                                            :: d, first, handle, i, i_delta_v, i_p, &
                                                            iatom, n_p, n_RI, P_1, P_2
      REAL(KIND=dp)                                      :: delta_v, delta_v_strain(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: p(:, :)

      CALL timeset(routineN, handle)

      n_RI = SIZE(gamma_V, 1)
      CALL lattice_vectors_within_radius(twopi*TRANSPOSE(h_inv), 3, correction%p_max, p, &
                                         offset=q_frac)
      DO first = 1, SIZE(p, 2), p_batch_size
         n_p = MIN(p_batch_size, SIZE(p, 2) - first + 1)
         CALL basis_fourier_transforms(qs_env, 'RI_AUX', p(:, first:first + n_p - 1), transform, &
                                       contraction, gradient)
         ALLOCATE (gamma_f, MOLD=transform)
         CALL zgemm('N', 'N', n_RI, n_p, n_RI, z_one, gamma_V, n_RI, transform, n_RI, z_zero, &
                    gamma_f, n_RI)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP PRIVATE(d, delta_v, delta_v_strain, i, i_delta_v, i_p, iatom, P_1, P_2) &
         !$OMP SHARED(bf_end, bf_start, correction, factor, first, gamma_f, gradient, n_p, p) &
         !$OMP SHARED(transform) &
         !$OMP REDUCTION(+:dE_dR, virial)
         DO i = 1, n_p
            i_p = first + i - 1
            i_delta_v = index_of_p(correction, p(:, i_p))
            delta_v = correction%delta_v(i_delta_v, 0)
            delta_v_strain(:, :) = RESHAPE(correction%delta_v(i_delta_v, 1:9), [3, 3])
            DO iatom = 1, SIZE(bf_start)
               P_1 = bf_start(iatom)
               P_2 = bf_end(iatom)
               dE_dR(:, iatom) = dE_dR(:, iatom) - 2.0_dp*factor*delta_v*p(:, i_p)* &
                                 AIMAG(DOT_PRODUCT(gamma_f(P_1:P_2, i), transform(P_1:P_2, i)))
            END DO
            virial(:, :) = virial - factor*delta_v_strain* &
                           REAL(DOT_PRODUCT(transform(:, i), gamma_f(:, i)), dp)
            DO d = 1, 3
               virial(:, d) = virial(:, d) + 2.0_dp*factor*delta_v*p(:, i_p)* &
                              REAL(DOT_PRODUCT(gamma_f(:, i), gradient(:, d, i)), dp)
            END DO
         END DO
         !$OMP END PARALLEL DO
         DEALLOCATE (gamma_f, gradient, transform)
      END DO

      CALL timestop(handle)

   END SUBROUTINE forces_stress_of_nearest_image_correction

END MODULE ri_rs_kp_nearest_image_exchange
