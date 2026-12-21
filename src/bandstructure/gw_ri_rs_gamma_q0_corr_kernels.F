!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Kernel tables and cell geometry of the Γ-point (q → 0) head-and-wing correction of W
!>        (gw_ri_rs_Gamma_q0_corr): slab and wire axes, measure and reciprocal vectors of
!>        the cell, the Wigner-Seitz cell of the supercell Brillouin zone, the Madelung constant, the
!>        out-of-plane form factors and z moments of a slab, the direction coefficients of an
!>        anisotropic head and the head, wing and zone-remainder kernel tables built from the head
!>        S and the wings T, and the slab head kernels of the fold into W and of Σ^c in the AO basis. Atomic units; α, β: x, y, z.
!> \author Ritaj Tyagi
! **************************************************************************************************
MODULE gw_ri_rs_Gamma_q0_corr_kernels
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_fm_types,                     ONLY: cp_fm_release
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_bulk,&
                                              q0_corr_slab,&
                                              q0_corr_type,&
                                              q0_corr_wire
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: euler,&
                                              fourpi,&
                                              pi,&
                                              twopi
   USE mathlib,                         ONLY: det_3x3,&
                                              expint,&
                                              gauss_legendre,&
                                              inv_3x3,&
                                              vector_product
   USE orbital_pointers,                ONLY: indco,&
                                              ncoset
   USE particle_types,                  ONLY: particle_type
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_Gamma_q0_corr_kernels'

   ! Out-of-plane form-factor classes (q0_corr_classify_atoms): per kind, the atom heights d are
   ! split into planes at gaps > class_plane_gap and binned within a plane at d̄ + k·class_bin_width
   ! (d̄ the plane mean), so |d − d_class| ≤ class_bin_width/2.
   REAL(KIND=dp), PARAMETER, PRIVATE :: class_bin_width = 0.1_dp, &
                                        class_plane_gap = 3.0_dp*class_bin_width

   ! Points per direction of the slab zone-remainder tables (q0_corr_tabulate); also used by
   ! the memory estimate of the Γ-only driver.
   INTEGER, PARAMETER, PUBLIC :: q0_corr_n_tab_rem = 32
   ! Points per direction of the slab head and wing tables (q0_corr_tabulate).
   INTEGER, PARAMETER, PUBLIC :: q0_corr_n_tab_slab = 128

   ! Wire kernel tables (q0_corr_tabulate_wire): n_tab = 2⌈L/wire_tab_spacing⌉ + 1 points over
   ! R ∈ [−L/2, L/2], clipped to [wire_tab_min, wire_tab_max] (odd, so R = 0 is a table point).
   REAL(KIND=dp), PARAMETER, PRIVATE :: wire_tab_spacing = 0.2_dp
   INTEGER, PARAMETER, PRIVATE :: wire_tab_min = 257, wire_tab_max = 4097

   ! Fractional atom displacements with | |du| − 1/2 | ≤ eps_image_tie have two equally near
   ! minimum images du = ±1/2; the kernel lookups average both (q0_corr_image_stencil).
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_image_tie = 1.0E-8_dp

   PUBLIC :: q0_corr_tabulate, &
             q0_corr_classify_atoms, &
             q0_corr_cell_geometry, &
             q0_corr_madelung_3d, &
             q0_corr_image_stencil, &
             q0_corr_pair_stencil, &
             q0_corr_head_element, &
             q0_corr_head_node_element, &
             q0_corr_z_moments, &
             slab_atom_heights, &
             q0_corr_slab_axes, &
             q0_corr_active_dirs

CONTAINS

! **************************************************************************************************
!> \brief Cartesian axes of a slab (exactly two periodic directions): the normal i_normal (the
!>        non-periodic axis) and the periodic axes i_par, (i_par(1), i_par(2), i_normal) a cyclic
!>        permutation of (1, 2, 3): XY → (1, 2, 3), YZ → (2, 3, 1), XZ → (3, 1, 2).
!> \param periodic periodicity per Cartesian axis (1 periodic, 0 not), two axes periodic
!> \param i_par periodic axes; the layer is spanned by the cell vectors a_{i_par(1)}, a_{i_par(2)}
!> \param i_normal axis of the layer normal
! **************************************************************************************************
   PURE SUBROUTINE q0_corr_slab_axes(periodic, i_par, i_normal)
      INTEGER, DIMENSION(3), INTENT(IN)                  :: periodic
      INTEGER, DIMENSION(2), INTENT(OUT)                 :: i_par
      INTEGER, INTENT(OUT)                               :: i_normal

      i_normal = FINDLOC(periodic, 0, DIM=1)
      ! cyclic successors of the normal: i_par(1) = i_normal + 1, i_par(2) = i_normal + 2 (mod 3)
      i_par(1) = MODULO(i_normal, 3) + 1
      i_par(2) = MODULO(i_normal + 1, 3) + 1
   END SUBROUTINE q0_corr_slab_axes

! **************************************************************************************************
!> \brief Cartesian directions α of the dipoles, head and wings that the correction needs: all three
!>        for bulk, α = i_wire for a wire, the in-plane axes i_par for a slab whose in-plane
!>        reciprocal vectors have no component along the normal (all three otherwise).
!> \param qc Γ-point correction data after q0_corr_init
!> \return active(α) for α = x, y, z
! **************************************************************************************************
   PURE FUNCTION q0_corr_active_dirs(qc) RESULT(active)
      TYPE(q0_corr_type), INTENT(IN)                     :: qc
      LOGICAL, DIMENSION(3)                              :: active

      active(:) = .TRUE.
      SELECT CASE (qc%geometry)
      CASE (q0_corr_wire)
         active(:) = [1, 2, 3] == qc%i_wire
      CASE (q0_corr_slab)
         IF (ALL(qc%b_recip(qc%i_normal, 1:2) == 0.0_dp)) active(qc%i_normal) = .FALSE.
      CASE (q0_corr_bulk)
      END SELECT
   END FUNCTION q0_corr_active_dirs

! **************************************************************************************************
!> \brief Madelung constant ξ of a 3D lattice in the Ewald convention of V(q = 0) (no G = 0 term),
!>
!>          v_E(x) = Σ_L erfc(ω|x+L|)/|x+L| + (4π/Ω) Σ_{G≠0} e^{−G²/4ω²} cos(G·x)/G² − π/(Ωω²)
!>          ξ      = lim_{x→0} [1/|x| − v_E(x)]
!>                 = 2ω/√π − Σ_{L≠0} erfc(ω|L|)/|L| − (4π/Ω) Σ_{G≠0} e^{−G²/4ω²}/G² + π/(Ωω²),
!>
!>        independent of ω (here ω = √π/Ω^{1/3}).
!> \param hmat cell matrix, columns are the lattice vectors (bohr)
!> \return ξ (1/bohr = Hartree for unit charges)
! **************************************************************************************************
   FUNCTION q0_corr_madelung_3d(hmat) RESULT(xi)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: hmat
      REAL(KIND=dp)                                      :: xi

      REAL(KIND=dp), PARAMETER                           :: arg_max = 8.0_dp

      INTEGER                                            :: i1, i2, i3
      INTEGER, DIMENSION(3)                              :: n_g, n_l
      REAL(KIND=dp)                                      :: g2, g_cut, l_cut, omega, r, sum_g, &
                                                            sum_l, volume
      REAL(KIND=dp), DIMENSION(3)                        :: g_vec, l_vec
      REAL(KIND=dp), DIMENSION(3, 3)                     :: b_mat, h_inv

      volume = ABS(det_3x3(hmat))
      h_inv = inv_3x3(hmat)
      ! reciprocal vectors b_i = 2π (h⁻¹)_i,: (rows), b_i · a_j = 2π δ_ij
      b_mat = twopi*TRANSPOSE(h_inv)
      omega = SQRT(pi)/volume**(1.0_dp/3.0_dp)
      ! erfc(ω L) < e^{−64} and e^{−G²/4ω²} < e^{−64} beyond these radii
      l_cut = arg_max/omega
      g_cut = 2.0_dp*omega*arg_max
      DO i1 = 1, 3
         ! lattice: |m_i| ≤ L / h_i with the cell height h_i = 2π/|b_i|
         n_l(i1) = CEILING(l_cut*NORM2(b_mat(:, i1))/twopi) + 1
         ! reciprocal: |m_i| = |G·a_i|/2π ≤ G |a_i|/2π
         n_g(i1) = CEILING(g_cut*NORM2(hmat(:, i1))/twopi) + 1
      END DO

      sum_l = 0.0_dp
      DO i1 = -n_l(1), n_l(1)
         DO i2 = -n_l(2), n_l(2)
            DO i3 = -n_l(3), n_l(3)
               IF (i1 == 0 .AND. i2 == 0 .AND. i3 == 0) CYCLE
               l_vec = i1*hmat(:, 1) + i2*hmat(:, 2) + i3*hmat(:, 3)
               r = NORM2(l_vec)
               IF (r > l_cut) CYCLE
               sum_l = sum_l + ERFC(omega*r)/r
            END DO
         END DO
      END DO

      sum_g = 0.0_dp
      DO i1 = -n_g(1), n_g(1)
         DO i2 = -n_g(2), n_g(2)
            DO i3 = -n_g(3), n_g(3)
               IF (i1 == 0 .AND. i2 == 0 .AND. i3 == 0) CYCLE
               g_vec = i1*b_mat(:, 1) + i2*b_mat(:, 2) + i3*b_mat(:, 3)
               g2 = SUM(g_vec**2)
               IF (g2 > g_cut**2) CYCLE
               sum_g = sum_g + EXP(-g2/(4.0_dp*omega**2))/g2
            END DO
         END DO
      END DO

      xi = 2.0_dp*omega/SQRT(pi) - sum_l - fourpi/volume*sum_g + pi/(volume*omega**2)

   END FUNCTION q0_corr_madelung_3d

! **************************************************************************************************
!> \brief Measure and reciprocal vectors b_i (b_i · a_j = 2π δ_ij) of a periodic cell of any shape:
!>        slab, the layer area A = |a_1 × a_2| and the in-plane b_1, b_2 of a_1 = a_{i_par(1)},
!>        a_2 = a_{i_par(2)}; bulk, the cell volume Ω = |det h| and b_i = 2π (h⁻¹)ᵀ e_i; wire along
!>        the Cartesian axis i_wire, the repeat L = |a_{i_wire}| and b_1 = 2π ê_{i_wire}/L.
!> \param bs_env band-structure environment; the cell matrix hmat and, for a slab, qc%i_par
!> \param slab .TRUE. for a slab (PERIODIC XY, YZ or XZ), .FALSE. for PERIODIC XYZ (ignored for a
!>        wire)
!> \param measure L in bohr (wire), A in bohr² (slab) or Ω in bohr³ (bulk)
!> \param b_recip reciprocal vectors b_recip(1:3, i), Cartesian, 1/bohr; column 3 is zero for a slab,
!>        columns 2 and 3 for a wire
!> \param i_wire Cartesian axis of a wire; a wire if present and > 0
! **************************************************************************************************
   SUBROUTINE q0_corr_cell_geometry(bs_env, slab, measure, b_recip, i_wire)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL, INTENT(IN)                                :: slab
      REAL(KIND=dp), INTENT(OUT)                         :: measure
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT)        :: b_recip
      INTEGER, INTENT(IN), OPTIONAL                      :: i_wire

      REAL(KIND=dp)                                      :: area
      REAL(KIND=dp), DIMENSION(3)                        :: a_1, a_2, normal
      REAL(KIND=dp), DIMENSION(3, 3)                     :: h_inv

      b_recip(:, :) = 0.0_dp

      IF (PRESENT(i_wire)) THEN
         IF (i_wire > 0) THEN
            ! L = |a_{i_wire}|, the cell vector along the wire axis; b_1 = 2π ê_{i_wire}/L.
            measure = NORM2(bs_env%hmat(:, i_wire))
            CPASSERT(measure > 0.0_dp)
            b_recip(i_wire, 1) = twopi/measure
            RETURN
         END IF
      END IF

      IF (.NOT. slab) THEN
         ! Ω = |det h|; b_i are the rows of 2π h⁻¹ (b_i · a_j = 2π δ_ij by construction).
         measure = ABS(det_3x3(bs_env%hmat))
         CPASSERT(measure > 0.0_dp)
         h_inv = inv_3x3(bs_env%hmat)
         b_recip(:, :) = twopi*TRANSPOSE(h_inv)
         RETURN
      END IF

      ! The columns of hmat are the Cartesian cell vectors (bohr); a_1, a_2 span the layer.
      CPASSERT(bs_env%q0_corr%i_normal > 0)
      a_1 = bs_env%hmat(:, bs_env%q0_corr%i_par(1))
      a_2 = bs_env%hmat(:, bs_env%q0_corr%i_par(2))

      ! normal = a_1 × a_2; its length is the layer area A, its direction the layer normal n.
      normal = [a_1(2)*a_2(3) - a_1(3)*a_2(2), &
                a_1(3)*a_2(1) - a_1(1)*a_2(3), &
                a_1(1)*a_2(2) - a_1(2)*a_2(1)]
      area = NORM2(normal)
      CPASSERT(area > 0.0_dp)
      ! n = (a_1 × a_2)/A, the unit normal used to build the in-plane reciprocal vectors.
      normal = normal/area

      ! b_1 = 2π (a_2 × n)/A and b_2 = 2π (n × a_1)/A satisfy b_i·a_j = 2π δ_ij in the plane.
      b_recip(:, 1) = twopi*[a_2(2)*normal(3) - a_2(3)*normal(2), &
                             a_2(3)*normal(1) - a_2(1)*normal(3), &
                             a_2(1)*normal(2) - a_2(2)*normal(1)]/area
      b_recip(:, 2) = twopi*[normal(2)*a_1(3) - normal(3)*a_1(2), &
                             normal(3)*a_1(1) - normal(1)*a_1(3), &
                             normal(1)*a_1(2) - normal(2)*a_1(1)]/area
      measure = area

   END SUBROUTINE q0_corr_cell_geometry

! **************************************************************************************************
!> \brief Ratio ρ(q, iω) = c(iω)/(1 + γ(iω) q²) of the in-plane head to q̂ᵀ S(iω) q̂
!>        of a slab or wire (fitted in q0_corr_finite_q_head_2d, c = 1 and γ = 0 where the fit is
!>        not of screening form).
!> \param qc Γ-point correction data
!> \param q in-plane |q| (1/bohr)
!> \param i_w frequency index
!> \return ρ(q, iω)
! **************************************************************************************************
   PURE FUNCTION q0_corr_head_ratio(qc, q, i_w) RESULT(rho)
      TYPE(q0_corr_type), INTENT(IN)                     :: qc
      REAL(KIND=dp), INTENT(IN)                          :: q
      INTEGER, INTENT(IN)                                :: i_w
      REAL(KIND=dp)                                      :: rho

      ! c/(1 + γ q²)
      rho = qc%q_par(1, i_w)/(1.0_dp + qc%q_par(2, i_w)*q*q)
   END FUNCTION q0_corr_head_ratio

! **************************************************************************************************
!> \brief Slab: tabulates the head and wing kernels, integrated over the Brillouin-zone cell around
!>        Γ, on a regular mesh of in-plane minimum-image displacements R, per frequency:
!>
!>          K_h(R,iω)   = (A/(2π)²) ∮dq̂ w(q̂) ∫_0^{q_max} dq q · [−4π² a/(1 + 2πq a)] cos(q q̂·R)
!>          K_w,α(R,iω) = (A/(2π)²) ∮dq̂ w(q̂) q̂_α ∫_0^{q_max} dq q · [2π/(1 + 2πq a)] sin(q q̂·R)
!>
!>        a = q̂ᵀ S q̂ · ρ(q, iω); K_h1, K_h2, K_w1,α have an extra factor q, q², q. Then calls
!>        q0_corr_tabulate_remainder_2d. GPW slab (qc%ao_head): no wing kernels, head tables at the
!>        outputs i, K(R, i) = Σ_k w2t_ik K(R, iω_k). Bulk: only calls q0_corr_direction_coefficients.
!>        Wire: only calls q0_corr_tabulate_wire.
!> \param bs_env band-structure environment; the tables are stored in its q0_corr
!> \param qs_env QS environment, for the atoms and the RI_AUX basis of the zone remainder
! **************************************************************************************************
   SUBROUTINE q0_corr_tabulate(bs_env, qs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'q0_corr_tabulate'
      INTEGER, PARAMETER                                 :: n_face = 24, n_radial = 32, &
                                                            n_tab_rem = q0_corr_n_tab_rem

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER                                            :: handle, i_atom, i_dir, i_node, i_pair, &
                                                            i_tab, i_u, i_v, i_w, n_dir, n_tab, n_w
      LOGICAL                                            :: wings
      REAL(KIND=dp)                                      :: a_q, a_scalar, area_bz, denom, jac, &
                                                            proj, q, q_max, radial_w, start_time, &
                                                            term_h, term_w
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cos_q, dir_radius, dir_weight, kh, kh1, &
                                                            kh2, nodes, rule, sin_q
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dir_hat, kw, kw1, q_node
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: coef_h, coef_w
      REAL(KIND=dp), DIMENSION(3)                        :: R_cart
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(q0_corr_type), POINTER                        :: qc

      ! n_tab_rem: points per direction of the remainder tables (the remainder is smooth in R)

      CALL timeset(routineN, handle)

      start_time = m_walltime()
      qc => bs_env%q0_corr
      n_w = qc%n_w

      SELECT CASE (qc%geometry)
      CASE (q0_corr_bulk)
         ! Bulk cell: no tables; head constant and A, B tensors by quadrature.
         CALL q0_corr_direction_coefficients(bs_env)
         qc%wall_time = qc%wall_time + m_walltime() - start_time
         CALL timestop(handle)
         RETURN
      CASE (q0_corr_wire)
         ! Wire: the five kernel tables K_i(R, iω); the head tensor is not needed afterwards.
         CALL q0_corr_tabulate_wire(bs_env)
         DEALLOCATE (qc%S_head)
         qc%wall_time = qc%wall_time + m_walltime() - start_time
         CALL timestop(handle)
         RETURN
      CASE (q0_corr_slab)
         ! Slab: the tables below
      CASE DEFAULT
         CPABORT("Gamma-point correction: geometry not set")
      END SELECT

      ! Area of the small Brillouin zone, (2π)²/A; dividing by it gives the A/(2π)² prefactor.
      area_bz = twopi**2/qc%measure

      ! Angular quadrature (q̂, w(q̂), q_max(q̂)) and the radial Gauss-Legendre rule on [−1, 1].
      CALL q0_corr_ws_cell(bs_env, .TRUE., n_face, dir_hat, dir_weight, dir_radius)
      n_dir = SIZE(dir_weight)
      ALLOCATE (nodes(n_radial), rule(n_radial))
      CALL gauss_legendre(n_radial, nodes, rule)

      ! wing kernels only for the fold into W (not for the head on Σ^c of a GPW slab)
      wings = .NOT. qc%ao_head

      ! Square n_tab x n_tab table, flattened: K_head(i_R, i_w), K_wing(i_R, α, i_w).
      ! Out-of-plane expansion: the same integrands times q and q² (K_h1, K_h2, K_w1).
      n_tab = q0_corr_n_tab_slab
      ALLOCATE (qc%K_head(n_tab*n_tab, n_w), qc%K_head1(n_tab*n_tab, n_w), qc%K_head2(n_tab*n_tab, n_w))
      qc%K_head(:, :) = 0.0_dp
      qc%K_head1(:, :) = 0.0_dp
      qc%K_head2(:, :) = 0.0_dp
      IF (wings) THEN
         ALLOCATE (qc%K_wing(n_tab*n_tab, 3, n_w), qc%K_wing1(n_tab*n_tab, 3, n_w))
         qc%K_wing(:, :, :) = 0.0_dp
         qc%K_wing1(:, :, :) = 0.0_dp
      END IF

      ! R-independent radial factors per direction, frequency and node x ∈ [−1, 1]:
      !   q = q_max (x + 1)/2,   a = q̂ᵀ S q̂ · ρ(q, iω),   radial_w = (q_max/2) w_GL · q / (1 + 2πq a)
      !   coef_h = w(q̂) A/(2π)² · radial_w · 4π² a,   coef_w = w(q̂) A/(2π)² · radial_w · 2π
      ALLOCATE (q_node(n_radial, n_dir), coef_h(n_radial, n_w, n_dir))
      IF (wings) ALLOCATE (coef_w(n_radial, n_w, n_dir))
      DO i_dir = 1, n_dir
         q_max = dir_radius(i_dir)
         jac = dir_weight(i_dir)/area_bz
         DO i_node = 1, n_radial
            q_node(i_node, i_dir) = 0.5_dp*q_max*(nodes(i_node) + 1.0_dp)
         END DO
         DO i_w = 1, n_w
            a_scalar = DOT_PRODUCT(dir_hat(:, i_dir), &
                                   MATMUL(qc%S_head(:, :, i_w), dir_hat(:, i_dir)))
            DO i_node = 1, n_radial
               q = q_node(i_node, i_dir)
               a_q = a_scalar*q0_corr_head_ratio(qc, q, i_w)
               denom = 1.0_dp + twopi*q*a_q
               radial_w = 0.5_dp*q_max*rule(i_node)*q/denom
               coef_h(i_node, i_w, i_dir) = jac*radial_w*4.0_dp*pi**2*a_q
               IF (wings) coef_w(i_node, i_w, i_dir) = jac*radial_w*twopi
            END DO
         END DO
      END DO

      ! Table points evenly spaced in fractional coordinates over [−1/2, 1/2]² (both ends included),
      ! round-robin over the ranks, then over the threads.
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          PRIVATE(i_tab, i_u, i_v, R_cart, i_dir, proj, i_w, i_node, q, term_h, term_w, &
!$OMP                  phase, cos_q, sin_q, kh, kh1, kh2, kw, kw1) &
!$OMP          SHARED(qc, bs_env, n_tab, n_dir, n_w, dir_hat, q_node, coef_h, coef_w, wings)
      ALLOCATE (cos_q(n_radial), sin_q(n_radial), kh(n_w), kh1(n_w), kh2(n_w), kw(3, n_w), &
                kw1(3, n_w))
!$OMP DO SCHEDULE(dynamic, 16)
      DO i_tab = bs_env%para_env%mepos + 1, n_tab*n_tab, bs_env%para_env%num_pe
         ! i_tab − 1 = i_u + n_tab·i_v, with i_u, i_v ∈ {0, …, n_tab − 1}.
         i_u = MODULO(i_tab - 1, n_tab)
         i_v = (i_tab - 1)/n_tab
         ! R = (i_u/(n_tab−1) − 1/2) a_1 + (i_v/(n_tab−1) − 1/2) a_2, a_k = a_{i_par(k)}, Cartesian, bohr.
         R_cart = bs_env%hmat(:, qc%i_par(1))*(REAL(i_u, dp)/REAL(n_tab - 1, dp) - 0.5_dp) + &
                  bs_env%hmat(:, qc%i_par(2))*(REAL(i_v, dp)/REAL(n_tab - 1, dp) - 0.5_dp)
         kh(:) = 0.0_dp
         kh1(:) = 0.0_dp
         kh2(:) = 0.0_dp
         kw(:, :) = 0.0_dp
         kw1(:, :) = 0.0_dp

         DO i_dir = 1, n_dir
            ! projection t = q̂·R and the phases cos(q t), sin(q t) at the radial nodes
            proj = DOT_PRODUCT(dir_hat(:, i_dir), R_cart)
            DO i_node = 1, n_radial
               phase = EXP(CMPLX(0.0_dp, q_node(i_node, i_dir)*proj, KIND=dp))
               cos_q(i_node) = REAL(phase, KIND=dp)
               sin_q(i_node) = AIMAG(phase)
            END DO
            DO i_w = 1, n_w
               DO i_node = 1, n_radial
                  q = q_node(i_node, i_dir)
                  ! K_h += w(q̂) A/(2π)² · dq q · [−4π² a/(1 + 2πq a)] cos(q q̂·R)
                  term_h = -coef_h(i_node, i_w, i_dir)*cos_q(i_node)
                  kh(i_w) = kh(i_w) + term_h
                  ! K_h1, K_h2: the integrand times q, q² (expansion of e^{−q|z−z_s|})
                  kh1(i_w) = kh1(i_w) + term_h*q
                  kh2(i_w) = kh2(i_w) + term_h*q*q
                  IF (.NOT. wings) CYCLE
                  ! K_w,α += w(q̂) A/(2π)² · dq q · [2π/(1 + 2πq a)] sin(q q̂·R) q̂_α, K_w1,α times q
                  term_w = coef_w(i_node, i_w, i_dir)*sin_q(i_node)
                  kw(:, i_w) = kw(:, i_w) + term_w*dir_hat(:, i_dir)
                  kw1(:, i_w) = kw1(:, i_w) + term_w*q*dir_hat(:, i_dir)
               END DO
            END DO
         END DO
         qc%K_head(i_tab, :) = kh(:)
         qc%K_head1(i_tab, :) = kh1(:)
         qc%K_head2(i_tab, :) = kh2(:)
         IF (wings) THEN
            qc%K_wing(i_tab, :, :) = kw(:, :)
            qc%K_wing1(i_tab, :, :) = kw1(:, :)
         END IF
      END DO
!$OMP END DO
      DEALLOCATE (cos_q, sin_q, kh, kh1, kh2, kw, kw1)
!$OMP END PARALLEL
      DEALLOCATE (q_node, coef_h)
      IF (wings) DEALLOCATE (coef_w)

      ! Every table point was computed by exactly one rank (zeros elsewhere): sum = gather.
      CALL bs_env%para_env%sum(qc%K_head)
      CALL bs_env%para_env%sum(qc%K_head1)
      CALL bs_env%para_env%sum(qc%K_head2)
      IF (wings) THEN
         CALL bs_env%para_env%sum(qc%K_wing)
         CALL bs_env%para_env%sum(qc%K_wing1)
      END IF

      ! remainder ∫_all − ∫_cell − (1/A) Σ_{g≠0} as separate tables, per class of atoms
      CALL q0_corr_tabulate_remainder_2d(bs_env, qs_env, n_tab_rem, wings)

      ! the head tensor is not needed any more
      DEALLOCATE (qc%S_head)

      DEALLOCATE (dir_hat, dir_weight, dir_radius, nodes, rule)

      ! fractional in-plane atom positions u_A = (a⁻¹ r_A)_{i_par(1)}, v_A = (a⁻¹ r_A)_{i_par(2)}
      NULLIFY (particle_set)
      CALL get_qs_env(qs_env, particle_set=particle_set)
      IF (ALLOCATED(qc%frac_atom)) DEALLOCATE (qc%frac_atom)
      ALLOCATE (qc%frac_atom(2, SIZE(particle_set)))
      DO i_atom = 1, SIZE(particle_set)
         qc%frac_atom(1, i_atom) = DOT_PRODUCT(bs_env%ri_rs%cell%h_inv(qc%i_par(1), :), particle_set(i_atom)%r)
         qc%frac_atom(2, i_atom) = DOT_PRODUCT(bs_env%ri_rs%cell%h_inv(qc%i_par(2), :), particle_set(i_atom)%r)
      END DO

      IF (qc%ao_head) THEN
         ! GPW slab: tables at the outputs i, K(R, i) = Σ_k w2t_ik K(R, iω_k) (w2t square)
         CPASSERT(SIZE(qc%w2t, 1) == n_w)
         CPASSERT(SIZE(qc%w2t, 2) == n_w)
         CALL head_tables_frequency_to_time(qc%K_head, qc%w2t)
         CALL head_tables_frequency_to_time(qc%K_head1, qc%w2t)
         CALL head_tables_frequency_to_time(qc%K_head2, qc%w2t)
         DO i_pair = 1, SIZE(qc%K_rem_head, 3)
            CALL head_tables_frequency_to_time(qc%K_rem_head(:, :, i_pair), qc%w2t)
         END DO
      END IF

      qc%wall_time = qc%wall_time + m_walltime() - start_time
      ! GPW slab: the correction is complete here
      IF (qc%ao_head .AND. bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point head for Σ^c (2D slab, AO basis),', 'Execution time', qc%wall_time, ' s'

      CALL timestop(handle)

   END SUBROUTINE q0_corr_tabulate

! **************************************************************************************************
!> \brief In place K(R, i) = Σ_k w2t_ik K(R, iω_k) for a table K(n_R, n_w), w2t square (n_w x n_w),
!>        through a copy of K and one DGEMM.
!> \param K table, columns the frequencies on entry and the outputs on exit
!> \param w2t frequency-to-output weights w2t(i, k)
! **************************************************************************************************
   SUBROUTINE head_tables_frequency_to_time(K, w2t)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: K
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: w2t

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: K_freq

      ALLOCATE (K_freq(SIZE(K, 1), SIZE(K, 2)))
      K_freq(:, :) = K(:, :)
      ! K = K_freq w2tᵀ
      CALL dgemm('N', 'T', SIZE(K, 1), SIZE(K, 2), SIZE(K, 2), 1.0_dp, K_freq, SIZE(K, 1), w2t, &
                 SIZE(w2t, 1), 0.0_dp, K, SIZE(K, 1))
      DEALLOCATE (K_freq)
   END SUBROUTINE head_tables_frequency_to_time

! **************************************************************************************************
!> \brief Wire: tabulates the five kernels of ΔW on the n_tab points
!>        R_k = (−1/2 + (k−1)/(n_tab−1)) L of the minimum-image displacement along the wire,
!>        per frequency (h = 2π/L, g_j = j h),
!>
!>          K_i(R, iω) = (L/π) lim_{η→0} [ ∫_0^∞ dq f_i(q) e^{−η²q²} t_i(qR)
!>                                         − h Σ_{j≥1} f_i(g_j) e^{−η²g_j²} t_i(g_j R) ] ,
!>          f_1 = −v² q² a/D,  f_2 = −v q² a/D,  f_3 = −q² a/D   (t_i = cos),
!>          f_4 = v q/D,       f_5 = q/D                         (t_i = sin),
!>          v(q) = E_1(q²/4β),  β = e^{C_eff + γ_E}/(4L²),  D = 1 + v q² a,  a = S ρ(q, iω),
!>
!>        S = S_ii(iω) and ρ of the head (i = i_wire). The integral runs over the graded panel
!>        q = (h/2) t³, t ∈ [0, 1], and the panels [(j − 1/2)h, (j + 1/2)h], j = 1 .. j_max(η), with
!>        Gauss-Legendre in each; η = L/16, L/20, L/24 and the quadratic extrapolation in η² to
!>        η = 0 (linear in the results) is folded into the node weights.
!> \param bs_env band-structure environment: qc%S_head, qc%C_eff, qc%q_par, qc%measure; sets qc%K_wire
! **************************************************************************************************
   SUBROUTINE q0_corr_tabulate_wire(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_tabulate_wire'
      INTEGER, PARAMETER                                 :: n_eta = 3, n_gl = 48
      REAL(KIND=dp), DIMENSION(n_eta), PARAMETER :: &
         eta_frac = [1.0_dp/16.0_dp, 1.0_dp/20.0_dp, 1.0_dp/24.0_dp]
      REAL(KIND=dp), PARAMETER                           :: q_cut_eta = 6.5_dp

      CHARACTER(LEN=128)                                 :: message
      INTEGER                                            :: handle, i_eta, i_gl, i_kern, i_q, i_tab, &
                                                            i_w, j, n_j, n_q, n_tab, n_w
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: panel_of
      INTEGER, DIMENSION(n_eta)                          :: j_max
      REAL(KIND=dp)                                      :: a_q, beta, h, length, q, R, s_head, t, &
                                                            v_q
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cos_q, nodes, q_node, rule, sin_q, &
                                                            w_node, w_quad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: wgt
      REAL(KIND=dp), DIMENSION(5)                        :: f
      REAL(KIND=dp), DIMENSION(n_eta)                    :: eta2, extrap
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry == q0_corr_wire)
      CPASSERT(ALLOCATED(qc%C_eff) .AND. ALLOCATED(qc%S_head))
      n_w = qc%n_w
      length = qc%measure
      h = twopi/length

      ! n_tab = 2⌈L/wire_tab_spacing⌉ + 1, clipped to [wire_tab_min, wire_tab_max] (all odd)
      n_tab = MIN(MAX(2*CEILING(length/wire_tab_spacing) + 1, wire_tab_min), wire_tab_max)

      ! η_s = L·eta_frac_s, j_max(η) = ⌈q_cut_eta/(η h)⌉ + 1 (e^{−η²q²} < 5e-19 beyond), and the
      ! factors of the quadratic extrapolation in η² to η = 0: λ_s = Π_{r≠s} η_r²/(η_r² − η_s²)
      DO i_eta = 1, n_eta
         eta2(i_eta) = (eta_frac(i_eta)*length)**2
         j_max(i_eta) = CEILING(q_cut_eta/(eta_frac(i_eta)*length*h)) + 1
      END DO
      extrap(:) = lagrange_at_zero(eta2)
      n_j = MAXVAL(j_max)

      ! Nodes: n_gl on the graded panel [0, h/2], n_gl on each panel j = 1 .. n_j, then the lattice
      ! points g_j = j h; panel_of = panel or lattice index j (0: graded panel).
      n_q = n_gl*(n_j + 1) + n_j
      ALLOCATE (nodes(n_gl), rule(n_gl), q_node(n_q), w_quad(n_q), panel_of(n_q), w_node(n_q))
      CALL gauss_legendre(n_gl, nodes, rule)
      i_q = 0
      DO i_gl = 1, n_gl
         ! q = (h/2) t³, dq = (3h/2) t² dt, t = (x + 1)/2 ∈ [0, 1], dt = dx/2
         i_q = i_q + 1
         t = 0.5_dp*(nodes(i_gl) + 1.0_dp)
         q_node(i_q) = 0.5_dp*h*t**3
         w_quad(i_q) = 0.5_dp*rule(i_gl)*1.5_dp*h*t**2
         panel_of(i_q) = 0
      END DO
      DO j = 1, n_j
         DO i_gl = 1, n_gl
            ! q = (j − 1/2) h + (x + 1) h/2 on [(j − 1/2)h, (j + 1/2)h], dq = (h/2) dx
            i_q = i_q + 1
            q_node(i_q) = (REAL(j, dp) - 0.5_dp)*h + 0.5_dp*h*(nodes(i_gl) + 1.0_dp)
            w_quad(i_q) = 0.5_dp*h*rule(i_gl)
            panel_of(i_q) = j
         END DO
      END DO
      DO j = 1, n_j
         ! − h Σ_{j≥1} f(g_j) e^{−η²g_j²} t(g_j R)
         i_q = i_q + 1
         q_node(i_q) = REAL(j, dp)*h
         w_quad(i_q) = -h
         panel_of(i_q) = j
      END DO
      CPASSERT(i_q == n_q)

      ! w_node = (L/π) Σ_η λ_η e^{−η²q²} w_quad, the node in the η sum only up to j_max(η)
      DO i_q = 1, n_q
         w_node(i_q) = 0.0_dp
         DO i_eta = 1, n_eta
            IF (panel_of(i_q) > j_max(i_eta)) CYCLE
            w_node(i_q) = w_node(i_q) + extrap(i_eta)*EXP(-eta2(i_eta)*q_node(i_q)**2)*w_quad(i_q)
         END DO
         w_node(i_q) = length/pi*w_node(i_q)
      END DO

      ! wgt(q, i, iω) = w_node f_i(q, iω), R independent
      ALLOCATE (wgt(n_q, 5, n_w))
      DO i_w = 1, n_w
         s_head = qc%S_head(qc%i_wire, qc%i_wire, i_w)
         IF (s_head <= 0.0_dp) THEN
            WRITE (message, '(A,ES9.2,A)') 'Gamma-point correction: the wire head S(i omega) is '// &
               'not positive at omega = ', qc%freq(i_w), ' Hartree.'
            CPABORT(TRIM(message))
         END IF
         ! β = e^{C_eff + γ_E}/(4L²): v(q) = E_1(q²/4β) = −2 ln(qL) + C_eff + O(q²)
         beta = EXP(qc%C_eff(i_w) + euler)/(4.0_dp*length**2)
         DO i_q = 1, n_q
            q = q_node(i_q)
            ! a = S ρ(q, iω), v = E_1(q²/4β), D = 1 + v q² a
            a_q = s_head*q0_corr_head_ratio(qc, q, i_w)
            v_q = expint(1, q*q/(4.0_dp*beta))
            f(:) = [-v_q**2*q*q*a_q, -v_q*q*q*a_q, -q*q*a_q, v_q*q, q]/(1.0_dp + v_q*q*q*a_q)
            wgt(i_q, :, i_w) = w_node(i_q)*f(:)
         END DO
      END DO
      DEALLOCATE (nodes, rule, w_quad, panel_of, w_node)

      IF (ALLOCATED(qc%K_wire)) DEALLOCATE (qc%K_wire)
      ALLOCATE (qc%K_wire(n_tab, 5, n_w))
      qc%K_wire(:, :, :) = 0.0_dp

      ! Table points round-robin over the ranks, then over the threads:
      ! K_i(R_k, iω) = Σ_q wgt(q, i, iω) t_i(q R_k)
!$OMP PARALLEL DEFAULT(NONE) PRIVATE(i_tab, R, i_q, i_w, i_kern, cos_q, sin_q) &
!$OMP          SHARED(qc, bs_env, n_tab, n_q, n_w, length, q_node, wgt)
      ALLOCATE (cos_q(n_q), sin_q(n_q))
!$OMP DO SCHEDULE(dynamic, 16)
      DO i_tab = bs_env%para_env%mepos + 1, n_tab, bs_env%para_env%num_pe
         R = (REAL(i_tab - 1, dp)/REAL(n_tab - 1, dp) - 0.5_dp)*length
         DO i_q = 1, n_q
            cos_q(i_q) = COS(q_node(i_q)*R)
            sin_q(i_q) = SIN(q_node(i_q)*R)
         END DO
         DO i_w = 1, n_w
            DO i_kern = 1, 3
               qc%K_wire(i_tab, i_kern, i_w) = DOT_PRODUCT(cos_q, wgt(:, i_kern, i_w))
            END DO
            DO i_kern = 4, 5
               qc%K_wire(i_tab, i_kern, i_w) = DOT_PRODUCT(sin_q, wgt(:, i_kern, i_w))
            END DO
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (cos_q, sin_q)
!$OMP END PARALLEL
      DEALLOCATE (q_node, wgt)

      ! Every table point was computed by exactly one rank (zeros elsewhere): sum = gather.
      CALL bs_env%para_env%sum(qc%K_wire)
      ! R = ±L/2 are the same pair of images: the odd kernels K_4, K_5 vanish there
      qc%K_wire(1, 4:5, :) = 0.0_dp
      qc%K_wire(n_tab, 4:5, :) = 0.0_dp

      CALL timestop(handle)

   END SUBROUTINE q0_corr_tabulate_wire

! **************************************************************************************************
!> \brief Slab: tabulates the remainder of the head and wing model outside the Brillouin-zone cell
!>        for the form-factor classes A, B (form factors ζ_A from q0_corr_form_factors):
!>
!>          K^rem_AB(R, iω) = A [ ∫_all d²q/(2π)² f_h ζ_A ζ_B cos(q·R) − ∫_cell (…)
!>                                − (1/A) Σ_{g≠0} f_h(g) ζ_A(g) ζ_B(g) cos(g·R) ] ,
!>          K^rem_A,α(R, iω) = A [ same with f_w,α ζ_A sin(q·R) ] ,
!>          f_h = −4π² a/(1 + 2πq a),   f_w,α = 2π q̂_α/(1 + 2πq a),   a = q̂ᵀ S q̂ · ρ(q, iω).
!>
!>        All terms are damped by e^{−σ²q²}, then extrapolated quadratically in σ² to σ = 0.
!>        In-plane vectors q, R have two components along the axes i_par(1), i_par(2); the wing
!>        tables store α = i_par(1), i_par(2) as 1, 2.
!> \param bs_env band-structure environment: qc%S_head, qc%measure, hmat; sets qc%K_rem_head (and qc%K_rem_wing)
!> \param qs_env QS environment, for the atoms and the RI_AUX basis of the form factors
!> \param n_tab points per direction of the tabulation mesh
!> \param wings also tabulate the wing remainder K^rem_A,α
! **************************************************************************************************
   SUBROUTINE q0_corr_tabulate_remainder_2d(bs_env, qs_env, n_tab, wings)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: n_tab
      LOGICAL, INTENT(IN)                                :: wings

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_tabulate_remainder_2d'
      INTEGER, PARAMETER :: n_angle = 512, n_chunk = 32, n_face = 24, n_grid_phi = 4096, &
                            n_radial = 192, n_radial_cell = 32, n_sigma = 3
      REAL(KIND=dp), DIMENSION(n_sigma), PARAMETER :: &
         sigma_frac = [1.0_dp/16.0_dp, 1.0_dp/20.0_dp, 1.0_dp/24.0_dp]
      REAL(KIND=dp), PARAMETER                           :: q_cut_sigma = 6.0_dp

      INTEGER                                            :: i_item, last_pass, n_chunks
      INTEGER :: cls_a, cls_b, handle, i_a, i_c, i_dir, i_g, i_pair, i_pass, i_q, i_r, i_s, &
                 i_tab, i_u, i_v, i_w, m1, m2, m_max, n_c, n_cell, n_dir, n_g, n_half, n_pair, n_pass, &
                 n_q, n_w, n_col
      COMPLEX(KIND=dp)                                   :: phase
      REAL(KIND=dp)                                      :: a_q, area, b_len, denom, dq_phi, q, &
                                                            q_cut, q_cut_max, r_min, theta, w_ang, &
                                                            w_node
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: dir_radius, dir_weight, extrap, nodes, &
                                                            phi_a, phi_b, q_abs, rule
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: base_h, base_wx, base_wy, dir_hat, &
                                                            phase_qr, phi, q_vec, R_chunk, res, wgt
      REAL(KIND=dp), DIMENSION(2)                        :: b1, b2, g2, q_hat
      REAL(KIND=dp), DIMENSION(3)                        :: R_cart
      REAL(KIND=dp), DIMENSION(n_sigma)                  :: s2
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      qc => bs_env%q0_corr
      ! correction frequencies ω_k, k = 1 .. n_w (q0_corr_init)
      n_w = qc%n_w
      area = qc%measure
      ! one weight column per (frequency, σ)
      n_col = n_w*n_sigma

      ! shortest in-plane lattice vector and the in-plane reciprocal vectors b_i·a_j = 2π δ_ij;
      ! two-component in-plane vectors are given in the axes (i_par(1), i_par(2))
      r_min = HUGE(1.0_dp)
      DO m1 = -2, 2
         DO m2 = -2, 2
            IF (m1 == 0 .AND. m2 == 0) CYCLE
            R_cart = REAL(m1, dp)*bs_env%hmat(:, qc%i_par(1)) + REAL(m2, dp)*bs_env%hmat(:, qc%i_par(2))
            r_min = MIN(r_min, NORM2(R_cart(qc%i_par)))
         END DO
      END DO
      CALL q0_corr_reciprocal_2d(bs_env%hmat(qc%i_par, qc%i_par), b1, b2)
      DO i_s = 1, n_sigma
         s2(i_s) = (sigma_frac(i_s)*r_min)**2
      END DO
      q_cut_max = q_cut_sigma/(sigma_frac(n_sigma)*r_min)

      ! form-factor classes and ζ_A(q) on a uniform grid [0, q_cut_max]
      dq_phi = q_cut_max/REAL(n_grid_phi, dp)
      CALL q0_corr_form_factors(qs_env, bs_env, n_grid_phi, dq_phi, phi)

      ! node set: (a) ∫_all, (b) −∫_cell, (c) −(1/A) Σ_{g≠0}; vectors in q_vec, the base weights
      ! (quadrature weight · damping · f, without form factors) per (frequency, σ) column
      b_len = MIN(NORM2(b1), NORM2(b2))
      m_max = CEILING(2.0_dp*q_cut_max/b_len) + 1
      n_g = 0
      DO m1 = -m_max, m_max
         DO m2 = -m_max, m_max
            IF (m1 == 0 .AND. m2 == 0) CYCLE
            IF (NORM2(REAL(m1, dp)*b1 + REAL(m2, dp)*b2) < q_cut_max) n_g = n_g + 1
         END DO
      END DO
      CALL q0_corr_ws_cell(bs_env, .TRUE., n_face, dir_hat, dir_weight, dir_radius)
      n_dir = SIZE(dir_weight)
      n_cell = n_dir*n_radial_cell
      n_q = (n_angle/2)*n_radial*n_sigma + n_cell*n_sigma + n_g
      ALLOCATE (q_vec(2, n_q), q_abs(n_q), base_h(n_q, n_col))
      base_h(:, :) = 0.0_dp
      IF (wings) THEN
         ALLOCATE (base_wx(n_q, n_col), base_wy(n_q, n_col))
         base_wx(:, :) = 0.0_dp
         base_wy(:, :) = 0.0_dp
      END IF
      i_q = 0

      ! (a) ∫_all d²q/(2π)²: half circle × 2, weight (1/(2π)²)(2π/n_angle)·2·w_GL q, only in the
      !     columns of its own σ
      ALLOCATE (nodes(n_radial), rule(n_radial))
      CALL gauss_legendre(n_radial, nodes, rule)
      w_ang = 2.0_dp*(twopi/REAL(n_angle, dp))/twopi**2
      DO i_s = 1, n_sigma
         q_cut = q_cut_sigma/SQRT(s2(i_s))
         DO i_a = 1, n_angle/2
            theta = twopi*REAL(i_a - 1, dp)/REAL(n_angle, dp)
            phase = EXP(CMPLX(0.0_dp, theta, KIND=dp))
            q_hat = [REAL(phase, KIND=dp), AIMAG(phase)]
            DO i_r = 1, n_radial
               i_q = i_q + 1
               q = 0.5_dp*q_cut*(nodes(i_r) + 1.0_dp)
               q_vec(:, i_q) = q*q_hat
               w_node = w_ang*0.5_dp*q_cut*rule(i_r)*q*EXP(-s2(i_s)*q*q)
               CALL node_weights(i_q, q, q_hat, w_node, i_s)
            END DO
         END DO
      END DO
      DEALLOCATE (nodes, rule)

      ! (b) −∫_cell d²q/(2π)²: the cell quadrature of q0_corr_tabulate,
      !     weight −w(q̂)/(2π)² (q_max/2) w_GL q
      ALLOCATE (nodes(n_radial_cell), rule(n_radial_cell))
      CALL gauss_legendre(n_radial_cell, nodes, rule)
      DO i_s = 1, n_sigma
         DO i_dir = 1, n_dir
            q_hat = dir_hat(qc%i_par, i_dir)
            DO i_r = 1, n_radial_cell
               i_q = i_q + 1
               q = 0.5_dp*dir_radius(i_dir)*(nodes(i_r) + 1.0_dp)
               q_vec(:, i_q) = q*q_hat
               w_node = -dir_weight(i_dir)/twopi**2*0.5_dp*dir_radius(i_dir)*rule(i_r)*q* &
                        EXP(-s2(i_s)*q*q)
               CALL node_weights(i_q, q, q_hat, w_node, i_s)
            END DO
         END DO
      END DO
      DEALLOCATE (nodes, rule, dir_hat, dir_weight, dir_radius)

      ! (c) −(1/A) Σ_{0<|g|<6/σ_min} f(g) e^{−σ²g²}, in every σ column
      i_g = 0
      DO m1 = -m_max, m_max
         DO m2 = -m_max, m_max
            IF (m1 == 0 .AND. m2 == 0) CYCLE
            g2 = REAL(m1, dp)*b1 + REAL(m2, dp)*b2
            q = NORM2(g2)
            IF (q >= q_cut_max) CYCLE
            i_q = i_q + 1
            q_vec(:, i_q) = g2
            DO i_s = 1, n_sigma
               CALL node_weights(i_q, q, g2/q, -EXP(-s2(i_s)*q*q)/area, i_s)
            END DO
         END DO
      END DO
      CPASSERT(i_q == n_q)
      DO i_q = 1, n_q
         q_abs(i_q) = NORM2(q_vec(:, i_q))
      END DO

      ! output tables: head per class pair, wing per class
      n_pair = qc%n_class*(qc%n_class + 1)/2
      IF (ALLOCATED(qc%K_rem_head)) DEALLOCATE (qc%K_rem_head)
      IF (ALLOCATED(qc%K_rem_wing)) DEALLOCATE (qc%K_rem_wing)
      ALLOCATE (qc%K_rem_head(n_tab*n_tab, n_w, n_pair))
      qc%K_rem_head(:, :, :) = 0.0_dp
      IF (wings) THEN
         ALLOCATE (qc%K_rem_wing(n_tab*n_tab, 2, n_w, qc%n_class))
         qc%K_rem_wing(:, :, :, :) = 0.0_dp
      END IF

      ! σ² → 0 extrapolation factors, times A
      ALLOCATE (extrap(n_sigma))
      extrap(:) = lagrange_at_zero(s2)*area

      ! first half of the table points (the rest follows by R → −R symmetry)
      n_half = (n_tab*n_tab + 1)/2
      ! Work items (pass, chunk of table points), round-robin over the ranks. Passes: every class pair
      ! (A ≤ B) for the head, then (with wings) every class for the wing along i_par(1) and i_par(2).
      ALLOCATE (wgt(n_q, n_col), res(n_chunk, n_col), phase_qr(n_chunk, n_q), R_chunk(2, n_chunk))
      ALLOCATE (phi_a(n_q), phi_b(n_q))
      n_pass = n_pair
      IF (wings) n_pass = n_pair + 2*qc%n_class
      n_chunks = (n_half + n_chunk - 1)/n_chunk
      last_pass = 0
      DO i_item = bs_env%para_env%mepos + 1, n_pass*n_chunks, bs_env%para_env%num_pe
         i_pass = (i_item - 1)/n_chunks + 1
         i_tab = MODULO(i_item - 1, n_chunks)*n_chunk + 1
         IF (i_pass /= last_pass) THEN
            last_pass = i_pass
            ! weights of this pass: base × ζ_A ζ_B (head) or base × ζ_A (wing)
            IF (i_pass <= n_pair) THEN
               ! pair index i_pair = A + B(B−1)/2 with A ≤ B
               i_pair = i_pass
               cls_b = CEILING((SQRT(8.0_dp*REAL(i_pair, dp) + 1.0_dp) - 1.0_dp)/2.0_dp)
               cls_a = i_pair - cls_b*(cls_b - 1)/2
               CALL interpolate_phi(cls_a, phi_a)
               CALL interpolate_phi(cls_b, phi_b)
               DO i_c = 1, n_col
                  wgt(:, i_c) = base_h(:, i_c)*phi_a(:)*phi_b(:)
               END DO
            ELSE
               cls_a = (i_pass - n_pair + 1)/2
               CALL interpolate_phi(cls_a, phi_a)
               IF (MODULO(i_pass - n_pair, 2) == 1) THEN
                  DO i_c = 1, n_col
                     wgt(:, i_c) = base_wx(:, i_c)*phi_a(:)
                  END DO
               ELSE
                  DO i_c = 1, n_col
                     wgt(:, i_c) = base_wy(:, i_c)*phi_a(:)
                  END DO
               END IF
            END IF
         END IF
         ! table points of the chunk: cos/sin(q·R) (chunk x n_q) times the weights (n_q x n_col)
         n_c = MIN(n_chunk, n_half - i_tab + 1)
         DO i_c = 1, n_c
            i_u = MODULO(i_tab + i_c - 2, n_tab)
            i_v = (i_tab + i_c - 2)/n_tab
            R_cart = bs_env%hmat(:, qc%i_par(1))*(REAL(i_u, dp)/REAL(n_tab - 1, dp) - 0.5_dp) + &
                     bs_env%hmat(:, qc%i_par(2))*(REAL(i_v, dp)/REAL(n_tab - 1, dp) - 0.5_dp)
            R_chunk(:, i_c) = R_cart(qc%i_par)
         END DO
         ! Head passes use only the cosine, wing passes only the sine.
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(static) PRIVATE(i_q, i_c, theta) &
!$OMP             SHARED(n_q, n_c, q_vec, R_chunk, phase_qr, i_pass, n_pair)
         DO i_q = 1, n_q
            DO i_c = 1, n_c
               theta = q_vec(1, i_q)*R_chunk(1, i_c) + q_vec(2, i_q)*R_chunk(2, i_c)
               IF (i_pass <= n_pair) THEN
                  phase_qr(i_c, i_q) = COS(theta)
               ELSE
                  phase_qr(i_c, i_q) = SIN(theta)
               END IF
            END DO
         END DO
!$OMP END PARALLEL DO
         CALL dgemm('N', 'N', n_c, n_col, n_q, 1.0_dp, phase_qr, n_chunk, wgt, n_q, 0.0_dp, res, n_chunk)
         ! D(σ) = D(0) + c₁σ² + c₂σ⁴ → D(0), times A
         DO i_s = 1, n_sigma
            DO i_w = 1, n_w
               i_c = i_w + (i_s - 1)*n_w
               IF (i_pass <= n_pair) THEN
                  qc%K_rem_head(i_tab:i_tab + n_c - 1, i_w, i_pair) = &
                     qc%K_rem_head(i_tab:i_tab + n_c - 1, i_w, i_pair) + extrap(i_s)*res(1:n_c, i_c)
               ELSE IF (MODULO(i_pass - n_pair, 2) == 1) THEN
                  qc%K_rem_wing(i_tab:i_tab + n_c - 1, 1, i_w, cls_a) = &
                     qc%K_rem_wing(i_tab:i_tab + n_c - 1, 1, i_w, cls_a) + extrap(i_s)*res(1:n_c, i_c)
               ELSE
                  qc%K_rem_wing(i_tab:i_tab + n_c - 1, 2, i_w, cls_a) = &
                     qc%K_rem_wing(i_tab:i_tab + n_c - 1, 2, i_w, cls_a) + extrap(i_s)*res(1:n_c, i_c)
               END IF
            END DO
         END DO
      END DO
      CALL bs_env%para_env%sum(qc%K_rem_head)
      IF (wings) CALL bs_env%para_env%sum(qc%K_rem_wing)
      ! mirror of the second half: K(−R) = K(R) for the head, K(−R) = −K(R) for the wing
      DO i_tab = n_half + 1, n_tab*n_tab
         qc%K_rem_head(i_tab, :, :) = qc%K_rem_head(n_tab*n_tab + 1 - i_tab, :, :)
         IF (wings) qc%K_rem_wing(i_tab, :, :, :) = -qc%K_rem_wing(n_tab*n_tab + 1 - i_tab, :, :, :)
      END DO
      DEALLOCATE (wgt, res, phase_qr, R_chunk, phi_a, phi_b, base_h, q_vec, q_abs, extrap, phi)
      IF (wings) DEALLOCATE (base_wx, base_wy)

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Base weights of node i_q in the σ columns i_s: w · f_h and w · f_w,α with
!>        f_h = −4π² a/(1 + 2πq a), f_w,α = 2π q̂_α/(1 + 2πq a), a = q̂ᵀSq̂ ρ(q, iω).
!> \param i_q node index
!> \param qq |q|
!> \param qh unit vector q̂ (in-plane)
!> \param w quadrature weight times damping (sign included)
!> \param is σ index
! **************************************************************************************************
      SUBROUTINE node_weights(i_q, qq, qh, w, is)
         INTEGER, INTENT(IN)                                :: i_q
         REAL(KIND=dp), INTENT(IN)                          :: qq
         REAL(KIND=dp), DIMENSION(2), INTENT(IN)            :: qh
         REAL(KIND=dp), INTENT(IN)                          :: w
         INTEGER, INTENT(IN)                                :: is

         INTEGER                                            :: ic, iw

         DO iw = 1, n_w
            a_q = DOT_PRODUCT(qh, MATMUL(qc%S_head(qc%i_par, qc%i_par, iw), qh))*q0_corr_head_ratio(qc, qq, iw)
            denom = 1.0_dp + twopi*qq*a_q
            ic = iw + (is - 1)*n_w
            base_h(i_q, ic) = w*(-4.0_dp*pi**2*a_q/denom)
            IF (wings) THEN
               base_wx(i_q, ic) = w*twopi*qh(1)/denom
               base_wy(i_q, ic) = w*twopi*qh(2)/denom
            END IF
         END DO
      END SUBROUTINE node_weights

! **************************************************************************************************
!> \brief ζ_class(|q|) at every node by linear interpolation on the uniform grid.
!> \param cls form-factor class
!> \param out ζ at the nodes
! **************************************************************************************************
      SUBROUTINE interpolate_phi(cls, out)
         INTEGER, INTENT(IN)                                :: cls
         REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: out

         INTEGER                                            :: ig, iq
         REAL(KIND=dp)                                      :: x

         DO iq = 1, n_q
            x = q_abs(iq)/dq_phi
            ig = MIN(INT(x), n_grid_phi - 1)
            x = x - REAL(ig, dp)
            out(iq) = (1.0_dp - x)*phi(ig, cls) + x*phi(ig + 1, cls)
         END DO
      END SUBROUTINE interpolate_phi

   END SUBROUTINE q0_corr_tabulate_remainder_2d

! **************************************************************************************************
!> \brief Atom heights of a slab along the layer normal ê_{i_normal} (q0_corr_slab_axes),
!>        unwrapped relative to atom 1 by the minimum image with period l_z = (a_{i_normal})_{i_normal},
!>          z_A = z_1 + d_A − l_z ANINT(d_A/l_z),   d_A = (r_A − r_1)_{i_normal},
!>        and the sheet plane z_s = mean_A z_A.
!> \param particles particles of the slab
!> \param cell periodic cell
!> \param z_sheet z_s
!> \param z_atom z_A of every atom (n_atom), optional
! **************************************************************************************************
   SUBROUTINE slab_atom_heights(particles, cell, z_sheet, z_atom)
      TYPE(particle_type), DIMENSION(:), INTENT(IN)      :: particles
      TYPE(cell_type), INTENT(IN)                        :: cell
      REAL(KIND=dp), INTENT(OUT)                         :: z_sheet
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT), OPTIONAL :: z_atom

      INTEGER                                            :: i_normal, iatom, n_atom
      INTEGER, DIMENSION(2)                              :: i_par
      REAL(KIND=dp)                                      :: d, l_z
      REAL(KIND=dp), DIMENSION(SIZE(particles))          :: z

      n_atom = SIZE(particles)
      CALL q0_corr_slab_axes(cell%perd, i_par, i_normal)
      l_z = cell%hmat(i_normal, i_normal)
      DO iatom = 1, n_atom
         d = particles(iatom)%r(i_normal) - particles(1)%r(i_normal)
         IF (l_z > 0.0_dp) d = d - l_z*ANINT(d/l_z)
         z(iatom) = particles(1)%r(i_normal) + d
      END DO
      z_sheet = SUM(z)/REAL(n_atom, dp)
      IF (PRESENT(z_atom)) z_atom(:) = z(:)

   END SUBROUTINE slab_atom_heights

! **************************************************************************************************
!> \brief Form-factor classes of the atoms of a slab: per kind, the heights d = Z_A − z_s above the
!>        sheet plane z_s (mean atom height; z along the layer normal ê_{i_normal}, q0_corr_slab_axes)
!>        are split into planes at gaps > class_plane_gap and
!>        binned around the plane mean d̄: class = (kind, plane, k), k = NINT((d − d̄)/w),
!>        w = class_bin_width, class height d_class = d̄ + k w. The first atom of a class represents it.
!> \param qs_env QS environment, for the particles and the cell
!> \param n_class number of classes
!> \param atom_class class of every atom (n_atom)
!> \param d_class height d of every class (first n_class entries used)
!> \param rep_atom representative atom of every class (first n_class entries used)
! **************************************************************************************************
   SUBROUTINE q0_corr_classify_atoms(qs_env, n_class, atom_class, d_class, rep_atom)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(OUT)                               :: n_class
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(INOUT)  :: atom_class
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: d_class
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: rep_atom

      INTEGER                                            :: i_cls, i_first, i_kind, i_s, iatom, j_s, &
                                                            n_atom, n_k, n_kind, n_plane
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of, bin_of, kind_class, order, &
                                                            plane_class, plane_of
      LOGICAL                                            :: found, new_plane
      REAL(KIND=dp)                                      :: z_sheet
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: d_sorted, plane_mean, z_atom
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles

      CALL get_qs_env(qs_env, particle_set=particles, cell=cell)
      n_atom = SIZE(particles)
      IF (ALLOCATED(atom_class)) DEALLOCATE (atom_class)
      ALLOCATE (atom_class(n_atom), z_atom(n_atom), kind_class(n_atom), d_class(n_atom), &
                rep_atom(n_atom), plane_of(n_atom), plane_mean(n_atom), bin_of(n_atom), &
                order(n_atom), d_sorted(n_atom), plane_class(n_atom), atom_of(n_atom))

      ! atom heights z = r_{i_normal} and the sheet plane z_s
      CALL slab_atom_heights(particles, cell, z_sheet, z_atom)

      ! planes per kind: sorted heights split at gaps > class_plane_gap; d̄ = d_1 + mean(d − d_1)
      n_plane = 0
      n_kind = 0
      DO iatom = 1, n_atom
         n_kind = MAX(n_kind, particles(iatom)%atomic_kind%kind_number)
      END DO
      DO i_kind = 1, n_kind
         n_k = 0
         DO iatom = 1, n_atom
            IF (particles(iatom)%atomic_kind%kind_number /= i_kind) CYCLE
            n_k = n_k + 1
            d_sorted(n_k) = z_atom(iatom) - z_sheet
            atom_of(n_k) = iatom
         END DO
         IF (n_k == 0) CYCLE
         ! sort overwrites order with the original positions: sorted entry i is atom atom_of(order(i))
         CALL sort(d_sorted, n_k, order)
         i_first = 1
         DO i_s = 1, n_k
            IF (i_s == n_k) THEN
               new_plane = .TRUE.
            ELSE
               new_plane = d_sorted(i_s + 1) - d_sorted(i_s) > class_plane_gap
            END IF
            IF (.NOT. new_plane) CYCLE
            ! atoms i_first .. i_s of the sorted list form one plane
            n_plane = n_plane + 1
            plane_mean(n_plane) = d_sorted(i_first) + &
                                  SUM(d_sorted(i_first:i_s) - d_sorted(i_first))/REAL(i_s - i_first + 1, dp)
            DO j_s = i_first, i_s
               plane_of(atom_of(order(j_s))) = n_plane
               bin_of(atom_of(order(j_s))) = NINT((d_sorted(j_s) - plane_mean(n_plane))/class_bin_width)
            END DO
            i_first = i_s + 1
         END DO
      END DO

      ! classes (plane, bin), numbered in the order of their first atom
      n_class = 0
      DO iatom = 1, n_atom
         found = .FALSE.
         DO i_cls = 1, n_class
            IF (plane_class(i_cls) == plane_of(iatom) .AND. kind_class(i_cls) == bin_of(iatom)) THEN
               atom_class(iatom) = i_cls
               found = .TRUE.
               EXIT
            END IF
         END DO
         IF (.NOT. found) THEN
            n_class = n_class + 1
            ! kind_class holds the bin index here (the plane already fixes the kind)
            plane_class(n_class) = plane_of(iatom)
            kind_class(n_class) = bin_of(iatom)
            d_class(n_class) = plane_mean(plane_of(iatom)) + REAL(bin_of(iatom), dp)*class_bin_width
            rep_atom(n_class) = iatom
            atom_class(iatom) = n_class
         END IF
      END DO
      DEALLOCATE (plane_of, plane_mean, bin_of, order, d_sorted, plane_class, atom_of)
      DEALLOCATE (z_atom, kind_class)

   END SUBROUTINE q0_corr_classify_atoms

! **************************************************************************************************
!> \brief Out-of-plane form factors of the auxiliary functions per class of atoms
!>        (q0_corr_classify_atoms) on a uniform q grid, at the class height d:
!>
!>          ζ(q) = Σ_P ∫dr φ_P(r) e^{−q|z−z_s|} / Σ_P ∫dr φ_P(r) ,
!>
!>        where a Cartesian primitive x^{n_x} y^{n_y} u^n e^{−αr²} (u = z − Z_A, n even) adds
!>        μ_{n_x} μ_{n_y} G_n(d, q) to the numerator, G_n(d, q) = ∫du u^n e^{−αu²} e^{−q|u+d|}.
!>        The Cartesian powers are read in the slab frame (x, y in-plane, z along the normal), so
!>        the class sum over the spherical functions does not depend on the orientation of the layer.
!> \param qs_env QS environment, for the particles, the cell and the RI_AUX basis
!> \param bs_env band-structure environment; sets qc%n_class and qc%atom_class
!> \param n_grid number of grid intervals
!> \param dq grid spacing (1/bohr)
!> \param phi form factors ζ(q) indexed (0:n_grid, n_class), allocated here
! **************************************************************************************************
   SUBROUTINE q0_corr_form_factors(qs_env, bs_env, n_grid, dq, phi)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: n_grid
      REAL(KIND=dp), INTENT(IN)                          :: dq
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: phi

      INTEGER, PARAMETER                                 :: n_gl = 64
      REAL(KIND=dp), PARAMETER                           :: gauss_exp_cut = 40.0_dp

      INTEGER                                            :: i_cls, i_gl, i_piece, i_q, ico, ipgf, &
                                                            iset, isgf, jatom, lmax, ncart, nz, &
                                                            offset
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: rep_atom
      REAL(KIND=dp)                                      :: alpha, c_sum, d, hi, lo, u, w
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: c_prim, d_class, gl_w, gl_x, mom, num
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: g_prim
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles
      TYPE(q0_corr_type), POINTER                        :: qc
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kinds

      qc => bs_env%q0_corr
      CALL get_qs_env(qs_env, particle_set=particles, qs_kind_set=qs_kinds)
      ! classes (kind, height d above the sheet plane) and their representative atoms
      CALL q0_corr_classify_atoms(qs_env, qc%n_class, qc%atom_class, d_class, rep_atom)

      ALLOCATE (gl_x(n_gl), gl_w(n_gl))
      CALL gauss_legendre(n_gl, gl_x, gl_w)
      ALLOCATE (phi(0:n_grid, qc%n_class))
      ! Classes are independent and each fills its own column of ζ: one class per thread.
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          PRIVATE(i_cls, jatom, d, basis, num, c_sum, iset, lmax, ncart, mom, c_prim, g_prim, &
!$OMP                  ipgf, alpha, ico, nz, i_piece, lo, hi, i_gl, u, w, i_q, offset, isgf) &
!$OMP          SHARED(qc, rep_atom, d_class, qs_kinds, particles, n_grid, dq, gl_x, gl_w, phi, &
!$OMP                 ncoset, indco)
      ALLOCATE (num(0:n_grid))
!$OMP DO SCHEDULE(dynamic)
      DO i_cls = 1, qc%n_class
         jatom = rep_atom(i_cls)
         d = d_class(i_cls)
         CALL get_qs_kind(qs_kinds(particles(jatom)%atomic_kind%kind_number), &
                          basis_set=basis, basis_type='RI_AUX')
         num(:) = 0.0_dp
         c_sum = 0.0_dp
         DO iset = 1, basis%nset
            lmax = basis%lmax(iset)
            ncart = ncoset(lmax)
            ALLOCATE (mom(0:lmax), c_prim(ncart*basis%npgf(iset)), &
                      g_prim(ncart*basis%npgf(iset), 0:n_grid))
            c_prim(:) = 0.0_dp
            g_prim(:, :) = 0.0_dp
            DO ipgf = 1, basis%npgf(iset)
               alpha = basis%zet(ipgf, iset)
               ! μ_k = ∫du u^k e^{−αu²}
               CALL gauss_moments(alpha, mom)
               DO ico = ncoset(basis%lmin(iset) - 1) + 1, ncart
                  nz = indco(3, ico)
                  ! only the charge-carrying components (even n_z) enter the class average
                  IF (MODULO(nz, 2) == 1) CYCLE
                  ! charge μ_{n_x} μ_{n_y} μ_{n_z}
                  c_prim((ipgf - 1)*ncart + ico) = mom(indco(1, ico))*mom(indco(2, ico))*mom(nz)
                  ! z factor G_n(d, q) on the grid, two Gauss-Legendre pieces split at u = −d
                  DO i_piece = 1, 2
                     IF (i_piece == 1) THEN
                        lo = -SQRT(gauss_exp_cut/alpha)
                        hi = MIN(-d, SQRT(gauss_exp_cut/alpha))
                     ELSE
                        lo = MAX(-d, -SQRT(gauss_exp_cut/alpha))
                        hi = SQRT(gauss_exp_cut/alpha)
                     END IF
                     IF (hi <= lo) CYCLE
                     DO i_gl = 1, n_gl
                        u = 0.5_dp*(hi - lo)*gl_x(i_gl) + 0.5_dp*(hi + lo)
                        w = 0.5_dp*(hi - lo)*gl_w(i_gl)*u**nz*EXP(-alpha*u*u)* &
                            mom(indco(1, ico))*mom(indco(2, ico))
                        DO i_q = 0, n_grid
                           g_prim((ipgf - 1)*ncart + ico, i_q) = g_prim((ipgf - 1)*ncart + ico, i_q) + &
                                                                 w*EXP(-REAL(i_q, dp)*dq*ABS(u + d))
                        END DO
                     END DO
                  END DO
               END DO
            END DO
            ! contract to the spherical functions of the set and sum over them
            offset = basis%first_sgf(1, iset)
            DO isgf = offset, offset + basis%nsgf_set(iset) - 1
               c_sum = c_sum + SUM(basis%sphi(1:SIZE(c_prim), isgf)*c_prim)
               num(0:n_grid) = num(0:n_grid) + MATMUL(basis%sphi(1:SIZE(c_prim), isgf), g_prim(:, 0:n_grid))
            END DO
            DEALLOCATE (mom, c_prim, g_prim)
         END DO
         ! ζ(q) = Σ_P ρ̂_P(q)/Σ_P c_P
         phi(:, i_cls) = num(:)/c_sum
      END DO
!$OMP END DO
      DEALLOCATE (num)
!$OMP END PARALLEL

      DEALLOCATE (d_class, rep_atom, gl_x, gl_w)

   END SUBROUTINE q0_corr_form_factors

! **************************************************************************************************
!> \brief Weights of the value at x = 0 of the polynomial through (x_s, f_s), s = 1 .. n, in
!>        Lagrange form: f(0) = Σ_s λ_s f_s,  λ_s = Π_{r≠s} (0 − x_r)/(x_s − x_r).
!> \param x the distinct abscissae x_s (here η² or σ² of a damped integral)
!> \return λ_s
! **************************************************************************************************
   PURE FUNCTION lagrange_at_zero(x) RESULT(lambda)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: x
      REAL(KIND=dp), DIMENSION(SIZE(x))                  :: lambda

      INTEGER                                            :: r, s
      REAL(KIND=dp)                                      :: prod

      DO s = 1, SIZE(x)
         prod = 1.0_dp
         DO r = 1, SIZE(x)
            IF (r /= s) prod = prod*(0.0_dp - x(r))/(x(s) - x(r))
         END DO
         lambda(s) = prod
      END DO
   END FUNCTION lagrange_at_zero

! **************************************************************************************************
!> \brief Moments of a 1D Gaussian, μ_k = ∫du u^k e^{−αu²}: μ_0 = √(π/α), μ_k = (k−1)/(2α) μ_{k−2},
!>        odd k zero.
!> \param alpha Gaussian exponent
!> \param mu μ_k, k = 0 .. UBOUND(mu, 1)
! **************************************************************************************************
   PURE SUBROUTINE gauss_moments(alpha, mu)
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      REAL(KIND=dp), DIMENSION(0:), INTENT(OUT)          :: mu

      INTEGER                                            :: k

      mu(:) = 0.0_dp
      mu(0) = SQRT(pi/alpha)
      DO k = 2, UBOUND(mu, 1), 2
         mu(k) = REAL(k - 1, dp)*mu(k - 2)/(2.0_dp*alpha)
      END DO
   END SUBROUTINE gauss_moments

! **************************************************************************************************
!> \brief In-plane reciprocal vectors b_1, b_2 of the in-plane cell vectors a_1, a_2:
!>        b_i·a_j = 2π δ_ij.
!> \param h_par 2x2 in-plane block of the cell matrix, columns a_1, a_2 (bohr), rows the in-plane
!>        axes (hmat(i_par, i_par) of a slab)
!> \param b1 first reciprocal vector, in the same in-plane axes
!> \param b2 second reciprocal vector, in the same in-plane axes
! **************************************************************************************************
   PURE SUBROUTINE q0_corr_reciprocal_2d(h_par, b1, b2)
      REAL(KIND=dp), DIMENSION(2, 2), INTENT(IN)         :: h_par
      REAL(KIND=dp), DIMENSION(2), INTENT(OUT)           :: b1, b2

      REAL(KIND=dp)                                      :: det

      ! [b1 b2]ᵀ [a1 a2] = 2π 1 for the 2x2 in-plane block
      det = h_par(1, 1)*h_par(2, 2) - h_par(1, 2)*h_par(2, 1)
      b1 = twopi/det*[h_par(2, 2), -h_par(1, 2)]
      b2 = twopi/det*[-h_par(2, 1), h_par(1, 1)]
   END SUBROUTINE q0_corr_reciprocal_2d

! **************************************************************************************************
!> \brief Linear-interpolation stencil of a table over the minimum-image fractional displacement
!>        du ∈ [−1/2, 1/2] (n points, i = (du + 1/2)(n − 1), 0-based): K(du) = Σ_p w_p K(i_p).
!>        At a tie | |du| − 1/2 | ≤ eps_image_tie the two images are equally near and
!>        K = [K(−1/2) + K(+1/2)]/2, so even and odd kernels do not depend on rounding noise.
!> \param du fractional displacement, any image
!> \param n table points
!> \param i_p 0-based table points
!> \param w_p weights
! **************************************************************************************************
   PURE SUBROUTINE q0_corr_image_stencil(du, n, i_p, w_p)
      REAL(KIND=dp), INTENT(IN)                          :: du
      INTEGER, INTENT(IN)                                :: n
      INTEGER, DIMENSION(2), INTENT(OUT)                 :: i_p
      REAL(KIND=dp), DIMENSION(2), INTENT(OUT)           :: w_p

      REAL(KIND=dp)                                      :: f, u

      u = du - ANINT(du)
      IF (ABS(ABS(u) - 0.5_dp) <= eps_image_tie) THEN
         i_p(:) = [0, n - 1]
         w_p(:) = 0.5_dp
         RETURN
      END IF
      f = (u + 0.5_dp)*REAL(n - 1, dp)
      i_p(1) = MIN(MAX(INT(f), 0), n - 2)
      i_p(2) = i_p(1) + 1
      f = f - REAL(i_p(1), dp)
      w_p(1) = 1.0_dp - f
      w_p(2) = f
   END SUBROUTINE q0_corr_image_stencil

! **************************************************************************************************
!> \brief Slab: table indices and weights at the minimum-image fractional displacement of atoms X − Y,
!>        K(R_XY) = Σ_p wt_p K(idx_p), the product of the 1D stencils of q0_corr_image_stencil.
!> \param qc Γ-point correction data, for the fractional atom positions qc%frac_atom
!> \param X first atom
!> \param Y second atom
!> \param n table points per direction
!> \param idx table indices
!> \param wt weights
! **************************************************************************************************
   PURE SUBROUTINE q0_corr_pair_stencil(qc, X, Y, n, idx, wt)
      TYPE(q0_corr_type), INTENT(IN)                     :: qc
      INTEGER, INTENT(IN)                                :: X, Y, n
      INTEGER, DIMENSION(4), INTENT(OUT)                 :: idx
      REAL(KIND=dp), DIMENSION(4), INTENT(OUT)           :: wt

      INTEGER                                            :: a, b
      INTEGER, DIMENSION(2)                              :: i_u, i_v
      REAL(KIND=dp), DIMENSION(2)                        :: w_u, w_v

      CALL q0_corr_image_stencil(qc%frac_atom(1, X) - qc%frac_atom(1, Y), n, i_u, w_u)
      CALL q0_corr_image_stencil(qc%frac_atom(2, X) - qc%frac_atom(2, Y), n, i_v, w_v)
      DO b = 1, 2
         DO a = 1, 2
            idx(a + 2*(b - 1)) = 1 + i_u(a) + n*i_v(b)
            wt(a + 2*(b - 1)) = w_u(a)*w_v(b)
         END DO
      END DO
   END SUBROUTINE q0_corr_pair_stencil

! **************************************************************************************************
!> \brief Slab: head kernel of the coefficient types (k, l) (1 c, 2 m, 3 s) of atoms (X, Y) at R_XY, without 1/A,
!>          c c: K_h + K^rem_h,AB,   c m, m c: −K_h1,   m m: K_h2,   c s, s c: K_h2/2,   else 0,
!>        for the table columns j1 .. j2 (frequencies ω_k, or outputs i for a GPW slab).
!> \param qc Γ-point correction data (tables, classes, fractional atom positions)
!> \param X atom of the first function
!> \param Y atom of the second function
!> \param k coefficient type of the first
!> \param l coefficient type of the second
!> \param j1 first table column
!> \param j2 last table column
!> \param v kernel per column, v(1 .. j2 − j1 + 1)
! **************************************************************************************************
   SUBROUTINE q0_corr_head_element(qc, X, Y, k, l, j1, j2, v)
      TYPE(q0_corr_type), INTENT(IN)                     :: qc
      INTEGER, INTENT(IN)                                :: X, Y, k, l, j1, j2
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v

      INTEGER                                            :: cls_hi, cls_lo, i_pair, kl, p
      INTEGER, DIMENSION(4)                              :: idx
      REAL(KIND=dp), DIMENSION(4)                        :: wt

      v(:) = 0.0_dp
      kl = 10*MIN(k, l) + MAX(k, l)
      IF (kl == 23 .OR. kl == 33) RETURN
      ! K(R_XY) = Σ_p wt_p K(idx_p)
      CALL q0_corr_pair_stencil(qc, X, Y, q0_corr_n_tab_slab, idx, wt)
      DO p = 1, 4
         SELECT CASE (kl)
         CASE (11)
            v(:) = v(:) + wt(p)*qc%K_head(idx(p), j1:j2)
         CASE (12)
            v(:) = v(:) + wt(p)*qc%K_head1(idx(p), j1:j2)
         CASE (22, 13)
            v(:) = v(:) + wt(p)*qc%K_head2(idx(p), j1:j2)
         END SELECT
      END DO
      ! c m / m c: −K_h1
      IF (kl == 12) v(:) = -v(:)
      ! (s_P c_Q + c_P s_Q)/2: half of K_h2 in each of the c s and s c entries
      IF (kl == 13) v(:) = 0.5_dp*v(:)
      ! remainder outside the cell, charge-charge only, per pair of form-factor classes
      IF (kl == 11) THEN
         CALL q0_corr_pair_stencil(qc, X, Y, q0_corr_n_tab_rem, idx, wt)
         cls_lo = MIN(qc%atom_class(X), qc%atom_class(Y))
         cls_hi = MAX(qc%atom_class(X), qc%atom_class(Y))
         i_pair = cls_lo + cls_hi*(cls_hi - 1)/2
         DO p = 1, 4
            v(:) = v(:) + wt(p)*qc%K_rem_head(idx(p), j1:j2, i_pair)
         END DO
      END IF
   END SUBROUTINE q0_corr_head_element

! **************************************************************************************************
!> \brief GPW slab: kernel k^(n) of the node q_n = nκ of e^{−q(u+u')} ≈ Σ_n L_n(q) e^{−nκu} e^{−nκu'}, atoms (X, Y), without 1/A,
!>          k^(0) = h_cc + 3 h_cm/(2κ) + h_mm/(2κ²),   k^(1) = −2 h_cm/κ − h_mm/κ²,   k^(2) = h_cm/(2κ) + h_mm/(2κ²),
!>        h_cc = K_h + K^rem_h, h_cm = −K_h1, h_mm = K_h2, u = |z − z_s|; table columns j1 .. j2 (outputs i).
!> \param qc Γ-point correction data (tables, classes, fractional atom positions, cell area A of κ = sqrt(π/A))
!> \param X atom of the first function
!> \param Y atom of the second function
!> \param n interpolation node, 0, 1 or 2
!> \param j1 first table column
!> \param j2 last table column
!> \param v kernel per column, v(1 .. j2 − j1 + 1)
! **************************************************************************************************
   SUBROUTINE q0_corr_head_node_element(qc, X, Y, n, j1, j2, v)
      TYPE(q0_corr_type), INTENT(IN)                     :: qc
      INTEGER, INTENT(IN)                                :: X, Y, n, j1, j2
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v

      REAL(KIND=dp)                                      :: kappa
      REAL(KIND=dp), DIMENSION(SIZE(v))                  :: h_cm, h_mm

      kappa = SQRT(pi/qc%measure)
      ! h_cm = −K_h1, h_mm = K_h2 (coefficient types 1 c, 2 m)
      CALL q0_corr_head_element(qc, X, Y, 1, 2, j1, j2, h_cm)
      CALL q0_corr_head_element(qc, X, Y, 2, 2, j1, j2, h_mm)
      SELECT CASE (n)
      CASE (0)
         ! k^(0) = h_cc + 3 h_cm/(2κ) + h_mm/(2κ²), h_cc = K_h + K^rem_h
         CALL q0_corr_head_element(qc, X, Y, 1, 1, j1, j2, v)
         v(:) = v(:) + 1.5_dp*h_cm(:)/kappa + 0.5_dp*h_mm(:)/kappa**2
      CASE (1)
         ! k^(1) = −2 h_cm/κ − h_mm/κ²
         v(:) = -2.0_dp*h_cm(:)/kappa - h_mm(:)/kappa**2
      CASE (2)
         ! k^(2) = h_cm/(2κ) + h_mm/(2κ²)
         v(:) = 0.5_dp*h_cm(:)/kappa + 0.5_dp*h_mm(:)/kappa**2
      CASE DEFAULT
         CPABORT("head node n must be 0, 1 or 2")
      END SELECT
   END SUBROUTINE q0_corr_head_node_element

! **************************************************************************************************
!> \brief Out-of-plane moments of the auxiliary functions about the sheet plane z_s (mean atom
!>        height, minimum image along the normal relative to atom 1; z = r_{i_normal} and x, y the
!>        in-plane axes i_par of q0_corr_slab_axes),
!>
!>          m_P = ∫dr φ_P(r) |z − z_s|,     s_P = ∫dr φ_P(r) (z − z_s)².
!>
!>        For a Cartesian primitive x^{n_x} y^{n_y} u^n e^{−α r²} at height Z_P (u = z − Z_P,
!>        d = Z_P − z_s) they are μ_{n_x} μ_{n_y} F_n(d) and μ_{n_x} μ_{n_y} (μ_{n+2} + 2d μ_{n+1} + d² μ_n),
!>        with μ_k = ∫du u^k e^{−αu²} and F_n(d) of z_abs_moment, contracted with sphi to the RI
!>        functions (ordering of charges_of_ri_functions).
!> \param qs_env QS environment, for the particles and the RI_AUX basis
!> \param m_z m_P (n_RI)
!> \param s_z s_P (n_RI)
! **************************************************************************************************
   SUBROUTINE q0_corr_z_moments(qs_env, m_z, s_z)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: m_z, s_z

      INTEGER                                            :: first, i_normal, iatom, ico, ipgf, iset, &
                                                            isgf, lmax, n_atom, ncart, nx, ny, nz, &
                                                            offset
      INTEGER, DIMENSION(2)                              :: i_par
      REAL(KIND=dp)                                      :: alpha, d, f_abs, f_sq, z_sheet
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: mom, p_abs, p_sq, z_atom
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kinds

      CALL get_qs_env(qs_env, particle_set=particles, qs_kind_set=qs_kinds, cell=cell)
      n_atom = SIZE(particles)

      ! Atom heights z = r_{i_normal} and their mean z_s.
      CALL q0_corr_slab_axes(cell%perd, i_par, i_normal)
      ALLOCATE (z_atom(n_atom))
      CALL slab_atom_heights(particles, cell, z_sheet, z_atom)

      m_z(:) = 0.0_dp
      s_z(:) = 0.0_dp
      first = 0
      DO iatom = 1, n_atom
         ! d = Z_P − z_s for every function on this atom
         d = z_atom(iatom) - z_sheet
         CALL get_qs_kind(qs_kinds(particles(iatom)%atomic_kind%kind_number), &
                          basis_set=basis, basis_type='RI_AUX')
         DO iset = 1, basis%nset
            lmax = basis%lmax(iset)
            ncart = ncoset(lmax)
            ALLOCATE (mom(0:lmax + 2), p_abs(ncart*basis%npgf(iset)), p_sq(ncart*basis%npgf(iset)))
            p_abs(:) = 0.0_dp
            p_sq(:) = 0.0_dp
            DO ipgf = 1, basis%npgf(iset)
               alpha = basis%zet(ipgf, iset)
               ! μ_k = ∫du u^k e^{−αu²}, k = 0 .. lmax + 2
               CALL gauss_moments(alpha, mom)
               DO ico = ncoset(basis%lmin(iset) - 1) + 1, ncart
                  ! powers along the in-plane axes and along the normal
                  nx = indco(i_par(1), ico)
                  ny = indco(i_par(2), ico)
                  nz = indco(i_normal, ico)
                  ! F_n(d) = ∫u^n e^{−αu²}|u + d|
                  f_abs = z_abs_moment(nz, alpha, d, mom)
                  ! ∫u^n e^{−αu²}(u + d)²
                  f_sq = mom(nz + 2) + 2.0_dp*d*mom(nz + 1) + d*d*mom(nz)
                  p_abs((ipgf - 1)*ncart + ico) = mom(nx)*mom(ny)*f_abs
                  p_sq((ipgf - 1)*ncart + ico) = mom(nx)*mom(ny)*f_sq
               END DO
            END DO
            offset = basis%first_sgf(1, iset)
            DO isgf = offset, offset + basis%nsgf_set(iset) - 1
               m_z(first + isgf) = SUM(basis%sphi(1:SIZE(p_abs), isgf)*p_abs)
               s_z(first + isgf) = SUM(basis%sphi(1:SIZE(p_sq), isgf)*p_sq)
            END DO
            DEALLOCATE (mom, p_abs, p_sq)
         END DO
         first = first + basis%nsgf
      END DO
      CPASSERT(first == SIZE(m_z))
      DEALLOCATE (z_atom)

   CONTAINS

! **************************************************************************************************
!> \brief F_n(d) = ∫du u^n e^{−αu²} |u + d| = J_{n+1}(d) + d J_n(d), with
!>
!>          J_k(d) = ∫du u^k e^{−αu²} sign(u + d) = 2 I_k(−d) − μ_k,   I_k(a) = ∫_a^∞ du u^k e^{−αu²},
!>          I_0 = (1/2)√(π/α) erfc(√α a),   I_1 = e^{−αa²}/(2α),
!>          I_k = a^{k−1} e^{−αa²}/(2α) + (k−1)/(2α) I_{k−2}.
!> \param n power of u
!> \param alpha Gaussian exponent
!> \param d offset Z_P − z_s
!> \param mu full moments μ_k, k = 0 .. ≥ n + 1
!> \return F_n(d)
! **************************************************************************************************
      PURE FUNCTION z_abs_moment(n, alpha, d, mu) RESULT(f)
         INTEGER, INTENT(IN)                                :: n
         REAL(KIND=dp), INTENT(IN)                          :: alpha, d
         REAL(KIND=dp), DIMENSION(0:), INTENT(IN)           :: mu
         REAL(KIND=dp)                                      :: f

         INTEGER                                            :: k
         REAL(KIND=dp)                                      :: a, gauss
         REAL(KIND=dp), DIMENSION(0:n+1)                    :: i_tail, j_sign

         ! I_k(a) at a = −d by the upward recurrence
         a = -d
         gauss = EXP(-alpha*a*a)
         i_tail(0) = 0.5_dp*SQRT(pi/alpha)*ERFC(SQRT(alpha)*a)
         i_tail(1) = gauss/(2.0_dp*alpha)
         DO k = 2, n + 1
            i_tail(k) = a**(k - 1)*gauss/(2.0_dp*alpha) + &
                        REAL(k - 1, dp)/(2.0_dp*alpha)*i_tail(k - 2)
         END DO
         ! J_k = 2 I_k(−d) − μ_k
         DO k = 0, n + 1
            j_sign(k) = 2.0_dp*i_tail(k) - mu(k)
         END DO
         f = j_sign(n + 1) + d*j_sign(n)
      END FUNCTION z_abs_moment

   END SUBROUTINE q0_corr_z_moments

! **************************************************************************************************
!> \brief Directions q̂, angular weights and radii L(q̂) of the Wigner-Seitz cell of the supercell
!>        reciprocal lattice around the Γ-point, for a bulk cell (solid angle) or a slab (in-plane angle):
!>
!>          WS = { q : q·g ≤ |g|²/2 for all g ≠ 0 } ,   L(q̂) = min_{g: q̂·g > 0} (|g|²/2)/(q̂·g) .
!>
!>        Bulk: each face (clipped by the other g, Sutherland-Hodgman) is fanned into triangles
!>        (c, v_k, v_k+1) with Gauss-Legendre in the Duffy map q(s, t) = c + s [(v_k − c) + t (v_k+1 − v_k)]
!>        and dΩ = (q·ĝ) dA/|q|³. Slab: Gauss-Legendre along each edge with dθ = |q × dq|/|q|².
!>        The −g faces are added as exact negative images, so the set is symmetric under q̂ → −q̂.
!> \param bs_env band-structure environment, for the measure and the reciprocal vectors of
!>        q0_corr_init (qc%measure, qc%b_recip)
!> \param slab .TRUE. for a slab (PERIODIC XY, YZ or XZ), .FALSE. for bulk; must match qc%geometry
!> \param n_face Gauss-Legendre points per edge (slab) or per triangle side (bulk)
!> \param dir_hat unit directions, 3 x n_dir, Cartesian
!> \param dir_weight angular weights; they sum to 2π (slab) or 4π (bulk)
!> \param dir_radius distance to the cell boundary along each direction (1/bohr)
! **************************************************************************************************
   SUBROUTINE q0_corr_ws_cell(bs_env, slab, n_face, dir_hat, dir_weight, dir_radius)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL, INTENT(IN)                                :: slab
      INTEGER, INTENT(IN)                                :: n_face
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: dir_hat
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: dir_weight, dir_radius

      INTEGER, PARAMETER                                 :: max_vert = 32, n_shell = 3
      REAL(KIND=dp), PARAMETER :: eps_measure = 1.0E-8_dp, eps_parallel = 1.0E-12_dp, &
                                  eps_vertex = 1.0E-10_dp, min_perp_norm2 = 0.1_dp

      INTEGER                                            :: i_dir, i_g, i_node, i_sign, i_v, j_c, &
                                                            j_node, n1, n2, n3, n_cand, n_dir, &
                                                            n_half, n_per, n_v, n_v_new
      LOGICAL                                            :: in_a, in_b
      REAL(KIND=dp)                                      :: big, d_a, d_b, g_len, half_g2, measure, &
                                                            proj, rhs, s_hi, s_lo, scale_b, tol, &
                                                            triangle, w_dir
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: nodes, r_tmp, rule, w_tmp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: cand, h_tmp
      REAL(KIND=dp), DIMENSION(3)                        :: centre, cross, dq, e_1, e_2, g_hat, &
                                                            normal, q, t_line
      REAL(KIND=dp), DIMENSION(3, 3)                     :: b
      REAL(KIND=dp), DIMENSION(3, max_vert)              :: poly, poly_new

      ! A or Ω and the reciprocal vectors b_i of the cell (q0_corr_init)
      CPASSERT(slab .EQV. bs_env%q0_corr%geometry == q0_corr_slab)
      measure = bs_env%q0_corr%measure
      b(:, :) = bs_env%q0_corr%b_recip
      ALLOCATE (nodes(n_face), rule(n_face))
      CALL gauss_legendre(n_face, nodes, rule)
      n_per = 3
      IF (slab) n_per = 2
      scale_b = MAXVAL(NORM2(b(:, 1:n_per), DIM=1))
      tol = eps_vertex*scale_b
      big = 4.0_dp*REAL(n_shell, dp)*SUM(NORM2(b(:, 1:n_per), DIM=1))

      ! Candidate lattice vectors g = Σ n_i b_i, |n_i| ≤ n_shell, g ≠ 0. The first n_half are
      ! the "positive" half (first non-zero coefficient > 0); the rest are their negatives.
      n_cand = (2*n_shell + 1)**n_per - 1
      ALLOCATE (cand(3, n_cand))
      n_half = 0
      DO n1 = -n_shell, n_shell
         DO n2 = -n_shell, n_shell
            DO n3 = -n_shell, n_shell
               IF (slab .AND. n3 /= 0) CYCLE
               IF (n1 < 0 .OR. (n1 == 0 .AND. n2 < 0) .OR. (n1 == 0 .AND. n2 == 0 .AND. n3 <= 0)) CYCLE
               n_half = n_half + 1
               cand(:, n_half) = REAL(n1, dp)*b(:, 1) + REAL(n2, dp)*b(:, 2)
               IF (.NOT. slab) cand(:, n_half) = cand(:, n_half) + REAL(n3, dp)*b(:, 3)
            END DO
         END DO
      END DO
      cand(:, n_half + 1:2*n_half) = -cand(:, 1:n_half)
      n_cand = 2*n_half

      ! Upper bound on the number of directions, for the temporary arrays.
      IF (slab) THEN
         n_dir = 2*n_half*n_face
      ELSE
         n_dir = 2*n_half*max_vert*n_face**2
      END IF
      ALLOCATE (h_tmp(3, n_dir), w_tmp(n_dir), r_tmp(n_dir))
      i_dir = 0

      IF (slab) THEN
         ! Unit normal of the periodic plane.
         normal = [b(2, 1)*b(3, 2) - b(3, 1)*b(2, 2), b(3, 1)*b(1, 2) - b(1, 1)*b(3, 2), &
                   b(1, 1)*b(2, 2) - b(2, 1)*b(1, 2)]
         normal = normal/NORM2(normal)
      END IF

      DO i_g = 1, n_half
         half_g2 = 0.5_dp*SUM(cand(:, i_g)**2)
         g_len = SQRT(2.0_dp*half_g2)
         g_hat = cand(:, i_g)/g_len

         IF (slab) THEN
            ! Edge: q = g/2 + s t, t = n × ĝ; each other g' bounds s via q·g' ≤ |g'|²/2.
            t_line = vector_product(normal, g_hat)
            s_lo = -big
            s_hi = big
            DO j_c = 1, n_cand
               IF (j_c == i_g) CYCLE
               ! s (t·g') ≤ |g'|²/2 − (g/2)·g'
               proj = DOT_PRODUCT(t_line, cand(:, j_c))
               rhs = 0.5_dp*SUM(cand(:, j_c)**2) - 0.5_dp*DOT_PRODUCT(cand(:, i_g), cand(:, j_c))
               IF (ABS(proj) < eps_parallel*scale_b) THEN
                  IF (rhs < -tol) s_hi = s_lo - 1.0_dp
               ELSE IF (proj > 0.0_dp) THEN
                  s_hi = MIN(s_hi, rhs/proj)
               ELSE
                  s_lo = MAX(s_lo, rhs/proj)
               END IF
            END DO
            IF (s_hi - s_lo <= tol) CYCLE
            ! Gauss-Legendre on the edge, x ∈ [−1, 1]: q = g/2 + (s_mid + x s_half) t.
            dq = 0.5_dp*(s_hi - s_lo)*t_line
            DO i_sign = 1, -1, -2
               DO i_node = 1, n_face
                  q = REAL(i_sign, dp)*(0.5_dp*cand(:, i_g) + 0.5_dp*(s_hi + s_lo)*t_line + &
                                        nodes(i_node)*dq)
                  i_dir = i_dir + 1
                  r_tmp(i_dir) = NORM2(q)
                  h_tmp(:, i_dir) = q/r_tmp(i_dir)
                  ! dθ = |q × dq/dx| dx/|q|²
                  cross = vector_product(q, dq)
                  w_tmp(i_dir) = rule(i_node)*NORM2(cross)/SUM(q*q)
               END DO
            END DO
            CYCLE
         END IF

         ! Bulk face: start from a large square in the plane q·ĝ = |g|/2, clip by every other g'.
         e_1 = [g_hat(2), -g_hat(1), 0.0_dp]
         IF (SUM(e_1**2) < min_perp_norm2) e_1 = [0.0_dp, g_hat(3), -g_hat(2)]
         e_1 = e_1/NORM2(e_1)
         e_2 = vector_product(g_hat, e_1)
         centre = 0.5_dp*cand(:, i_g)
         n_v = 4
         poly(:, 1) = centre + big*(e_1 + e_2)
         poly(:, 2) = centre + big*(-e_1 + e_2)
         poly(:, 3) = centre + big*(-e_1 - e_2)
         poly(:, 4) = centre + big*(e_1 - e_2)
         DO j_c = 1, n_cand
            IF (j_c == i_g .OR. n_v == 0) CYCLE
            rhs = 0.5_dp*SUM(cand(:, j_c)**2)
            ! Sutherland-Hodgman against the half-space q·g' ≤ |g'|²/2.
            n_v_new = 0
            DO i_v = 1, n_v
               d_a = DOT_PRODUCT(poly(:, i_v), cand(:, j_c)) - rhs
               d_b = DOT_PRODUCT(poly(:, MODULO(i_v, n_v) + 1), cand(:, j_c)) - rhs
               in_a = d_a <= 0.0_dp
               in_b = d_b <= 0.0_dp
               IF (in_a) THEN
                  n_v_new = n_v_new + 1
                  poly_new(:, n_v_new) = poly(:, i_v)
               END IF
               IF (in_a .NEQV. in_b) THEN
                  ! Crossing point of the edge with the plane.
                  n_v_new = n_v_new + 1
                  poly_new(:, n_v_new) = poly(:, i_v) + d_a/(d_a - d_b)* &
                                         (poly(:, MODULO(i_v, n_v) + 1) - poly(:, i_v))
               END IF
               IF (n_v_new > max_vert - 1) THEN
                  CALL cp_abort(__LOCATION__, 'Gamma-point correction: '// &
                                'Wigner-Seitz face has too many vertices')
               END IF
            END DO
            ! Drop consecutive (near-)duplicate vertices left by cuts through a vertex.
            n_v = 0
            DO i_v = 1, n_v_new
               IF (n_v > 0) THEN
                  IF (NORM2(poly_new(:, i_v) - poly(:, n_v)) < tol) CYCLE
               END IF
               n_v = n_v + 1
               poly(:, n_v) = poly_new(:, i_v)
            END DO
            IF (n_v > 1) THEN
               IF (NORM2(poly(:, n_v) - poly(:, 1)) < tol) n_v = n_v - 1
            END IF
            IF (n_v < 3) n_v = 0
         END DO
         IF (n_v < 3) CYCLE
         ! Fan of triangles (c, v_k, v_k+1) from the vertex mean c; zero-area triangles are skipped
         centre = SUM(poly(:, 1:n_v), DIM=2)/REAL(n_v, dp)
         DO i_v = 1, n_v
            ! Triangle sides e_1 = v_k − c, e_2 = v_k+1 − v_k and twice its area |e_1 × e_2|.
            e_1 = poly(:, i_v) - centre
            e_2 = poly(:, MODULO(i_v, n_v) + 1) - poly(:, i_v)
            cross = vector_product(e_1, e_2)
            triangle = NORM2(cross)
            IF (triangle < tol*scale_b) CYCLE
            DO i_node = 1, n_face
               DO j_node = 1, n_face
                  ! (s, t) ∈ [0, 1]² from the Gauss-Legendre nodes on [−1, 1]; weight
                  ! (w_s/2)(w_t/2) s |e_1 × e_2| (Duffy Jacobian), times dΩ/dA = (|g|/2)/|q|³.
                  q = centre + 0.5_dp*(nodes(i_node) + 1.0_dp)* &
                      (e_1 + 0.5_dp*(nodes(j_node) + 1.0_dp)*e_2)
                  w_dir = 0.25_dp*rule(i_node)*rule(j_node)*0.5_dp*(nodes(i_node) + 1.0_dp)* &
                          triangle*0.5_dp*g_len/NORM2(q)**3
                  DO i_sign = 1, -1, -2
                     i_dir = i_dir + 1
                     r_tmp(i_dir) = NORM2(q)
                     h_tmp(:, i_dir) = REAL(i_sign, dp)*q/r_tmp(i_dir)
                     w_tmp(i_dir) = w_dir
                  END DO
               END DO
            END DO
         END DO
      END DO

      n_dir = i_dir
      ALLOCATE (dir_hat(3, n_dir), dir_weight(n_dir), dir_radius(n_dir))
      dir_hat(:, :) = h_tmp(:, 1:n_dir)
      dir_weight(:) = w_tmp(1:n_dir)
      dir_radius(:) = r_tmp(1:n_dir)
      DEALLOCATE (cand, h_tmp, w_tmp, r_tmp, nodes, rule)

      ! Closure: Σ w L²/2 = (2π)²/A (slab), Σ w L³/3 = (2π)³/Ω (bulk).
      IF (slab) THEN
         proj = 0.5_dp*SUM(dir_weight*dir_radius**2)*measure/twopi**2
      ELSE
         proj = SUM(dir_weight*dir_radius**3)/3.0_dp*measure/twopi**3
      END IF
      IF (ABS(proj - 1.0_dp) > eps_measure) THEN
         CALL cp_abort(__LOCATION__, &
                       'Gamma-point correction: Wigner-Seitz cell measure check failed')
      END IF

   END SUBROUTINE q0_corr_ws_cell

! **************************************************************************************************
!> \brief Bulk cell: head constant w(iω) (q0_corr_head_zone_remainder) and the wing (A) and
!>        head-dipole (B) tensors of the Γ-point correction, integrated over the Wigner-Seitz cell
!>        around the Γ-point (q0_corr_ws_cell: directions q̂, weights w(q̂), radii L(q̂)),
!>
!>          A_αβ(iω) = (1/(2π)³) Σ_q̂ w(q̂) ∫_0^{L(q̂)} dq q² 4π/(1 + 4πa) q̂_α q̂_β,
!>          B_αβ(iω) = (1/(2π)³) Σ_q̂ w(q̂) ∫_0^{L(q̂)} dq q² 4π (1/(1 + 4πa) − 1) q̂_α q̂_β,
!>
!>        with the finite-q head a = q̂ᵀ S q̂/(1 + γ(iω) q²) (q0_corr_finite_q_head), and the
!>        TAIL_3D screening factor 1/ε_0(iω) − 1 = −4π ā/(1 + 4π ā), ā = tr S(iω)/3.
!> \param bs_env band-structure environment; consumes qc%S_head, qc%head_gamma and sets qc%head_pot_freq,
!>        qc%A_wing, qc%B_hd, qc%q_max, qc%tail_factor (TAIL_3D is switched off for an anisotropic head)
! **************************************************************************************************
   SUBROUTINE q0_corr_direction_coefficients(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_direction_coefficients'
      INTEGER, PARAMETER                                 :: n_face = 8, n_radial = 32
      REAL(KIND=dp), PARAMETER                           :: max_anisotropy = 0.01_dp

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: handle, i_dir, i_node, i_w, n_dir, n_w
      REAL(KIND=dp)                                      :: a_q, a_scalar, anisotropy, denom, &
                                                            int_inv, int_vol, L, q, w_q
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: dir_weight, nodes, rule, w_zone
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry == q0_corr_bulk)
      n_w = qc%n_w

      CALL q0_corr_ws_cell(bs_env, .FALSE., n_face, qc%dir_hat, dir_weight, qc%dir_radius)
      n_dir = SIZE(dir_weight)
      ALLOCATE (qc%A_wing(3, 3, n_w), qc%B_hd(3, 3, n_w))
      qc%A_wing(:, :, :) = 0.0_dp
      qc%B_hd(:, :, :) = 0.0_dp

      ! Gauss-Legendre rule for the radial integrals on [0, L(q̂)]
      CPASSERT(ALLOCATED(qc%head_gamma))
      ALLOCATE (nodes(n_radial), rule(n_radial))
      CALL gauss_legendre(n_radial, nodes, rule)

      ! TAIL_3D screening factor 1/ε_0(iω) − 1 = −4π ā/(1 + 4π ā), ā = tr S(iω)/3. It needs an
      ! isotropic head (diagonal of S within 1 % of ā); otherwise fall back to the head-only treatment.
      IF (qc%tail_3d) THEN
         DO i_w = 1, n_w
            a_scalar = (qc%S_head(1, 1, i_w) + qc%S_head(2, 2, i_w) + qc%S_head(3, 3, i_w))/3.0_dp
            anisotropy = MAXVAL(ABS([qc%S_head(1, 1, i_w), qc%S_head(2, 2, i_w), &
                                     qc%S_head(3, 3, i_w)] - a_scalar))/ABS(a_scalar)
            IF (anisotropy > max_anisotropy) THEN
               WRITE (message, '(A,F0.3,A,ES9.2,A)') 'Gamma-point correction: the dielectric '// &
                  'head S(i omega) is anisotropic (max |S_aa - tr S/3|/(tr S/3) = ', anisotropy, &
                  ' at omega = ', qc%freq(i_w), ' Hartree); the sphere-tail term needs isotropic '// &
                  'screening (cubic cells). Continuing with the head-only treatment.'
               CPWARN(TRIM(message))
               qc%tail_3d = .FALSE.
               IF (ALLOCATED(qc%tail_factor)) DEALLOCATE (qc%tail_factor)
               CALL cp_fm_release(qc%fm_K_tail)
               EXIT
            END IF
         END DO
      END IF
      IF (qc%tail_3d) THEN
         IF (ALLOCATED(qc%tail_factor)) DEALLOCATE (qc%tail_factor)
         ALLOCATE (qc%tail_factor(n_w))
         DO i_w = 1, n_w
            a_scalar = (qc%S_head(1, 1, i_w) + qc%S_head(2, 2, i_w) + qc%S_head(3, 3, i_w))/3.0_dp
            qc%tail_factor(i_w) = -fourpi*a_scalar/(1.0_dp + fourpi*a_scalar)
         END DO
      END IF

      DO i_w = 1, n_w
         DO i_dir = 1, n_dir
            ! a(q̂, iω) = q̂ᵀ S q̂ and the macroscopic denominator 1 + 4π a.
            a_scalar = DOT_PRODUCT(qc%dir_hat(:, i_dir), &
                                   MATMUL(qc%S_head(:, :, i_w), qc%dir_hat(:, i_dir)))
            denom = 1.0_dp + fourpi*a_scalar
            ! ε_M(q̂, iω) = 1 + 4π q̂ᵀ S q̂ must be positive in every direction
            IF (denom <= 0.0_dp) THEN
               CALL cp_abort(__LOCATION__, "Gamma-point correction: the fitted "// &
                             "dielectric head 1 + 4 pi q^T S q is not positive along some direction. The "// &
                             "cell is too small for the finite-q head (smallest |g| too large); "// &
                             "use a larger supercell.")
            END IF
            ! Radial integrals along q̂ with a(q) = a/(1 + γ q²), Gauss-Legendre on [0, L]:
            !   int_inv  = ∫_0^L dq q² /(1 + 4π a(q))            (wing tensor A)
            !   int_vol  = ∫_0^L dq q² [1/(1 + 4π a(q)) − 1]     (head-dipole tensor B)
            L = qc%dir_radius(i_dir)
            int_inv = 0.0_dp
            int_vol = 0.0_dp
            DO i_node = 1, n_radial
               ! node map x ∈ [−1, 1] → q = L (x + 1)/2, weight L/2 · w_GL
               q = 0.5_dp*L*(nodes(i_node) + 1.0_dp)
               w_q = 0.5_dp*L*rule(i_node)
               a_q = a_scalar/(1.0_dp + qc%head_gamma(i_w)*q*q)
               int_inv = int_inv + w_q*q*q/(1.0_dp + fourpi*a_q)
               int_vol = int_vol + w_q*q*q*(1.0_dp/(1.0_dp + fourpi*a_q) - 1.0_dp)
            END DO
            ! A_αβ += w(q̂) 4π int_inv q̂_α q̂_β/(2π)³,   B_αβ += w(q̂) 4π int_vol q̂_α q̂_β/(2π)³
            qc%A_wing(:, :, i_w) = qc%A_wing(:, :, i_w) + &
                                   dir_weight(i_dir)*int_inv/twopi**3*fourpi* &
                                   SPREAD(qc%dir_hat(:, i_dir), 2, 3)*SPREAD(qc%dir_hat(:, i_dir), 1, 3)
            qc%B_hd(:, :, i_w) = qc%B_hd(:, :, i_w) + &
                                 dir_weight(i_dir)*int_vol/twopi**3*fourpi* &
                                 SPREAD(qc%dir_hat(:, i_dir), 2, 3)*SPREAD(qc%dir_hat(:, i_dir), 1, 3)
         END DO
      END DO
      ! Head constant w(iω) = ∫ d³q/(2π)³ W_h(q) − (1/Ω) Σ_{g≠0} W_h(g) (q0_corr_head_zone_remainder)
      ALLOCATE (w_zone(n_w))
      CALL q0_corr_head_zone_remainder(bs_env, dir_weight, qc%head_gamma, w_zone)
      DEALLOCATE (nodes, rule, qc%head_gamma)

      ! Head potential w(iω) = w_zone.
      ALLOCATE (qc%head_pot_freq(n_w))
      qc%head_pot_freq(:) = w_zone(:)

      ! Largest radius of the BZ cell; q0_corr_sigma_shifts clips |d_nm| at 1/q_max
      qc%q_max = MAXVAL(qc%dir_radius)
      ! The direction data are consumed; T_RI, A_wing, B_hd and head_pot_freq are kept for q0_corr_sigma_shifts
      DEALLOCATE (qc%S_head, dir_weight, qc%dir_hat, qc%dir_radius)
      DEALLOCATE (w_zone)

      CALL timestop(handle)

   END SUBROUTINE q0_corr_direction_coefficients

! **************************************************************************************************
!> \brief Bulk cell: head constant w(iω) as the remainder of the zone sum of the head model
!>        (Gygi and Baldereschi, PRB 34, 4405 (1986)),
!>
!>          w(iω) = ∫ d³q/(2π)³ W_h(q) − (1/Ω) Σ_{g≠0} W_h(g),
!>          W_h(q) = −(4π/q²) 4π a_q/(1 + 4π a_q),   a_q = q̂ᵀ S q̂/(1 + γ q²).
!>
!>        Both terms are damped by e^{−σ²q²}; the damped difference D(σ) = w + c₁σ² + c₂σ⁴ +
!>        O(e^{−R²/4σ²}) (R = shortest supercell lattice vector) is extrapolated to σ = 0 by a
!>        quadratic fit in σ² through σ = R/8, R/10, R/12.
!> \param bs_env band-structure environment: hmat and qc%S_head, qc%b_recip, qc%measure, qc%dir_hat
!> \param dir_weight solid-angle weights of the BZ-cell cubature directions qc%dir_hat
!> \param head_gamma γ(iω) of the finite-q head (zero where no direction fit has screening form)
!> \param w_zone w(iω) per frequency (Hartree)
! **************************************************************************************************
   SUBROUTINE q0_corr_head_zone_remainder(bs_env, dir_weight, head_gamma, w_zone)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: dir_weight, head_gamma
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: w_zone

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_head_zone_remainder'
      INTEGER, PARAMETER                                 :: n_radial = 64, n_sigma = 3
      REAL(KIND=dp), DIMENSION(n_sigma), PARAMETER :: &
         sigma_frac = [0.125_dp, 0.1_dp, 1.0_dp/12.0_dp]
      REAL(KIND=dp), PARAMETER                           :: q_cut_sigma = 6.0_dp

      INTEGER                                            :: handle, i_dim, i_dir, i_node, i_s, i_w, &
                                                            n1, n2, n3, n_dir, n_t
      INTEGER, DIMENSION(3)                              :: n_max
      REAL(KIND=dp)                                      :: a_dir, a_q, damp, g2, q, q_cut, r_min, &
                                                            sigma, w_q
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: nodes, rule
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: D
      REAL(KIND=dp), DIMENSION(3)                        :: g_hat, g_vec, r_vec
      REAL(KIND=dp), DIMENSION(n_sigma)                  :: lagrange, s2
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry == q0_corr_bulk)
      n_t = SIZE(w_zone)
      n_dir = SIZE(dir_weight)

      ! R = shortest supercell lattice vector Σ_i n_i a_i, n ∈ {−1, 0, 1}³ \ {0}, a_i = hmat(:, i)
      r_min = HUGE(1.0_dp)
      DO n1 = -1, 1
         DO n2 = -1, 1
            DO n3 = -1, 1
               IF (n1 == 0 .AND. n2 == 0 .AND. n3 == 0) CYCLE
               r_vec = MATMUL(bs_env%hmat, REAL([n1, n2, n3], dp))
               r_min = MIN(r_min, NORM2(r_vec))
            END DO
         END DO
      END DO

      ALLOCATE (nodes(n_radial), rule(n_radial))
      CALL gauss_legendre(n_radial, nodes, rule)
      ALLOCATE (D(n_t, n_sigma))
      D(:, :) = 0.0_dp

      DO i_s = 1, n_sigma
         sigma = sigma_frac(i_s)*r_min
         s2(i_s) = sigma**2
         ! e^{−σ²q²} < 3e-16 beyond q_cut = 6/σ
         q_cut = q_cut_sigma/sigma

         ! (a) ∫ d³q/(2π)³ W_h(q) e^{−σ²q²} = (1/(2π)³) Σ_q̂ w(q̂) ∫_0^{q_cut} dq q² W_h(q q̂) e^{−σ²q²},
         !     q² W_h = −16π² a_q/(1 + 4π a_q)
         DO i_dir = 1, n_dir
            DO i_w = 1, n_t
               ! a(q̂, iω) = q̂ᵀ S q̂
               a_dir = DOT_PRODUCT(qc%dir_hat(:, i_dir), &
                                   MATMUL(qc%S_head(:, :, i_w), qc%dir_hat(:, i_dir)))
               DO i_node = 1, n_radial
                  ! node map x ∈ [−1, 1] → q = q_cut (x + 1)/2, weight q_cut/2 · w_GL
                  q = 0.5_dp*q_cut*(nodes(i_node) + 1.0_dp)
                  w_q = 0.5_dp*q_cut*rule(i_node)
                  a_q = a_dir/(1.0_dp + head_gamma(i_w)*q*q)
                  D(i_w, i_s) = D(i_w, i_s) - dir_weight(i_dir)*w_q*16.0_dp*pi**2* &
                                a_q/(1.0_dp + fourpi*a_q)*EXP(-(sigma*q)**2)/twopi**3
               END DO
            END DO
         END DO

         ! (b) −(1/Ω) Σ_{0<|g|<q_cut} W_h(g) e^{−σ²g²} over g = Σ_i n_i b_i. n_i = a_i·g/(2π), so
         !     |n_i| ≤ q_cut |a_i|/(2π) bounds the integer box.
         DO i_dim = 1, 3
            n_max(i_dim) = CEILING(q_cut*NORM2(bs_env%hmat(:, i_dim))/twopi)
         END DO
         DO n1 = -n_max(1), n_max(1)
            DO n2 = -n_max(2), n_max(2)
               DO n3 = -n_max(3), n_max(3)
                  IF (n1 == 0 .AND. n2 == 0 .AND. n3 == 0) CYCLE
                  g_vec = MATMUL(qc%b_recip, REAL([n1, n2, n3], dp))
                  g2 = SUM(g_vec**2)
                  IF (g2 >= q_cut**2) CYCLE
                  g_hat = g_vec/SQRT(g2)
                  damp = EXP(-sigma*sigma*g2)
                  DO i_w = 1, n_t
                     ! a_g = ĝᵀ S ĝ/(1 + γ g²);  −W_h(g)/Ω = +(4π/g²) 4π a_g/(1 + 4π a_g)/Ω
                     a_q = DOT_PRODUCT(g_hat, MATMUL(qc%S_head(:, :, i_w), g_hat))/ &
                           (1.0_dp + head_gamma(i_w)*g2)
                     D(i_w, i_s) = D(i_w, i_s) + (fourpi/g2)*fourpi*a_q/(1.0_dp + fourpi*a_q)* &
                                   damp/qc%measure
                  END DO
               END DO
            END DO
         END DO
      END DO

      ! w = D(σ → 0): value at σ² = 0 of the quadratic through (σ_k², D_k), Lagrange form
      !   w = Σ_k D_k Π_{j≠k} (0 − σ_j²)/(σ_k² − σ_j²)
      lagrange(:) = lagrange_at_zero(s2)
      w_zone(:) = 0.0_dp
      DO i_s = 1, n_sigma
         w_zone(:) = w_zone(:) + lagrange(i_s)*D(:, i_s)
      END DO

      DEALLOCATE (D, nodes, rule)

      CALL timestop(handle)

   END SUBROUTINE q0_corr_head_zone_remainder
END MODULE gw_ri_rs_Gamma_q0_corr_kernels
