!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Data of RI-RS with k-points: fit coefficients Z_lP(q), metric and K(q) = M(q)^-1 V(q)^1/2
!>        of the
!>        RI basis, and the integration grid, AO images and radial tables of the integrals d_lP(R).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_types
   USE auto_ri_types,                   ONLY: auto_ri_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cp_cfm_types,                    ONLY: cp_cfm_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE fft_tools,                       ONLY: fft_deallocate
   USE kinds,                           ONLY: dp,&
                                              int_1,&
                                              int_8
   USE kpoint_lattice_fft,              ONLY: k_grid_to_cell_release,&
                                              k_grid_to_cell_work_type
   USE kpoint_types,                    ONLY: kpoint_type
   USE local_gemm_api,                  ONLY: local_gemm_pool_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE ri_rs_types,                     ONLY: ri_rs_env
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_types'

   PUBLIC :: analytic_pair_type, pair_slot_type, ao_image_type, quadrature_block_values_type, &
             X_ll_fft_batch_type, X_ll_fft_type, ll_segment_type, grid_blocks_type, &
             radial_interpolation_type, nearest_cell_search_type, ri_matrix_of_q_type, &
             one_centre_expansion_type, &
             compensation_coulomb_type, steep_exchange_type, ri_rs_kp_type, space_group_type, &
             d_lP_quadrature_grid_type, ri_rs_kp_release, &
             ri_rs_translation_map_type, X_ll_fft_release

   ! Fit coefficients Z_lP(q) and RI matrices of RI-RS with k-points
   TYPE ri_rs_kp_type
      ! References to data of the caller, never released here. kpoints is the k mesh of the
      ! orbitals; qpoints is the mesh of the momentum transfers q = k - k', the same object as
      ! kpoints unless the k mesh is shifted by half a mesh step. ri_rs holds the ranks, output
      ! unit, atoms, cell, basis sets and RI metric
      TYPE(kpoint_type), POINTER                :: kpoints => NULL(), qpoints => NULL()
      TYPE(ri_rs_env), POINTER                  :: ri_rs => NULL()
      TYPE(auto_ri_type), POINTER               :: auto_ri => NULL()
      TYPE(cp_fm_struct_type), POINTER          :: ri_matrix_struct => NULL()
      ! All grid batches of this geometry reuse the same per-thread contexts.
      TYPE(local_gemm_pool_type)                :: gemm
      INTEGER                                   :: nkp = 0, n_ao = 0, n_RI = 0
      ! First and last AO and RI function of each atom
      INTEGER, ALLOCATABLE                      :: i_ao_start_from_atom(:), i_ao_end_from_atom(:), &
                                                   i_RI_start_from_atom(:), i_RI_end_from_atom(:)
      ! Cells R of the AO images ϕ_μ(r - R) on the RI-RS grid, indexed (1:3, image)
      INTEGER, ALLOCATABLE                      :: ao_image_cells(:, :)
      ! Filter threshold of the AOs and regularization of the RI metric
      REAL(dp)                                  :: eps_filter = 0.0_dp, regularization_RI = 0.0_dp
      ! Keep the intermediates of the derivatives with respect to Z_lP, M and V (forces, stress)
      LOGICAL                                   :: keep_derivative_intermediates = .FALSE.
      ! Rank MOD(q,P) owns q; of ±q only q <= index_of_minus_q(q) is kept, in the local column
      ! local_index_of_q(q)
      INTEGER, ALLOCATABLE                      :: index_of_minus_q(:), local_index_of_q(:)
      ! Index of q = 0 in the q mesh, 0 if q = 0 is not a mesh point (shifted q meshes)
      INTEGER                                   :: iq_zero = 0
      ! Cells R of the lattice transforms between the k mesh and real space, indexed (1:3, cell)
      INTEGER, ALLOCATABLE                      :: cells_R_of_k_mesh(:, :)
      ! Z_lP(q) of the owned q and the fit at q = 0 with the charge column
      COMPLEX(dp), ALLOCATABLE                  :: Z_lP_q(:, :, :), Z_lP_zero(:, :, :)
      ! GW and RPA: K(q) = M(q)^-1 V(q)^1/2 of the owned q, in the order of local_index_of_q
      COMPLEX(dp), ALLOCATABLE                  :: K_q(:, :, :)
      ! Slab or wire on a Γ-centred mesh, on the rank that owns q = 0: V(0) is indefinite, and
      ! M(0)⁻¹ V(0) M(0)⁻¹ = K(0) K(0)ᴴ + w v vᴴ (split_indefinite_coulomb_zero)
      COMPLEX(dp), ALLOCATABLE                  :: coulomb_zero_vector(:)
      REAL(dp)                                  :: coulomb_zero_weight = 0.0_dp
      ! HFX slab correction, only on the rank that owns q = 0 and only for derivatives.
      COMPLEX(dp), ALLOCATABLE                  :: slab_charge(:)
      ! Derivatives: M(q) = U λ Uᴴ of the owned q, Uᴴ V(q) U, M(0) = U λ Uᴴ
      COMPLEX(dp), ALLOCATABLE                  :: metric_vectors(:, :, :), &
                                                   coulomb_in_metric_eigenbasis_q(:, :, :), &
                                                   metric_zero_vectors(:, :)
      REAL(dp), ALLOCATABLE                     :: metric_eigenvalues(:, :), metric_zero_eigenvalues(:)
      ! Blocks (a 0, b S'|c T') of the analytic d_lP of this rank that enter its derivative
      INTEGER(KIND=int_8), ALLOCATABLE          :: d_lP_derivative_blocks(:)
      ! M_PQ(R) of the RI metric, from compute_metric_inverse_at_q_zero to
      ! compute_ri_interaction_q
      TYPE(cp_fm_type), ALLOCATABLE             :: metric_lattice(:)
      INTEGER, ALLOCATABLE                      :: metric_lattice_cells(:, :)
   END TYPE ri_rs_kp_type

   TYPE X_ll_fft_batch_type
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER :: input(:) => NULL()
      LOGICAL                               :: owns_input = .TRUE.
   END TYPE X_ll_fft_batch_type

   TYPE ll_segment_type
      INTEGER :: rank = -1, first_row = 0, last_row = 0, displacement = 0
   END TYPE ll_segment_type

   ! The (r_l, r_l') of the grid columns first_col, ..., last_col of the packed triangle, the share
   ! fraction_of_all_ll of all (r_l, r_l'); this rank owns the n_ll (r_l, r_l') from
   ! first_ll on.
   TYPE X_ll_fft_type
      TYPE(local_gemm_pool_type), POINTER    :: gemm => NULL() ! Owned by ri_rs_kp_type
      INTEGER                                :: first_col = 1, last_col = 0
      INTEGER(KIND=int_8)                    :: first_ll = 1_int_8
      REAL(KIND=dp)                          :: fraction_of_all_ll = 1.0_dp
      INTEGER                                :: n_ll = 0, width = 0, k_batch = 0, output_batch = 1, &
                                                n_G_ll_from_conjugate = 0, nmesh(3) = 0
      INTEGER(KIND=int_8)                    :: nfft_grid = 0_int_8
      COMPLEX(KIND=dp), ALLOCATABLE          :: product_phase(:)
      INTEGER, ALLOCATABLE                   :: grid_linear(:), partner_linear(:), extract_q(:), &
                                                extract_partner(:), mirror_cell(:)
      INTEGER, ALLOCATABLE                   :: input_to_native(:), G_ll_source_k(:), &
                                                ll_counts(:), ll_displs(:), column_segments(:)
      INTEGER, ALLOCATABLE                   :: q_source(:), local_index_of_q(:)
      TYPE(ll_segment_type), ALLOCATABLE     :: segments(:)
      LOGICAL, ALLOCATABLE                   :: diagonal(:)
      ! Signed weights of X_ll'(R) in the forward transform, times ll_stencil_denominator or
      ! nearest_cell_denominator. Unit weights need no array.
      INTEGER(KIND=int_1), ALLOCATABLE :: weight(:, :)
      ! Lattice shift of the nearest image, directions with two nearest images, and r_l - r_l'
      INTEGER, ALLOCATABLE                   :: image_shift(:, :)
      INTEGER(KIND=int_1), ALLOCATABLE       :: image_tie(:, :)
      REAL(KIND=dp), ALLOCATABLE             :: displacement(:, :)
      ! largest |x_i| of r_l - r_l' - image_shift = Σ_i x_i a_i
      REAL(KIND=dp)                          :: largest_delta(3) = 0.0_dp
      TYPE(k_grid_to_cell_work_type)         :: inverse = k_grid_to_cell_work_type()
      TYPE(X_ll_fft_batch_type), ALLOCATABLE :: batches(:)
   END TYPE X_ll_fft_type

   ! Search for the cells R with the shortest distance |d - R| among R + L, L = lattice vectors of the
   ! supercell of a k mesh (nearest_cells)
   TYPE nearest_cell_search_type
      REAL(KIND=dp)                          :: hmat(3, 3) = 0.0_dp
      INTEGER                                :: nmesh(3) = 0
      ! The L that bound the Wigner-Seitz cell of the supercell, and |L|²/2 with the tolerance
      REAL(KIND=dp), ALLOCATABLE             :: supercell_vectors(:, :), half_squares(:)
      ! Cells c = R - s that are nearest for some d, hmat·c and L·(hmat·c)
      INTEGER, ALLOCATABLE                   :: cells(:, :)
      REAL(KIND=dp), ALLOCATABLE             :: cell_vectors(:, :), projections(:, :)
      ! odd in the directions i in which the summand changes sign from R to R + N_i a_i
      INTEGER                                :: sign_of_wrap(3) = 0
      ! cells with |d - R|² above this value are left out, unless it is negative
      REAL(KIND=dp)                          :: cutoff_squared = -1.0_dp
   END TYPE nearest_cell_search_type

   !> values(P,Q,j) stores the Hermitian matrix A(q) of one q point in real numbers, with j an
   !> imaginary frequency or time: Re A_PQ at (P,Q) and Im A_PQ at (Q,P) for P <= Q.
   !> Each q allocation can be released after its last use independently.
   TYPE ri_matrix_of_q_type
      REAL(KIND=dp), ALLOCATABLE :: values(:, :, :)
   END TYPE ri_matrix_of_q_type

   TYPE d_lP_quadrature_grid_type
      REAL(dp)                          :: accuracy = 0.0_dp, &
                                           spacing = 0.0_dp, padding = 0.0_dp, &
                                           l_block_edge = 0.0_dp
      INTEGER                           :: counts(3) = 0, subdivisions(3) = 0
      REAL(dp)                          :: lower(3) = 0.0_dp, &
                                           origin(3) = 0.0_dp, &
                                           step(3, 3) = 0.0_dp, &
                                           weight = 0.0_dp
   END TYPE d_lP_quadrature_grid_type

   TYPE grid_blocks_type
      INTEGER                           :: nblocks = 0
      INTEGER, ALLOCATABLE              :: first(:), indices(:)
      REAL(dp), ALLOCATABLE             :: lower(:, :), upper(:, :)
   END TYPE grid_blocks_type

   ! Values of atom-centred functions at r - R_A - hT on the points of one class of cell-aligned
   ! quadrature blocks: the RI potentials V_P (with point bounds) or the AO values ϕ_μ. A block
   ! shifted by the lattice vector hT' gives the same values at U = T - T', so all lattice copies
   ! of the class share them. Slots are indexed by (U, A).
   TYPE quadrature_block_values_type
      INTEGER                           :: block_class = -1, n_slots = 0, n_used = 0
      INTEGER, ALLOCATABLE              :: keys(:, :), slot(:, :, :, :)
      LOGICAL, ALLOCATABLE              :: evaluated(:, :)
      REAL(dp), ALLOCATABLE             :: point_bound(:, :), values(:, :, :)
   END TYPE quadrature_block_values_type

   TYPE ao_image_type
      TYPE(gto_basis_set_type), POINTER :: basis => NULL()
      ! Atom A and cell R of the image, centred at R_A + hR.
      INTEGER                           :: atom = 0, cell(3) = 0
      REAL(dp)                          :: center(3) = 0.0_dp
      REAL(dp)                          :: bound = 0.0_dp, decay = 0.0_dp
      REAL(dp), ALLOCATABLE             :: primary(:, :)
      ! Norms of the local rows of primary, by angular momentum shell (analytic d_lP).
      REAL(dp), ALLOCATABLE             :: shell_norm(:, :)
      INTEGER, ALLOCATABLE              :: primary_l(:)
      REAL(dp), ALLOCATABLE             :: envelope_exponents(:), &
                                           radial_envelope(:, :)
   END TYPE ao_image_type

   ! Unique AO pair (a 0, b S') of the analytic d_lP: segments, i.e. image cells R with points r_l
   ! shared by the images (a, R) and (b, R+S'), their rows, screening data
   ! (bounding spheres, largest AO values, bound weights, primitive-pair envelopes) and the
   ! candidate integral blocks (c, T') of this rank, block_list(1:4, i) = (c, T'). seg_n_rows is the number
   ! of shared grid rows of each segment.
   TYPE analytic_pair_type
      INTEGER                           :: atom_a = 0, atom_b = 0, cell(3) = 0, &
                                           n_a = 0, n_b = 0, n_seg = 0, n_block = 0
      REAL(dp)                          :: fac = 0.0_dp
      INTEGER, ALLOCATABLE              :: block_list(:, :), seg_cell(:, :), seg_image(:, :), seg_n_rows(:)
      REAL(dp), ALLOCATABLE             :: amax_a(:, :), amax_b(:, :), pair_envelope(:, :), seg_amax(:), &
                                           seg_center(:, :), seg_radius(:), seg_weight(:)
   END TYPE analytic_pair_type

   ! Most atom pairs at a given lattice shift have no shared grid rows.
   TYPE pair_slot_type
      TYPE(analytic_pair_type), ALLOCATABLE :: pair
   END TYPE pair_slot_type

   ! Space group of the crystal for the analytic d_lP. Operation g maps atom a to atom
   ! atom_map(a, g) in cell atom_cell(:, a, g), lattice vectors with the integer matrix
   ! frac_rot(:, :, g) and the real solid harmonics of angular momentum l with sph_rot(:, :, l, g).
   ! is_pure_translation(g): frac_rot(:, :, g) is the unit matrix, the functions keep their orientation.
   ! A block (a 0, b S'|c T') is coded as one integer; cell components lie in [-cell_range, cell_range].
   TYPE space_group_type
      INTEGER                           :: n_op = 0, n_atom = 0, cell_range = 0, identity = 0
      INTEGER, ALLOCATABLE              :: atom_map(:, :), atom_cell(:, :, :), frac_rot(:, :, :)
      LOGICAL, ALLOCATABLE              :: is_pure_translation(:)
      REAL(dp), ALLOCATABLE             :: sph_rot(:, :, :, :)
   END TYPE space_group_type

   ! Per-atom interpolation tables for the erfc kernel.
   TYPE radial_interpolation_type
      REAL(dp), ALLOCATABLE             :: short_abscissae(:)
      REAL(dp), ALLOCATABLE             :: coefficients(:, :), &
                                           series(:, :, :), &
                                           short_series(:, :, :), &
                                           short_moments(:, :, :, :)
      ! Radial value and derivative, indexed (2, primitive/angular channel,
      ! squared-radius index).
      REAL(dp), ALLOCATABLE             :: mesh_moments(:, :, :)
      INTEGER, ALLOCATABLE              :: mesh_first(:, :), &
                                           spherical_mesh_first(:, :)
      ! An optional exact factorization of primitive Cartesian rows through
      ! spherical RI functions.
      REAL(dp), ALLOCATABLE             :: spherical_selection(:, :), &
                                           spherical_angular(:, :, :, :), &
                                           spherical_primitive(:, :, :)
      LOGICAL                           :: spherical_factorized = .FALSE.
      REAL(dp)                          :: mesh_spacing = 0.0_dp, &
                                           mesh_offset = 0.0_dp, &
                                           mesh_exponent = 0.0_dp
      REAL(dp)                          :: attenuation = 0.0_dp
      ! Bound on all |V_P(r)| of the atom on radial intervals, indexed from r = 0.
      REAL(dp), ALLOCATABLE             :: short_bounds(:)
   END TYPE radial_interpolation_type

   ! Cells with the same mesh residue differ only by the sign of the half-mesh twist.
   TYPE ri_rs_translation_map_type
      INTEGER, ALLOCATABLE :: cells(:, :), slot(:)
      INTEGER              :: n_stored = 0
      LOGICAL              :: separate_gamma = .FALSE.
   END TYPE ri_rs_translation_map_type

   ! Expansion of the AO functions in local functions u_lp(r) Y_lm around one atom
   ! (one_centre_expansion_of_ao_functions)
   TYPE one_centre_expansion_type
      ! radial grid r_i, K_L(r_i, r_j), ∫ Y_a Y_b Y_LM dΩ, and the radial functions with their number
      ! for every l; last index: basis u_lp(r_i) of the expanded functions (1), steep functions of the
      ! atom (2). The expanded functions are the diffuse functions of the atom and v_ν + ½ h_ν of all
      ! other atoms (values_of_functions_around_atom)
      REAL(KIND=dp), ALLOCATABLE                :: radius(:), coulomb_kernel(:, :, :), &
                                                   gaunt(:, :, :), radial_basis(:, :, :, :)
      INTEGER, ALLOCATABLE                      :: n_rad(:, :)
      ! steep functions of the atom in the order of the local functions, and the coefficients (local
      ! function, expanded function, cell R) of the expanded functions: rows of this rank for all
      ! cells (cells)
      INTEGER, ALLOCATABLE                      :: steep_functions(:), used_cells(:), cells(:, :)
      REAL(KIND=dp), ALLOCATABLE                :: expanded_cells(:, :, :)
      ! Bloch sums F(k) of the coefficients of the expanded functions at the SCF k points of this
      ! rank, kept for the next SCF steps
      COMPLEX(KIND=dp), ALLOCATABLE             :: expanded_k(:, :, :)
      ! multipoles Q^c_hλ(k) of the expanded functions and of the steep functions of the atom at the same
      ! k points, kept with them
      COMPLEX(KIND=dp), ALLOCATABLE             :: multipole_k(:, :, :)
      ! points r_i r̂_a + R_A of the atom grid, index (i-1) n_angular + a, 4π w_a Y_lm(r̂_a), and
      ! the first radial shell needed per cell of ao_image_cells, zero for unused cells
      REAL(KIND=dp), ALLOCATABLE                :: grid_points(:, :), y_lm_weighted(:, :)
      INTEGER, ALLOCATABLE                      :: first_shell(:)
   END TYPE one_centre_expansion_type

   ! Coulomb interaction of the compensation Gaussians of the steep functions with k-points
   ! (coulomb_matrices_of_compensation_gaussians)
   TYPE compensation_coulomb_type
      ! Coulomb matrix W_cd(R), indexed (c, d, cell R of the k mesh)
      REAL(KIND=dp), ALLOCATABLE                :: matrix_of_cells(:, :, :)
      ! Madelung constant of the Born-von Kármán supercell and its strain derivative for the
      ! Γ-centred q mesh and for the q mesh of the RI-RS terms
      REAL(KIND=dp)                             :: madelung = 0.0_dp, madelung_shifted = 0.0_dp, &
                                                   madelung_strain(3, 3) = 0.0_dp, &
                                                   madelung_shifted_strain(3, 3) = 0.0_dp
      ! Diffuse functions ϕ_μ(k, r_l) at all RI-RS grid points for the SCF k points of this rank,
      ! indexed (l, μ, k of this rank)
      COMPLEX(KIND=dp), ALLOCATABLE             :: valence_functions_at_grid(:, :, :)
   END TYPE compensation_coulomb_type

   ! All-electron exchange with k-points (ri_rs_kp_steep_exchange.F): every AO function is split
   ! exactly, ϕ_μ = v_μ + h_μ, into a diffuse part v_μ (basis_set_AO of ri_rs, on the RI-RS grid)
   ! and a steep part h_μ (basis_set_AO_steep). References to data of the caller, never released
   ! here.
   TYPE steep_exchange_type
      ! Fit coefficients Z_lP(q), q mesh, AO images, and the RI-RS grid, atoms and cell
      TYPE(ri_rs_kp_type), POINTER              :: ri_rs_kp => NULL()
      TYPE(ri_rs_env), POINTER                  :: ri_rs => NULL()
      TYPE(mp_para_env_type), POINTER           :: para_env => NULL()
      ! h_μ and v_μ + ½ h_μ
      TYPE(gto_basis_set_p_type), POINTER       :: basis_set_AO_steep(:) => NULL(), &
                                                   basis_set_AO_mean(:) => NULL()
      ! AO functions μ of the i-th diffuse and of the i-th steep part; first and last AO function μ
      ! of each atom
      INTEGER, POINTER                          :: valence_aos(:) => NULL(), steep_aos(:) => NULL(), &
                                                   i_ao_start_from_atom(:) => NULL(), &
                                                   i_ao_end_from_atom(:) => NULL()
      ! Orbital coefficients C_μn(k), indexed (k, spin), and number of occupied bands of each spin
      TYPE(cp_cfm_type), POINTER                :: cfm_mo_coeff_kp(:, :) => NULL()
      INTEGER, POINTER                          :: n_occ(:) => NULL()
      ! k in units of the reciprocal lattice vectors: the k of the density matrix (of the mesh
      ! N₁ x N₂ x N₃) first, then the k points of a band structure
      REAL(KIND=dp), POINTER                    :: xkp(:, :) => NULL()
      INTEGER                                   :: mesh(3) = 0, nkp = 0
      ! number of k of the density matrix: all k of the mesh, or one of every pair (k, -k), whose
      ! density matrix is P(k) + P(-k)* = 2 P(k)
      INTEGER                                   :: n_density_kpoints = 0
      INTEGER                                   :: n_ao = 0, n_ao_images = 0, n_spin = 0, &
                                                   unit_nr = -1
      ! s of the energy E = s/2 Σ_kn Σˣ_nn(k)/N_k: the spin degeneracy; for Hartree-Fock forces also
      ! the fraction of exact exchange, the ADMM scaling and the weight (2 or -1) of the part of a
      ! density matrix with negative eigenvalues
      REAL(KIND=dp)                             :: exchange_prefactor = 0.0_dp, temperature = 0.0_dp
      ! interaction a/r + b erf(ω r)/r: a, b and ω
      REAL(KIND=dp)                             :: scale_coulomb = 1.0_dp, &
                                                   scale_long_range = 0.0_dp, &
                                                   omega_long_range = 0.0_dp
      ! Expansion around every atom, computed in the first step and kept for the next SCF steps of
      ! the geometry; not associated: computed in every call
      TYPE(one_centre_expansion_type), POINTER  :: one_centre_expansions(:) => NULL()
      ! the same for the Coulomb interaction of the compensation Gaussians
      TYPE(compensation_coulomb_type), POINTER  :: compensation_coulomb => NULL()
   END TYPE steep_exchange_type

CONTAINS

! **************************************************************************************************
!> \brief Releases the RI-RS k-point data.
!> \param ri_rs_kp ...
! **************************************************************************************************
   SUBROUTINE ri_rs_kp_release(ri_rs_kp)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp

      IF (.NOT. ASSOCIATED(ri_rs_kp)) RETURN
      CALL ri_rs_kp%gemm%release()
      IF (ALLOCATED(ri_rs_kp%metric_lattice)) CALL cp_fm_release(ri_rs_kp%metric_lattice)
      DEALLOCATE (ri_rs_kp)

   END SUBROUTINE ri_rs_kp_release

! **************************************************************************************************
!> \brief Release the inverse FFT workspace and the aligned inputs of the product column_batches.
!>        Here and not in ri_rs_kp_X_ll_fft.F: hfx_ri_rs_types.F releases its plan, and
!>        ri_rs_kp_X_ll_fft.F depends on the RI-RS setup, which hfx_types.F must not depend on.
!> \param work plan of the k ↔ R transforms of the matrices of grid-point pairs (r_l, r_l')
! **************************************************************************************************
   SUBROUTINE X_ll_fft_release(work)
      TYPE(X_ll_fft_type), INTENT(INOUT)                 :: work

      INTEGER                                            :: ibatch

      CALL k_grid_to_cell_release(work%inverse)
      IF (ALLOCATED(work%batches)) THEN
         DO ibatch = 1, SIZE(work%batches)
            IF (work%batches(ibatch)%owns_input .AND. ASSOCIATED(work%batches(ibatch)%input)) THEN
               CALL fft_deallocate(work%batches(ibatch)%input)
            END IF
         END DO
      END IF
      work = X_ll_fft_type()
   END SUBROUTINE X_ll_fft_release

END MODULE ri_rs_kp_types
