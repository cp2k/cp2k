!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Shared real-space resolution-of-identity grid and matrix data.
! **************************************************************************************************
MODULE ri_rs_types
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cell_types,                      ONLY: cell_type
   USE coulomb_integral_interface,      ONLY: coulomb_integral_context_type
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE input_constants,                 ONLY: do_potential_id
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: ri_rs_env, ri_rs_grid_opt_type, ri_rs_atomic_grid_type, ri_rs_release, &
             gamma_corr_type, ri_rs_first_geometry_type, three_centre_context_type, &
             three_centre_workspace_type, rows_of_rank, atom_ao_block_type, &
             ri_rs_set_basis_and_parallel_environment

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_types'

   ! Atom-relative RI-RS grids
   TYPE ri_rs_atomic_grid_type
      INTEGER                    :: npts = 0
      REAL(KIND=dp), ALLOCATABLE :: raw_points(:, :)
   END TYPE ri_rs_atomic_grid_type

   ! RI_RS_RPA: RI-RS grid and AUTO_RI basis of the first geometry of an MD or optimisation. All
   ! later geometries use them, so that energies, forces and stress belong to one energy surface.
   TYPE ri_rs_first_geometry_type
      LOGICAL                                          :: available = .FALSE.
      LOGICAL                                          :: forces_in_run = .FALSE.
      LOGICAL                                          :: d_lP_by_quadrature = .FALSE.
      ! grid points relative to their atoms, and as fractional coordinates (input order of atoms)
      TYPE(ri_rs_atomic_grid_type), ALLOCATABLE                :: atomic_grids(:)
      REAL(KIND=dp), ALLOCATABLE                       :: fractional_grid(:, :)
      ! AUTO_RI contraction U_Pp of every atom, as in auto_ri_type
      INTEGER, ALLOCATABLE                             :: sizes_opt_RI(:), sizes_ref_RI(:), &
                                                          U_Pp_atom_offset(:)
      REAL(KIND=dp), ALLOCATABLE                       :: U_Pp_atom(:)
   END TYPE ri_rs_first_geometry_type

   TYPE gamma_corr_type
      LOGICAL                                          :: enabled = .FALSE.
      LOGICAL                                          :: slab = .TRUE.
      ! wire: exactly one periodic direction, the Cartesian axis i_wire; bulk: PERIODIC XYZ
      LOGICAL                                          :: wire = .FALSE.
      LOGICAL                                          :: bulk = .FALSE.
      INTEGER                                          :: i_wire = 0
      ! slab: exactly two periodic directions; Cartesian axis i_normal of the layer normal and
      ! periodic axes i_par, (i_par(1), i_par(2), i_normal) a cyclic permutation of (1, 2, 3);
      ! the layer is spanned by the cell vectors a_{i_par(1)}, a_{i_par(2)}; 0 if not a slab
      INTEGER                                          :: i_normal = 0
      INTEGER, DIMENSION(2)                            :: i_par = 0
      LOGICAL                                          :: ready = .FALSE.
      ! Frequency set of the correction (gamma_corr_init): ω_k, k = 1 .. n_w, with
      !   f(iω_k) = Σ_t t2w(k, t) f(iτ_t)   and   f_out(i) = Σ_k w2t(i, k) f(iω_k) .
      ! Dynamic (G0W0, evGW0): the minimax grid, outputs at the τ points. Static (static COHSEX):
      ! n_w = 1, ω = 0, t2w(1, t) = w⁰_t, w2t = 1, the output is ω = 0.
      LOGICAL                                          :: static = .FALSE.
      INTEGER                                          :: n_w = 0
      REAL(KIND=dp), ALLOCATABLE                       :: freq(:)
      REAL(KIND=dp), ALLOCATABLE                       :: t2w(:, :), w2t(:, :)
      REAL(KIND=dp)                                    :: regularization_RI_corr = 0.0_dp
      REAL(KIND=dp)                                    :: wall_time = 0.0_dp
      REAL(KIND=dp)                                    :: measure = 0.0_dp
      REAL(KIND=dp), DIMENSION(3, 3)                   :: b_recip = 0.0_dp
      REAL(KIND=dp)                                    :: ewald_omega = 0.0_dp
      LOGICAL                                          :: V_zero_cached = .FALSE.
      TYPE(cp_fm_type)                                 :: fm_V_zero = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE                       :: charge(:)
      REAL(KIND=dp)                                    :: charge_norm = 0.0_dp
      TYPE(cp_fm_type)                                 :: fm_F_density = cp_fm_type()
      TYPE(cp_fm_type)                                 :: fm_G_extern = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE                       :: T_RI(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: S_head(:, :, :)
      INTEGER, DIMENSION(2)                            :: n_tab = 0
      REAL(KIND=dp), ALLOCATABLE                       :: K_head(:, :), K_wing(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: K_head1(:, :), K_head2(:, :), &
                                                          K_wing1(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: q_par(:, :)
      INTEGER                                          :: n_class = 0, n_tab_rem = 0
      INTEGER, ALLOCATABLE                             :: atom_class(:)
      REAL(KIND=dp), ALLOCATABLE                       :: K_rem_head(:, :, :), K_rem_wing(:, :, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: dir_hat(:, :), dir_radius(:)
      REAL(KIND=dp), ALLOCATABLE                       :: head_pot_freq(:)
      REAL(KIND=dp)                                    :: q_max = 0.0_dp
      REAL(KIND=dp), ALLOCATABLE                       :: A_wing(:, :, :), B_hd(:, :, :)
      REAL(KIND=dp)                                    :: xi_madelung = 0.0_dp
      LOGICAL                                          :: tail_3d = .TRUE.
      REAL(KIND=dp), ALLOCATABLE                       :: tail_factor(:)
      TYPE(cp_fm_type)                                 :: fm_K_tail = cp_fm_type()
      ! M⁺_c, smooth inverse of the RI metric with ε_c = regularization_RI_corr; only created if larger
      ! than REGULARIZATION_RI, otherwise the correction uses M⁺ = fm_Minv_Gamma
      TYPE(cp_fm_type)                                 :: fm_Minv_corr = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE                       :: eigenval_dipole(:, :)
      REAL(KIND=dp), ALLOCATABLE                       :: head_gamma(:)
      ! Wire: profile p (n_RI), π̂(P, iω), C_eff(iω) and the kernel tables K_i(R, iω),
      ! K_wire(n_tab, 5, n_freq)
      REAL(KIND=dp), ALLOCATABLE                       :: profile(:)
      REAL(KIND=dp), ALLOCATABLE                       :: pi_hat(:, :)
      REAL(KIND=dp), ALLOCATABLE                       :: C_eff(:)
      REAL(KIND=dp), ALLOCATABLE                       :: K_wire(:, :, :)
      ! AO matrices of [H, r^α] = −∂^α + [V_nl, r^α], α = x, y, z, built before GW releases the
      ! SCF environment (needs the neighbor list sap_ppnl)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER        :: mat_commutator => NULL()
   END TYPE gamma_corr_type

   ! User input for the in-memory RI-RS grid optimization.
   TYPE ri_rs_grid_opt_type
      LOGICAL                                          :: enabled = .FALSE.
      REAL(KIND=dp)                                    :: cutoff_atomic_cluster = -1.0_dp
      REAL(KIND=dp)                                    :: rs_ao_ratio = -1.0_dp
      INTEGER                                          :: max_iter = 200
      LOGICAL                                          :: reproducible_ties = .TRUE.
      INTEGER, ALLOCATABLE                             :: grid_rep(:), grid_centers(:)
   END TYPE ri_rs_grid_opt_type

   TYPE ri_rs_env

      ! Input parameters for RI-RS
      INTEGER                                          :: grid_select = 1
      INTEGER                                          :: d_lP_computation = 0
      ! d_lP is computed by quadrature (.FALSE.: analytic integrals)
      LOGICAL                                          :: d_lP_by_quadrature = .FALSE.
      ! RI_RS_RPA: the MD or optimisation computes forces or the stress at some geometry
      LOGICAL                                          :: forces_in_run = .FALSE.
      ! RI_RS_RPA, later geometries of an MD or optimisation: atomic_grids, the AUTO_RI basis and
      ! the computation of d_lP are those of the first geometry
      LOGICAL                                          :: use_grid_and_ri_of_first_geometry = .FALSE.
      ! AO values ϕ_μ(r_l) are cut at the radius of ao_radius_factor*EPS_FILTER (RPA: 0.01)
      REAL(KIND=dp)                                    :: ao_radius_factor = 1.0_dp
      REAL(KIND=dp)                                    :: tikhonov = 1.0E-08_dp
      REAL(KIND=dp)                                    :: cutoff_radius_ri_ao = -1.0_dp
      REAL(KIND=dp)                                    :: cutoff_radius_v_w = -1.0_dp
      TYPE(ri_rs_grid_opt_type)                        :: grid_opt = ri_rs_grid_opt_type()

      ! Geometry references used by RI-RS grid setup and optimization.
      ! They remain owned by qs_env and must never be deallocated here.
      TYPE(cell_type), POINTER                         :: cell => NULL()
      TYPE(particle_type), DIMENSION(:), POINTER       :: particle_set => NULL()
      TYPE(atomic_kind_type), DIMENSION(:), POINTER    :: atomic_kind_set => NULL()
      ! Set by ri_rs_set_basis_and_parallel_environment: references to data of the caller,
      ! number of AOs of each atom
      TYPE(mp_para_env_type), POINTER                  :: para_env => NULL()
      INTEGER                                          :: unit_nr = -1, n_atom = 0
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER :: basis_set_AO => NULL(), &
                                                           basis_set_RI => NULL()
      TYPE(coulomb_operator_type)                      :: ri_metric = coulomb_operator_type()
      INTEGER, ALLOCATABLE                             :: sizes_AO(:)
      ! Default RS_AO_RATIO by basis set name (rs_ao_ratio_of_kind), for RI-RS with k-points
      LOGICAL                                          :: basis_specific_rs_ao_ratio = .FALSE.

      ! Data types for cutoffs based DBCSR matrices
      REAL(KIND=dp), ALLOCATABLE                       :: chunk_centroids(:, :)
      INTEGER, ALLOCATABLE                             :: grid_atom_boundaries(:)
      INTEGER, ALLOCATABLE                             :: grid_atom_order(:)
      ! Atom A whose position R_A the offset of each grid point refers to, and the offset r_l - R_A
      ! (Cartesian)
      INTEGER, ALLOCATABLE                             :: grid_point_atom(:)
      REAL(KIND=dp), ALLOCATABLE                       :: grid_point_offset(:, :)
      ! Index of every grid point when the atoms are in the order of the input instead of the
      ! spatial order of the current geometry (spatial_atom_order)
      INTEGER, ALLOCATABLE                             :: grid_point_input_order(:)
      INTEGER, ALLOCATABLE                             :: pan_first(:), pan_last(:)
      REAL(KIND=dp)                                    :: batch_plan_cutoff = 0.0_dp
      REAL(KIND=dp)                                    :: batch_reserve_GB = 0.0_dp

      ! Atom-specific grids used directly by the grid assembler
      TYPE(ri_rs_atomic_grid_type), ALLOCATABLE                :: atomic_grids(:)
      ! Fractional grid points of the first geometry, which fix the cells R of every grid-point
      ! pair on k meshes without the Γ-point
      REAL(KIND=dp), ALLOCATABLE                       :: fractional_grid_first_geometry(:, :)

      ! Data types for storing RI-RS matrices
      INTEGER                                          :: n_grid_points = 0
      TYPE(dbcsr_type)                                 :: mat_phi_mu_l = dbcsr_type()
      TYPE(dbcsr_type)                                 :: mat_Z_lP = dbcsr_type()
      REAL(KIND=dp), ALLOCATABLE                       :: grid_points(:, :)
      LOGICAL                                          :: Z_lP_exists = .FALSE.

      ! Memory of the Z_lP fit (D_ll', ϕ_μ(r_l), d_lP with one copy per thread), collected during setup.
      INTEGER                                          :: fit_max_grid = 0
      REAL(KIND=dp)                                    :: fit_peak_bytes = 0.0_dp

      ! Spatial extent of most diffuse Gaussian primitive of AO/RI basis for each atom
      REAL(KIND=dp), ALLOCATABLE                       :: radius_ao_per_atom(:)
      REAL(KIND=dp), ALLOCATABLE                       :: radius_ri_per_atom(:)

      ! Set TRUE once mat_phi_mu_l and mat_Z_lP have been populated in memory (by GW RI-RS
      ! or on-demand by the RT-BSE RI-RS kernel path).
      LOGICAL                                          :: grid_built = .FALSE.

      TYPE(gamma_corr_type)                            :: gamma_corr = gamma_corr_type()

   END TYPE ri_rs_env

! **************************************************************************************************
!> \brief Shared read-only context for repeated 3-center integral block builds: screening
!>        parameters, basis maxima, contracted sphi tables, and the one-time Γ-function /
!>        truncated-Coulomb table initializations. Create and release OUTSIDE any OMP parallel
!>        region; creation is MPI-collective when the potential is truncated.
! **************************************************************************************************
   TYPE three_centre_context_type
      TYPE(coulomb_operator_type)                        :: potential_parameter = coulomb_operator_type()
      INTEGER                                            :: op_ij = do_potential_id, &
                                                            op_jk = do_potential_id
      REAL(KIND=dp)                                      :: dr_ij = 0.0_dp, dr_jk = 0.0_dp, &
                                                            dr_ik = 0.0_dp
      INTEGER                                            :: maxli = 0, maxlj = 0, maxlk = 0, &
                                                            max_am = 0, m_max = 0
      INTEGER                                            :: max_ncoi = 0, max_ncoj = 0, max_ncok = 0
      INTEGER                                            :: max_nsgfi = 0, max_nsgfj = 0, &
                                                            max_nsgfk = 0, max_nset = 0, natom = 0
      TYPE(cp_2d_r_p_type), DIMENSION(:, :), POINTER     :: spi => NULL(), tspj => NULL(), &
                                                            spk => NULL()
      TYPE(gto_basis_set_p_type), DIMENSION(:), ALLOCATABLE :: basis_i, basis_j, basis_k
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set => NULL()
      TYPE(cell_type), POINTER                           :: cell => NULL()
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat = 0.0_dp
   END TYPE three_centre_context_type

! **************************************************************************************************
!> \brief Per-thread workspace for 3-center integral block builds: libint object + contraction
!>        buffers. Each thread creates its own (inside the parallel region is fine).
! **************************************************************************************************
   TYPE three_centre_workspace_type
      TYPE(coulomb_integral_context_type)                :: integrals = coulomb_integral_context_type()
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cpp_buffer, ccp_buffer
   END TYPE three_centre_workspace_type

   ! AO values on the grid points of one atom that are active in the Cholesky selection
   TYPE atom_ao_block_type
      INTEGER, ALLOCATABLE                 :: point_indices(:)
      REAL(KIND=dp), ALLOCATABLE           :: values(:, :) ! (AO, active point)
   END TYPE atom_ao_block_type

CONTAINS

! **************************************************************************************************
!> \brief Release owned RI-RS matrices and grid data, then clear construction state.
!>        Input settings and restart-file availability are retained. Geometry references are
!>        borrowed from qs_env and are only nullified. Repeated calls are safe.
!> \param ri_rs RI-RS input, owned grid/matrix data and borrowed geometry references
! **************************************************************************************************
   SUBROUTINE ri_rs_release(ri_rs)
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'ri_rs_release'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (ri_rs%grid_built) THEN
         CALL dbcsr_release(ri_rs%mat_phi_mu_l)
         CALL dbcsr_release(ri_rs%mat_Z_lP)
      END IF
      IF (ALLOCATED(ri_rs%grid_points)) DEALLOCATE (ri_rs%grid_points)
      IF (ALLOCATED(ri_rs%atomic_grids)) DEALLOCATE (ri_rs%atomic_grids)
      IF (ALLOCATED(ri_rs%grid_opt%grid_rep)) DEALLOCATE (ri_rs%grid_opt%grid_rep)
      IF (ALLOCATED(ri_rs%grid_opt%grid_centers)) DEALLOCATE (ri_rs%grid_opt%grid_centers)
      IF (ALLOCATED(ri_rs%fractional_grid_first_geometry)) THEN
         DEALLOCATE (ri_rs%fractional_grid_first_geometry)
      END IF
      IF (ALLOCATED(ri_rs%radius_ao_per_atom)) DEALLOCATE (ri_rs%radius_ao_per_atom)
      IF (ALLOCATED(ri_rs%sizes_AO)) DEALLOCATE (ri_rs%sizes_AO)
      IF (ALLOCATED(ri_rs%radius_ri_per_atom)) DEALLOCATE (ri_rs%radius_ri_per_atom)
      IF (ALLOCATED(ri_rs%chunk_centroids)) DEALLOCATE (ri_rs%chunk_centroids)
      IF (ALLOCATED(ri_rs%grid_atom_boundaries)) DEALLOCATE (ri_rs%grid_atom_boundaries)
      IF (ALLOCATED(ri_rs%grid_atom_order)) DEALLOCATE (ri_rs%grid_atom_order)
      IF (ALLOCATED(ri_rs%grid_point_atom)) DEALLOCATE (ri_rs%grid_point_atom)
      IF (ALLOCATED(ri_rs%grid_point_offset)) DEALLOCATE (ri_rs%grid_point_offset)
      IF (ALLOCATED(ri_rs%grid_point_input_order)) DEALLOCATE (ri_rs%grid_point_input_order)
      IF (ALLOCATED(ri_rs%pan_first)) DEALLOCATE (ri_rs%pan_first)
      IF (ALLOCATED(ri_rs%pan_last)) DEALLOCATE (ri_rs%pan_last)
      ri_rs%batch_plan_cutoff = 0.0_dp
      NULLIFY (ri_rs%atomic_kind_set, ri_rs%cell, ri_rs%particle_set)
      ri_rs%fit_max_grid = 0
      ri_rs%fit_peak_bytes = 0.0_dp
      ri_rs%n_grid_points = 0
      ri_rs%grid_built = .FALSE.

      IF (ri_rs%gamma_corr%V_zero_cached) THEN
         CALL cp_fm_release(ri_rs%gamma_corr%fm_V_zero)
         ri_rs%gamma_corr%V_zero_cached = .FALSE.
      END IF
      IF (ALLOCATED(ri_rs%gamma_corr%charge)) DEALLOCATE (ri_rs%gamma_corr%charge)
      CALL cp_fm_release(ri_rs%gamma_corr%fm_F_density)
      CALL cp_fm_release(ri_rs%gamma_corr%fm_G_extern)
      IF (ALLOCATED(ri_rs%gamma_corr%T_RI)) DEALLOCATE (ri_rs%gamma_corr%T_RI)
      IF (ALLOCATED(ri_rs%gamma_corr%S_head)) DEALLOCATE (ri_rs%gamma_corr%S_head)
      IF (ALLOCATED(ri_rs%gamma_corr%K_head)) DEALLOCATE (ri_rs%gamma_corr%K_head)
      IF (ALLOCATED(ri_rs%gamma_corr%K_wing)) DEALLOCATE (ri_rs%gamma_corr%K_wing)
      IF (ALLOCATED(ri_rs%gamma_corr%K_head1)) DEALLOCATE (ri_rs%gamma_corr%K_head1)
      IF (ALLOCATED(ri_rs%gamma_corr%K_head2)) DEALLOCATE (ri_rs%gamma_corr%K_head2)
      IF (ALLOCATED(ri_rs%gamma_corr%K_wing1)) DEALLOCATE (ri_rs%gamma_corr%K_wing1)
      IF (ALLOCATED(ri_rs%gamma_corr%q_par)) DEALLOCATE (ri_rs%gamma_corr%q_par)
      IF (ALLOCATED(ri_rs%gamma_corr%atom_class)) DEALLOCATE (ri_rs%gamma_corr%atom_class)
      IF (ALLOCATED(ri_rs%gamma_corr%K_rem_head)) DEALLOCATE (ri_rs%gamma_corr%K_rem_head)
      IF (ALLOCATED(ri_rs%gamma_corr%K_rem_wing)) DEALLOCATE (ri_rs%gamma_corr%K_rem_wing)
      IF (ALLOCATED(ri_rs%gamma_corr%dir_hat)) DEALLOCATE (ri_rs%gamma_corr%dir_hat)
      IF (ALLOCATED(ri_rs%gamma_corr%dir_radius)) DEALLOCATE (ri_rs%gamma_corr%dir_radius)
      IF (ALLOCATED(ri_rs%gamma_corr%head_pot_freq)) DEALLOCATE (ri_rs%gamma_corr%head_pot_freq)
      IF (ALLOCATED(ri_rs%gamma_corr%A_wing)) DEALLOCATE (ri_rs%gamma_corr%A_wing)
      IF (ALLOCATED(ri_rs%gamma_corr%B_hd)) DEALLOCATE (ri_rs%gamma_corr%B_hd)
      IF (ALLOCATED(ri_rs%gamma_corr%tail_factor)) DEALLOCATE (ri_rs%gamma_corr%tail_factor)
      CALL cp_fm_release(ri_rs%gamma_corr%fm_K_tail)
      IF (ASSOCIATED(ri_rs%gamma_corr%mat_commutator)) THEN
         CALL dbcsr_deallocate_matrix_set(ri_rs%gamma_corr%mat_commutator)
      END IF
      CALL cp_fm_release(ri_rs%gamma_corr%fm_Minv_corr)
      IF (ALLOCATED(ri_rs%gamma_corr%eigenval_dipole)) DEALLOCATE (ri_rs%gamma_corr%eigenval_dipole)
      IF (ALLOCATED(ri_rs%gamma_corr%head_gamma)) DEALLOCATE (ri_rs%gamma_corr%head_gamma)
      IF (ALLOCATED(ri_rs%gamma_corr%profile)) DEALLOCATE (ri_rs%gamma_corr%profile)
      IF (ALLOCATED(ri_rs%gamma_corr%pi_hat)) DEALLOCATE (ri_rs%gamma_corr%pi_hat)
      IF (ALLOCATED(ri_rs%gamma_corr%C_eff)) DEALLOCATE (ri_rs%gamma_corr%C_eff)
      IF (ALLOCATED(ri_rs%gamma_corr%K_wire)) DEALLOCATE (ri_rs%gamma_corr%K_wire)
      IF (ALLOCATED(ri_rs%gamma_corr%freq)) DEALLOCATE (ri_rs%gamma_corr%freq)
      IF (ALLOCATED(ri_rs%gamma_corr%t2w)) DEALLOCATE (ri_rs%gamma_corr%t2w)
      IF (ALLOCATED(ri_rs%gamma_corr%w2t)) DEALLOCATE (ri_rs%gamma_corr%w2t)
      ri_rs%gamma_corr%n_w = 0
      ri_rs%gamma_corr%static = .FALSE.
      ri_rs%gamma_corr%ready = .FALSE.

      CALL timestop(handle)

   END SUBROUTINE ri_rs_release

! **************************************************************************************************
!> \brief Contiguous rows first, ..., last of 1, ..., n owned by one rank of a block distribution;
!>        a rank may own no row (last = first - 1).
!> \param n number of distributed rows (grid points, (r_l, r_l'), cells, columns)
!> \param rank zero-based rank
!> \param n_rank number of ranks
!> \param first first owned row
!> \param last last owned row
!> \param n_rows number of owned rows
! **************************************************************************************************
   PURE SUBROUTINE rows_of_rank(n, rank, n_rank, first, last, n_rows)
      INTEGER, INTENT(IN)                                :: n, rank, n_rank
      INTEGER, INTENT(OUT)                               :: first
      INTEGER, INTENT(OUT), OPTIONAL                     :: last, n_rows

      INTEGER                                            :: last_row

      first = INT(INT(n, int_8)*rank/n_rank) + 1
      last_row = INT(INT(n, int_8)*(rank + 1)/n_rank)
      IF (PRESENT(last)) last = last_row
      IF (PRESENT(n_rows)) n_rows = last_row - first + 1

   END SUBROUTINE rows_of_rank

! **************************************************************************************************
!> \brief Stores in ri_rs the references to the data of the caller that the RI-RS grid and AUTO_RI
!>        use: ranks, output unit, basis sets, RI metric and the number of AOs of every atom.
!> \param ri_rs RI-RS settings with cell and atoms
!> \param para_env ranks of the caller
!> \param unit_nr output unit
!> \param basis_set_AO AO basis sets of the kinds
!> \param basis_set_RI RI basis sets of the kinds
!> \param ri_metric RI metric
!> \param basis_specific_rs_ao_ratio default RS_AO_RATIO of k-point RI-RS (rs_ao_ratio_of_kind)
! **************************************************************************************************
   SUBROUTINE ri_rs_set_basis_and_parallel_environment(ri_rs, para_env, unit_nr, basis_set_AO, &
                                                       basis_set_RI, ri_metric, &
                                                       basis_specific_rs_ao_ratio)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN), POINTER                             :: basis_set_AO, basis_set_RI
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      LOGICAL, INTENT(IN)                                :: basis_specific_rs_ao_ratio

      INTEGER                                            :: iatom, ikind

      ri_rs%para_env => para_env
      ri_rs%unit_nr = unit_nr
      ri_rs%basis_set_AO => basis_set_AO
      ri_rs%basis_set_RI => basis_set_RI
      ri_rs%ri_metric = ri_metric
      ri_rs%basis_specific_rs_ao_ratio = basis_specific_rs_ao_ratio
      ri_rs%n_atom = SIZE(ri_rs%particle_set)
      IF (ALLOCATED(ri_rs%sizes_AO)) DEALLOCATE (ri_rs%sizes_AO)
      ALLOCATE (ri_rs%sizes_AO(ri_rs%n_atom))
      DO iatom = 1, ri_rs%n_atom
         ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         ri_rs%sizes_AO(iatom) = basis_set_AO(ikind)%gto_basis_set%nsgf
      END DO

   END SUBROUTINE ri_rs_set_basis_and_parallel_environment

END MODULE ri_rs_types
