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
   USE basis_set_types,                 ONLY: deallocate_gto_basis_set,&
                                              gto_basis_set_p_type
   USE cell_types,                      ONLY: cell_type
   USE coulomb_integral_interface,      ONLY: coulomb_integral_context_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_release,&
                                              dbcsr_type
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE input_constants,                 ONLY: do_potential_id
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: ri_rs_env, ri_rs_grid_opt_type, ri_rs_atomic_grid_type, ri_rs_release, &
             ri_rs_ao_radius, ri_rs_first_geometry_type, three_centre_context_type, &
             three_centre_workspace_type, rows_of_rank, atom_ao_block_type, &
             ri_rs_set_basis_and_parallel_environment, interaction_on_grid_release, &
             interaction_on_grid_type, steep_products_of_atom_type, steep_products_type, &
             steep_products_release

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
      ! without k-points: Z_lP is fitted on all grid points instead of the spheres of the atoms
      LOGICAL                                          :: fit_domain_available = .FALSE.
      LOGICAL                                          :: fit_on_all_grid_points = .FALSE.
      ! grid points relative to their atoms, and as fractional coordinates (input order of atoms)
      TYPE(ri_rs_atomic_grid_type), ALLOCATABLE        :: atomic_grids(:)
      REAL(KIND=dp), ALLOCATABLE                       :: fractional_grid(:, :)
      ! AUTO_RI contraction U_Pp of every atom, as in auto_ri_type
      INTEGER, ALLOCATABLE                             :: sizes_opt_RI(:), sizes_ref_RI(:), &
                                                          U_Pp_atom_offset(:)
      REAL(KIND=dp), ALLOCATABLE                       :: U_Pp_atom(:)
   END TYPE ri_rs_first_geometry_type

   ! User input for the in-memory RI-RS grid optimization.
   TYPE ri_rs_grid_opt_type
      LOGICAL                                          :: enabled = .FALSE.
      REAL(KIND=dp)                                    :: cutoff_atomic_cluster = -1.0_dp
      REAL(KIND=dp)                                    :: rs_ao_ratio = -1.0_dp
      ! default α of rs_ao_ratio_of_kind, used when RS_AO_RATIO is not positive: 7, or 16 set by
      ! read_ri_rs_input when the run computes forces or the stress (RI_RS_RPA, Hartree-Fock)
      REAL(KIND=dp)                                    :: default_rs_ao_ratio = 7.0_dp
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
      ! the AUTO_RI basis is that of the first geometry: the first geometry has stored one
      LOGICAL                                          :: use_auto_ri_of_first_geometry = .FALSE.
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
      TYPE(gto_basis_set_p_type), POINTER              :: basis_set_AO(:) => NULL()
      TYPE(gto_basis_set_p_type), POINTER              :: basis_set_RI(:) => NULL()
      TYPE(coulomb_operator_type)                      :: ri_metric = coulomb_operator_type()
      INTEGER, ALLOCATABLE                             :: sizes_AO(:)
      ! Default RS_AO_RATIO by basis set name (rs_ao_ratio_of_kind), for RI-RS with k-points
      LOGICAL                                          :: basis_specific_rs_ao_ratio = .FALSE.
      ! χ(r_l, r_l') and W of a periodic Γ-only calculation are represented on the grid (periodic
      ! Γ-only RI-RS GW and static COHSEX): the grid needs more points than RI functions,
      ! χ_PQ = Zᵀ χ Z, and CUTOFF_RADIUS_RL_W > 0 cuts the grid pairs of the periodic images
      LOGICAL                                          :: periodic_chi_and_W = .FALSE.
      ! Settings of the Γ-only / molecular build, build_ri_rs_grid_and_Z_lP_gamma:
      ! filter threshold of the AO values ϕ_μ(r_l) and of Z_lP
      REAL(KIND=dp)                                    :: eps_filter = -1.0_dp
      ! prefix of the Z_lP restart file <restart_prefix>Z_lP.matrix
      CHARACTER(LEN=default_path_length)               :: restart_prefix = ""
      ! cut radius of grid-block pairs, a positive value builds the grid-block centroids (W0 cut of RT-BSE)
      REAL(KIND=dp)                                    :: cutoff_radius_w0 = -1.0_dp
      ! write Z_lP to <restart_prefix>Z_lP.matrix after the fit
      LOGICAL                                          :: write_Z_lP_restart = .FALSE.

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
      TYPE(ri_rs_atomic_grid_type), ALLOCATABLE        :: atomic_grids(:)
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
      ! Z_lP is fitted on all grid points instead of the spheres of the atoms, as in the first
      ! geometry of an MD or optimisation
      LOGICAL                                          :: fit_domain_of_first_geometry = .FALSE.
      LOGICAL                                          :: fit_on_all_grid_points = .FALSE.
      REAL(KIND=dp)                                    :: fit_peak_bytes = 0.0_dp
      ! Fit on all grid points, kept for the forces: Cholesky factor of the fit matrix
      ! d_l D_ll' d_l' + λ δ_ll' and its scaling d_l
      TYPE(cp_fm_type)                                 :: fit_matrix_cholesky = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE                       :: fit_matrix_scaling(:)

      ! Spatial extent of most diffuse Gaussian primitive of AO/RI basis for each atom
      REAL(KIND=dp), ALLOCATABLE                       :: radius_ao_per_atom(:)
      REAL(KIND=dp), ALLOCATABLE                       :: radius_ri_per_atom(:)

      ! Set TRUE once mat_phi_mu_l and mat_Z_lP have been populated in memory (by GW RI-RS
      ! or on-demand by the RT-BSE RI-RS kernel path).
      LOGICAL                                          :: grid_built = .FALSE.

   END TYPE ri_rs_env

! **************************************************************************************************
!> \brief Shared read-only context for repeated 3-center integral block builds: screening
!>        parameters, basis sets, and the one-time Γ-function /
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
      INTEGER                                            :: natom = 0
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: basis_i(:), basis_j(:), basis_k(:)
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
      ! images r_j, r_k of the AO atoms j, k near the RI atom i (distances d_ij, d_ik) and the image
      ! n_img pairs img_rj, img_rk with img_dist = (|r_k − r_j|, |r_j − r_i|, |r_k − r_i|),
      ! and the shortest distance djk_min of all images of j and k
      INTEGER                                            :: n_img = 0
      REAL(KIND=dp)                                      :: djk_min = 0.0_dp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: d_ij, d_ik
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: img_dist, img_rj, img_rk, r_j, r_k
   END TYPE three_centre_workspace_type

   ! ϕ_μ(r_l) of a block of grid points l for the AOs μ that are not zero at all of them
   TYPE ao_values_of_grid_block_type
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ao
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: phi ! (μ, l)
   END TYPE ao_values_of_grid_block_type

! **************************************************************************************************
!> \brief Interaction W_ll' = Σ_PQ Z_lP Ṽ_PQ Z_l'Q of the grid points, columns l' distributed over
!>        the ranks in blocks of points_per_block, and ϕ_μ(r_l) of every block of grid points l;
!>        in a column block J only the row blocks J, ..., J + n_blocks/2 (cyclic) are used, the
!>        others may be not set
! **************************************************************************************************
   TYPE interaction_on_grid_type
      INTEGER                                            :: points_per_block = 0
      TYPE(cp_fm_type)                                   :: W = cp_fm_type(), fm_phi = cp_fm_type()
      TYPE(ao_values_of_grid_block_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: ao_values
   END TYPE interaction_on_grid_type

   ! AO values on the grid points of one atom that are active in the Cholesky selection
   TYPE atom_ao_block_type
      INTEGER, ALLOCATABLE                 :: point_indices(:)
      REAL(KIND=dp), ALLOCATABLE           :: values(:, :) ! (AO, active point)
   END TYPE atom_ao_block_type

! **************************************************************************************************
!> \brief Products of atomic orbitals with a steep part h_λ on one atom (ri_rs_steep_products),
!>
!>          m_μ(r) h_λ(r) ≈ Σ_a T_aμ Σ_s X^s_aλ s(r),   s(r) = Σ_S Q_Ss S(r)
! **************************************************************************************************
   TYPE steep_products_of_atom_type
      INTEGER                                            :: atom = 0
      ! numbers of the a and of the s
      INTEGER                                            :: n_a = 0, n_fit = 0
      ! the λ
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: steep_aos
      ! X^s_aλ as (s, a, λ), only on the ranks in the process row or column of the atom, and Q_Ss on
      ! all ranks (the blocks of V_Ps, W_ss' and the contraction of {P, S} to {P, s} need it anywhere)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: X
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Q
   END TYPE steep_products_of_atom_type

! **************************************************************************************************
!> \brief All-electron basis sets in RI-RS Hartree-Fock: diffuse and steep parts of the atomic
!>        orbitals and the products with a steep part. Allocated only if the basis has steep primitives
! **************************************************************************************************
   TYPE steep_products_type
      ! diffuse part v_μ, steep part h_μ and m_μ = ½ (ϕ_μ + v_μ) of the atomic orbitals ϕ_μ, and the
      ! steep auxiliary functions S, for every element
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: basis_set_AO_valence, basis_set_AO_steep, &
                                                            basis_set_AO_mean, basis_set_S
      ! atomic orbitals with a diffuse and with a steep part
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: valence_aos, steep_aos
      TYPE(steep_products_of_atom_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: atoms
      ! rows: δ_νμ of the ν with a diffuse part, then T_aμ and δ_λμ of every atom; columns: all μ
      TYPE(cp_fm_type)                                   :: T = cp_fm_type()
      ! U_ls, potential of the s at the grid points, and W_ss' = (s|v|s')
      TYPE(dbcsr_type)                                   :: potential_on_grid = dbcsr_type(), &
                                                            interaction = dbcsr_type()
   END TYPE steep_products_type

CONTAINS

! **************************************************************************************************
!> \brief AO cutoff radius of an atom for the values ϕ_μ(r_l):
!>          r_AO(A) = CUTOFF_RADIUS_RL_AO if it is positive, else the automatic radius r_AO^auto(A)
!> \param ri_rs RI-RS settings and per-atom radii
!> \param iatom atom A
!> \return r_AO(A) (bohr)
! **************************************************************************************************
   PURE FUNCTION ri_rs_ao_radius(ri_rs, iatom) RESULT(radius)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: iatom
      REAL(KIND=dp)                                      :: radius

      radius = ri_rs%radius_ao_per_atom(iatom)
      IF (ri_rs%cutoff_radius_ri_ao > 0.0_dp) radius = ri_rs%cutoff_radius_ri_ao

   END FUNCTION ri_rs_ao_radius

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
      CALL cp_fm_release(ri_rs%fit_matrix_cholesky)
      IF (ALLOCATED(ri_rs%fit_matrix_scaling)) DEALLOCATE (ri_rs%fit_matrix_scaling)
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

      CALL timestop(handle)

   END SUBROUTINE ri_rs_release

! **************************************************************************************************
!> \brief Releases the products with a steep part
!> \param steep ...
! **************************************************************************************************
   SUBROUTINE steep_products_release(steep)
      TYPE(steep_products_type), INTENT(INOUT)           :: steep

      INTEGER                                            :: ikind

      IF (ALLOCATED(steep%basis_set_AO_valence)) THEN
         DO ikind = 1, SIZE(steep%basis_set_AO_valence)
            CALL deallocate_gto_basis_set(steep%basis_set_AO_valence(ikind)%gto_basis_set)
            CALL deallocate_gto_basis_set(steep%basis_set_AO_steep(ikind)%gto_basis_set)
            CALL deallocate_gto_basis_set(steep%basis_set_AO_mean(ikind)%gto_basis_set)
            CALL deallocate_gto_basis_set(steep%basis_set_S(ikind)%gto_basis_set)
         END DO
         DEALLOCATE (steep%basis_set_AO_valence, steep%basis_set_AO_steep, steep%basis_set_AO_mean, &
                     steep%basis_set_S)
      END IF
      IF (ALLOCATED(steep%atoms)) THEN
         CALL cp_fm_release(steep%T)
         CALL dbcsr_release(steep%potential_on_grid)
         CALL dbcsr_release(steep%interaction)
         DEALLOCATE (steep%atoms)
      END IF

   END SUBROUTINE steep_products_release

! **************************************************************************************************
!> \brief Releases the interaction W_ll' of the grid points
!> \param interaction W_ll' and ϕ_μ(r_l)
! **************************************************************************************************
   SUBROUTINE interaction_on_grid_release(interaction)
      TYPE(interaction_on_grid_type), INTENT(INOUT)      :: interaction

      IF (.NOT. ALLOCATED(interaction%ao_values)) RETURN
      CALL cp_fm_release(interaction%W)
      CALL cp_fm_release(interaction%fm_phi)
      DEALLOCATE (interaction%ao_values)

   END SUBROUTINE interaction_on_grid_release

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
!> \param periodic_chi_and_W χ and W of a periodic Γ-only calculation on the grid
!>        (ri_rs_env%periodic_chi_and_W), default .FALSE.
! **************************************************************************************************
   SUBROUTINE ri_rs_set_basis_and_parallel_environment(ri_rs, para_env, unit_nr, basis_set_AO, &
                                                       basis_set_RI, ri_metric, &
                                                       basis_specific_rs_ao_ratio, &
                                                       periodic_chi_and_W)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN), POINTER                             :: basis_set_AO, basis_set_RI
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      LOGICAL, INTENT(IN)                                :: basis_specific_rs_ao_ratio
      LOGICAL, INTENT(IN), OPTIONAL                      :: periodic_chi_and_W

      INTEGER                                            :: iatom, ikind

      ri_rs%para_env => para_env
      ri_rs%unit_nr = unit_nr
      ri_rs%basis_set_AO => basis_set_AO
      ri_rs%basis_set_RI => basis_set_RI
      ri_rs%ri_metric = ri_metric
      ri_rs%basis_specific_rs_ao_ratio = basis_specific_rs_ao_ratio
      ri_rs%periodic_chi_and_W = .FALSE.
      IF (PRESENT(periodic_chi_and_W)) ri_rs%periodic_chi_and_W = periodic_chi_and_W
      ri_rs%n_atom = SIZE(ri_rs%particle_set)
      IF (ALLOCATED(ri_rs%sizes_AO)) DEALLOCATE (ri_rs%sizes_AO)
      ALLOCATE (ri_rs%sizes_AO(ri_rs%n_atom))
      DO iatom = 1, ri_rs%n_atom
         ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         ri_rs%sizes_AO(iatom) = basis_set_AO(ikind)%gto_basis_set%nsgf
      END DO

   END SUBROUTINE ri_rs_set_basis_and_parallel_environment

END MODULE ri_rs_types
