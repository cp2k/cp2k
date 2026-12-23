!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Shared real-space resolution-of-identity grid and matrix data.
! **************************************************************************************************
MODULE ri_rs_types
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE coulomb_integral_interface,      ONLY: coulomb_integral_context_type
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_type
   USE input_constants,                 ONLY: do_potential_id
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE mathconstants,                   ONLY: pi
   USE mathlib,                         ONLY: vector_product
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: ri_rs_env, ri_rs_grid_opt_type, ri_rs_atomic_grid_type, ri_rs_release, &
             ri_rs_ao_radius, ri_rs_first_geometry_type, three_centre_context_type, &
             three_centre_workspace_type, rows_of_rank, atom_ao_block_type, &
             ri_rs_set_basis_and_parallel_environment, grid_panel_cache_type, &
             grid_panel_cache_release, periodic_area_2d, erfc_zero_mode

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_types'
   ! Relative difference of the checksums of two equal basis sets and of two equal ω: rounding errors
   REAL(KIND=dp), PARAMETER, PRIVATE                   :: tolerance_first_geometry = 1.0E-12_dp

   ! Atom-relative RI-RS grids
   TYPE ri_rs_atomic_grid_type
      INTEGER                    :: npts = 0
      REAL(KIND=dp), ALLOCATABLE :: raw_points(:, :)
   END TYPE ri_rs_atomic_grid_type

   ! RI_RS_RPA and HF%RI_RS: RI-RS grid and AUTO_RI basis of the first geometry of an MD or optimisation. All
   ! later geometries use them, so that energies, forces and stress belong to one energy surface.
   TYPE ri_rs_first_geometry_type
      LOGICAL                                          :: available = .FALSE.
      LOGICAL                                          :: forces_in_run = .FALSE.
      LOGICAL                                          :: d_lP_by_quadrature = .FALSE.
      ! .FALSE.: the AUTO_RI basis is optimized for the density matrix of SCF_GUESS (start_second_auto_ri_optimization)
      LOGICAL                                          :: auto_ri_basis_is_final = .FALSE.
      ! grid points relative to their atoms, and as fractional coordinates (input order of atoms)
      TYPE(ri_rs_atomic_grid_type), ALLOCATABLE        :: atomic_grids(:)
      REAL(KIND=dp), ALLOCATABLE                       :: fractional_grid(:, :)
      ! AUTO_RI contraction U_Pp of every atom and RI_AO_RATIO, as in auto_ri_type
      REAL(KIND=dp)                                    :: ri_ao_ratio = -1.0_dp
      INTEGER, ALLOCATABLE                             :: sizes_opt_RI(:), sizes_ref_RI(:), &
                                                          U_Pp_atom_offset(:)
      ! checksum_basis_sets and ω of the RI metric erfc(ωr)/r, as in ri_rs_env
      REAL(KIND=dp), ALLOCATABLE                       :: checksum_basis_sets(:, :)
      REAL(KIND=dp)                                    :: omega_ri_metric = 0.0_dp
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
      ! Only the SCF exchange fit uses the augmented USPP/PAW transition densities.
      LOGICAL                                          :: use_upf_augmentation = .FALSE.
      INTEGER                                          :: grid_select = 1
      INTEGER                                          :: d_lP_computation = 0
      ! d_lP is computed by quadrature (.FALSE.: analytic integrals)
      LOGICAL                                          :: d_lP_by_quadrature = .FALSE.
      ! RI_RS_RPA: the MD or optimisation computes forces or the stress at some geometry
      LOGICAL                                          :: forces_in_run = .FALSE.
      ! atomic_grids and the computation of d_lP are those of the first geometry: later geometries of an MD or
      ! optimisation, and the second optimization of the AUTO_RI basis in the SCF of the first geometry
      LOGICAL                                          :: use_grid_of_first_geometry = .FALSE.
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
      ! RI functions of the integrals (μν|P): basis_set_RI, with AUTO_RI only its functions with a
      ! contraction coefficient U_Pp /= 0
      TYPE(gto_basis_set_p_type), POINTER              :: basis_set_RI_3c(:) => NULL()
      TYPE(coulomb_operator_type)                      :: ri_metric = coulomb_operator_type()
      INTEGER, ALLOCATABLE                             :: sizes_AO(:)
      ! checksum_of_basis_set of the AO (1, atom) and of the RI basis set (2, atom); with AUTO_RI the reference RI pool
      REAL(KIND=dp), ALLOCATABLE                       :: checksum_basis_sets(:, :)
      ! the same and ω of the RI metric for the first geometry (use_grid_of_first_geometry)
      REAL(KIND=dp), ALLOCATABLE                       :: checksum_first_geometry(:, :)
      REAL(KIND=dp)                                    :: omega_first_geometry = 0.0_dp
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
      REAL(KIND=dp)                                    :: fit_peak_bytes = 0.0_dp

      ! Spatial extent of most diffuse Gaussian primitive of AO/RI basis for each atom
      REAL(KIND=dp), ALLOCATABLE                       :: radius_ao_per_atom(:)
      REAL(KIND=dp), ALLOCATABLE                       :: radius_ri_per_atom(:)

      ! Set TRUE once mat_phi_mu_l and mat_Z_lP have been populated in memory (by GW RI-RS
      ! or on-demand by the RT-BSE RI-RS kernel path).
      LOGICAL                                          :: grid_built = .FALSE.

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
      ! pairs img_rj, img_rk with img_dist = (|r_k − r_j|, |r_j − r_i|, |r_k − r_i|)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: d_ij, d_ik
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: img_dist, img_rj, img_rk, r_j, r_k
   END TYPE three_centre_workspace_type

! **************************************************************************************************
!> \brief Grid panels B_p = L_B,p M_B L_Bᵀ of contract_grid_block_batches kept between its calls;
!>        a kept B_p is used only while it holds every block of the current A panels.
! **************************************************************************************************
   TYPE grid_panel_cache_type
      ! kept B_p (unassociated: rebuilt in every call) and their memory, largest rank, bytes
      TYPE(dbcsr_p_type), ALLOCATABLE, DIMENSION(:)      :: panel
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: panel_bytes
      ! budget of the kept panels per rank and its use (sum of the per-panel largest ranks), bytes
      REAL(KIND=dp)                                      :: budget_bytes = 0.0_dp, &
                                                            kept_bytes = 0.0_dp
      ! budget per rank (bytes) of the panel plan for keeping all panels; zero: the free-memory rule
      REAL(KIND=dp)                                      :: planned_budget_bytes = 0.0_dp
   END TYPE grid_panel_cache_type

   ! AO values on the grid points of one atom that are active in the Cholesky selection
   TYPE atom_ao_block_type
      INTEGER, ALLOCATABLE                 :: point_indices(:)
      REAL(KIND=dp), ALLOCATABLE           :: values(:, :) ! (AO, active point)
   END TYPE atom_ao_block_type

CONTAINS

! **************************************************************************************************
!> \brief Area A = |a_i × a_j| of the two periodic lattice vectors of a 2D cell
!> \param cell the cell, two periodic directions
!> \return A (bohr²)
! **************************************************************************************************
   PURE FUNCTION periodic_area_2d(cell) RESULT(area)
      TYPE(cell_type), INTENT(IN)                        :: cell
      REAL(KIND=dp)                                      :: area

      INTEGER, DIMENSION(2)                              :: dirs

      dirs = PACK([1, 2, 3], cell%perd /= 0)
      area = NORM2(vector_product(cell%hmat(:, dirs(1)), cell%hmat(:, dirs(2))))

   END FUNCTION periodic_area_2d

! **************************************************************************************************
!> \brief Constant Fourier component of erfc(ωr)/r in the periodic directions of a slab or bulk cell.
!> \param cell simulation cell
!> \param omega range separation parameter
!> \return 2√π/(A ω) in 2D or π/(Ω ω²) in 3D
! **************************************************************************************************
   PURE FUNCTION erfc_zero_mode(cell, omega) RESULT(value)
      TYPE(cell_type), INTENT(IN)                        :: cell
      REAL(KIND=dp), INTENT(IN)                          :: omega
      REAL(KIND=dp)                                      :: value

      IF (ALL(cell%perd == 1)) THEN
         value = pi/(cell%deth*omega**2)
      ELSE
         value = 2.0_dp*SQRT(pi)/(periodic_area_2d(cell)*omega)
      END IF
   END FUNCTION erfc_zero_mode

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
      IF (ALLOCATED(ri_rs%grid_points)) DEALLOCATE (ri_rs%grid_points)
      IF (ALLOCATED(ri_rs%atomic_grids)) DEALLOCATE (ri_rs%atomic_grids)
      IF (ALLOCATED(ri_rs%grid_opt%grid_rep)) DEALLOCATE (ri_rs%grid_opt%grid_rep)
      IF (ALLOCATED(ri_rs%grid_opt%grid_centers)) DEALLOCATE (ri_rs%grid_opt%grid_centers)
      IF (ALLOCATED(ri_rs%fractional_grid_first_geometry)) THEN
         DEALLOCATE (ri_rs%fractional_grid_first_geometry)
      END IF
      IF (ALLOCATED(ri_rs%radius_ao_per_atom)) DEALLOCATE (ri_rs%radius_ao_per_atom)
      IF (ALLOCATED(ri_rs%sizes_AO)) DEALLOCATE (ri_rs%sizes_AO)
      IF (ALLOCATED(ri_rs%checksum_basis_sets)) DEALLOCATE (ri_rs%checksum_basis_sets)
      IF (ALLOCATED(ri_rs%checksum_first_geometry)) DEALLOCATE (ri_rs%checksum_first_geometry)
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
!> \brief Releases the kept grid panels; the cache is empty on return
!> \param cache the cache
! **************************************************************************************************
   SUBROUTINE grid_panel_cache_release(cache)
      TYPE(grid_panel_cache_type), INTENT(INOUT)         :: cache

      INTEGER                                            :: ipan

      IF (ALLOCATED(cache%panel)) THEN
         DO ipan = 1, SIZE(cache%panel)
            IF (ASSOCIATED(cache%panel(ipan)%matrix)) THEN
               CALL dbcsr_release(cache%panel(ipan)%matrix)
               DEALLOCATE (cache%panel(ipan)%matrix)
            END IF
         END DO
         DEALLOCATE (cache%panel)
      END IF
      IF (ALLOCATED(cache%panel_bytes)) DEALLOCATE (cache%panel_bytes)

   END SUBROUTINE grid_panel_cache_release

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
!>        use: ranks, output unit, basis sets, RI metric, the number of AOs and the checksums of the
!>        basis sets of every atom. Stops if grid and RI basis come from a first geometry with others.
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
      ri_rs%basis_set_RI_3c => basis_set_RI
      ri_rs%ri_metric = ri_metric
      ri_rs%basis_specific_rs_ao_ratio = basis_specific_rs_ao_ratio
      ri_rs%periodic_chi_and_W = .FALSE.
      IF (PRESENT(periodic_chi_and_W)) ri_rs%periodic_chi_and_W = periodic_chi_and_W
      ri_rs%n_atom = SIZE(ri_rs%particle_set)
      IF (ALLOCATED(ri_rs%sizes_AO)) DEALLOCATE (ri_rs%sizes_AO)
      IF (ALLOCATED(ri_rs%checksum_basis_sets)) DEALLOCATE (ri_rs%checksum_basis_sets)
      ALLOCATE (ri_rs%sizes_AO(ri_rs%n_atom), ri_rs%checksum_basis_sets(2, ri_rs%n_atom))
      DO iatom = 1, ri_rs%n_atom
         ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         ri_rs%sizes_AO(iatom) = basis_set_AO(ikind)%gto_basis_set%nsgf
         ri_rs%checksum_basis_sets(:, iatom) = [checksum_of_basis_set(basis_set_AO(ikind)%gto_basis_set), &
                                                checksum_of_basis_set(basis_set_RI(ikind)%gto_basis_set)]
      END DO
      IF (ri_rs%use_grid_of_first_geometry) CALL check_basis_sets_and_metric_of_first_geometry(ri_rs)

   END SUBROUTINE ri_rs_set_basis_and_parallel_environment

! **************************************************************************************************
!> \brief The grid and the AUTO_RI basis of the first geometry (of this run or of RESTART_FILE_NAME) belong
!>        to its basis sets and RI metric: stops if this geometry has others
!> \param ri_rs basis sets and RI metric of this geometry, their data for the first geometry
! **************************************************************************************************
   SUBROUTINE check_basis_sets_and_metric_of_first_geometry(ri_rs)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs

      IF (ABS(ri_rs%ri_metric%omega - ri_rs%omega_first_geometry) > &
          tolerance_first_geometry*ABS(ri_rs%ri_metric%omega)) THEN
         CPABORT("RESTART_FILE_NAME: the file was written with another RI_CUTOFF_ATTENUATION")
      END IF
      IF (ANY(ABS(ri_rs%checksum_basis_sets - ri_rs%checksum_first_geometry) > &
              tolerance_first_geometry*ABS(ri_rs%checksum_basis_sets))) THEN
         CALL cp_abort(__LOCATION__, &
                       "RESTART_FILE_NAME: the file was written with another AO or RI basis set "// &
                       "or, with AUTO_RI, another LMAX")
      END IF

   END SUBROUTINE check_basis_sets_and_metric_of_first_geometry

! **************************************************************************************************
!> \brief Σ_s s Σ_i (l_s + i) (ln α_i + c_is) with the exponents α_i and the contraction coefficients c_is of
!>        the contracted functions s = 1, 2, ... of a basis set. It differs if an exponent, a contraction
!>        coefficient, an angular momentum or the order of the functions differs.
!> \param basis_set ...
!> \return checksum
! **************************************************************************************************
   FUNCTION checksum_of_basis_set(basis_set) RESULT(checksum)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis_set
      REAL(KIND=dp)                                      :: checksum

      INTEGER                                            :: i, iset, ishell, s

      checksum = 0.0_dp
      s = 0
      DO iset = 1, basis_set%nset
         DO ishell = 1, basis_set%nshell(iset)
            s = s + 1
            DO i = 1, basis_set%npgf(iset)
               checksum = checksum + REAL(s*(basis_set%l(ishell, iset) + i), dp)* &
                          (LOG(basis_set%zet(i, iset)) + basis_set%gcc(i, ishell, iset))
            END DO
         END DO
      END DO

   END FUNCTION checksum_of_basis_set

END MODULE ri_rs_types
