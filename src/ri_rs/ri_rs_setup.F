!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Builds the shared RI-RS grid, AO collocation and fitting representation.
!> \par History
!>      09.2026 created Jan Wilhelm
!>      09.2026 moved code by Ritaj Tyagi from gw_ri_rs_non_periodic.F
!>      09.2026 added routine to compute Z_lP for automatic RI optimization
! **************************************************************************************************
MODULE ri_rs_setup
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_create,&
                                              dbcsr_distribution_get,&
                                              dbcsr_distribution_new,&
                                              dbcsr_distribution_release,&
                                              dbcsr_distribution_type,&
                                              dbcsr_get_info,&
                                              dbcsr_type,&
                                              dbcsr_type_no_symmetry
   USE cp_dbcsr_io,                     ONLY: dbcsr_binary_read,&
                                              dbcsr_binary_write
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_solve
   USE cp_fm_types,                     ONLY: cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp,&
                                              max_line_length
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE ri_rs_ao_on_grid,                ONLY: compute_ao_and_ri_support_radii,&
                                              evaluate_ao_basis_on_grid
   USE ri_rs_gamma_dbcsr_matrices,      ONLY: build_ao_values_on_grid_dbcsr,&
                                              pair_images,&
                                              print_matrix_occupation
   USE ri_rs_grid_optimization,         ONLY: &
        create_ri_rs_fit_rhs, factorize_ri_rs_fit_matrix, jacobi_scale_of_ri_rs_fit, &
        scale_rows_by_diag, scatter_Z_lP_blocks, solve_Z_lP_of_cluster, store_Z_lP_columns, &
        translation_equivalent_atom_images, z_lp_block_buffer_type
   USE ri_rs_grid_setup,                ONLY: setup_ri_rs_grid
   USE ri_rs_memory_budget,             ONLY: bytes_per_GB,&
                                              real_bytes
   USE ri_rs_three_centre_integrals,    ONLY: three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_integrals_of_atom_triple,&
                                              three_centre_integrals_of_atom_triple_images,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release
   USE ri_rs_types,                     ONLY: ri_rs_ao_radius,&
                                              ri_rs_env,&
                                              three_centre_context_type,&
                                              three_centre_workspace_type
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_setup'

   ! Margin (bohr) added to the atom radius of the grid points in the atom pre-test of a fit sphere
   REAL(KIND=dp), PARAMETER, PRIVATE :: grid_atom_margin = 1.0E-6_dp
   ! Fraction of the available memory per rank usable for the Z_lP fit
   REAL(KIND=dp), PARAMETER, PRIVATE :: z_lp_mem_safety = 0.8_dp
   ! Z_lP is fitted on all grid points if it fits in memory and global_fit_cost_factor*C_global < C_local,
   ! else on the spheres of the atoms
   REAL(KIND=dp), PARAMETER, PRIVATE :: global_fit_cost_factor = 4.0_dp
   ! Largest replicated buffer (bytes) of right-hand-side columns of the fit on all grid points
   REAL(KIND=dp), PARAMETER, PRIVATE :: global_fit_buffer_bytes = 1.28E8_dp
   ! Largest number of elements of the local ScaLAPACK slice of a rank (32-bit indices)
   REAL(KIND=dp), PARAMETER, PRIVATE :: scalapack_loc_limit = 2.0E9_dp
   ! Threshold of the terms of d_lP relative to the Jacobi scale S_l = Σ_μ ϕ_μ(r_l)² of the fit
   REAL(KIND=dp), PARAMETER         :: d_lp_row_threshold = 1.0E-16_dp

   PUBLIC :: assign_global_fit_atoms, build_phi_on_sphere, build_ri_rs_grid_and_Z_lP_gamma, &
             d_lp_row_threshold, ranks_of_largest_fit, ri_sizes_of_atoms

   ! Fitted Z_lP columns of one atom on the sphere rows grid_idx, kept for its translated images
   TYPE z_lp_fit_type
      INTEGER                                            :: atom = 0
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: grid_idx
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Z
   END TYPE z_lp_fit_type

CONTAINS

! **************************************************************************************************
!> \brief Populate the RI-RS grid, AO collocation and auxiliary fitting coefficients once.
!>        In a periodic cell, ϕ_μ(r_l) and Z_lP sum the same AO images, all within the AO radius r_AO.
!>        The basis sets, ranks, output unit, RI metric and sizes_AO are those of
!>        ri_rs_set_basis_and_parallel_environment.
!>        The settings of the build are those stored in ri_rs by the caller: eps_filter (filter
!>        threshold of ϕ_μ(r_l) and Z_lP), restart_prefix and write_Z_lP_restart (Z_lP restart file
!>        <restart_prefix>Z_lP.matrix, read if ri_rs%Z_lP_exists) and cutoff_radius_w0 (a positive value builds the grid-block
!>        centroids that a cut of grid-block pairs needs, e.g. the W0 cut of RT-BSE).
!> \param qs_env electronic-structure environment
!> \param ri_rs RI-RS settings, geometry and owned output matrices
!> \param auto_ri AUTO_RI basis: the RI functions of an atom are its optimized contractions
!> \param matrix_ao_template AO x AO matrix whose distribution the matrix ϕ_μ(r_l) follows
! **************************************************************************************************
   SUBROUTINE build_ri_rs_grid_and_Z_lP_gamma(qs_env, ri_rs, auto_ri, matrix_ao_template)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_ao_template

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_ri_rs_grid_and_Z_lP_gamma'

      CHARACTER(LEN=200)                                 :: message
      INTEGER                                            :: handle, n_RI
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: sizes_RI
      LOGICAL                                            :: periodic_images
      REAL(KIND=dp)                                      :: build_start

      CALL timeset(routineN, handle)
      IF (.NOT. ri_rs%grid_built) THEN
         build_start = m_walltime()
         CALL get_qs_env(qs_env, atomic_kind_set=ri_rs%atomic_kind_set, &
                         cell=ri_rs%cell, particle_set=ri_rs%particle_set)
         ! image sums of ϕ_μ(r_l) and Z_lP in a cell with a periodic direction
         periodic_images = ANY(ri_rs%cell%perd /= 0)
         ! AO/RI support radii determine which atoms and grid points enter each local fit.
         IF (.NOT. ALLOCATED(ri_rs%radius_ao_per_atom)) THEN
            CALL compute_ao_and_ri_support_radii(ri_rs, ri_rs%basis_set_AO, ri_rs%basis_set_RI, &
                                                 ri_rs%eps_filter, ri_rs%unit_nr)
         END IF
         ! Place atom-centered RI-RS grids at r_l = R_A + r_l^(A), then flatten them into one grid.
         CALL setup_ri_rs_grid(ri_rs)
         ! χ_PQ = Zᵀ χ_grid Z has rank ≤ n_grid: n_grid ≤ n_RI leaves RI directions unscreened.
         CALL ri_sizes_of_atoms(ri_rs, auto_ri, sizes_RI)
         n_RI = SUM(sizes_RI)
         IF (ri_rs%periodic_chi_and_W .AND. ri_rs%n_grid_points <= n_RI) THEN
            WRITE (message, '(A,I0,A,I0,A)') 'RI-RS grid has ', ri_rs%n_grid_points, &
               ' points, not more than the ', n_RI, ' RI basis functions: '// &
               'chi_PQ = Z^T chi(r,r'') Z is rank deficient. Increase RS_AO_RATIO.'
            CPABORT(TRIM(message))
         END IF
         ! Collocation matrix ϕ_μl = ϕ_μ(r_l); Γ-point: Σ_R ϕ_μ(r_l − R) over all images within r_AO.
         CALL build_ao_values_on_grid_dbcsr(ri_rs, ri_rs%basis_set_AO, &
                                            matrix_ao_template, ri_rs%para_env, ri_rs%eps_filter, &
                                            ri_rs%unit_nr, &
                                            periodic_images=periodic_images, &
                                            cutoff_radius_w0=ri_rs%cutoff_radius_w0, &
                                            periodic_pair_cutoff=(ri_rs%periodic_chi_and_W .AND. &
                                                                  ri_rs%cutoff_radius_v_w > 0.0_dp))
         CALL print_matrix_occupation(ri_rs%mat_phi_mu_l, 'ϕ_μ(r_l)', &
                                      ri_rs%para_env, ri_rs%unit_nr)
         ! Fit Z_lP using the integration domains and RI basis described in compute_Z_lP_gamma below.
         CALL compute_Z_lP_gamma(qs_env, ri_rs, auto_ri, sizes_RI, ri_rs%eps_filter, ri_rs%restart_prefix, &
                                 ri_rs%write_Z_lP_restart, &
                                 ri_rs%grid_points, ri_rs%mat_phi_mu_l, ri_rs%mat_Z_lP, &
                                 periodic_images=periodic_images)
         DEALLOCATE (sizes_RI)
         ri_rs%grid_built = .TRUE.
         IF (ri_rs%unit_nr > 0) THEN
            WRITE (ri_rs%unit_nr, '(T2,A,T58,A,F7.1,A)') &
               'Built RI-RS representation,', 'Execution time', m_walltime() - build_start, ' s'
         END IF
      END IF
      CALL timestop(handle)
   END SUBROUTINE build_ri_rs_grid_and_Z_lP_gamma

! **************************************************************************************************
!> \brief Computes the RI-RS fitting coefficients Z_lP by solving, independently for every RI
!>        atom P, a Jacobi-conditioned, Tikhonov-regularized linear system restricted to the
!>        grid points r_l inside P's integration sphere |r_l - R_P| <= cutoff_ri(P):
!>
!>        1.  D_ll'  = [ Σ_μ ϕ_μ(r_l) ϕ_μ(r_l') ]²
!>        2.  d_l    = 1 / sqrt(max(D_ll, jacobi_floor)) (Jacobi conditioning vector)
!>        3.  D'_ll' = d_l D_ll' d_l' + λ δ_ll'         (λ = TIKHONOV regularization)
!>        4.  d_lP   = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|P)
!>        5.  Σ_l' D'_ll' Z'_l'P = d_l d_lP             (solve linear system for Z'_lP)
!>        6.  Z_lP   = d_l Z'_lP                        (undo the conditioning)
!>
!>        With AUTO_RI, the optimized functions of atom P are φ_p = Σ_{P∈A} U_Pp φ_P, so step 4
!>        uses the reference functions of P and d_lp = Σ_P d_lP U_Pp (translation orbits: Z_lp = Σ_P Z_lP U_Pp).
!>
!>        See Duchemin and Blase, arXiv:1902.00066, Sec. II.3 for the least-squares construction
!>        and balancing, and solve_Z_lP_of_cluster for the common floor and regularization convention.
!>
!>        The Γ-point path uses image-summed AO values Φ_µ(r_l) = Σ_R ϕ_µ(r_l − A_µ − R) and
!>        three-center integrals, with RI atom P fixed in the reference cell. Both paths use the
!>        same integration sphere cutoff_ri(P) = r_c + r_RI(P).
!>
!>        Work is distributed over atoms in two phases (planned by classify_z_lp_atoms and
!>        lpt_assign_atoms): Phase A solves "small" atoms with single-rank LAPACK
!>        (dpotrf/dpotrs); Phase B solves "big" atoms, whose dense matrix D'_ll' would exceed one
!>        rank's memory, with ScaLAPACK (pdpotrf/pdpotrs) over rank subgroups of size G.
!>        The solved Z columns are scattered into the sparse global mat_Z_lP, whose blocks are
!>        then moved to their owner ranks (place_blocks_on_owners).
!>        If cheaper and within memory (choose_fit_on_all_grid_points), all atoms are fitted
!>        on all grid points (fit_Z_lP_on_all_grid_points).
!>        If ri_rs%Z_lP_exists, the Z_lP restart file is read instead of the solve.
!> \param qs_env ...
!> \param ri_rs RI-RS settings, geometry and fitting statistics
!> \param auto_ri AUTO_RI basis
!> \param sizes_RI number of RI functions of every atom, the optimized contractions with AUTO_RI
!> \param eps_filter filter threshold of the AO values and of Z_lP
!> \param restart_prefix prefix of the Z_lP restart file
!> \param write_Z_lP_restart write Z_lP to <restart_prefix>Z_lP.matrix after the fit
!> \param ri_rs_grid_points ...
!> \param mat_phi_mu_l ...
!> \param mat_Z_lP ...
!> \param periodic_images use Γ-point image sums and minimum-image integration spheres
! **************************************************************************************************
   SUBROUTINE compute_Z_lP_gamma(qs_env, ri_rs, auto_ri, sizes_RI, eps_filter, restart_prefix, write_Z_lP_restart, &
                                 ri_rs_grid_points, mat_phi_mu_l, mat_Z_lP, periodic_images)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, DIMENSION(:), INTENT(IN)                  :: sizes_RI
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      CHARACTER(LEN=*), INTENT(IN)                       :: restart_prefix
      LOGICAL, INTENT(IN)                                :: write_Z_lP_restart
      REAL(KIND=dp), INTENT(IN)                          :: ri_rs_grid_points(:, :)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: mat_phi_mu_l
      TYPE(dbcsr_type), INTENT(OUT)                      :: mat_Z_lP
      LOGICAL, INTENT(IN)                                :: periodic_images

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_Z_lP_gamma'
      REAL(KIND=dp), PARAMETER                           :: imbalance_factor = 1.3_dp

      INTEGER :: atom_j_mepos, atom_j_mepos_all, atom_j_stride, atom_j_stride_all, atom_P, G, &
         handle, i_blk, iatom, idx, iphase, j, max_ao_size, my_group, n_big, n_done, n_fits, &
         n_groups, n_loc_ri, n_local_grid, n_my_atoms, n_ref_ri, n_small, n_trans, natom, &
         npcol_phi, num_grid_chunks, phase_hi, rank_fit_max
      INTEGER, ALLOCATABLE, DIMENSION(:) :: ao_atoms, ao_col_start, big_list, local_grid_idx, &
         my_atoms_A, my_atoms_all, my_atoms_B, n_ao_sphere, n_local_grid_atom, n_rhs_atom, &
         ref_blk_sizes, row_offset, small_list
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: trans_images
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_dist_ri, r_blk_sizes, &
                                                            r_blk_sizes_read, ri_blk_sizes, &
                                                            ri_blk_sizes_read, row_dist_grid
      LOGICAL                                            :: do_scatter, fit_ref, global_fit, &
                                                            same_blocks, too_large, use_dist
      LOGICAL, ALLOCATABLE                               :: ao_nonzero(:, :), fit_atom(:)
      REAL(KIND=dp)                                      :: cutoff_ri, item_start_time, &
                                                            mem_avail_GB, r_c, t1, t_fit_max, &
                                                            t_fit_mean, t_fit_rank
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cutoff_ri_per_atom
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: d_lp_local, phi_local
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env_sub
      TYPE(dbcsr_distribution_type)                      :: dist_phi, dist_Z
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_sub
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(three_centre_context_type)                    :: ctx_3c
      TYPE(z_lp_block_buffer_type)                       :: z_lp_buf
      TYPE(z_lp_fit_type), ALLOCATABLE, DIMENSION(:)     :: fits

      CALL timeset(routineN, handle)

      t1 = m_walltime()

      CALL get_qs_env(qs_env, para_env=para_env, particle_set=particle_set, cell=cell)

      NULLIFY (para_env_sub, blacs_env_sub)

      natom = ri_rs%n_atom
      ri_rs%fit_max_grid = 0
      ri_rs%fit_peak_bytes = 0.0_dp

      ! =========================================================================
      ! 1. SETUP DBCSR TOPOLOGY & EXACT OFFSETS
      !    mat_Z_lP inherits the grid row blocking (and row distribution) of
      !    mat_phi_mu_l; its columns are one block per RI atom.
      ! =========================================================================
      CALL dbcsr_get_info(mat_phi_mu_l, row_blk_size=r_blk_sizes, distribution=dist_phi)
      CALL dbcsr_distribution_get(dist_phi, row_dist=row_dist_grid, npcols=npcol_phi)

      num_grid_chunks = SIZE(r_blk_sizes)

      ALLOCATE (row_offset(num_grid_chunks))
      row_offset(1) = 0
      DO i_blk = 2, num_grid_chunks
         row_offset(i_blk) = row_offset(i_blk - 1) + r_blk_sizes(i_blk - 1)
      END DO

      ALLOCATE (ri_blk_sizes(natom), col_dist_ri(natom))
      DO iatom = 1, natom
         ri_blk_sizes(iatom) = sizes_RI(iatom)
         col_dist_ri(iatom) = MOD(iatom - 1, npcol_phi)
      END DO
      ! (μν|P) and d_lP use the reference RI functions; AUTO_RI contracts them to ri_blk_sizes.
      ALLOCATE (ref_blk_sizes(natom))
      ref_blk_sizes(:) = ri_blk_sizes
      IF (auto_ri%enabled) ref_blk_sizes(:) = auto_ri%sizes_ref_RI

      CALL dbcsr_distribution_new(dist_Z, template=dist_phi, &
                                  row_dist=row_dist_grid, col_dist=col_dist_ri)

      ! Z_lP of a restart file
      IF (ri_rs%Z_lP_exists) THEN
         CALL dbcsr_binary_read(filepath=TRIM(restart_prefix)//"Z_lP.matrix", &
                                distribution=dist_Z, &
                                matrix_new=mat_Z_lP)
         ! the file must have the grid blocks (rows) and the RI atom blocks (columns) of this run
         CALL dbcsr_get_info(mat_Z_lP, row_blk_size=r_blk_sizes_read, col_blk_size=ri_blk_sizes_read)
         same_blocks = SIZE(r_blk_sizes_read) == SIZE(r_blk_sizes) .AND. &
                       SIZE(ri_blk_sizes_read) == SIZE(ri_blk_sizes)
         IF (same_blocks) same_blocks = ALL(r_blk_sizes_read == r_blk_sizes) .AND. &
                                        ALL(ri_blk_sizes_read == ri_blk_sizes)
         IF (.NOT. same_blocks) THEN
            CALL cp_abort(__LOCATION__, "The restart file "//TRIM(restart_prefix)// &
                          "Z_lP.matrix does not belong to this calculation (basis, grid or "// &
                          "geometry changed); delete it")
         END IF
         IF (ri_rs%unit_nr > 0) THEN
            WRITE (ri_rs%unit_nr, '(T2,A,T57,A,F7.1,A)') &
               'Read Z_lP from file ', ' Execution time', m_walltime() - t1, ' s'
            ! The grid rows use Morton order (spatial_atom_order). A Z_lP.matrix
            ! written with another grid ordering would be silently read into
            ! the current row order. Delete stale Z_lP.matrix files and recompute if in doubt.
            WRITE (ri_rs%unit_nr, '(T2,A)') &
               '*** NOTE: Z_lP restart must match the current (spatial) grid row ordering ***'
            WRITE (ri_rs%unit_nr, '(A)') ' '
         END IF
      ELSE

         IF (ri_rs%unit_nr > 0) THEN
            WRITE (ri_rs%unit_nr, '(A)') ' '
            WRITE (ri_rs%unit_nr, '(T2,A)') 'Started computing Z_lP'
            CALL m_flush(ri_rs%unit_nr)
         END IF
         CALL dbcsr_create(mat_Z_lP, name="mat_Z_lP", dist=dist_Z, &
                           matrix_type=dbcsr_type_no_symmetry, &
                           row_blk_size=r_blk_sizes, col_blk_size=ri_blk_sizes)

         ! Largest per-atom AO block, needed to size the 3c-integral work buffers.
         max_ao_size = 0
         DO j = 1, ri_rs%n_atom
            max_ao_size = MAX(max_ao_size, ri_rs%sizes_AO(j))
         END DO

         ! Per-atom RI-RS integration sphere cutoff_ri(P) = r_c + r_RI(P), with r_c the range of
         ! the RI metric and r_RI(P) the radius of the most diffuse RI Gaussian on P.
         ALLOCATE (cutoff_ri_per_atom(natom))

         r_c = ri_rs%ri_metric%cutoff_radius
         DO iatom = 1, natom
            cutoff_ri_per_atom(iatom) = r_c + ri_rs%radius_ri_per_atom(iatom)
         END DO

         CALL print_sphere_cutoff_table(ri_rs, cutoff_ri_per_atom)

         ! =========================================================================
         ! 2. TRANSLATION ORBITS
         !    The grid of a translated atom B(A,t) is the grid of A shifted by t (see
         !    find_translation_equivalent_atoms), so the fit of an image is the fit of its representative
         !    rep = min_t B(rep,t) with the grid rows mapped (copy_Z_lP_to_images):
         !       Z_{l',B(rep,t)} = Z_{l,rep},  l' = l - first_row(C) + first_row(B(C,t)),
         !    with C the atom of grid row l. AUTO_RI: Z_{l',p}(B) = Σ_P Z^ref_{l,P}(rep) U^B_Pp.
         ! =========================================================================
         IF (periodic_images) THEN
            CALL translation_equivalent_atom_images(ri_rs, trans_images)
         ELSE
            ALLOCATE (trans_images(natom, 1))
            trans_images(:, 1) = [(iatom, iatom=1, natom)]
         END IF
         n_trans = SIZE(trans_images, 2)
         fit_ref = auto_ri%enabled .AND. n_trans > 1
         ALLOCATE (fit_atom(natom))
         DO iatom = 1, natom
            fit_atom(iatom) = MINVAL(trans_images(iatom, :)) == iatom
         END DO

         ! Right-hand sides of every fitted atom (0: not fitted): the reference functions with
         ! fit_ref, else the RI functions of the atom
         ALLOCATE (n_rhs_atom(natom))
         n_rhs_atom(:) = 0
         DO iatom = 1, natom
            IF (.NOT. fit_atom(iatom) .OR. ref_blk_sizes(iatom) == 0) CYCLE
            IF (fit_ref) THEN
               n_rhs_atom(iatom) = ref_blk_sizes(iatom)
            ELSE
               n_rhs_atom(iatom) = ri_blk_sizes(iatom)
            END IF
         END DO

         ! =========================================================================
         ! 3. PER-ATOM SOLVER CLASSIFICATION
         !    Split the fitted atoms into "small" (single-rank LAPACK, Phase A) and "big"
         !    (distributed ScaLAPACK over subgroups of G ranks, Phase B) by comparing
         !    each atom's estimated solve peak memory against the measured budget.
         !    With translation orbits, fewer atoms than ranks are all solved in Phase B.
         ! =========================================================================
         CALL classify_z_lp_atoms(ri_rs, ri_rs_grid_points, cutoff_ri_per_atom, n_rhs_atom, &
                                  fit_atom, n_trans > 1, n_local_grid_atom, small_list, n_small, &
                                  big_list, n_big, G, periodic_images, n_ao_in_sphere=n_ao_sphere, &
                                  mem_avail_GB=mem_avail_GB, too_large=too_large)

         ! Fit domain: the spheres of the atoms or all grid points
         CALL assign_global_fit_atoms(para_env, n_rhs_atom, n_local_grid_atom, my_atoms_all, &
                                      atom_j_mepos_all, atom_j_stride_all)
         CALL choose_fit_on_all_grid_points(ri_rs, n_local_grid_atom, n_ao_sphere, n_rhs_atom, &
                                            my_atoms_all, n_trans > 1, mem_avail_GB, global_fit)
         ri_rs%fit_on_all_grid_points = global_fit
         DEALLOCATE (n_ao_sphere)

         IF (global_fit) THEN
            n_my_atoms = SIZE(my_atoms_all)
         ELSE
            CALL print_fit_memory_estimate(ri_rs, mem_avail_GB)
            IF (too_large) CALL abort_z_lp_atom_too_large()

            ! LPT assignment of the atoms by solve cost n_local_grid³ to ranks (Phase A) and
            ! subgroups (Phase B)
            CALL lpt_assign_atoms(small_list, n_small, n_local_grid_atom, para_env%num_pe, &
                                  para_env%mepos, my_atoms_A)
            IF (n_big > 0) THEN
               n_groups = para_env%num_pe/G
               my_group = MIN(para_env%mepos/G, n_groups - 1)
               CALL lpt_assign_atoms(big_list, n_big, n_local_grid_atom, n_groups, my_group, &
                                     my_atoms_B)
            ELSE
               ALLOCATE (my_atoms_B(0))
            END IF

            ! Atoms of this rank in both phases, for the progress output
            n_my_atoms = SIZE(my_atoms_A) + SIZE(my_atoms_B)
         END IF
         n_done = 0
         t_fit_rank = 0.0_dp
         ! Fits kept by this rank for the translated images
         ALLOCATE (fits(n_my_atoms))
         n_fits = 0

         ! Shared context for the three-center integrals (μν|P) of the RHS build
         CALL three_centre_context_create(ctx_3c, ri_rs%ri_metric, ri_rs%basis_set_AO, &
                                          ri_rs%basis_set_AO, ri_rs%basis_set_RI, &
                                          ri_rs%atomic_kind_set, ri_rs%cell, &
                                          ri_rs%n_atom, ri_rs%para_env, ri_rs%particle_set)

         ! =========================================================================
         ! 4. TWO-PHASE LOOP OVER ATOMS
         !    Phase A processes the "small" atoms with the single-rank BLAS path
         !    Phase B processes the "big" atoms with the distributed ScaLAPACK path
         !    over rank subgroups of size G. phi_local for each atom's cutoff sphere
         !    is built on the fly to avoid replicating a global grid x AO matrix.
         ! =========================================================================
         IF (global_fit) THEN
            CALL fit_Z_lP_on_all_grid_points(ri_rs, auto_ri, eps_filter, ri_rs_grid_points, &
                                             periodic_images, ctx_3c, max_ao_size, fit_ref, &
                                             n_trans > 1, n_rhs_atom, ri_blk_sizes, ref_blk_sizes, &
                                             my_atoms_all, atom_j_mepos_all, atom_j_stride_all, &
                                             r_blk_sizes, row_offset, z_lp_buf, fits, n_fits)
         ELSE
            DO iphase = 1, 2
               IF (iphase == 1) THEN
                  use_dist = .FALSE.
                  atom_j_mepos = 0
                  atom_j_stride = 1
                  phase_hi = SIZE(my_atoms_A)
               ELSE
                  IF (n_big == 0) CYCLE
                  use_dist = .TRUE.
                  n_groups = para_env%num_pe/G
                  my_group = MIN(para_env%mepos/G, n_groups - 1)
                  ALLOCATE (para_env_sub)
                  CALL para_env_sub%from_split(para_env, my_group)
                  CALL cp_blacs_env_create(blacs_env=blacs_env_sub, para_env=para_env_sub)
                  atom_j_mepos = para_env_sub%mepos
                  atom_j_stride = para_env_sub%num_pe
                  ! All ranks of a subgroup share my_group, hence the identical my_atoms_B list
                  ! (the per-atom ScaLAPACK solve is collective over the subgroup).
                  phase_hi = SIZE(my_atoms_B)
               END IF

               DO idx = 1, phase_hi
                  item_start_time = m_walltime()
                  IF (iphase == 1) THEN
                     atom_P = my_atoms_A(idx)
                  ELSE
                     atom_P = my_atoms_B(idx)
                  END IF

                  n_loc_ri = ri_blk_sizes(atom_P)
                  n_ref_ri = ref_blk_sizes(atom_P)
                  ! fit_ref: the images of atom_P can have optimized functions where atom_P has none
                  IF (n_loc_ri == 0 .AND. .NOT. fit_ref) CYCLE
                  IF (n_ref_ri == 0) CYCLE
                  cutoff_ri = cutoff_ri_per_atom(atom_P)

                  ! ---------------------------------------------------------------------
                  ! A. Sphere-local AO matrix ϕ_μ(r_l): select the grid points with
                  !    |r_l - R_P| <= cutoff_ri(P), using minimum-image distances for the Γ-point.
                  !    The molecular path drops rows below EPS_FILTER; the Γ-point path keeps all sphere rows.
                  ! ---------------------------------------------------------------------
                  CALL build_phi_on_sphere(ri_rs, eps_filter, &
                                           ri_rs_grid_points, atom_P, cutoff_ri, &
                                           local_grid_idx, n_local_grid, phi_local, &
                                           ao_atoms, ao_col_start, periodic_images=periodic_images, ao_nonzero=ao_nonzero)

                  ! ---------------------------------------------------------------------
                  ! B. Right-hand side  d_lP = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|P); AUTO_RI without
                  !    translation orbits: d_lp = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|p), (μν|p) = Σ_P (μν|P) U_Pp.
                  ! ---------------------------------------------------------------------
                  ALLOCATE (d_lp_local(n_local_grid, n_rhs_atom(atom_P)))
                  d_lp_local = 0.0_dp

                  CALL compute_d_lp_of_atom(auto_ri, fit_ref, ctx_3c, phi_local, ao_atoms, ao_col_start, &
                                            ao_nonzero, d_lp_local, n_local_grid, n_ref_ri, n_loc_ri, &
                                            atom_P, max_ao_size, atom_j_mepos, atom_j_stride, &
                                            periodic_images)

                  DEALLOCATE (ao_atoms, ao_col_start, ao_nonzero)

                  ! Reduce per-subgroup-rank partials into the replicated d_lp_local.
                  ! Skipped for BLAS path: each rank has the full sum locally.
                  IF (use_dist) THEN
                     CALL para_env_sub%sum(d_lp_local)
                  END IF

                  ! ---------------------------------------------------------------------
                  ! C. Solve the Jacobi-scaled, regularized fit with LAPACK or ScaLAPACK.
                  ! ---------------------------------------------------------------------
                  IF (use_dist) THEN
                     CALL solve_Z_lP_of_cluster(phi_local, d_lp_local, ri_rs%tikhonov, &
                                                para_env_sub, blacs_env_sub)
                  ELSE
                     CALL solve_Z_lP_of_cluster(phi_local, d_lp_local, ri_rs%tikhonov)
                  END IF

                  ! ---------------------------------------------------------------------
                  ! D. Scatter the solved Z columns back into the global sparse mat_Z_lP.
                  ! ---------------------------------------------------------------------
                  do_scatter = .TRUE.
                  IF (use_dist) do_scatter = (para_env_sub%mepos == 0)
                  IF (do_scatter) THEN
                     CALL store_fit_of_atom(auto_ri, atom_P, fit_ref, n_trans > 1, d_lp_local, &
                                            local_grid_idx, n_local_grid, n_loc_ri, r_blk_sizes, &
                                            row_offset, eps_filter, z_lp_buf, fits, n_fits)
                  END IF

                  IF (ALLOCATED(d_lp_local)) DEALLOCATE (d_lp_local)
                  IF (ALLOCATED(local_grid_idx)) DEALLOCATE (local_grid_idx)
                  DEALLOCATE (phi_local)

                  ! Report each atom completed by the printing rank. No inter-rank communication is
                  ! needed; the final message below is printed only after the global synchronization.
                  n_done = n_done + 1
                  t_fit_rank = t_fit_rank + (m_walltime() - item_start_time)
                  CALL print_Z_lP_progress(ri_rs, n_done, n_my_atoms, &
                                           m_walltime() - item_start_time)
               END DO   ! idx: atoms of this phase owned by this rank / subgroup

               ! Tear down the Phase-B subgroup (all ranks created it collectively).
               IF (iphase == 2) THEN
                  CALL cp_blacs_env_release(blacs_env_sub)
                  CALL para_env_sub%free()
                  DEALLOCATE (para_env_sub)
               END IF
            END DO   ! iphase
         END IF

         DEALLOCATE (cutoff_ri_per_atom)
         DEALLOCATE (small_list, big_list, n_rhs_atom, my_atoms_all)

         CALL three_centre_context_release(ctx_3c)

         IF (n_trans > 1) THEN
            CALL copy_Z_lP_to_images(ri_rs, auto_ri, eps_filter, z_lp_buf, fits, n_fits, trans_images, &
                                     ref_blk_sizes, ri_blk_sizes, r_blk_sizes, row_offset)
         END IF
         DEALLOCATE (fits, fit_atom, trans_images)

         CALL scatter_Z_lP_blocks(z_lp_buf, mat_Z_lP, r_blk_sizes, ri_blk_sizes)
         CALL para_env%sync()

         CALL print_Z_lP_progress(ri_rs, natom, natom, m_walltime() - t1, &
                                  all_mpi_ranks=.TRUE.)

         t_fit_max = t_fit_rank
         t_fit_mean = t_fit_rank
         CALL para_env%max(t_fit_max)
         CALL para_env%sum(t_fit_mean)
         t_fit_mean = t_fit_mean/REAL(para_env%num_pe, dp)
         rank_fit_max = para_env%num_pe
         IF (t_fit_rank >= t_fit_max) rank_fit_max = para_env%mepos
         CALL para_env%min(rank_fit_max)
         ! printed only for a clear imbalance (slowest rank > imbalance_factor × mean)
         IF (ri_rs%unit_nr > 0 .AND. t_fit_mean > 0.0_dp .AND. t_fit_max > imbalance_factor*t_fit_mean) THEN
            WRITE (ri_rs%unit_nr, '(T2,A,I0,A,F0.1,A,/)') 'Z_lP fit: slowest MPI rank ', rank_fit_max, &
               ' took ', t_fit_max/t_fit_mean, ' times the mean rank time'
         END IF

         IF (write_Z_lP_restart) THEN
            CALL dbcsr_binary_write(matrix=mat_Z_lP, filepath=TRIM(restart_prefix)//"Z_lP.matrix")
         END IF

      END IF

      DEALLOCATE (row_offset, ri_blk_sizes, ref_blk_sizes, col_dist_ri)
      CALL dbcsr_distribution_release(dist_Z)

      CALL timestop(handle)

   END SUBROUTINE compute_Z_lP_gamma

! **************************************************************************************************
!> \brief Stores the fit Z_lP of atom P on the rows grid_idx in the block buffer of mat_Z_lP
!>        (fit_ref: Z_lp = Σ_P Z^ref_lP U_Pp) and, with keep_fit, keeps it for the translated images.
!> \param auto_ri AUTO_RI basis
!> \param atom_P RI atom
!> \param fit_ref Z holds the fit of the reference functions of atom_P
!> \param keep_fit keep the fit for the translated images
!> \param Z fitted coefficients on the rows grid_idx; moved to fits with keep_fit
!> \param grid_idx ascending grid rows of Z; moved to fits with keep_fit
!> \param n_rows number of rows of Z
!> \param n_loc_ri number of RI functions of atom_P in mat_Z_lP
!> \param r_blk_sizes grid row blocks of mat_Z_lP
!> \param row_offset first row - 1 of every grid row block
!> \param eps_filter filter threshold of Z_lP
!> \param z_lp_buf block buffer of mat_Z_lP
!> \param fits fits kept for the translated images
!> \param n_fits number of kept fits
! **************************************************************************************************
   SUBROUTINE store_fit_of_atom(auto_ri, atom_P, fit_ref, keep_fit, Z, grid_idx, n_rows, n_loc_ri, &
                                r_blk_sizes, row_offset, eps_filter, z_lp_buf, fits, n_fits)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, INTENT(IN)                                :: atom_P
      LOGICAL, INTENT(IN)                                :: fit_ref, keep_fit
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: Z
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(INOUT)  :: grid_idx
      INTEGER, INTENT(IN)                                :: n_rows, n_loc_ri
      INTEGER, DIMENSION(:), INTENT(IN)                  :: r_blk_sizes, row_offset
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      TYPE(z_lp_block_buffer_type), INTENT(INOUT)        :: z_lp_buf
      TYPE(z_lp_fit_type), DIMENSION(:), INTENT(INOUT)   :: fits
      INTEGER, INTENT(INOUT)                             :: n_fits

      IF (fit_ref) THEN
         ! Z_lp = Σ_P Z^ref_lP U_Pp of atom_P; the kept fit is Z^ref
         IF (n_loc_ri > 0) THEN
            CALL store_contracted_Z_lP_columns(auto_ri, atom_P, Z, grid_idx, n_rows, n_loc_ri, &
                                               r_blk_sizes, row_offset, eps_filter, z_lp_buf)
         END IF
      ELSE
         CALL store_Z_lP_columns(z_lp_buf, Z, grid_idx, n_rows, n_loc_ri, atom_P, r_blk_sizes, &
                                 row_offset, eps_filter)
      END IF
      IF (keep_fit) THEN
         n_fits = n_fits + 1
         fits(n_fits)%atom = atom_P
         CALL MOVE_ALLOC(grid_idx, fits(n_fits)%grid_idx)
         CALL MOVE_ALLOC(Z, fits(n_fits)%Z)
      END IF

   END SUBROUTINE store_fit_of_atom

! **************************************************************************************************
!> \brief Stores the AUTO_RI columns Z_lp = Σ_P Z^ref_lP U_Pp of an atom in the block buffer of
!>        mat_Z_lP.
!> \param auto_ri AUTO_RI basis
!> \param atom the atom, whose contraction U_Pp is used
!> \param Z_ref Z^ref_lP of the reference functions on the rows grid_idx
!> \param grid_idx ascending grid rows of Z_ref
!> \param n_rows number of rows of Z_ref
!> \param n_opt number of AUTO_RI functions p of the atom
!> \param r_blk_sizes grid row blocks of mat_Z_lP
!> \param row_offset first row - 1 of every grid row block
!> \param eps_filter filter threshold of Z_lP
!> \param z_lp_buf block buffer of mat_Z_lP
! **************************************************************************************************
   SUBROUTINE store_contracted_Z_lP_columns(auto_ri, atom, Z_ref, grid_idx, n_rows, n_opt, &
                                            r_blk_sizes, row_offset, eps_filter, z_lp_buf)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, INTENT(IN)                                :: atom
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: Z_ref
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_idx
      INTEGER, INTENT(IN)                                :: n_rows, n_opt
      INTEGER, DIMENSION(:), INTENT(IN)                  :: r_blk_sizes, row_offset
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      TYPE(z_lp_block_buffer_type), INTENT(INOUT)        :: z_lp_buf

      INTEGER                                            :: n_ref
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: U_Pp, Z_opt

      n_ref = SIZE(Z_ref, 2)
      CALL auto_ri_contraction_of_atom(auto_ri, atom, U_Pp)
      CPASSERT(SIZE(U_Pp, 1) == n_ref .AND. SIZE(U_Pp, 2) == n_opt)
      ALLOCATE (Z_opt(n_rows, n_opt))
      CALL dgemm('N', 'N', n_rows, n_opt, n_ref, 1.0_dp, Z_ref, n_rows, U_Pp, n_ref, &
                 0.0_dp, Z_opt, n_rows)
      CALL store_Z_lP_columns(z_lp_buf, Z_opt, grid_idx, n_rows, n_opt, atom, r_blk_sizes, &
                              row_offset, eps_filter)
      DEALLOCATE (U_Pp, Z_opt)

   END SUBROUTINE store_contracted_Z_lP_columns

! **************************************************************************************************
!> \brief d_lP of atom P (compute_d_lp); AUTO_RI without translation orbits: d_lp with
!>        (μν|p) = Σ_P (μν|P) U_Pp.
!> \param auto_ri AUTO_RI basis
!> \param fit_ref fit the reference functions of AUTO_RI (translation orbits)
!> \param ctx_3c three-center integral context
!> \param phi AO values on the grid rows of the fit
!> \param ao_atoms global indices of the active AO atoms
!> \param ao_col_start first column of every active AO atom in phi
!> \param ao_nonzero nonzero AO support on the grid rows
!> \param d_lp right-hand side (n_rows × n_rhs), zeroed by the caller
!> \param n_rows number of grid rows of the fit
!> \param n_ref_ri number of reference RI functions of atom P
!> \param n_loc_ri number of RI functions of atom P in mat_Z_lP
!> \param atom_P RI atom
!> \param max_ao_size largest number of AOs of an atom
!> \param atom_j_mepos rank of this rank in its group
!> \param atom_j_stride number of ranks of the group
!> \param periodic_images Γ-point image sums
! **************************************************************************************************
   SUBROUTINE compute_d_lp_of_atom(auto_ri, fit_ref, ctx_3c, phi, ao_atoms, ao_col_start, ao_nonzero, &
                                   d_lp, n_rows, n_ref_ri, n_loc_ri, atom_P, max_ao_size, atom_j_mepos, &
                                   atom_j_stride, periodic_images)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      LOGICAL, INTENT(IN)                                :: fit_ref
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx_3c
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      INTEGER, DIMENSION(:), INTENT(IN)                  :: ao_atoms, ao_col_start
      LOGICAL, DIMENSION(:, :), INTENT(IN)               :: ao_nonzero
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: d_lp
      INTEGER, INTENT(IN)                                :: n_rows, n_ref_ri, n_loc_ri, atom_P, &
                                                            max_ao_size, atom_j_mepos, &
                                                            atom_j_stride
      LOGICAL, INTENT(IN)                                :: periodic_images

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: U_Pp

      IF (auto_ri%enabled .AND. .NOT. fit_ref) THEN
         CPASSERT(SIZE(d_lp, 2) == n_loc_ri)
         CALL auto_ri_contraction_of_atom(auto_ri, atom_P, U_Pp)
         CALL compute_d_lp(ctx_3c, phi, ao_atoms, ao_col_start, ao_nonzero, d_lp, n_rows, n_ref_ri, &
                           n_loc_ri, atom_P, max_ao_size, atom_j_mepos, atom_j_stride, &
                           periodic_images, contraction=U_Pp)
         DEALLOCATE (U_Pp)
      ELSE
         CPASSERT(SIZE(d_lp, 2) == n_ref_ri)
         CALL compute_d_lp(ctx_3c, phi, ao_atoms, ao_col_start, ao_nonzero, d_lp, n_rows, n_ref_ri, &
                           n_ref_ri, atom_P, max_ao_size, atom_j_mepos, atom_j_stride, periodic_images)
      END IF

   END SUBROUTINE compute_d_lp_of_atom

! **************************************************************************************************
!> \brief Atoms of this rank in the fit on all grid points: LPT assignment of the fitted atoms to
!>        min(n_fit, num_pe) rank groups, whose ranks split the AO pairs of d_lP.
!> \param para_env all ranks
!> \param n_rhs_atom right-hand sides of every atom (0: not fitted)
!> \param n_local_grid_atom sphere size of every atom, the cost weight of the LPT assignment
!> \param my_atoms atoms of the group of this rank
!> \param atom_j_mepos rank of this rank in its group
!> \param atom_j_stride number of ranks of the group
!> \param min_ranks_per_group smallest number of ranks of a group (default 1)
! **************************************************************************************************
   SUBROUTINE assign_global_fit_atoms(para_env, n_rhs_atom, n_local_grid_atom, my_atoms, &
                                      atom_j_mepos, atom_j_stride, min_ranks_per_group)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_rhs_atom, n_local_grid_atom
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: my_atoms
      INTEGER, INTENT(OUT)                               :: atom_j_mepos, atom_j_stride
      INTEGER, INTENT(IN), OPTIONAL                      :: min_ranks_per_group

      INTEGER                                            :: first_rank, iatom, my_group, n_fit, &
                                                            n_groups
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: fit_list

      n_fit = COUNT(n_rhs_atom > 0)
      ALLOCATE (fit_list(n_fit))
      n_fit = 0
      DO iatom = 1, SIZE(n_rhs_atom)
         IF (n_rhs_atom(iatom) == 0) CYCLE
         n_fit = n_fit + 1
         fit_list(n_fit) = iatom
      END DO
      n_groups = para_env%num_pe
      IF (PRESENT(min_ranks_per_group)) n_groups = para_env%num_pe/min_ranks_per_group
      n_groups = MAX(1, MIN(n_fit, n_groups))
      ! largest g with floor(g num_pe/n_groups) ≤ mepos
      my_group = ((para_env%mepos + 1)*n_groups - 1)/para_env%num_pe
      first_rank = (my_group*para_env%num_pe)/n_groups
      atom_j_mepos = para_env%mepos - first_rank
      atom_j_stride = ((my_group + 1)*para_env%num_pe)/n_groups - first_rank
      CALL lpt_assign_atoms(fit_list, n_fit, n_local_grid_atom, n_groups, my_group, my_atoms)
      DEALLOCATE (fit_list)

   END SUBROUTINE assign_global_fit_atoms

! **************************************************************************************************
!> \brief Chooses the fit domain of Z_lP: all grid points if it fits in memory and
!>        global_fit_cost_factor C_global < C_local, else the spheres of the atoms,
!>        C_local = Σ_a [n_S³/3 + n_S² n_AO,S + 2 n_S² n_rhs(a)],
!>        C_global = n_g³/3 + n_g² n_AO + 2 n_g² Σ_a n_rhs(a).
!> \param ri_rs grid, AO sizes, ranks and output unit
!> \param n_local_grid_atom n_S of every fitted atom
!> \param n_ao_sphere n_AO,S of every fitted atom
!> \param n_rhs_atom n_rhs of every atom (0: not fitted), the columns of d_lP
!> \param my_atoms atoms of this rank in the fit on all grid points (assign_global_fit_atoms)
!> \param keep_fits the fits are kept for translated images
!> \param mem_avail_GB available memory per rank (≤ 0: unknown)
!> \param global_fit .TRUE.: fit on all grid points
! **************************************************************************************************
   SUBROUTINE choose_fit_on_all_grid_points(ri_rs, n_local_grid_atom, n_ao_sphere, n_rhs_atom, &
                                            my_atoms, keep_fits, mem_avail_GB, global_fit)
!$    USE OMP_LIB, ONLY: omp_get_max_threads
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_local_grid_atom, n_ao_sphere, &
                                                            n_rhs_atom, my_atoms
      LOGICAL, INTENT(IN)                                :: keep_fits
      REAL(KIND=dp), INTENT(IN)                          :: mem_avail_GB
      LOGICAL, INTENT(OUT)                               :: global_fit

      CHARACTER(LEN=10)                                  :: domain
      INTEGER                                            :: iatom, my_cols, n_ao_atoms, nthreads
      LOGICAL                                            :: fits_index_range, fits_memory, &
                                                            global_is_cheaper
      REAL(KIND=dp)                                      :: c_global, c_local, mem_bytes, n_ao, ng, &
                                                            ns, num_pe

      ! Operation counts of the fits on the spheres (C_local) and on all grid points (C_global)
      c_local = 0.0_dp
      DO iatom = 1, ri_rs%n_atom
         IF (n_rhs_atom(iatom) == 0) CYCLE
         ns = REAL(n_local_grid_atom(iatom), dp)
         c_local = c_local + ns**3/3.0_dp + ns**2*REAL(n_ao_sphere(iatom), dp) + &
                   2.0_dp*ns**2*REAL(n_rhs_atom(iatom), dp)
      END DO
      ng = REAL(ri_rs%n_grid_points, dp)
      n_ao = REAL(SUM(ri_rs%sizes_AO), dp)
      c_global = ng**3/3.0_dp + ng**2*n_ao + 2.0_dp*ng**2*REAL(SUM(n_rhs_atom), dp)

      ! Memory per rank of the fit on all grid points: replicated ϕ_μ(r_l) and row tables, shares of
      ! D'_ll' and of the right-hand sides, d_lP columns of this rank, thread partials, column buffer
      nthreads = 1
!$    nthreads = omp_get_max_threads()
      num_pe = REAL(ri_rs%para_env%num_pe, dp)
      n_ao_atoms = COUNT(ri_rs%sizes_AO > 0)
      my_cols = 0
      DO iatom = 1, SIZE(my_atoms)
         my_cols = my_cols + n_rhs_atom(my_atoms(iatom))
      END DO
      CALL ri_rs%para_env%max(my_cols)
      mem_bytes = real_bytes*ng*n_ao + 16.0_dp*ng*REAL(n_ao_atoms, dp) + real_bytes*ng*ng/num_pe + &
                  real_bytes*ng*REAL(SUM(n_rhs_atom), dp)/num_pe + &
                  real_bytes*ng*REAL(my_cols, dp)*MERGE(2.0_dp, 1.0_dp, keep_fits) + &
                  real_bytes*ng*REAL(MAXVAL(n_rhs_atom), dp)*REAL(1 + nthreads, dp) + &
                  global_fit_buffer_bytes
      fits_memory = mem_avail_GB <= 0.0_dp .OR. mem_bytes <= z_lp_mem_safety*mem_avail_GB*bytes_per_GB
      ! 32-bit indices: local slices of D'_ll' and of the right-hand sides, row tables
      fits_index_range = ng*ng/num_pe < scalapack_loc_limit .AND. &
                         ng*REAL(SUM(n_rhs_atom), dp)/num_pe < scalapack_loc_limit .AND. &
                         ng*REAL(n_ao_atoms, dp) < scalapack_loc_limit
      global_is_cheaper = global_fit_cost_factor*c_global < c_local

      global_fit = global_is_cheaper .AND. fits_memory .AND. fits_index_range
      ! later geometries of an MD or optimisation keep the fit domain, for a smooth energy
      IF (ri_rs%fit_domain_of_first_geometry) THEN
         global_fit = ri_rs%fit_on_all_grid_points
         IF (global_fit .AND. .NOT. fits_index_range) THEN
            CALL cp_abort(__LOCATION__, "RI-RS: the fit of Z_lP on all grid points, chosen at the "// &
                          "first geometry of the run, needs more MPI ranks.")
         END IF
         IF (global_fit .AND. .NOT. fits_memory) THEN
            CALL cp_warn(__LOCATION__, "RI-RS: the fit of Z_lP on all grid points, chosen at the "// &
                         "first geometry of the run, may need more memory than available.")
         END IF
      END IF

      IF (ri_rs%unit_nr > 0) THEN
         domain = MERGE("ALL POINTS", "SPHERES   ", global_fit)
         WRITE (ri_rs%unit_nr, '(T2,A,ES9.2,A,T71,A10)') &
            'Z_lP fit domain (operation count all points/spheres ', c_global/MAX(c_local, 1.0_dp), ')', &
            ADJUSTR(domain)
         IF (global_is_cheaper .AND. .NOT. (global_fit .OR. ri_rs%fit_domain_of_first_geometry)) THEN
            WRITE (ri_rs%unit_nr, '(T2,A)') &
               'Z_lP fit on all grid points: not enough memory per MPI rank, fit on the spheres'
         END IF
      END IF

   END SUBROUTINE choose_fit_on_all_grid_points

! **************************************************************************************************
!> \brief Fit of Z_lP of all RI atoms on all grid points with one ScaLAPACK
!>        factorization, D'_ll' = d_l [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]² d_l' + λ δ_ll',
!>        Σ_l' D'_ll' Z'_l'P = d_l d_lP,   Z_lP = d_l Z'_lP.
!> \param ri_rs RI-RS grid, basis sets, ranks and output unit
!> \param auto_ri AUTO_RI basis
!> \param eps_filter filter threshold of the AO values (molecular row filter) and of Z_lP
!> \param ri_rs_grid_points grid points r_l
!> \param periodic_images Γ-point image sums
!> \param ctx_3c three-center integral context
!> \param max_ao_size largest number of AOs of an atom
!> \param fit_ref fit the reference functions of AUTO_RI (translation orbits)
!> \param keep_fits keep the fits for the translated images
!> \param n_rhs_atom right-hand sides of every atom (0: not fitted)
!> \param ri_blk_sizes RI functions of every atom in mat_Z_lP
!> \param ref_blk_sizes reference RI functions of every atom
!> \param my_atoms atoms of the rank group of this rank
!> \param atom_j_mepos rank of this rank in its group
!> \param atom_j_stride number of ranks of the group
!> \param r_blk_sizes grid row blocks of mat_Z_lP
!> \param row_offset first row - 1 of every grid row block
!> \param z_lp_buf block buffer of mat_Z_lP
!> \param fits fits kept for the translated images
!> \param n_fits number of kept fits
! **************************************************************************************************
   SUBROUTINE fit_Z_lP_on_all_grid_points(ri_rs, auto_ri, eps_filter, ri_rs_grid_points, &
                                          periodic_images, ctx_3c, max_ao_size, fit_ref, keep_fits, &
                                          n_rhs_atom, ri_blk_sizes, ref_blk_sizes, my_atoms, &
                                          atom_j_mepos, atom_j_stride, r_blk_sizes, row_offset, &
                                          z_lp_buf, fits, n_fits)
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: ri_rs_grid_points
      LOGICAL, INTENT(IN)                                :: periodic_images
      TYPE(three_centre_context_type), INTENT(IN)        :: ctx_3c
      INTEGER, INTENT(IN)                                :: max_ao_size
      LOGICAL, INTENT(IN)                                :: fit_ref, keep_fits
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_rhs_atom, ri_blk_sizes, ref_blk_sizes, &
                                                            my_atoms
      INTEGER, INTENT(IN)                                :: atom_j_mepos, atom_j_stride
      INTEGER, DIMENSION(:), INTENT(IN)                  :: r_blk_sizes, row_offset
      TYPE(z_lp_block_buffer_type), INTENT(INOUT)        :: z_lp_buf
      TYPE(z_lp_fit_type), DIMENSION(:), INTENT(INOUT)   :: fits
      INTEGER, INTENT(INOUT)                             :: n_fits

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_Z_lP_on_all_grid_points'

      INTEGER                                            :: atom_P, c0, handle, handle2, i_batch, &
                                                            i_my, info, max_batch_cols, n_batches, &
                                                            n_cols, n_loc_ri, n_ref_ri, n_rows, &
                                                            natom, nb
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ao_atoms, ao_col_start, batch_first, &
                                                            col_first, grid_idx, my_grid_idx
      LOGICAL, ALLOCATABLE                               :: ao_nonzero(:, :), owner(:)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: d_vec
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: buffer, d_lp, phi, Z
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type)                                   :: fm_D, fm_rhs
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(z_lp_fit_type), ALLOCATABLE, DIMENSION(:)     :: d_lp_mine

      CALL timeset(routineN, handle)
      para_env => ri_rs%para_env
      natom = ri_rs%n_atom

      ! ϕ_μ(r_l) of all AOs on all grid rows, replicated on every rank (molecular: rows with
      ! some |ϕ_μ(r_l)| > EPS_FILTER), and the Jacobi scaling d_l
      CALL build_phi_on_sphere(ri_rs, eps_filter, ri_rs_grid_points, 1, 0.0_dp, grid_idx, n_rows, &
                               phi, ao_atoms, ao_col_start, periodic_images=periodic_images, &
                               ao_nonzero=ao_nonzero, all_points=.TRUE.)
      ALLOCATE (d_vec(n_rows))
      CALL jacobi_scale_of_ri_rs_fit(phi, d_vec)
      IF (ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs%unit_nr, '(T2,A,T71,I10)') 'Z_lP fit on all grid points: number of grid points', n_rows
         WRITE (ri_rs%unit_nr, '(T2,A,T69,F9.2,A,/)') 'Z_lP fit on all grid points: D_ll'' (distributed)', &
            real_bytes*REAL(n_rows, dp)**2/bytes_per_GB, ' GB'
         CALL m_flush(ri_rs%unit_nr)
      END IF

      ! d_lP = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|P) of the atoms of this rank's group, the share of its
      ! AO pairs; AUTO_RI without translation orbits: d_lp with (μν|p) = Σ_P (μν|P) U_Pp
      ALLOCATE (d_lp_mine(SIZE(my_atoms)), owner(natom))
      owner(:) = .FALSE.
      DO i_my = 1, SIZE(my_atoms)
         atom_P = my_atoms(i_my)
         n_ref_ri = ref_blk_sizes(atom_P)
         n_loc_ri = ri_blk_sizes(atom_P)
         owner(atom_P) = atom_j_mepos == 0
         ALLOCATE (d_lp(n_rows, n_rhs_atom(atom_P)))
         d_lp(:, :) = 0.0_dp
         CALL compute_d_lp_of_atom(auto_ri, fit_ref, ctx_3c, phi, ao_atoms, ao_col_start, ao_nonzero, &
                                   d_lp, n_rows, n_ref_ri, n_loc_ri, atom_P, max_ao_size, atom_j_mepos, &
                                   atom_j_stride, periodic_images)
         d_lp_mine(i_my)%atom = atom_P
         CALL MOVE_ALLOC(d_lp, d_lp_mine(i_my)%Z)
      END DO
      DEALLOCATE (ao_atoms, ao_col_start, ao_nonzero)

      ! Columns col_first(a):col_first(a+1)−1 of atom a in the right-hand sides; batches of whole
      ! atoms batch_first(i):batch_first(i+1)−1 of at most max_batch_cols columns
      ALLOCATE (col_first(natom + 1), batch_first(natom + 1))
      col_first(1) = 1
      DO atom_P = 1, natom
         col_first(atom_P + 1) = col_first(atom_P) + n_rhs_atom(atom_P)
      END DO
      n_cols = col_first(natom + 1) - 1
      max_batch_cols = MAX(1, INT(global_fit_buffer_bytes/(real_bytes*REAL(MAX(n_rows, 1), dp))))
      n_batches = 1
      batch_first(1) = 1
      DO atom_P = 2, natom
         IF (col_first(atom_P + 1) - col_first(batch_first(n_batches)) > max_batch_cols) THEN
            n_batches = n_batches + 1
            batch_first(n_batches) = atom_P
         END IF
      END DO
      batch_first(n_batches + 1) = natom + 1

      ! Build and factorize D'_ll' once over all ranks
      NULLIFY (blacs_env)
      CALL cp_blacs_env_create(blacs_env=blacs_env, para_env=para_env)
      CALL factorize_ri_rs_fit_matrix(phi, d_vec, ri_rs%tikhonov, para_env, blacs_env, fm_D)
      DEALLOCATE (phi)

      ! Distributed right-hand sides d_l d_lP: in every batch the ranks add their d_lP columns to a
      ! replicated buffer, which is summed and scaled by d_l
      CALL create_ri_rs_fit_rhs(fm_D, n_cols, fm_rhs)
      DO i_batch = 1, n_batches
         c0 = col_first(batch_first(i_batch))
         nb = col_first(batch_first(i_batch + 1)) - c0
         IF (nb == 0) CYCLE
         ALLOCATE (buffer(n_rows, nb))
         buffer(:, :) = 0.0_dp
         DO i_my = 1, SIZE(my_atoms)
            atom_P = d_lp_mine(i_my)%atom
            IF (atom_P < batch_first(i_batch) .OR. atom_P >= batch_first(i_batch + 1)) CYCLE
            buffer(:, col_first(atom_P) - c0 + 1:col_first(atom_P + 1) - c0) = &
               buffer(:, col_first(atom_P) - c0 + 1:col_first(atom_P + 1) - c0) + d_lp_mine(i_my)%Z
            DEALLOCATE (d_lp_mine(i_my)%Z)
         END DO
         CALL para_env%sum(buffer)
         CALL scale_rows_by_diag(buffer, d_vec)
         CALL cp_fm_set_submatrix(fm_rhs, buffer, start_row=1, start_col=c0, n_rows=n_rows, n_cols=nb)
         DEALLOCATE (buffer)
      END DO
      DEALLOCATE (d_lp_mine)

      ! One solve for all atoms, Σ_l' D'_ll' Z'_l'P = d_l d_lP
      CALL timeset(routineN//'_solve', handle2)
      CALL cp_fm_cholesky_solve(fm_D, fm_rhs, n=n_rows, info_out=info)
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "RI-RS: the Cholesky solve of the fit of "// &
                       "Z_lP failed. Increase RI_RS%TIKHONOV.")
      END IF
      CALL timestop(handle2)
      IF (ri_rs%forces_in_run) THEN
         CALL cp_fm_release(ri_rs%fit_matrix_cholesky)
         ri_rs%fit_matrix_cholesky = fm_D
         IF (ALLOCATED(ri_rs%fit_matrix_scaling)) DEALLOCATE (ri_rs%fit_matrix_scaling)
         ALLOCATE (ri_rs%fit_matrix_scaling, SOURCE=d_vec)
      ELSE
         CALL cp_fm_release(fm_D)
      END IF

      ! Z_lP = d_l Z'_lP in batches; the first rank of the group of every atom stores its fit
      DO i_batch = 1, n_batches
         c0 = col_first(batch_first(i_batch))
         nb = col_first(batch_first(i_batch + 1)) - c0
         IF (nb == 0) CYCLE
         ALLOCATE (buffer(n_rows, nb))
         CALL cp_fm_get_submatrix(fm_rhs, buffer, start_row=1, start_col=c0, n_rows=n_rows, n_cols=nb)
         CALL scale_rows_by_diag(buffer, d_vec)
         DO atom_P = batch_first(i_batch), batch_first(i_batch + 1) - 1
            IF (.NOT. owner(atom_P) .OR. n_rhs_atom(atom_P) == 0) CYCLE
            ALLOCATE (Z(n_rows, n_rhs_atom(atom_P)), my_grid_idx(n_rows))
            Z(:, :) = buffer(:, col_first(atom_P) - c0 + 1:col_first(atom_P + 1) - c0)
            my_grid_idx(:) = grid_idx(1:n_rows)
            CALL store_fit_of_atom(auto_ri, atom_P, fit_ref, keep_fits, Z, my_grid_idx, n_rows, &
                                   ri_blk_sizes(atom_P), r_blk_sizes, row_offset, eps_filter, &
                                   z_lp_buf, fits, n_fits)
            IF (ALLOCATED(Z)) DEALLOCATE (Z)
            IF (ALLOCATED(my_grid_idx)) DEALLOCATE (my_grid_idx)
         END DO
         DEALLOCATE (buffer)
      END DO

      CALL cp_fm_release(fm_rhs)
      CALL cp_blacs_env_release(blacs_env)
      DEALLOCATE (d_vec, grid_idx, col_first, batch_first, owner)

      CALL timestop(handle)

   END SUBROUTINE fit_Z_lP_on_all_grid_points

! **************************************************************************************************
!> \brief Aborts the Z_lP fit on the spheres if an atom does not fit even over all ranks.
! **************************************************************************************************
   SUBROUTINE abort_z_lp_atom_too_large()

      CALL cp_abort(__LOCATION__, &
                    "RI-RS Z_lP: an atom is too large to fit even when "// &
                    "distributed over all ranks. Add nodes, use fewer MPI ranks "// &
                    "per node, lower CUTOFF_RADIUS_RI, or raise EPS_FILTER "// &
                    "for more grid screening.")

   END SUBROUTINE abort_z_lp_atom_too_large

! **************************************************************************************************
!> \brief Number of RI functions of every atom: the optimized contractions of AUTO_RI, else the
!>        functions of the RI basis set of its kind.
!> \param ri_rs RI-RS atoms and RI basis sets
!> \param auto_ri AUTO_RI basis
!> \param sizes_RI number of RI functions of every atom, allocated here
! **************************************************************************************************
   SUBROUTINE ri_sizes_of_atoms(ri_rs, auto_ri, sizes_RI)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: sizes_RI

      INTEGER                                            :: iatom, ikind

      ALLOCATE (sizes_RI(ri_rs%n_atom))
      DO iatom = 1, ri_rs%n_atom
         IF (auto_ri%enabled) THEN
            sizes_RI(iatom) = auto_ri%sizes_opt_RI(iatom)
         ELSE
            ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
            sizes_RI(iatom) = ri_rs%basis_set_RI(ikind)%gto_basis_set%nsgf
         END IF
      END DO

   END SUBROUTINE ri_sizes_of_atoms

! **************************************************************************************************
!> \brief Copies the Z_lP fits of the translation-orbit representatives to their images,
!>          Z_{l',B(rep,t)} = Z_{l,rep},   l' = l - first_row(C) + first_row(B(C,t)),
!>        with C the atom of grid row l, first_row(C) its first grid row and B(C,t) = trans_images(C,t).
!>        AUTO_RI: Z_{l',p}(B) = Σ_P Z^ref_{l,P}(rep) U^B_Pp.
!> \param ri_rs RI-RS grid layout, ranks and output unit
!> \param auto_ri AUTO_RI basis
!> \param eps_filter filter threshold of Z_lP
!> \param z_lp_buf local block buffer
!> \param fits fits held by this rank
!> \param n_fits number of fits held by this rank
!> \param trans_images atom maps of the translations; column 1 is the identity
!> \param fit_blk_sizes number of columns of the fit of every atom (reference functions with AUTO_RI)
!> \param ri_blk_sizes number of RI functions of every atom in mat_Z_lP
!> \param r_blk_sizes ...
!> \param row_offset ...
! **************************************************************************************************
   SUBROUTINE copy_Z_lP_to_images(ri_rs, auto_ri, eps_filter, z_lp_buf, fits, n_fits, trans_images, &
                                  fit_blk_sizes, ri_blk_sizes, r_blk_sizes, row_offset)

      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      TYPE(z_lp_block_buffer_type), INTENT(INOUT)        :: z_lp_buf
      TYPE(z_lp_fit_type), DIMENSION(:), INTENT(IN)      :: fits
      INTEGER, INTENT(IN)                                :: n_fits
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: trans_images
      INTEGER, DIMENSION(:), INTENT(IN)                  :: fit_blk_sizes, ri_blk_sizes, &
                                                            r_blk_sizes, row_offset

      CHARACTER(LEN=*), PARAMETER :: routineN = 'copy_Z_lP_to_images'

      INTEGER                                            :: atom_B, atom_C, handle, i, i_fit, &
                                                            i_task, iatom, ilayout, it, j, n_fit, &
                                                            n_loc, n_ri, natom, owner_rank, rep
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_row, first_row, grid_idx, &
                                                            image_idx, owner, perm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Z, Z_image
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      para_env => ri_rs%para_env
      natom = ri_rs%n_atom

      ! The grid rows are grouped by atom, in the order grid_atom_order.
      ALLOCATE (first_row(natom), atom_of_row(ri_rs%n_grid_points))
      DO ilayout = 1, natom
         iatom = ri_rs%grid_atom_order(ilayout)
         first_row(iatom) = ri_rs%grid_atom_boundaries(ilayout)
         atom_of_row(ri_rs%grid_atom_boundaries(ilayout): &
                     ri_rs%grid_atom_boundaries(ilayout + 1) - 1) = iatom
      END DO

      ! Rank holding the fit of each representative (-1: no fit, e.g. no RI functions).
      ALLOCATE (owner(natom))
      owner(:) = -1
      DO i_fit = 1, n_fits
         owner(fits(i_fit)%atom) = para_env%mepos
      END DO
      CALL para_env%max(owner)

      i_task = 0
      DO rep = 1, natom
         owner_rank = owner(rep)
         IF (owner_rank < 0) CYCLE
         n_fit = fit_blk_sizes(rep)
         i_fit = 0
         n_loc = 0
         IF (owner_rank == para_env%mepos) THEN
            DO i_fit = 1, n_fits
               IF (fits(i_fit)%atom == rep) EXIT
            END DO
            n_loc = SIZE(fits(i_fit)%grid_idx)
         END IF
         CALL para_env%bcast(n_loc, owner_rank)
         ALLOCATE (grid_idx(n_loc), Z(n_loc, n_fit))
         IF (owner_rank == para_env%mepos) THEN
            grid_idx(:) = fits(i_fit)%grid_idx
            Z(:, :) = fits(i_fit)%Z
         END IF
         CALL para_env%bcast(grid_idx, owner_rank)
         CALL para_env%bcast(Z, owner_rank)

         ALLOCATE (image_idx(n_loc), perm(n_loc), Z_image(n_loc, n_fit))
         DO it = 2, SIZE(trans_images, 2)
            i_task = i_task + 1
            IF (MOD(i_task - 1, para_env%num_pe) /= para_env%mepos) CYCLE
            atom_B = trans_images(rep, it)
            n_ri = ri_blk_sizes(atom_B)
            IF (n_ri == 0) CYCLE
            DO i = 1, n_loc
               atom_C = atom_of_row(grid_idx(i))
               image_idx(i) = grid_idx(i) - first_row(atom_C) + first_row(trans_images(atom_C, it))
            END DO
            ! store_Z_lP_columns walks the rows in ascending order
            CALL sort(image_idx, n_loc, perm)
            DO j = 1, n_fit
               Z_image(:, j) = Z(perm, j)
            END DO
            IF (auto_ri%enabled) THEN
               ! Z_{l',p}(B) = Σ_P Z^ref_{l',P} U^B_Pp; B has the kind and reference functions of rep
               CALL store_contracted_Z_lP_columns(auto_ri, atom_B, Z_image, image_idx, n_loc, n_ri, &
                                                  r_blk_sizes, row_offset, eps_filter, z_lp_buf)
            ELSE
               CALL store_Z_lP_columns(z_lp_buf, Z_image, image_idx, n_loc, n_ri, atom_B, &
                                       r_blk_sizes, row_offset, eps_filter)
            END IF
         END DO
         DEALLOCATE (grid_idx, Z, image_idx, perm, Z_image)
      END DO

      IF (ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs%unit_nr, '(T2,A,T71,I10)') &
            'Z_lP: atoms fitted (one per translation orbit)', COUNT(owner >= 0)
         WRITE (ri_rs%unit_nr, '(T2,A,T71,I10)') &
            'Z_lP: atoms copied from their translated orbit atom', i_task
      END IF

      DEALLOCATE (first_row, atom_of_row, owner)

      CALL timestop(handle)

   END SUBROUTINE copy_Z_lP_to_images

! **************************************************************************************************
!> \brief Prints the per-kind maximum RI-RS integration-sphere cutoff table.
!> \param ri_rs atoms and output unit
!> \param cutoff_ri_per_atom ...
! **************************************************************************************************
   SUBROUTINE print_sphere_cutoff_table(ri_rs, cutoff_ri_per_atom)

      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: cutoff_ri_per_atom

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_sphere_cutoff_table'

      INTEGER                                            :: handle, iatom, ikind, nkind
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cutoff_ri_per_kind
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      atomic_kind_set => ri_rs%atomic_kind_set
      particle_set => ri_rs%particle_set

      IF (ri_rs%unit_nr <= 0) THEN
         CALL timestop(handle)
         RETURN
      END IF

      nkind = SIZE(atomic_kind_set)
      ALLOCATE (cutoff_ri_per_kind(nkind))
      cutoff_ri_per_kind(:) = 0.0_dp

      DO iatom = 1, ri_rs%n_atom
         ikind = particle_set(iatom)%atomic_kind%kind_number
         cutoff_ri_per_kind(ikind) = MAX(cutoff_ri_per_kind(ikind), cutoff_ri_per_atom(iatom))
      END DO

      WRITE (ri_rs%unit_nr, '(T2,A)') 'Per-kind maximum RI-RS sphere cutoff (Å):'
      WRITE (ri_rs%unit_nr, '(T4,A4,A14)') 'Kind', 'cutoff (Å)'
      DO ikind = 1, nkind
         WRITE (ri_rs%unit_nr, '(T4,A4,F14.4)') &
            atomic_kind_set(ikind)%element_symbol, &
            cutoff_ri_per_kind(ikind)*angstrom
      END DO
      WRITE (ri_rs%unit_nr, '(A)') ' '

      DEALLOCATE (cutoff_ri_per_kind)

      CALL timestop(handle)

   END SUBROUTINE print_sphere_cutoff_table

! **************************************************************************************************
!> \brief LPT (longest-processing-time) assignment of the Z_lP atoms to workers (MPI ranks in
!>        Phase A, rank subgroups in Phase B): sort by estimated solve cost n_local_grid³
!>        (the per-atom Cholesky dominates; the n² assembly terms order the atoms the same
!>        way) and greedily give each atom to the least-loaded worker.
!> \param atom_list ...
!> \param n_atoms ...
!> \param n_local_grid_atom ...
!> \param n_workers ...
!> \param my_worker ...
!> \param my_atoms ...
! **************************************************************************************************
   SUBROUTINE lpt_assign_atoms(atom_list, n_atoms, n_local_grid_atom, n_workers, my_worker, &
                               my_atoms)

      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_list
      INTEGER, INTENT(IN)                                :: n_atoms
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_local_grid_atom
      INTEGER, INTENT(IN)                                :: n_workers, my_worker
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: my_atoms

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'lpt_assign_atoms'

      INTEGER                                            :: handle, i, iw, n_mine, w_min
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: mine_tmp, perm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cost, load

      CALL timeset(routineN, handle)

      IF (n_atoms <= 0) THEN
         ALLOCATE (my_atoms(0))
         CALL timestop(handle)
         RETURN
      END IF

      ALLOCATE (cost(n_atoms), perm(n_atoms), mine_tmp(n_atoms), load(n_workers))
      DO i = 1, n_atoms
         cost(i) = REAL(n_local_grid_atom(atom_list(i)), dp)**3
      END DO
      CALL sort(cost, n_atoms, perm)   ! ascending; walk backwards for largest-first

      load(:) = 0.0_dp
      n_mine = 0
      DO i = n_atoms, 1, -1
         w_min = 1
         DO iw = 2, n_workers
            IF (load(iw) < load(w_min)) w_min = iw
         END DO
         load(w_min) = load(w_min) + cost(i)
         IF (w_min - 1 == my_worker) THEN
            n_mine = n_mine + 1
            mine_tmp(n_mine) = atom_list(perm(i))
         END IF
      END DO

      ALLOCATE (my_atoms(n_mine))
      my_atoms(:) = mine_tmp(1:n_mine)

      CALL timestop(handle)

   END SUBROUTINE lpt_assign_atoms

! **************************************************************************************************
!> \brief Computes the dense localized right-hand side for one RI atom P,
!>
!>          d_lP = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|P).
!>
!>        AUTO_RI: d_lp with (μν|p) = Σ_P (μν|P) U_Pp. Atom-pair terms with Cauchy–Schwarz bound
!>        ‖ϕ_j(r_l)‖ ‖ϕ_k(r_l)‖ max_p [Σ_μν (μν|p)²]^½ ≤ d_lp_row_threshold S_l are skipped.
!>        OMP-threaded over unordered AO-atom pairs: build (μ ν|P) in the reference cell,
!>        or sum (μ_R ν_S|P_0) over all images in range for the Γ-point. Contract grid-chunked pair
!>        densities into a thread-private d_lp partial, then reduce the partials into d_lp.
!>        The shared integral context caches Libint/spherical-transform tables; each thread
!>        owns its integral workspace. three_centre_integrals_of_atom_triple_images skips
!>        negligible image triples with the kind-radius triangle screen.
!> \param ctx shared three-center integral context
!> \param phi_val AO values on local-sphere grid rows and compact active-AO columns
!> \param ao_atoms global indices of the active AO atoms
!> \param ao_col_start first column of every active AO atom in the local ϕ_μ(r_l); last entry: n_AO + 1
!> \param ao_nonzero exact nonzero AO support on the retained grid rows
!> \param d_lp RHS (n_grid_total × n_rhs), zeroed by the caller and accumulated here
!> \param n_grid_total number of retained local-sphere grid rows
!> \param n_int_ri number of RI functions P on atom_P of the integrals (μν|P)
!> \param n_rhs number of columns of d_lp: n_int_ri, or the contracted functions p of contraction
!> \param atom_P RI atom fixed in the reference cell (0,0,0)
!> \param max_ao_size ...
!> \param atom_j_mepos ...
!> \param atom_j_stride ...
!> \param periodic_images sum the AO images with RI atom P fixed in the reference cell
!> \param contraction AUTO_RI contraction U_Pp (n_int_ri × n_rhs) applied to the integrals
! **************************************************************************************************
   SUBROUTINE compute_d_lp(ctx, phi_val, ao_atoms, ao_col_start, ao_nonzero, d_lp, n_grid_total, &
                           n_int_ri, n_rhs, atom_P, max_ao_size, atom_j_mepos, atom_j_stride, &
                           periodic_images, contraction)

!$    USE OMP_LIB, ONLY: omp_get_num_threads, omp_get_thread_num

      TYPE(three_centre_context_type), INTENT(IN)                   :: ctx
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi_val
      INTEGER, DIMENSION(:), INTENT(IN)                  :: ao_atoms, ao_col_start
      LOGICAL, DIMENSION(:, :), INTENT(IN)               :: ao_nonzero
      INTEGER, INTENT(IN)                                :: n_grid_total, n_int_ri, n_rhs
      REAL(KIND=dp), INTENT(INOUT)                       :: d_lp(n_grid_total, n_rhs)
      INTEGER, INTENT(IN)                                :: atom_P, max_ao_size, atom_j_mepos, &
                                                            atom_j_stride
      LOGICAL, INTENT(IN)                                :: periodic_images
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: contraction

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_d_lp'
      INTEGER, PARAMETER                                 :: grid_chunk = 1024

      INTEGER :: atom_j, atom_k, c, col, handle, handle2, i_item, i_row, i_thr, j, jj, jk_idx, &
                 jsize, jstart, k, kk, ksize, kstart, l, l0, my_thr, n_items, n_kept, n_ll, n_thr, &
                 point, ri, thr_min
      INTEGER, ALLOCATABLE                               :: grid_index(:), item_order(:), &
                                                            item_rows(:), item_thread(:), &
                                                            n_rows_item(:), row_first(:)
      REAL(KIND=dp), ALLOCATABLE                         :: item_cost(:), neg_cost(:), thread_load(:)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: b2_p, item_norm2, norm2_j, row_scale2, &
                                                            w_row
      LOGICAL                                            :: any_kept, do_contract, screened
      REAL(KIND=dp)                                      :: b2, pair_factor
      REAL(KIND=dp), ALLOCATABLE                         :: grid_result(:, :), int_3c_prv(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: d_lp_prv, int_2d_prv, int_ref_prv, phi_j, &
                                                            phi_k, rho_chunk, U_Pp
      TYPE(three_centre_workspace_type)                                :: ws

      CALL timeset(routineN, handle)
      ! U_Pp is copied so that the parallel region below does not reference an optional argument
      do_contract = PRESENT(contraction)
      IF (do_contract) THEN
         CPASSERT(SIZE(contraction, 1) == n_int_ri .AND. SIZE(contraction, 2) == n_rhs)
         ALLOCATE (U_Pp(n_int_ri, n_rhs))
         U_Pp(:, :) = contraction
      ELSE
         CPASSERT(n_rhs == n_int_ri)
      END IF
      n_items = SIZE(ao_atoms)
      ALLOCATE (item_cost(n_items), item_order(n_items), item_thread(n_items), n_rows_item(n_items), &
                neg_cost(n_items))
      DO jj = 1, n_items
         n_rows_item(jj) = COUNT(ao_nonzero(:, jj))
      END DO
      ! Ascending nonzero rows of every item jj, item_rows(row_first(jj):row_first(jj + 1) - 1).
      ALLOCATE (row_first(n_items + 1))
      row_first(1) = 1
      DO jj = 1, n_items
         row_first(jj + 1) = row_first(jj) + n_rows_item(jj)
      END DO
      ALLOCATE (item_rows(row_first(n_items + 1) - 1))
      DO jj = 1, n_items
         i_row = row_first(jj)
         DO point = 1, n_grid_total
            IF (.NOT. ao_nonzero(point, jj)) CYCLE
            item_rows(i_row) = point
            i_row = i_row + 1
         END DO
      END DO
      ! S_l² with S_l = Σ_μ ϕ_μ(r_l)² over all AO columns, and ‖ϕ_j(r_l)‖² = Σ_{μ∈j} ϕ_μ(r_l)² of every
      ! item j on its rows item_rows
      ALLOCATE (row_scale2(n_grid_total), item_norm2(row_first(n_items + 1) - 1))
      row_scale2(:) = 0.0_dp
      DO col = 1, SIZE(phi_val, 2)
         row_scale2(:) = row_scale2(:) + phi_val(1:n_grid_total, col)**2
      END DO
      row_scale2(:) = row_scale2(:)**2
      DO jj = 1, n_items
         DO i_row = row_first(jj), row_first(jj + 1) - 1
            item_norm2(i_row) = SUM(phi_val(item_rows(i_row), ao_col_start(jj):ao_col_start(jj + 1) - 1)**2)
         END DO
      END DO
      DO jj = 1, n_items
         item_cost(jj) = 0.0_dp
         IF (MOD(ao_atoms(jj) - 1, atom_j_stride) /= atom_j_mepos) CYCLE
         jsize = ao_col_start(jj + 1) - ao_col_start(jj)
         DO kk = jj, n_items
            ksize = ao_col_start(kk + 1) - ao_col_start(kk)
            item_cost(jj) = item_cost(jj) + REAL(jsize*ksize, dp)* &
                            REAL(MIN(n_rows_item(jj), n_rows_item(kk)), dp)
         END DO
      END DO

      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(ctx, phi_val, ao_atoms, ao_col_start, d_lp, &
      !$OMP        n_grid_total, n_int_ri, n_rhs, atom_P, max_ao_size, do_contract, U_Pp, &
      !$OMP        atom_j_mepos, atom_j_stride, periodic_images, n_items, item_cost, item_order, &
      !$OMP        item_thread, thread_load, neg_cost, row_first, item_rows, &
      !$OMP        item_norm2, row_scale2) &
      !$OMP PRIVATE(grid_index, grid_result, n_ll, point, pair_factor, phi_j, phi_k, &
      !$OMP         jj, kk, atom_j, atom_k, c, handle2, j, jk_idx, jsize, jstart, k, ksize, kstart, &
      !$OMP         l, l0, ri, d_lp_prv, int_2d_prv, int_ref_prv, rho_chunk, int_3c_prv, ws, any_kept, &
      !$OMP         screened, i_thr, my_thr, n_thr, i_item, thr_min, i_row, b2, b2_p, n_kept, norm2_j, w_row)

      ! The integral context is shared; all scratch arrays and the accumulating RHS are thread-private.
      ! The grid point is the column index of rho_chunk, grid_result and the partial d_lp_prv(P, l),
      ! so that ρ is built and d_Pl accumulated with unit stride.
      CALL three_centre_workspace_create(ws, ctx)
      ALLOCATE (int_3c_prv(max_ao_size, max_ao_size, n_int_ri))
      ALLOCATE (int_2d_prv(n_rhs, max_ao_size*max_ao_size))
      IF (do_contract) ALLOCATE (int_ref_prv(n_int_ri, max_ao_size*max_ao_size))
      ALLOCATE (rho_chunk(max_ao_size*max_ao_size, grid_chunk))
      ALLOCATE (phi_j(grid_chunk, max_ao_size), phi_k(grid_chunk, max_ao_size))
      ALLOCATE (d_lp_prv(n_rhs, n_grid_total))
      ALLOCATE (grid_index(n_grid_total), grid_result(n_rhs, grid_chunk))
      ALLOCATE (norm2_j(n_grid_total), w_row(n_grid_total), b2_p(n_rhs))
      d_lp_prv(:, :) = 0.0_dp
      norm2_j(:) = 0.0_dp

      n_thr = 1
      my_thr = 0
!$    n_thr = omp_get_num_threads()
!$    my_thr = omp_get_thread_num()

      !$OMP SINGLE
      ALLOCATE (thread_load(0:n_thr - 1))
      thread_load(:) = 0.0_dp
      ! order by decreasing cost, ties by increasing jj (sort is stable)
      neg_cost(:) = -item_cost
      CALL sort(neg_cost, n_items, item_order)
      DO i_item = 1, n_items
         jj = item_order(i_item)
         ! least-loaded thread, the first one on ties
         thr_min = MINLOC(thread_load, DIM=1) - 1
         item_thread(jj) = thr_min
         thread_load(thr_min) = thread_load(thr_min) + item_cost(jj)
      END DO
      !$OMP END SINGLE

      ! MPI assigns each unordered pair through its first atom; OpenMP divides those atoms.
      DO jj = 1, n_items
         IF (item_thread(jj) /= my_thr) CYCLE
         atom_j = ao_atoms(jj)
         IF (MOD(atom_j - 1, atom_j_stride) /= atom_j_mepos) CYCLE
         ! ‖ϕ_j(r_l)‖² of item jj on the dense rows, reset after the loop over kk
         DO i_row = row_first(jj), row_first(jj + 1) - 1
            norm2_j(item_rows(i_row)) = item_norm2(i_row)
         END DO
         DO kk = jj, n_items
            atom_k = ao_atoms(kk)
            jstart = ao_col_start(jj)
            kstart = ao_col_start(kk)
            jsize = ao_col_start(jj + 1) - jstart
            ksize = ao_col_start(kk + 1) - kstart

            ! Common support {l : ϕ_j(r_l) ≠ 0 and ϕ_k(r_l) ≠ 0} in ascending order, with the
            ! weights w_l = ‖ϕ_j(r_l)‖² ‖ϕ_k(r_l)‖².
            n_ll = 0
            DO i_row = row_first(kk), row_first(kk + 1) - 1
               point = item_rows(i_row)
               IF (norm2_j(point) <= 0.0_dp) CYCLE
               n_ll = n_ll + 1
               grid_index(n_ll) = point
               w_row(n_ll) = norm2_j(point)*item_norm2(i_row)
            END DO
            IF (n_ll == 0) CYCLE
            ! (μν|P) = (νμ|P): distinct atom pairs contribute twice.
            pair_factor = 1.0_dp
            IF (atom_j /= atom_k) pair_factor = 2.0_dp

            ! For the Γ-point, sum (μ_R ν_S|P_0); the molecular path has only R=S=0.
            ! AO exchange symmetry applies to the complete image sum, so the same
            ! unordered atom pairs and pair_factor are used in both paths.
            ! The kind-radius triangle screen rejects image triples beyond the integral cutoff.
            int_3c_prv(1:jsize, 1:ksize, 1:n_int_ri) = 0.0_dp
            IF (periodic_images) THEN
               CALL three_centre_integrals_of_atom_triple_images( &
                  int_3c_prv(1:jsize, 1:ksize, 1:n_int_ri), ctx, ws, atom_j, atom_k, atom_P, any_kept)
            ELSE
               CALL three_centre_integrals_of_atom_triple( &
                  int_3c_prv(1:jsize, 1:ksize, 1:n_int_ri), ctx, ws, atom_j, atom_k, atom_P, screened=screened)
               any_kept = .NOT. screened
            END IF
            IF (.NOT. any_kept) CYCLE

            ! (μν|P) as an n_RI x (jsize ksize) matrix with combined AO index (ν-1)*jsize + μ.
            IF (do_contract) THEN
               DO k = 1, ksize
                  DO j = 1, jsize
                     jk_idx = (k - 1)*jsize + j
                     int_ref_prv(1:n_int_ri, jk_idx) = int_3c_prv(j, k, 1:n_int_ri)
                  END DO
               END DO
               ! AUTO_RI: (μν|p) = Σ_P U_Pp (μν|P)
               CALL dgemm("T", "N", n_rhs, jsize*ksize, n_int_ri, 1.0_dp, U_Pp, n_int_ri, &
                          int_ref_prv, n_int_ri, 0.0_dp, int_2d_prv, n_rhs)
            ELSE
               DO k = 1, ksize
                  DO j = 1, jsize
                     jk_idx = (k - 1)*jsize + j
                     int_2d_prv(1:n_rhs, jk_idx) = int_3c_prv(j, k, 1:n_rhs)
                  END DO
               END DO
            END IF

            ! Keep the rows with pair_factor² w_l b_jk² > (d_lp_row_threshold S_l)²,
            ! b_jk² = max_p Σ_μν (μν|p)².
            b2_p(:) = 0.0_dp
            DO jk_idx = 1, jsize*ksize
               b2_p(:) = b2_p(:) + int_2d_prv(1:n_rhs, jk_idx)**2
            END DO
            b2 = pair_factor**2*MAXVAL(b2_p)
            n_kept = 0
            DO l = 1, n_ll
               IF (b2*w_row(l) <= d_lp_row_threshold**2*row_scale2(grid_index(l))) CYCLE
               n_kept = n_kept + 1
               grid_index(n_kept) = grid_index(l)
            END DO
            n_ll = n_kept
            IF (n_ll == 0) CYCLE

            ! Pair density ρ(μν, l) = ϕ_μ(r_l) ϕ_ν(r_l) in grid chunks, contracted on the fly:
            ! d_Pl += Σ_μν (μν|P) ρ(μν, l) (AUTO_RI: d_pl with (μν|p)), with the atom-pair
            ! multiplicity included in pair_factor.
            DO l0 = 1, n_ll, grid_chunk
               c = MIN(grid_chunk, n_ll - l0 + 1)
               ! Gather ϕ_μ(r_l) and ϕ_ν(r_l) of the chunk column by column, then
               ! ρ((ν-1)*jsize + μ, l) = ϕ_μ(r_l) ϕ_ν(r_l).
               DO j = 1, jsize
                  DO l = 1, c
                     phi_j(l, j) = phi_val(grid_index(l0 + l - 1), jstart + j - 1)
                  END DO
               END DO
               DO k = 1, ksize
                  DO l = 1, c
                     phi_k(l, k) = phi_val(grid_index(l0 + l - 1), kstart + k - 1)
                  END DO
               END DO
               DO l = 1, c
                  DO k = 1, ksize
                     DO j = 1, jsize
                        rho_chunk((k - 1)*jsize + j, l) = phi_j(l, j)*phi_k(l, k)
                     END DO
                  END DO
               END DO
               CALL timeset(routineN//"_dgemm", handle2)
               CALL dgemm("N", "N", n_rhs, c, jsize*ksize, &
                          pair_factor, int_2d_prv, n_rhs, &
                          rho_chunk, max_ao_size*max_ao_size, &
                          0.0_dp, grid_result, n_rhs)
               DO l = 1, c
                  point = grid_index(l0 + l - 1)
                  d_lp_prv(1:n_rhs, point) = d_lp_prv(1:n_rhs, point) + grid_result(1:n_rhs, l)
               END DO
               CALL timestop(handle2)
            END DO
         END DO
         DO i_row = row_first(jj), row_first(jj + 1) - 1
            norm2_j(item_rows(i_row)) = 0.0_dp
         END DO
      END DO
      !$OMP BARRIER

      ! Reduce once per thread in thread order, d_lp = ((d_lp_prv(0) + d_lp_prv(1)) + ...), so
      ! that the sum is reproducible. Distributed fits subsequently sum the rank partials in the subgroup.
      DO i_thr = 0, n_thr - 1
         IF (i_thr == my_thr) THEN
            DO ri = 1, n_rhs
               d_lp(1:n_grid_total, ri) = d_lp(1:n_grid_total, ri) + d_lp_prv(ri, 1:n_grid_total)
            END DO
         END IF
         !$OMP BARRIER
      END DO

      DEALLOCATE (int_3c_prv, int_2d_prv, rho_chunk, phi_j, phi_k, d_lp_prv, grid_index, grid_result)
      DEALLOCATE (norm2_j, w_row, b2_p)
      IF (do_contract) DEALLOCATE (int_ref_prv)
      CALL three_centre_workspace_release(ws)

      !$OMP END PARALLEL

      DEALLOCATE (item_cost, item_order, item_thread, n_rows_item, thread_load, neg_cost, row_first, &
                  item_rows, item_norm2, row_scale2)
      IF (do_contract) DEALLOCATE (U_Pp)

      CALL timestop(handle)

   END SUBROUTINE compute_d_lp

! **************************************************************************************************
!> \brief Prints completed Z_lP atoms and execution time from the printing rank.
!> \param ri_rs output unit
!> \param n_done Number of atoms completed by the printing rank.
!> \param n_total Total number of atoms assigned to the printing rank.
!> \param execution_time Wall-clock time used for the reported work.
!> \param all_mpi_ranks Whether all MPI ranks have completed the calculation.
! **************************************************************************************************
   SUBROUTINE print_Z_lP_progress(ri_rs, n_done, n_total, execution_time, all_mpi_ranks)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: n_done, n_total
      REAL(KIND=dp), INTENT(IN)                          :: execution_time
      LOGICAL, INTENT(IN), OPTIONAL                      :: all_mpi_ranks

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_Z_lP_progress'

      INTEGER                                            :: handle
      LOGICAL                                            :: completed

      CALL timeset(routineN, handle)

      IF (ri_rs%unit_nr > 0) THEN
         completed = .FALSE.
         IF (PRESENT(all_mpi_ranks)) completed = all_mpi_ranks
         IF (completed) THEN
            WRITE (ri_rs%unit_nr, '(T2,A,T58,A,F7.1,A,/)') &
               'Computed Z_lP (all MPI ranks) for all atoms,', &
               'Execution time', execution_time, ' s'
         ELSE
            WRITE (ri_rs%unit_nr, '(T2,A,I11,A,I3,A,F7.1,A)') &
               'Computed Z_lP (MPI rank 0) for atom', n_done, ' /', n_total, &
               ',    Execution time', execution_time, ' s'
         END IF
         CALL m_flush(ri_rs%unit_nr)
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_Z_lP_progress

! **************************************************************************************************
!> \brief Splits the atoms of the Z_lP solve into a single-rank list ("small", Phase A: LAPACK
!>        dpotrf/dpotrs on one rank) and a distributed list ("big", Phase B: ScaLAPACK
!>        pdpotrf/pdpotrs over a rank subgroup of size G), and sizes G.
!>        Each atom's single-rank peak memory is estimated as
!>          peak(P) = 8*n_local_grid(P)²                (D_ll', dense)
!>                  + 8*n_local_grid(P)*n_ao_used(P)     (phi_local)
!>                  + 8*n_local_grid(P)*n_rhs(P)*(1+n_threads)  (d_lp + OMP partials)
!>        and send atoms whose peak exceeds mem_safety * available-memory-per-proc to the
!>        distributed path; G is auto-sized so the biggest atom's slice of the distributed D_ll'
!>        fits alongside the replicated phi_local + d_lp. G is floored by the ScaLAPACK 32-bit
!>        index limit (a local block-cyclic slice of ~n_local_grid²/G elements must stay below
!>        2^31 or pdpotrf segfaults).
!>        With share_ranks, fewer fitted atoms than ranks all go to Phase B with
!>        G >= num_pe/n_fit, so that every rank takes part in a fit.
!>        Records and reports the memory estimates before the Z_lP solves.
!> \param ri_rs RI-RS grid, geometry, ranks and fitting statistics
!> \param ri_rs_grid_points ...
!> \param cutoff_ri_per_atom ...
!> \param n_rhs_atom right-hand sides of every atom, the columns of d_lP (0: not fitted)
!> \param fit_atom atoms that are fitted; the others are left out
!> \param share_ranks spread fewer fitted atoms than ranks over rank subgroups
!> \param n_local_grid_atom sphere size of the fitted atoms (0 for the others)
!> \param small_list ...
!> \param n_small ...
!> \param big_list ...
!> \param n_big ...
!> \param G ...
!> \param periodic_images use minimum-image distances for the Γ-point integration domain
!> \param n_ao_in_sphere number of AOs of the sphere of every fitted atom (0 for the others)
!> \param mem_avail_GB available memory per rank (≤ 0: unknown)
!> \param too_large an atom does not fit even over all ranks
! **************************************************************************************************
   SUBROUTINE classify_z_lp_atoms(ri_rs, ri_rs_grid_points, cutoff_ri_per_atom, n_rhs_atom, &
                                  fit_atom, share_ranks, n_local_grid_atom, small_list, n_small, &
                                  big_list, n_big, G, periodic_images, n_ao_in_sphere, &
                                  mem_avail_GB, too_large)

!$    USE OMP_LIB, ONLY: omp_get_max_threads

      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: ri_rs_grid_points

      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: cutoff_ri_per_atom
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_rhs_atom
      LOGICAL, DIMENSION(:), INTENT(IN)                  :: fit_atom
      LOGICAL, INTENT(IN)                                :: share_ranks
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: n_local_grid_atom, small_list, big_list
      INTEGER, INTENT(OUT)                               :: n_small, n_big, G
      LOGICAL, INTENT(IN)                                :: periodic_images
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: n_ao_in_sphere
      REAL(KIND=dp), INTENT(OUT)                         :: mem_avail_GB
      LOGICAL, INTENT(OUT)                               :: too_large

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'classify_z_lp_atoms'

      INTEGER                                            :: handle

      INTEGER                                            :: G_atom, i_fit, n_fit, natom, &
                                                            nthreads_cls, P_loop_atom
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: fit_list, n_ao_used
      REAL(KIND=dp)                                      :: budget_bytes, dlp_bytes, mem_avail, ng, &
                                                            nri, peak_bytes, phi_bytes
      LOGICAL :: sum_images
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: grid_radius
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)
      sum_images = periodic_images

      para_env => ri_rs%para_env
      natom = ri_rs%n_atom
      CPASSERT(SIZE(ri_rs_grid_points, 2) == ri_rs%n_grid_points)

      ! Per-atom sphere size: n_local_grid(P) = number of l with |r_l - R_P| <= cutoff_ri(P).
      ! It sets both the memory of D_ll' (n_local_grid²) and the solve
      ! cost (~n_local_grid³), so it drives classification and the LPT load balancing.
      ! n_local_grid(P) and n_ao_used(P) are computed round-robin over the ranks and summed.
      ALLOCATE (n_local_grid_atom(natom), n_ao_used(natom), small_list(natom), big_list(natom))
      n_local_grid_atom(:) = 0
      n_ao_used(:) = 0
      ALLOCATE (fit_list(COUNT(fit_atom)))
      n_fit = 0
      DO P_loop_atom = 1, natom
         IF (.NOT. fit_atom(P_loop_atom)) CYCLE
         n_fit = n_fit + 1
         fit_list(n_fit) = P_loop_atom
      END DO
      CALL grid_atom_radii(ri_rs, ri_rs_grid_points, sum_images, grid_radius)
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC, 1) &
      !$OMP SHARED(n_fit, fit_list, para_env, ri_rs, ri_rs_grid_points, cutoff_ri_per_atom, &
      !$OMP        sum_images, grid_radius, n_local_grid_atom, n_ao_used) &
      !$OMP PRIVATE(i_fit, P_loop_atom)
      DO i_fit = para_env%mepos + 1, n_fit, para_env%num_pe
         P_loop_atom = fit_list(i_fit)
         CALL grid_points_in_fit_sphere(ri_rs, ri_rs_grid_points, P_loop_atom, &
                                        cutoff_ri_per_atom(P_loop_atom), sum_images, grid_radius, &
                                        n_local_grid_atom(P_loop_atom))
         CALL get_n_ao_in_sphere(ri_rs, P_loop_atom, cutoff_ri_per_atom(P_loop_atom), &
                                 n_ao_used(P_loop_atom), sum_images)
      END DO
      !$OMP END PARALLEL DO
      CALL para_env%sum(n_local_grid_atom)
      CALL para_env%sum(n_ao_used)
      DEALLOCATE (fit_list, grid_radius)

      nthreads_cls = 1
!$    nthreads_cls = omp_get_max_threads()
      CALL mp_mem_avail_per_rank_GB(ri_rs%para_env, mem_avail)  ! collective over all ranks
      budget_bytes = z_lp_mem_safety*mem_avail*bytes_per_GB

      n_small = 0
      n_big = 0
      G = 1
      G_atom = 1              ! max G a big atom needs (memory + ScaLAPACK int32 floor)
      IF (mem_avail <= 0.0_dp .AND. ri_rs%unit_nr > 0) THEN
         CPWARN("RI-RS Z_lP: no meminfo; single-rank solve for all atoms")
      END IF
      DO P_loop_atom = 1, natom
         IF (.NOT. fit_atom(P_loop_atom)) CYCLE
         ng = REAL(n_local_grid_atom(P_loop_atom), dp)
         nri = REAL(n_rhs_atom(P_loop_atom), dp)
         CALL record_fit_memory(ri_rs, n_local_grid_atom(P_loop_atom), &
                                n_ao_used(P_loop_atom), n_rhs_atom(P_loop_atom), peak_bytes)
         IF (mem_avail <= 0.0_dp .OR. peak_bytes <= budget_bytes) THEN
            n_small = n_small + 1
            small_list(n_small) = P_loop_atom
         ELSE
            n_big = n_big + 1
            big_list(n_big) = P_loop_atom
            phi_bytes = 8.0_dp*ng*REAL(n_ao_used(P_loop_atom), dp)
            dlp_bytes = 8.0_dp*ng*nri*REAL(1 + nthreads_cls, dp)
            G_atom = MAX(G_atom, ranks_of_fit_matrix(ng, budget_bytes - phi_bytes - dlp_bytes))
         END IF
      END DO
      CALL MOVE_ALLOC(n_ao_used, n_ao_in_sphere)
      mem_avail_GB = mem_avail
      IF (share_ranks .AND. n_small + n_big < para_env%num_pe) THEN
         ! Fewer fits than ranks (translation orbits): subgroups of G >= num_pe/n_fit ranks.
         G_atom = MAX(G_atom, para_env%num_pe/(n_small + n_big))
         big_list(n_big + 1:n_big + n_small) = small_list(1:n_small)
         n_big = n_big + n_small
         n_small = 0
      END IF
      too_large = n_big > 0 .AND. G_atom > para_env%num_pe
      IF (n_big > 0) G = MIN(MAX(G_atom, 2), para_env%num_pe)

      CALL timestop(handle)

   END SUBROUTINE classify_z_lp_atoms

! **************************************************************************************************
!> \brief Number of ranks that share the matrix D_ll' of a fit, bound by the memory and by ScaLAPACK's
!>        32-bit local indexing
!> \param n_grid number of grid points l of the fit
!> \param budget_bytes memory per rank for D_ll'
!> \return number of ranks
! **************************************************************************************************
   PURE FUNCTION ranks_of_fit_matrix(n_grid, budget_bytes) RESULT(n_ranks)
      REAL(KIND=dp), INTENT(IN)                          :: n_grid, budget_bytes
      INTEGER                                            :: n_ranks

      n_ranks = CEILING(MIN(MAX(n_grid**2/scalapack_loc_limit, &
                                real_bytes*n_grid**2/MAX(budget_bytes, 1.0_dp)), &
                            REAL(HUGE(1), dp)))

   END FUNCTION ranks_of_fit_matrix

! **************************************************************************************************
!> \brief Number of ranks that solve the largest sphere of the Z_lP fit of this geometry together,
!>        from the memory that is available now: 1 if it fits on a single rank. Collective.
!> \param ri_rs sizes of the fits (record_fit_memory) and ranks
!> \param other_bytes memory per rank of the arrays that the caller needs next to the fit
!> \return number of ranks
! **************************************************************************************************
   FUNCTION ranks_of_largest_fit(ri_rs, other_bytes) RESULT(n_ranks)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), INTENT(IN)                          :: other_bytes
      INTEGER                                            :: n_ranks

      REAL(KIND=dp)                                      :: budget_bytes, matrix_bytes, &
                                                            mem_avail_GB, n_grid

      CALL mp_mem_avail_per_rank_GB(ri_rs%para_env, mem_avail_GB)
      budget_bytes = z_lp_mem_safety*mem_avail_GB*bytes_per_GB - other_bytes
      n_ranks = 1
      IF (mem_avail_GB > 0.0_dp .AND. ri_rs%fit_peak_bytes > budget_bytes) THEN
         n_grid = REAL(ri_rs%fit_max_grid, dp)
         matrix_bytes = real_bytes*n_grid**2
         n_ranks = MAX(2, ranks_of_fit_matrix(n_grid, &
                                              budget_bytes - (ri_rs%fit_peak_bytes - matrix_bytes)))
         n_ranks = MIN(n_ranks, ri_rs%para_env%num_pe)
      END IF
      ! fit_peak_bytes depends on the number of threads, which may differ between the ranks
      CALL ri_rs%para_env%max(n_ranks)

   END FUNCTION ranks_of_largest_fit

! **************************************************************************************************
!> \brief Number of AO basis functions that can be non-zero inside the RI-RS integration sphere.
!>        No timer: called inside OpenMP regions.
!> \param ri_rs RI-RS geometry and AO radii
!> \param atom_P ...
!> \param cutoff_ri ...
!> \param n_ao_used ...
!> \param periodic_images use minimum-image distances to the Γ-point integration sphere
! **************************************************************************************************
   SUBROUTINE get_n_ao_in_sphere(ri_rs, atom_P, cutoff_ri, n_ao_used, periodic_images)

      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: atom_P
      REAL(KIND=dp), INTENT(IN)                          :: cutoff_ri
      INTEGER, INTENT(OUT)                               :: n_ao_used
      LOGICAL, INTENT(IN)                                :: periodic_images

      INTEGER                                            :: ri_atom
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: images

      CALL fit_sphere_images(ri_rs%cell, cutoff_ri + MAXVAL(ri_rs%radius_ao_per_atom), &
                             periodic_images, images)
      n_ao_used = 0
      DO ri_atom = 1, ri_rs%n_atom
         IF (.NOT. ao_atom_in_fit_sphere(ri_rs, ri_atom, atom_P, cutoff_ri, periodic_images, images)) CYCLE
         n_ao_used = n_ao_used + ri_rs%sizes_AO(ri_atom)
      END DO

   END SUBROUTINE get_n_ao_in_sphere

! **************************************************************************************************
!> \brief Builds the sphere-local AO matrix phi_local(l, μ) = ϕ_μ(r_l) for one RI atom P, or
!>        with all_points the AO matrix of all grid points and all AOs
!> \param ri_rs RI-RS geometry, AO basis sets and AO radii
!> \param eps_filter rows below this AO value are dropped on the molecular path
!> \param ri_rs_grid_points ...
!> \param atom_P ...
!> \param cutoff_ri ...
!> \param local_grid_idx ...
!> \param n_local_grid ...
!> \param phi_local ...
!> \param ao_atoms global indices of the active AO atoms
!> \param ao_col_start first column of every active AO atom in the local ϕ_μ(r_l); last entry: n_AO + 1
!> \param periodic_images select Γ-point image-summed AO values and minimum-image sphere distances
!> \param ao_nonzero exact nonzero AO support on the retained grid rows
!> \param all_points all grid points and all atoms with AOs instead of the sphere of atom_P
! **************************************************************************************************
   SUBROUTINE build_phi_on_sphere(ri_rs, eps_filter, ri_rs_grid_points, &
                                  atom_P, cutoff_ri, local_grid_idx, n_local_grid, &
                                  phi_local, ao_atoms, ao_col_start, periodic_images, ao_nonzero, &
                                  all_points)

      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: ri_rs_grid_points
      INTEGER, INTENT(IN)                                :: atom_P
      REAL(KIND=dp), INTENT(IN)                          :: cutoff_ri
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: local_grid_idx
      INTEGER, INTENT(OUT)                               :: n_local_grid
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: phi_local
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: ao_atoms, ao_col_start
      LOGICAL, INTENT(IN), OPTIONAL                      :: periodic_images
      LOGICAL, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: ao_nonzero(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: all_points

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_phi_on_sphere'

      INTEGER                                            :: col_end, col_start, handle, iactive, j, &
                                                            k, l, loc_idx, n_active, n_ao_used, &
                                                            n_grid_total, n_keep, ri_atom
      INTEGER, ALLOCATABLE                               :: atom_candidates(:), grid_candidates(:)
      LOGICAL                                            :: all_rows, sum_images
      REAL(KIND=dp)                                      :: r2_threshold
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: grid_radius, w_pt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: images, phi_keep, sphere_grid
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      sum_images = .FALSE.
      IF (PRESENT(periodic_images)) sum_images = periodic_images

      cell => ri_rs%cell
      particle_set => ri_rs%particle_set
      n_grid_total = SIZE(ri_rs_grid_points, 2)

      all_rows = .FALSE.
      IF (PRESENT(all_points)) all_rows = all_points

      IF (all_rows) THEN
         n_local_grid = n_grid_total
         ALLOCATE (local_grid_idx(n_local_grid))
         DO l = 1, n_local_grid
            local_grid_idx(l) = l
         END DO
      ELSE
         CALL grid_atom_radii(ri_rs, ri_rs_grid_points, sum_images, grid_radius)
         ALLOCATE (grid_candidates(n_grid_total))
         CALL grid_points_in_fit_sphere(ri_rs, ri_rs_grid_points, atom_P, cutoff_ri, sum_images, &
                                        grid_radius, n_local_grid, grid_candidates)
         ALLOCATE (local_grid_idx(n_local_grid), SOURCE=grid_candidates(:n_local_grid))
         DEALLOCATE (grid_candidates, grid_radius)
      END IF

      ALLOCATE (sphere_grid(3, n_local_grid))
      DO loc_idx = 1, n_local_grid
         sphere_grid(:, loc_idx) = ri_rs_grid_points(:, local_grid_idx(loc_idx))
      END DO

      ! Keep atoms in global order; the columns of ϕ_μ(r_l) are contiguous within each active atom.
      ! all_points: every atom with AOs, without the sphere test
      IF (.NOT. all_rows) THEN
         CALL fit_sphere_images(cell, cutoff_ri + MAXVAL(ri_rs%radius_ao_per_atom), sum_images, images)
      END IF
      ALLOCATE (atom_candidates(ri_rs%n_atom))
      n_active = 0
      DO ri_atom = 1, ri_rs%n_atom
         IF (.NOT. all_rows) THEN
            IF (.NOT. ao_atom_in_fit_sphere(ri_rs, ri_atom, atom_P, cutoff_ri, sum_images, images)) CYCLE
         END IF
         IF (ri_rs%sizes_AO(ri_atom) < 1) CYCLE
         n_active = n_active + 1
         atom_candidates(n_active) = ri_atom
      END DO
      ALLOCATE (ao_atoms(n_active), SOURCE=atom_candidates(:n_active))
      DEALLOCATE (atom_candidates)
      IF (ALLOCATED(images)) DEALLOCATE (images)
      ALLOCATE (ao_col_start(n_active + 1))
      ao_col_start(1) = 1
      DO iactive = 1, n_active
         ri_atom = ao_atoms(iactive)
         ao_col_start(iactive + 1) = ao_col_start(iactive) + ri_rs%sizes_AO(ri_atom)
      END DO
      n_ao_used = ao_col_start(n_active + 1) - 1
      ALLOCATE (phi_local(n_local_grid, n_ao_used), SOURCE=0.0_dp)

      DO iactive = 1, n_active
         ri_atom = ao_atoms(iactive)
         col_start = ao_col_start(iactive)
         col_end = ao_col_start(iactive + 1) - 1
         ! ϕ_μ(r_l − R_μ − T) = 0 for |r_l − R_μ − T| > r_AO(A); a positive CUTOFF_RADIUS_RL_AO
         ! replaces the automatic radius, for every image term T of the Γ-point path as well.
         r2_threshold = ri_rs_ao_radius(ri_rs, ri_atom)**2
         CALL evaluate_ao_basis_on_grid(phi_local(:, col_start:col_end), sphere_grid, &
                                        ri_rs%basis_set_AO( &
                                        particle_set(ri_atom)%atomic_kind%kind_number)%gto_basis_set, &
                                        particle_set(ri_atom)%r, cell, &
                                        cutoff_squared=r2_threshold, periodic_images=sum_images)
      END DO

      DEALLOCATE (sphere_grid)

      IF (.NOT. sum_images .AND. n_local_grid > 0) THEN
         ALLOCATE (w_pt(n_local_grid))
         !$OMP PARALLEL DO DEFAULT(NONE) &
         !$OMP SHARED(n_local_grid, n_ao_used, phi_local, w_pt) &
         !$OMP PRIVATE(l, j) SCHEDULE(STATIC)
         DO l = 1, n_local_grid
            w_pt(l) = 0.0_dp
            DO j = 1, n_ao_used
               w_pt(l) = MAX(w_pt(l), ABS(phi_local(l, j)))
            END DO
         END DO
         !$OMP END PARALLEL DO
         n_keep = COUNT(w_pt > eps_filter)
         IF (n_keep < n_local_grid) THEN
            ALLOCATE (phi_keep(n_keep, n_ao_used))
            k = 0
            DO l = 1, n_local_grid
               IF (w_pt(l) > eps_filter) THEN
                  k = k + 1
                  phi_keep(k, :) = phi_local(l, :)
                  local_grid_idx(k) = local_grid_idx(l)
               END IF
            END DO
            CALL MOVE_ALLOC(phi_keep, phi_local)
            n_local_grid = n_keep
         END IF
         DEALLOCATE (w_pt)
      END IF

      IF (PRESENT(ao_nonzero)) THEN
         ! Build support on the final retained rows, once for all contractions of ϕ_μ(r_l) to d_lP.
         ALLOCATE (ao_nonzero(n_local_grid, n_active), SOURCE=.FALSE.)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(n_active, n_local_grid, ao_col_start, phi_local, ao_nonzero) &
         !$OMP PRIVATE(iactive, j, l)
         DO iactive = 1, n_active
            DO j = ao_col_start(iactive), ao_col_start(iactive + 1) - 1
               DO l = 1, n_local_grid
                  ao_nonzero(l, iactive) = ao_nonzero(l, iactive) .OR. phi_local(l, j) /= 0.0_dp
               END DO
            END DO
         END DO
         !$OMP END PARALLEL DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE build_phi_on_sphere

! **************************************************************************************************
!> \brief Image set of the fit-sphere tests for a radius r: h t of pair_images for the Γ-point
!>        (minimum-image distances), only t = 0 for the molecular path.
!> \param cell simulation cell
!> \param radius largest radius r of the tests (bohr)
!> \param sum_images Γ-point path
!> \param images h t, allocated here
! **************************************************************************************************
   SUBROUTINE fit_sphere_images(cell, radius, sum_images, images)
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), INTENT(IN)                          :: radius
      LOGICAL, INTENT(IN)                                :: sum_images
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: images

      INTEGER                                            :: n_img

      IF (sum_images) THEN
         CALL pair_images(cell, radius, images, n_img)
      ELSE
         ALLOCATE (images(3, 1), SOURCE=0.0_dp)
      END IF

   END SUBROUTINE fit_sphere_images

! **************************************************************************************************
!> \brief Radius of the grid points of every atom A about A,
!>          ρ(A) = max_{l ∈ A} |pbc(r_l, R_A)|   (|r_l − R_A| on the molecular path),
!>        from the row ranges of the atoms in the RI-RS grid (grid_atom_boundaries).
!> \param ri_rs RI-RS grid layout and geometry
!> \param ri_rs_grid_points grid points r_l
!> \param sum_images Γ-point path
!> \param grid_radius ρ(A), allocated here
! **************************************************************************************************
   SUBROUTINE grid_atom_radii(ri_rs, ri_rs_grid_points, sum_images, grid_radius)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: ri_rs_grid_points
      LOGICAL, INTENT(IN)                                :: sum_images
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: grid_radius

      INTEGER                                            :: iatom, ilayout, l
      REAL(KIND=dp)                                      :: dist
      TYPE(cell_type), POINTER                           :: cell

      cell => ri_rs%cell
      ALLOCATE (grid_radius(ri_rs%n_atom), SOURCE=0.0_dp)
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(ri_rs, ri_rs_grid_points, sum_images, cell, grid_radius) &
      !$OMP PRIVATE(ilayout, iatom, l, dist)
      DO ilayout = 1, ri_rs%n_atom
         iatom = ri_rs%grid_atom_order(ilayout)
         DO l = ri_rs%grid_atom_boundaries(ilayout), ri_rs%grid_atom_boundaries(ilayout + 1) - 1
            IF (sum_images) THEN
               dist = NORM2(pbc(ri_rs_grid_points(:, l), ri_rs%particle_set(iatom)%r, cell))
            ELSE
               dist = NORM2(ri_rs_grid_points(:, l) - ri_rs%particle_set(iatom)%r)
            END IF
            grid_radius(iatom) = MAX(grid_radius(iatom), dist)
         END DO
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE grid_atom_radii

! **************************************************************************************************
!> \brief Grid points { l : in_fit_sphere(r_l, R_P, cutoff_ri) } of the fit sphere of atom P in ascending
!>        order; the points of atoms A with d(R_A, R_P) > cutoff_ri + ρ(A) are not tested.
!>        No timer: called inside OpenMP regions.
!> \param ri_rs RI-RS grid layout and geometry
!> \param ri_rs_grid_points grid points r_l
!> \param atom_P centre atom P of the sphere
!> \param cutoff_ri radius of the sphere
!> \param sum_images Γ-point path
!> \param grid_radius ρ(A) from grid_atom_radii
!> \param n_local_grid number of points in the sphere
!> \param grid_idx the indices l of these points
! **************************************************************************************************
   SUBROUTINE grid_points_in_fit_sphere(ri_rs, ri_rs_grid_points, atom_P, cutoff_ri, sum_images, &
                                        grid_radius, n_local_grid, grid_idx)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: ri_rs_grid_points
      INTEGER, INTENT(IN)                                :: atom_P
      REAL(KIND=dp), INTENT(IN)                          :: cutoff_ri
      LOGICAL, INTENT(IN)                                :: sum_images
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: grid_radius
      INTEGER, INTENT(OUT)                               :: n_local_grid
      INTEGER, DIMENSION(:), INTENT(INOUT), OPTIONAL     :: grid_idx

      INTEGER                                            :: iatom, ilayout, l
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: images, images_atom
      TYPE(cell_type), POINTER                           :: cell

      cell => ri_rs%cell
      CALL fit_sphere_images(cell, cutoff_ri, sum_images, images)
      CALL fit_sphere_images(cell, cutoff_ri + MAXVAL(grid_radius) + grid_atom_margin, &
                             sum_images, images_atom)

      n_local_grid = 0
      DO ilayout = 1, ri_rs%n_atom
         iatom = ri_rs%grid_atom_order(ilayout)
         IF (.NOT. in_fit_sphere(ri_rs%particle_set(iatom)%r, ri_rs%particle_set(atom_P)%r, &
                                 cutoff_ri + grid_radius(iatom) + grid_atom_margin, cell, &
                                 sum_images, images_atom)) CYCLE
         DO l = ri_rs%grid_atom_boundaries(ilayout), ri_rs%grid_atom_boundaries(ilayout + 1) - 1
            IF (in_fit_sphere(ri_rs_grid_points(:, l), ri_rs%particle_set(atom_P)%r, cutoff_ri, &
                              cell, sum_images, images)) THEN
               n_local_grid = n_local_grid + 1
               IF (PRESENT(grid_idx)) grid_idx(n_local_grid) = l
            END IF
         END DO
      END DO

   END SUBROUTINE grid_points_in_fit_sphere

! **************************************************************************************************
!> \brief Whether the point a lies in the fit sphere of radius r about b,
!>          Γ-point:   min_t |pbc(a, b) + h t| ≤ r,   molecular:   |a − b| ≤ r .
!>        pbc(a, b) is the shortest of the 27 nearest images; the further images h t of
!>        pair_images (exact for distances ≤ r, see there) are tested only if it is outside.
!> \param a point (bohr)
!> \param b centre of the sphere (bohr)
!> \param radius r (bohr)
!> \param cell simulation cell
!> \param sum_images Γ-point path
!> \param images h t from fit_sphere_images for a radius ≥ r
!> \return .TRUE. if a is inside the sphere
! **************************************************************************************************
   FUNCTION in_fit_sphere(a, b, radius, cell, sum_images, images) RESULT(inside)
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: a, b
      REAL(KIND=dp), INTENT(IN)                          :: radius
      TYPE(cell_type), POINTER                           :: cell
      LOGICAL, INTENT(IN)                                :: sum_images
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: images
      LOGICAL                                            :: inside

      INTEGER                                            :: i_img
      REAL(KIND=dp), DIMENSION(3)                        :: displacement

      IF (.NOT. sum_images) THEN
         displacement = a - b
         inside = NORM2(displacement) <= radius
         RETURN
      END IF
      displacement = pbc(a, b, cell)
      inside = NORM2(displacement) <= radius
      IF (inside .OR. SIZE(images, 2) == 1) RETURN
      displacement = pbc(a - b, cell)
      DO i_img = 1, SIZE(images, 2)
         inside = NORM2(displacement + images(:, i_img)) <= radius
         IF (inside) RETURN
      END DO

   END FUNCTION in_fit_sphere

! **************************************************************************************************
!> \brief Whether the AO functions of atom A can be non-zero in the fit sphere of atom P,
!>          d(R_A, R_P) ≤ r_AO^auto(A) + cutoff_ri(P)   (minimum-image distance for the Γ-point)
!> \param ri_rs RI-RS geometry and AO radii
!> \param atom_A AO atom A
!> \param atom_P RI atom P
!> \param cutoff_ri radius cutoff_ri(P) of the fit sphere
!> \param sum_images Γ-point path
!> \param images h t from fit_sphere_images for the radius cutoff_ri(P) + max_A r_AO^auto(A)
!> \return .TRUE. if A is a candidate
! **************************************************************************************************
   FUNCTION ao_atom_in_fit_sphere(ri_rs, atom_A, atom_P, cutoff_ri, sum_images, images) RESULT(candidate)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: atom_A, atom_P
      REAL(KIND=dp), INTENT(IN)                          :: cutoff_ri
      LOGICAL, INTENT(IN)                                :: sum_images
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: images
      LOGICAL                                            :: candidate

      candidate = in_fit_sphere(ri_rs%particle_set(atom_A)%r, ri_rs%particle_set(atom_P)%r, &
                                ri_rs%radius_ao_per_atom(atom_A) + cutoff_ri, ri_rs%cell, &
                                sum_images, images)

   END FUNCTION ao_atom_in_fit_sphere

! **************************************************************************************************
!> \brief Record the memory of an RI-RS fit: dense D_ll', AO values ϕ_μ(r_l) and d_lP with one copy
!>        per thread. The single-rank estimate is an upper bound for a distributed solve.
!> \param ri_rs owned fitting statistics, reset with the representation
!> \param n_grid number of fitting grid rows, before screening when obtained by classification
!> \param n_ao number of AO columns
!> \param n_ri number of RHS columns
!> \param peak_bytes optional single-rank estimate used by solver classification
! **************************************************************************************************
   SUBROUTINE record_fit_memory(ri_rs, n_grid, n_ao, n_ri, peak_bytes)
!$    USE OMP_LIB, ONLY: omp_get_max_threads
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      INTEGER, INTENT(IN)                                :: n_grid, n_ao, n_ri
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: peak_bytes

      INTEGER                                            :: nthreads
      REAL(KIND=dp)                                      :: ng, peak

      nthreads = 1
!$    nthreads = omp_get_max_threads()
      ng = REAL(n_grid, dp)
      peak = 8.0_dp*ng*ng + 8.0_dp*ng*REAL(n_ao, dp) + &
             8.0_dp*ng*REAL(n_ri, dp)*REAL(1 + nthreads, dp)
      ri_rs%fit_max_grid = MAX(ri_rs%fit_max_grid, n_grid)
      ri_rs%fit_peak_bytes = MAX(ri_rs%fit_peak_bytes, peak)
      IF (PRESENT(peak_bytes)) peak_bytes = peak
   END SUBROUTINE record_fit_memory

! **************************************************************************************************
!> \brief Prints the fitting memory bound before allocating the local d_lP and D_ll'.
!> \param ri_rs recorded fitting sizes and output unit
!> \param mem_avail_GB available memory per rank, measured collectively by the caller
! **************************************************************************************************
   SUBROUTINE print_fit_memory_estimate(ri_rs, mem_avail_GB)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), INTENT(IN)                          :: mem_avail_GB

      CHARACTER(LEN=max_line_length)                     :: msg
      REAL(KIND=dp)                                      :: mem_D_ll_GB, mem_Zlp_peak_GB

      mem_D_ll_GB = 8.0_dp*REAL(ri_rs%fit_max_grid, dp)**2*1.0E-9_dp
      mem_Zlp_peak_GB = ri_rs%fit_peak_bytes*1.0E-9_dp
      IF (ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs%unit_nr, '(T2,A)') 'RI-RS fitting memory estimate per MPI process:'
         WRITE (ri_rs%unit_nr, '(T4,A,T69,F9.2,A)') &
            'Available memory per process (system)', mem_avail_GB, ' GB'
         WRITE (ri_rs%unit_nr, '(T4,A,T69,F9.2,A)') &
            'Required for Z_lP fit (D_ll''+phi+RHS, single-rank bound)', mem_Zlp_peak_GB, ' GB'
         WRITE (ri_rs%unit_nr, '(T4,A,T69,I12)') &
            'Largest fitting-grid number of grid points:', ri_rs%fit_max_grid
         WRITE (ri_rs%unit_nr, '(T4,A,T69,F9.2,A)') &
            'Largest dense D_ll'' matrix:', mem_D_ll_GB, ' GB'
         WRITE (ri_rs%unit_nr, '(A)') ' '
         CALL m_flush(ri_rs%unit_nr)
      END IF

      IF (mem_avail_GB > 0.0_dp .AND. mem_Zlp_peak_GB > mem_avail_GB) THEN
         WRITE (msg, '(A,F0.2,A,F0.2,A)') &
            "The estimated peak memory of the Z_lP solve, ", mem_Zlp_peak_GB, &
            " GB per process, exceeds the available ", mem_avail_GB, &
            " GB. The dense D_ll' matrix scales as n_local_grid^2; "// &
            "the estimate assumes a single-rank solve. Localized fits may distribute the D_ll' "// &
            "matrix over a ScaLAPACK subgroup. Use fewer MPI ranks per node if more memory "// &
            "per rank is needed."
         CPWARN(TRIM(msg))
      END IF
   END SUBROUTINE print_fit_memory_estimate

END MODULE ri_rs_setup
