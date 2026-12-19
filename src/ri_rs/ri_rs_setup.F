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
   USE ri_rs_grid_optimization,         ONLY: scatter_Z_lP_blocks,&
                                              solve_Z_lP_of_cluster,&
                                              store_Z_lP_columns,&
                                              translation_equivalent_atom_images,&
                                              z_lp_block_buffer_type
   USE ri_rs_grid_setup,                ONLY: setup_ri_rs_grid
   USE ri_rs_three_centre_integrals,    ONLY: three_centre_context_create,&
                                              three_centre_context_release,&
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

   PUBLIC :: build_ri_rs_grid_and_Z_lP_gamma

   ! Fitted Z_lP columns of one atom on the sphere rows grid_idx, kept for its translated images
   TYPE z_lp_fit_type
      INTEGER                                            :: atom = 0
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: grid_idx
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Z
   END TYPE z_lp_fit_type

CONTAINS

! **************************************************************************************************
!> \brief Populate the RI-RS grid, AO collocation and auxiliary fitting coefficients once.
!>        In a periodic cell, ϕ_μ(r_l) and Z_lP use the same image sums: all AO images within the
!>        AO radius r_AO.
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
!>        uses the reference functions of P and d_lp = Σ_P d_lP U_Pp.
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
!>        If a Z_lP restart file exists (ri_rs%Z_lP_exists; never set for the RI-RS RPA and HFX), it
!>        is read instead and the solve is skipped, except with AUTO_RI: the file does not record
!>        the contraction U_Pp, so Z_lP is fitted again. A file whose grid or RI blocks differ
!>        from those of this run aborts the run.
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

      INTEGER :: atom_j_mepos, atom_j_stride, atom_P, G, handle, i_blk, iatom, idx, iphase, j, &
         max_ao_size, my_group, n_big, n_done, n_fits, n_groups, n_loc_ri, n_local_grid, &
         n_my_atoms, n_ref_ri, n_small, n_trans, natom, npcol_phi, num_grid_chunks, phase_hi, &
         rank_fit_max
      INTEGER, ALLOCATABLE, DIMENSION(:) :: ao_atoms, ao_col_start, big_list, local_grid_idx, &
         my_atoms_A, my_atoms_B, n_local_grid_atom, ref_blk_sizes, row_offset, small_list
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: trans_images
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_dist_ri, r_blk_sizes, &
                                                            r_blk_sizes_read, ri_blk_sizes, &
                                                            ri_blk_sizes_read, row_dist_grid
      LOGICAL                                            :: do_scatter, same_blocks, use_dist
      LOGICAL, ALLOCATABLE                               :: ao_nonzero(:, :), fit_atom(:)
      REAL(KIND=dp)                                      :: cutoff_ri, item_start_time, r_c, t1, &
                                                            t_fit_max, t_fit_mean, t_fit_rank
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cutoff_ri_per_atom
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: d_lp_local, d_lp_opt, phi_local, U_Pp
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

      ! Z_lP of a restart file: not with AUTO_RI, whose contraction U_Pp the file does not record
      ! (a file of another AUTO_RI%RI_AO_RATIO can have the same blocks)
      IF (ri_rs%Z_lP_exists .AND. .NOT. auto_ri%enabled) THEN
         CALL dbcsr_binary_read(filepath=TRIM(restart_prefix)//"Z_lP.matrix", &
                                distribution=dist_Z, &
                                matrix_new=mat_Z_lP)
         ! the file must have the grid blocks (rows) and the RI atom blocks (columns) of this run;
         ! another number of blocks already stops dbcsr_binary_read (blocking vs. distribution)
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
         !    with C the atom of grid row l. Only representatives are fitted. AUTO_RI contracts
         !    the RI functions of every atom separately and therefore fits every atom.
         ! =========================================================================
         IF (periodic_images .AND. .NOT. auto_ri%enabled) THEN
            CALL translation_equivalent_atom_images(ri_rs, trans_images)
         ELSE
            ALLOCATE (trans_images(natom, 1))
            trans_images(:, 1) = [(iatom, iatom=1, natom)]
         END IF
         n_trans = SIZE(trans_images, 2)
         ALLOCATE (fit_atom(natom))
         DO iatom = 1, natom
            fit_atom(iatom) = MINVAL(trans_images(iatom, :)) == iatom
         END DO

         ! =========================================================================
         ! 3. PER-ATOM SOLVER CLASSIFICATION
         !    Split the fitted atoms into "small" (single-rank LAPACK, Phase A) and "big"
         !    (distributed ScaLAPACK over subgroups of G ranks, Phase B) by comparing
         !    each atom's estimated solve peak memory against the measured budget.
         !    With translation orbits, fewer atoms than ranks are all solved in Phase B.
         ! =========================================================================
         CALL classify_z_lp_atoms(ri_rs, ri_rs_grid_points, cutoff_ri_per_atom, ref_blk_sizes, &
                                  fit_atom, n_trans > 1, n_local_grid_atom, small_list, n_small, &
                                  big_list, n_big, G, periodic_images)

         ! LPT scheduling: sort the atoms of each phase by estimated solve cost
         ! (n_local_grid³, Cholesky-dominated) and greedily assign to the least-loaded
         ! rank (Phase A) / subgroup (Phase B).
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

         ! Atoms this rank will process across both phases for rank-0 progress
         n_my_atoms = SIZE(my_atoms_A) + SIZE(my_atoms_B)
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
               IF (n_loc_ri == 0) CYCLE
               n_ref_ri = ref_blk_sizes(atom_P)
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
               ! B. Right-hand side  d_lP = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|P).
               ! ---------------------------------------------------------------------
               ALLOCATE (d_lp_local(n_local_grid, n_ref_ri))
               d_lp_local = 0.0_dp

               CALL compute_d_lp(ri_rs, ctx_3c, phi_local, ao_atoms, ao_col_start, ao_nonzero, d_lp_local, n_local_grid, &
                                 n_ref_ri, atom_P, max_ao_size, atom_j_mepos, atom_j_stride, periodic_images)

               DEALLOCATE (ao_atoms, ao_col_start, ao_nonzero)

               ! Reduce per-subgroup-rank partials into the replicated d_lp_local.
               ! Skipped for BLAS path: each rank has the full sum locally.
               IF (use_dist) THEN
                  CALL para_env_sub%sum(d_lp_local)
               END IF
               IF (auto_ri%enabled) THEN
                  CALL auto_ri_contraction_of_atom(auto_ri, atom_P, U_Pp)
                  ALLOCATE (d_lp_opt(n_local_grid, n_loc_ri))
                  CALL dgemm('N', 'N', n_local_grid, n_loc_ri, n_ref_ri, 1.0_dp, d_lp_local, &
                             n_local_grid, U_Pp, n_ref_ri, 0.0_dp, d_lp_opt, n_local_grid)
                  CALL MOVE_ALLOC(d_lp_opt, d_lp_local)
                  DEALLOCATE (U_Pp)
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
                  CALL store_Z_lP_columns(z_lp_buf, d_lp_local, local_grid_idx, n_local_grid, &
                                          n_loc_ri, atom_P, r_blk_sizes, row_offset, &
                                          eps_filter)
                  IF (n_trans > 1) THEN
                     n_fits = n_fits + 1
                     fits(n_fits)%atom = atom_P
                     CALL MOVE_ALLOC(local_grid_idx, fits(n_fits)%grid_idx)
                     CALL MOVE_ALLOC(d_lp_local, fits(n_fits)%Z)
                  END IF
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

         DEALLOCATE (cutoff_ri_per_atom)
         DEALLOCATE (small_list, big_list)

         CALL three_centre_context_release(ctx_3c)

         IF (n_trans > 1) THEN
            CALL copy_Z_lP_to_images(ri_rs, eps_filter, z_lp_buf, fits, n_fits, trans_images, ri_blk_sizes, &
                                     r_blk_sizes, row_offset)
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
!> \param ri_rs RI-RS grid layout, ranks and output unit
!> \param eps_filter filter threshold of Z_lP
!> \param z_lp_buf local block buffer
!> \param fits fits held by this rank
!> \param n_fits number of fits held by this rank
!> \param trans_images atom maps of the translations; column 1 is the identity
!> \param ri_blk_sizes ...
!> \param r_blk_sizes ...
!> \param row_offset ...
! **************************************************************************************************
   SUBROUTINE copy_Z_lP_to_images(ri_rs, eps_filter, z_lp_buf, fits, n_fits, trans_images, ri_blk_sizes, &
                                  r_blk_sizes, row_offset)

      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      TYPE(z_lp_block_buffer_type), INTENT(INOUT)        :: z_lp_buf
      TYPE(z_lp_fit_type), DIMENSION(:), INTENT(IN)      :: fits
      INTEGER, INTENT(IN)                                :: n_fits
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: trans_images
      INTEGER, DIMENSION(:), INTENT(IN)                  :: ri_blk_sizes, r_blk_sizes, row_offset

      CHARACTER(LEN=*), PARAMETER :: routineN = 'copy_Z_lP_to_images'

      INTEGER                                            :: atom_C, handle, i, i_fit, i_task, iatom, &
                                                            ilayout, it, j, n_loc, n_ri, natom, &
                                                            owner_rank, rep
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
         n_ri = ri_blk_sizes(rep)
         i_fit = 0
         n_loc = 0
         IF (owner_rank == para_env%mepos) THEN
            DO i_fit = 1, n_fits
               IF (fits(i_fit)%atom == rep) EXIT
            END DO
            n_loc = SIZE(fits(i_fit)%grid_idx)
         END IF
         CALL para_env%bcast(n_loc, owner_rank)
         ALLOCATE (grid_idx(n_loc), Z(n_loc, n_ri))
         IF (owner_rank == para_env%mepos) THEN
            grid_idx(:) = fits(i_fit)%grid_idx
            Z(:, :) = fits(i_fit)%Z
         END IF
         CALL para_env%bcast(grid_idx, owner_rank)
         CALL para_env%bcast(Z, owner_rank)

         ALLOCATE (image_idx(n_loc), perm(n_loc), Z_image(n_loc, n_ri))
         DO it = 2, SIZE(trans_images, 2)
            i_task = i_task + 1
            IF (MOD(i_task - 1, para_env%num_pe) /= para_env%mepos) CYCLE
            DO i = 1, n_loc
               atom_C = atom_of_row(grid_idx(i))
               image_idx(i) = grid_idx(i) - first_row(atom_C) + first_row(trans_images(atom_C, it))
            END DO
            ! store_Z_lP_columns walks the rows in ascending order
            CALL sort(image_idx, n_loc, perm)
            DO j = 1, n_ri
               Z_image(:, j) = Z(perm, j)
            END DO
            CALL store_Z_lP_columns(z_lp_buf, Z_image, image_idx, n_loc, n_ri, trans_images(rep, it), &
                                    r_blk_sizes, row_offset, eps_filter)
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
!>        OMP-threaded over unordered AO-atom pairs: build (μ ν|P) in the reference cell,
!>        or sum (μ_R ν_S|P_0) over all images in range for the Γ-point. Contract grid-chunked pair
!>        densities into a thread-private d_lp partial, then reduce the partials into d_lp.
!>        The shared integral context caches Libint/spherical-transform tables; each thread
!>        owns its integral workspace. three_centre_integrals_of_atom_triple_images skips
!>        negligible image triples with the kind-radius triangle screen.
!> \param ri_rs RI-RS settings with the cell
!> \param ctx shared three-center integral context
!> \param phi_val AO values on local-sphere grid rows and compact active-AO columns
!> \param ao_atoms global indices of the active AO atoms
!> \param ao_col_start first column of every active AO atom in the local ϕ_μ(r_l); last entry: n_AO + 1
!> \param ao_nonzero exact nonzero AO support on the retained grid rows
!> \param d_lp RHS (n_grid_total × n_loc_ri), zeroed by the caller and accumulated here
!> \param n_grid_total number of retained local-sphere grid rows
!> \param n_loc_ri number of RI functions on atom_P
!> \param atom_P RI atom fixed in the reference cell (0,0,0)
!> \param max_ao_size ...
!> \param atom_j_mepos ...
!> \param atom_j_stride ...
!> \param periodic_images sum the AO images with RI atom P fixed in the reference cell
! **************************************************************************************************
   SUBROUTINE compute_d_lp(ri_rs, ctx, phi_val, ao_atoms, ao_col_start, ao_nonzero, d_lp, n_grid_total, n_loc_ri, atom_P, &
                           max_ao_size, atom_j_mepos, atom_j_stride, periodic_images)

!$    USE OMP_LIB, ONLY: omp_get_num_threads, omp_get_thread_num

      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(three_centre_context_type), INTENT(IN)                   :: ctx
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi_val
      INTEGER, DIMENSION(:), INTENT(IN)                  :: ao_atoms, ao_col_start
      LOGICAL, DIMENSION(:, :), INTENT(IN)               :: ao_nonzero
      INTEGER, INTENT(IN)                                :: n_grid_total, n_loc_ri
      REAL(KIND=dp), INTENT(INOUT)                       :: d_lp(n_grid_total, n_loc_ri)
      INTEGER, INTENT(IN)                                :: atom_P, max_ao_size, atom_j_mepos, &
                                                            atom_j_stride
      LOGICAL, INTENT(IN)                                :: periodic_images

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_d_lp'
      INTEGER, PARAMETER                                 :: grid_chunk = 1024

      INTEGER :: atom_j, atom_k, c, handle, handle2, i_item, i_thr, j, jj, &
                 jk_idx, jsize, jstart, k, kk, ksize, kstart, l, l0, my_thr, n_ll, n_items, &
                 n_thr, point, ri, thr_min
      INTEGER, ALLOCATABLE                               :: grid_index(:), item_order(:), &
                                                            item_thread(:), n_rows_item(:)
      REAL(KIND=dp), ALLOCATABLE                         :: item_cost(:), neg_cost(:), thread_load(:)
      LOGICAL                                            :: any_kept
      REAL(KIND=dp)                                      :: pair_factor, phi_k
      REAL(KIND=dp), ALLOCATABLE                         :: grid_result(:, :), int_3c_prv(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: d_lp_prv, int_2d_prv, rho_chunk
      TYPE(three_centre_workspace_type)                                :: ws

      CALL timeset(routineN, handle)
      n_items = SIZE(ao_atoms)
      ALLOCATE (item_cost(n_items), item_order(n_items), item_thread(n_items), n_rows_item(n_items), &
                neg_cost(n_items))
      DO jj = 1, n_items
         n_rows_item(jj) = COUNT(ao_nonzero(:, jj))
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
      !$OMP SHARED(ri_rs, ctx, phi_val, ao_atoms, ao_col_start, ao_nonzero, d_lp, &
      !$OMP        n_grid_total, n_loc_ri, atom_P, max_ao_size, &
      !$OMP        atom_j_mepos, atom_j_stride, periodic_images, n_items, item_cost, item_order, &
      !$OMP        item_thread, thread_load, neg_cost) &
      !$OMP PRIVATE(grid_index, grid_result, n_ll, point, pair_factor, phi_k, &
      !$OMP         jj, kk, atom_j, atom_k, c, handle2, j, jk_idx, jsize, jstart, k, ksize, kstart, &
      !$OMP         l, l0, ri, d_lp_prv, int_2d_prv, rho_chunk, int_3c_prv, ws, any_kept, &
      !$OMP         i_thr, my_thr, n_thr, i_item, thr_min)

      ! The integral context is shared; all scratch arrays and the accumulating RHS are thread-private.
      ! The grid point is the column index of rho_chunk, grid_result and the partial d_lp_prv(P, l),
      ! so that ρ is built and d_Pl accumulated with unit stride.
      CALL three_centre_workspace_create(ws, ctx)
      ALLOCATE (int_3c_prv(max_ao_size, max_ao_size, n_loc_ri))
      ALLOCATE (int_2d_prv(n_loc_ri, max_ao_size*max_ao_size))
      ALLOCATE (rho_chunk(max_ao_size*max_ao_size, grid_chunk))
      ALLOCATE (d_lp_prv(n_loc_ri, n_grid_total))
      ALLOCATE (grid_index(n_grid_total), grid_result(n_loc_ri, grid_chunk))
      d_lp_prv(:, :) = 0.0_dp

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
      ! Skip only exact-zero pair-grid support, without a new screening threshold.
      DO jj = 1, n_items
         IF (item_thread(jj) /= my_thr) CYCLE
         atom_j = ao_atoms(jj)
         IF (MOD(atom_j - 1, atom_j_stride) /= atom_j_mepos) CYCLE
         DO kk = jj, SIZE(ao_atoms)
            atom_k = ao_atoms(kk)
            jstart = ao_col_start(jj)
            kstart = ao_col_start(kk)
            jsize = ao_col_start(jj + 1) - jstart
            ksize = ao_col_start(kk + 1) - kstart

            n_ll = 0
            DO point = 1, n_grid_total
               IF (.NOT. (ao_nonzero(point, jj) .AND. ao_nonzero(point, kk))) CYCLE
               n_ll = n_ll + 1
               grid_index(n_ll) = point
            END DO
            IF (n_ll == 0) CYCLE
            ! (μν|P) = (νμ|P): distinct atom pairs contribute twice.
            pair_factor = 1.0_dp
            IF (atom_j /= atom_k) pair_factor = 2.0_dp

            ! For the Γ-point, sum (μ_R ν_S|P_0); the molecular path has only R=S=0.
            ! AO exchange symmetry applies to the complete image sum, so the same
            ! unordered atom pairs and pair_factor are used in both paths.
            ! The kind-radius triangle screen rejects image triples beyond the integral cutoff.
            int_3c_prv(1:jsize, 1:ksize, 1:n_loc_ri) = 0.0_dp
            CALL three_centre_integrals_of_atom_triple_images( &
               int_3c_prv(1:jsize, 1:ksize, 1:n_loc_ri), ctx, ws, atom_j, atom_k, atom_P, &
               periodic_images, any_kept)
            IF (.NOT. any_kept) CYCLE

            ! (μν|P) as an n_RI x (jsize ksize) matrix with combined AO index (ν-1)*jsize + μ.
            DO k = 1, ksize
               DO j = 1, jsize
                  jk_idx = (k - 1)*jsize + j
                  int_2d_prv(1:n_loc_ri, jk_idx) = int_3c_prv(j, k, 1:n_loc_ri)
               END DO
            END DO

            ! Pair density ρ(μν, l) = ϕ_μ(r_l) ϕ_ν(r_l) in grid chunks, contracted on the fly:
            ! d_Pl += Σ_μν (μν|P) ρ(μν, l), with the atom-pair multiplicity included in pair_factor.
            DO l0 = 1, n_ll, grid_chunk
               c = MIN(grid_chunk, n_ll - l0 + 1)
               DO l = 1, c
                  point = grid_index(l0 + l - 1)
                  DO k = 1, ksize
                     phi_k = phi_val(point, kstart + k - 1)
                     DO j = 1, jsize
                        rho_chunk((k - 1)*jsize + j, l) = phi_val(point, jstart + j - 1)*phi_k
                     END DO
                  END DO
               END DO
               CALL timeset(routineN//"_dgemm", handle2)
               CALL dgemm("N", "N", n_loc_ri, c, jsize*ksize, &
                          pair_factor, int_2d_prv, n_loc_ri, &
                          rho_chunk, max_ao_size*max_ao_size, &
                          0.0_dp, grid_result, n_loc_ri)
               DO l = 1, c
                  point = grid_index(l0 + l - 1)
                  d_lp_prv(1:n_loc_ri, point) = d_lp_prv(1:n_loc_ri, point) + grid_result(1:n_loc_ri, l)
               END DO
               CALL timestop(handle2)
            END DO
         END DO
      END DO
      !$OMP BARRIER

      ! Reduce once per thread in thread order, d_lp = ((d_lp_prv(0) + d_lp_prv(1)) + ...), so
      ! that the sum is reproducible. Distributed fits subsequently sum the rank partials in the subgroup.
      DO i_thr = 0, n_thr - 1
         IF (i_thr == my_thr) THEN
            DO ri = 1, n_loc_ri
               d_lp(1:n_grid_total, ri) = d_lp(1:n_grid_total, ri) + d_lp_prv(ri, 1:n_grid_total)
            END DO
         END IF
         !$OMP BARRIER
      END DO

      DEALLOCATE (int_3c_prv, int_2d_prv, rho_chunk, d_lp_prv, grid_index, grid_result)
      CALL three_centre_workspace_release(ws)

      !$OMP END PARALLEL

      DEALLOCATE (item_cost, item_order, item_thread, n_rows_item, thread_load, neg_cost)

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
!>                  + 8*n_local_grid(P)*n_RI(P)*(1+n_threads)   (d_lp + OMP partials)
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
!> \param ri_blk_sizes per-atom ...
!> \param fit_atom atoms that are fitted; the others are left out
!> \param share_ranks spread fewer fitted atoms than ranks over rank subgroups
!> \param n_local_grid_atom sphere size of the fitted atoms (0 for the others)
!> \param small_list ...
!> \param n_small ...
!> \param big_list ...
!> \param n_big ...
!> \param G ...
!> \param periodic_images use minimum-image distances for the Γ-point integration domain
! **************************************************************************************************
   SUBROUTINE classify_z_lp_atoms(ri_rs, ri_rs_grid_points, cutoff_ri_per_atom, ri_blk_sizes, &
                                  fit_atom, share_ranks, n_local_grid_atom, small_list, n_small, &
                                  big_list, n_big, G, periodic_images)

!$    USE OMP_LIB, ONLY: omp_get_max_threads

      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: ri_rs_grid_points

      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: cutoff_ri_per_atom
      INTEGER, DIMENSION(:), INTENT(IN)                  :: ri_blk_sizes
      LOGICAL, DIMENSION(:), INTENT(IN)                  :: fit_atom
      LOGICAL, INTENT(IN)                                :: share_ranks
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: n_local_grid_atom, small_list, big_list
      INTEGER, INTENT(OUT)                               :: n_small, n_big, G
      LOGICAL, INTENT(IN), OPTIONAL :: periodic_images
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'classify_z_lp_atoms'

      INTEGER                                            :: handle

      ! Conservative fraction of measured available memory usable per rank for the Z_lP
      REAL(KIND=dp), PARAMETER                           :: mem_safety = 0.8_dp

      ! ScaLAPACK/BLACS index the per-rank local block-cyclic slice (~n_local_grid²/G
      ! elements) with 32-bit integers; keep it safely below 2^31 or pdpotrf segfaults.
      REAL(KIND=dp), PARAMETER                           :: scalapack_loc_limit = 2.0E9_dp

      INTEGER                                            :: G_atom, G_int32, l, n_ao_used_atom, &
                                                            n_grid_total, n_local_grid, natom, &
                                                            nthreads_cls, P_loop_atom
      REAL(KIND=dp)                                      :: budget_bytes, cutoff_ri, dlp_bytes, &
                                                            mem_avail_GB, ng, nri, peak_bytes, &
                                                            phi_bytes
      LOGICAL :: sum_images
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: images
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      sum_images = .FALSE.
      IF (PRESENT(periodic_images)) sum_images = periodic_images

      para_env => ri_rs%para_env
      particle_set => ri_rs%particle_set
      natom = ri_rs%n_atom
      n_grid_total = ri_rs%n_grid_points
      CPASSERT(SIZE(ri_rs_grid_points, 2) == n_grid_total)

      ! Per-atom sphere size: n_local_grid(P) = number of l with |r_l - R_P| <= cutoff_ri(P).
      ! It sets both the memory of D_ll' (n_local_grid²) and the solve
      ! cost (~n_local_grid³), so it drives classification and the LPT load balancing.
      ALLOCATE (n_local_grid_atom(natom), small_list(natom), big_list(natom))
      n_local_grid_atom(:) = 0
      DO P_loop_atom = 1, natom
         IF (.NOT. fit_atom(P_loop_atom)) CYCLE
         cutoff_ri = cutoff_ri_per_atom(P_loop_atom)
         CALL fit_sphere_images(ri_rs%cell, cutoff_ri, sum_images, images)
         n_local_grid = 0
         DO l = 1, n_grid_total
            IF (in_fit_sphere(ri_rs_grid_points(:, l), particle_set(P_loop_atom)%r, cutoff_ri, &
                              ri_rs%cell, sum_images, images)) n_local_grid = n_local_grid + 1
         END DO
         n_local_grid_atom(P_loop_atom) = n_local_grid
         DEALLOCATE (images)
      END DO

      nthreads_cls = 1
!$    nthreads_cls = omp_get_max_threads()
      CALL mp_mem_avail_per_rank_GB(ri_rs%para_env, mem_avail_GB)  ! collective over all ranks
      budget_bytes = mem_safety*mem_avail_GB*1.0E9_dp

      n_small = 0
      n_big = 0
      G = 1
      G_atom = 1              ! max G a big atom needs (memory + ScaLAPACK int32 floor)
      IF (mem_avail_GB <= 0.0_dp .AND. ri_rs%unit_nr > 0) THEN
         CPWARN("RI-RS Z_lP: no meminfo; single-rank solve for all atoms")
      END IF
      DO P_loop_atom = 1, natom
         IF (.NOT. fit_atom(P_loop_atom)) CYCLE
         ng = REAL(n_local_grid_atom(P_loop_atom), dp)
         nri = REAL(ri_blk_sizes(P_loop_atom), dp)
         CALL get_n_ao_in_sphere(ri_rs, P_loop_atom, &
                                 cutoff_ri_per_atom(P_loop_atom), n_ao_used_atom, sum_images)
         CALL record_fit_memory(ri_rs, n_local_grid_atom(P_loop_atom), &
                                n_ao_used_atom, ri_blk_sizes(P_loop_atom), peak_bytes)
         IF (mem_avail_GB <= 0.0_dp .OR. peak_bytes <= budget_bytes) THEN
            n_small = n_small + 1
            small_list(n_small) = P_loop_atom
         ELSE
            n_big = n_big + 1
            big_list(n_big) = P_loop_atom
            phi_bytes = 8.0_dp*ng*REAL(n_ao_used_atom, dp)
            dlp_bytes = 8.0_dp*ng*nri*REAL(1 + nthreads_cls, dp)
            ! Bound both memory and ScaLAPACK's 32-bit local indexing.
            G_int32 = CEILING(ng*ng/scalapack_loc_limit)
            G_atom = MAX(G_atom, G_int32, &
                         CEILING(8.0_dp*ng*ng/MAX(budget_bytes - phi_bytes - dlp_bytes, 1.0_dp)))
         END IF
      END DO
      CALL print_fit_memory_estimate(ri_rs, mem_avail_GB)
      IF (share_ranks .AND. n_small + n_big < para_env%num_pe) THEN
         ! Fewer fits than ranks (translation orbits): subgroups of G >= num_pe/n_fit ranks.
         G_atom = MAX(G_atom, para_env%num_pe/(n_small + n_big))
         big_list(n_big + 1:n_big + n_small) = small_list(1:n_small)
         n_big = n_big + n_small
         n_small = 0
      END IF
      IF (n_big > 0) THEN
         IF (G_atom > para_env%num_pe) THEN
            CALL cp_abort(__LOCATION__, &
                          "RI-RS Z_lP: an atom is too large to fit even when "// &
                          "distributed over all ranks. Add nodes, use fewer MPI ranks "// &
                          "per node, lower CUTOFF_RADIUS_RI, or raise EPS_FILTER "// &
                          "for more grid screening.")
         END IF
         G = MIN(MAX(G_atom, 2), para_env%num_pe)
      END IF

      CALL timestop(handle)

   END SUBROUTINE classify_z_lp_atoms

! **************************************************************************************************
!> \brief Number of AO basis functions that can be non-zero inside the RI-RS integration sphere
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

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_n_ao_in_sphere'

      INTEGER                                            :: handle, ri_atom
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: images

      CALL timeset(routineN, handle)

      CALL fit_sphere_images(ri_rs%cell, cutoff_ri + MAXVAL(ri_rs%radius_ao_per_atom), &
                             periodic_images, images)
      n_ao_used = 0
      DO ri_atom = 1, ri_rs%n_atom
         IF (.NOT. ao_atom_in_fit_sphere(ri_rs, ri_atom, atom_P, cutoff_ri, periodic_images, images)) CYCLE
         n_ao_used = n_ao_used + ri_rs%sizes_AO(ri_atom)
      END DO

      CALL timestop(handle)

   END SUBROUTINE get_n_ao_in_sphere

! **************************************************************************************************
!> \brief Builds the sphere-local AO matrix phi_local(l, μ) = ϕ_μ(r_l) for one RI atom P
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
! **************************************************************************************************
   SUBROUTINE build_phi_on_sphere(ri_rs, eps_filter, ri_rs_grid_points, &
                                  atom_P, cutoff_ri, local_grid_idx, n_local_grid, &
                                  phi_local, ao_atoms, ao_col_start, periodic_images, ao_nonzero)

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

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_phi_on_sphere'

      INTEGER                                            :: col_end, col_start, handle, iactive, j, &
                                                            k, l, loc_idx, n_active, n_ao_used, &
                                                            n_grid_total, n_keep, ri_atom
      INTEGER, ALLOCATABLE                               :: atom_candidates(:), grid_candidates(:)
      LOGICAL                                            :: sum_images
      REAL(KIND=dp)                                      :: r2_threshold
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: w_pt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: images, phi_keep, sphere_grid
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      sum_images = .FALSE.
      IF (PRESENT(periodic_images)) sum_images = periodic_images

      cell => ri_rs%cell
      particle_set => ri_rs%particle_set
      ! AUTO_RI may pass only the global grid points needed for the current atom block.
      n_grid_total = SIZE(ri_rs_grid_points, 2)

      CALL fit_sphere_images(cell, cutoff_ri, sum_images, images)
      ALLOCATE (grid_candidates(n_grid_total))
      n_local_grid = 0
      DO l = 1, n_grid_total
         IF (in_fit_sphere(ri_rs_grid_points(:, l), particle_set(atom_P)%r, cutoff_ri, cell, &
                           sum_images, images)) THEN
            n_local_grid = n_local_grid + 1
            grid_candidates(n_local_grid) = l
         END IF
      END DO
      ALLOCATE (local_grid_idx(n_local_grid), SOURCE=grid_candidates(:n_local_grid))
      DEALLOCATE (grid_candidates, images)

      ALLOCATE (sphere_grid(3, n_local_grid))
      DO loc_idx = 1, n_local_grid
         sphere_grid(:, loc_idx) = ri_rs_grid_points(:, local_grid_idx(loc_idx))
      END DO

      ! Keep atoms in global order; the columns of ϕ_μ(r_l) are contiguous within each active atom.
      CALL fit_sphere_images(cell, cutoff_ri + MAXVAL(ri_rs%radius_ao_per_atom), sum_images, images)
      ALLOCATE (atom_candidates(ri_rs%n_atom))
      n_active = 0
      DO ri_atom = 1, ri_rs%n_atom
         IF (.NOT. ao_atom_in_fit_sphere(ri_rs, ri_atom, atom_P, cutoff_ri, sum_images, images)) CYCLE
         IF (ri_rs%sizes_AO(ri_atom) < 1) CYCLE
         n_active = n_active + 1
         atom_candidates(n_active) = ri_atom
      END DO
      ALLOCATE (ao_atoms(n_active), SOURCE=atom_candidates(:n_active))
      DEALLOCATE (atom_candidates, images)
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
