!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Atom-centred RI-RS grids: first grid by Cholesky selection of Lebedev points,
!>        least-squares fit of Z_lP for an atomic cluster, L-BFGS optimisation of the grid points.
!> \par History
!>      09.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE ri_rs_grid_optimization
   USE OMP_LIB,                         ONLY: omp_get_num_threads
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_finalize,&
                                              dbcsr_get_info,&
                                              dbcsr_get_stored_coordinates,&
                                              dbcsr_put_block,&
                                              dbcsr_type
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose,&
                                              cp_fm_cholesky_solve
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_get,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_type
   USE cp_lbfgs,                        ONLY: setulb
   USE input_constants,                 ONLY: do_gapw_log
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              dp_size,&
                                              int_8
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              lebedev_grid
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE mathlib,                         ONLY: diamat_all
   USE message_passing,                 ONLY: mp_comm_split_type_shared,&
                                              mp_comm_type,&
                                              mp_mem_avail_per_rank_GB,&
                                              mp_para_env_release,&
                                              mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE qs_grid_atom,                    ONLY: allocate_grid_atom,&
                                              create_grid_atom,&
                                              deallocate_grid_atom,&
                                              grid_atom_type
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_grid_atomic_clusters,      ONLY: atoms_of_ri_rs_cluster,&
                                              collect_cluster_grid_points,&
                                              filter_grid_to_voronoi
   USE ri_rs_three_centre_integrals,    ONLY: three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_integrals_of_atom_triple,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release
   USE ri_rs_types,                     ONLY: atom_ao_block_type,&
                                              ri_rs_atomic_grid_type,&
                                              ri_rs_env,&
                                              rows_of_rank,&
                                              three_centre_context_type,&
                                              three_centre_workspace_type
   USE string_utilities,                ONLY: uppercase
   USE util,                            ONLY: locate
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: optimize_ri_rs_grid, select_ri_rs_grid_by_cholesky, rs_ao_ratio_of_kind, &
             translation_equivalent_atom_images, ri_rs_fit_error_and_grid_gradient, &
             solve_Z_lP_of_cluster, store_Z_lP_columns, scatter_Z_lP_blocks, &
             z_lp_block_buffer_type, jacobi_scale_of_ri_rs_fit, &
             factorize_ri_rs_fit_matrix, create_ri_rs_fit_rhs, scale_rows_by_diag

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_grid_optimization'

   ! Share of the available memory (in GB of 1.0E9 bytes) for the cluster integrals.
   REAL(KIND=dp), PARAMETER :: integral_memory_share = 0.8_dp, bytes_per_GB = 1.0E9_dp
   REAL(KIND=dp), PARAMETER, PRIVATE :: jacobi_floor = 1.0E-16_dp
   ! Largest fit matrix K of the grid optimization that every rank factors itself (LAPACK).
   INTEGER, PARAMETER, PRIVATE :: max_grid_points_of_replicated_K = 2000
   ! Part of Σ_μνP (μν|P)² that the grid optimization may leave out; far below the fit errors, typically 1E-8 to 1E-6.
   ! It only acts on the choice of the grid points: the final Z_lP are fitted to all RI functions.
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_neglected_ri_combinations = 1.0E-10_dp

   TYPE z_lp_block_buffer_type
      INTEGER                                            :: nblks = 0
      INTEGER                                            :: ndata = 0
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: rows, cols, sizes
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: data
   END TYPE z_lp_block_buffer_type

   TYPE, PRIVATE :: local_cluster_3c_integrals_type
      INTEGER, ALLOCATABLE                 :: atom_indices(:)
      REAL(KIND=dp), ALLOCATABLE           :: centers(:, :), Int_3c(:, :)
      REAL(KIND=dp)                        :: Int_3c_norm2
   END TYPE local_cluster_3c_integrals_type

CONTAINS

! **************************************************************************************************
!> \brief Initialize Lebedev grids and subsequently optimize their grid-point coordinates.
!> \param ri_rs ...
! **************************************************************************************************
   SUBROUTINE optimize_ri_rs_grid(ri_rs)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'optimize_ri_rs_grid'

      INTEGER                                            :: handle
      TYPE(cp_blacs_env_type), POINTER                   :: atom_blacs_env
      TYPE(local_cluster_3c_integrals_type), ALLOCATABLE :: cluster_3c_int(:)
      TYPE(mp_para_env_type), POINTER                    :: atom_env

      CALL timeset(routineN, handle)

      ! Validate all state and user input before the initialization consumes them.
      CALL validate_ri_rs_grid_optimization_input(ri_rs)

      ! setup Lebedev initial grid inside Voronoi volume, select points with Cholesky decomp.
      CALL select_ri_rs_grid_by_cholesky(ri_rs)

      ! Validate the initialized RI-RS state and report the start of the optimization.
      CALL prepare_ri_rs_grid_optimization(ri_rs)

      ! C_A contains atom images within R_cut; distribute (μν|P) within its MPI group.
      CALL build_cluster_3c_int(ri_rs, atom_env, cluster_3c_int)
      ! The fit matrix of a cluster is distributed block-cyclically over the ranks of its group.
      CALL cp_blacs_env_create(blacs_env=atom_blacs_env, para_env=atom_env)

      ! E_A = Σ_{μνP∈C_A} [(μν|P) - Σ_{l∈G_A} ϕ_μ(r_l) ϕ_ν(r_l) Z_lP^(A)]².
      ! Minimize E_loc(norm) = N_atom^(-1) Σ_A [E_A / Σ_{μνP∈C_A} |(μν|P)|²].
      CALL optimize_grid_coordinates(ri_rs, atom_env, atom_blacs_env, cluster_3c_int)
      CALL cp_blacs_env_release(atom_blacs_env)
      CALL mp_para_env_release(atom_env)

      CALL timestop(handle)

   END SUBROUTINE optimize_ri_rs_grid

! **************************************************************************************************
!> \brief Validate state and user input needed to initialize and optimize RI-RS grids.
!> \param ri_rs ...
! **************************************************************************************************
   SUBROUTINE validate_ri_rs_grid_optimization_input(ri_rs)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs

      INTEGER                                            :: iatom, ikind

      CPASSERT(ASSOCIATED(ri_rs%cell))
      CPASSERT(ASSOCIATED(ri_rs%particle_set))
      CPASSERT(ASSOCIATED(ri_rs%para_env))
      CPASSERT(ASSOCIATED(ri_rs%basis_set_AO))
      CPASSERT(ASSOCIATED(ri_rs%basis_set_RI))
      CPASSERT(ALLOCATED(ri_rs%sizes_AO))
      CPASSERT(SIZE(ri_rs%particle_set) == ri_rs%n_atom)
      CPASSERT(SIZE(ri_rs%sizes_AO) == ri_rs%n_atom)
      CPASSERT(SIZE(ri_rs%basis_set_AO) == SIZE(ri_rs%basis_set_RI))

      IF (ri_rs%grid_opt%rs_ao_ratio == 0.0_dp) THEN
         CPABORT("GRID_OPTIMIZATION%RS_AO_RATIO must be nonzero")
      END IF
      IF (ri_rs%grid_opt%cutoff_atomic_cluster == 0.0_dp) THEN
         CPABORT("GRID_OPTIMIZATION%CUTOFF_ATOMIC_CLUSTER must be nonzero")
      END IF
      IF (ri_rs%grid_opt%max_iter < 1) THEN
         CPABORT("GRID_OPTIMIZATION%MAX_ITER must be positive")
      END IF

      DO iatom = 1, ri_rs%n_atom
         ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         CPASSERT(ikind >= 1 .AND. ikind <= SIZE(ri_rs%basis_set_AO))
         CPASSERT(ASSOCIATED(ri_rs%basis_set_AO(ikind)%gto_basis_set))
         CPASSERT(ASSOCIATED(ri_rs%basis_set_RI(ikind)%gto_basis_set))
         IF (ri_rs%sizes_AO(iatom) < 1 .OR. &
             ri_rs%basis_set_RI(ikind)%gto_basis_set%nsgf < 1) THEN
            CPABORT("Every atom in GRID_OPTIMIZATION needs ORB and RI_AUX functions")
         END IF
      END DO
   END SUBROUTINE validate_ri_rs_grid_optimization_input

! **************************************************************************************************
!> \brief Validate initialized RI-RS state and announce the grid optimization.
!> \param ri_rs ...
! **************************************************************************************************
   SUBROUTINE prepare_ri_rs_grid_optimization(ri_rs)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs

      INTEGER                                            :: iatom, unit_nr

      CPASSERT(ALLOCATED(ri_rs%atomic_grids))
      CPASSERT(SIZE(ri_rs%atomic_grids) == ri_rs%n_atom)

      DO iatom = 1, ri_rs%n_atom
         CPASSERT(ALLOCATED(ri_rs%atomic_grids(iatom)%raw_points))
         CPASSERT(SIZE(ri_rs%atomic_grids(iatom)%raw_points, 1) == 3)
         CPASSERT(SIZE(ri_rs%atomic_grids(iatom)%raw_points, 2) > 0)
      END DO

      unit_nr = ri_rs%unit_nr
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(/,T2,A)') 'Started RI-RS grid optimization'
         CALL m_flush(unit_nr)
      END IF
   END SUBROUTINE prepare_ri_rs_grid_optimization

! **************************************************************************************************
!> \brief Evaluate the normalized local objective E_loc and its gradient for one L-BFGS trial vector.
!> \param grid_coordinates Flattened atom-relative grid coordinates.
!> \param atom_coordinate_offsets Starting coordinate offset for each atom.
!> \param ri_rs ...
!> \param atom_env ...
!> \param atom_blacs_env BLACS context of atom_env for the fit matrices
!> \param cluster_3c_int Rank-local cluster three-centre integrals.
!> \param normalized_error Mean normalized squared three-centre-integral error.
!> \param coordinate_gradient Optional derivative of normalized_error with respect to coordinates.
!> \param fit_successful Whether every local-cluster evaluation succeeded.
!> \param max_abs_error Optional largest absolute three-centre-integral error.
! **************************************************************************************************
   SUBROUTINE grid_objective(grid_coordinates, atom_coordinate_offsets, ri_rs, atom_env, &
                             atom_blacs_env, cluster_3c_int, normalized_error, &
                             coordinate_gradient, fit_successful, max_abs_error)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: grid_coordinates
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_coordinate_offsets
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      TYPE(cp_blacs_env_type), POINTER                   :: atom_blacs_env
      TYPE(local_cluster_3c_integrals_type), &
         DIMENSION(:), INTENT(IN)                        :: cluster_3c_int
      REAL(KIND=dp), INTENT(OUT)                         :: normalized_error
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT), OPTIONAL :: coordinate_gradient
      LOGICAL, INTENT(OUT)                               :: fit_successful
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: max_abs_error

      INTEGER                                            :: failed, icluster, ncenters
      LOGICAL                                            :: cluster_fit_successful
      REAL(KIND=dp)                                      :: cluster_normalized_error, largest_error
      REAL(KIND=dp), ALLOCATABLE                         :: errors(:)

      CALL unpack_lbfgs_grid_coordinates(grid_coordinates, atom_coordinate_offsets, &
                                         ri_rs%atomic_grids)
      IF (PRESENT(coordinate_gradient)) THEN
         CPASSERT(SIZE(coordinate_gradient) == SIZE(grid_coordinates))
         coordinate_gradient = 0.0_dp
      END IF
      largest_error = 0.0_dp
      ALLOCATE (errors(ri_rs%n_atom), SOURCE=0.0_dp)
      failed = 0
      DO icluster = 1, SIZE(cluster_3c_int)
         CALL evaluate_local_cluster(cluster_3c_int(icluster), ri_rs, atom_env, atom_blacs_env, &
                                     atom_coordinate_offsets, cluster_normalized_error, &
                                     cluster_fit_successful, coordinate_gradient, max_abs_error)
         IF (PRESENT(max_abs_error)) largest_error = MAX(largest_error, max_abs_error)
         IF (.NOT. cluster_fit_successful) THEN
            failed = 1
            EXIT
         END IF
         ! The cluster error is already summed over its RI columns. Its gradient is still rank-local.
         IF (atom_env%mepos == 0) errors(cluster_3c_int(icluster)%atom_indices(1)) = cluster_normalized_error
      END DO
      IF (PRESENT(max_abs_error)) max_abs_error = largest_error
      CALL ri_rs%para_env%max(failed)
      fit_successful = failed == 0
      IF (.NOT. fit_successful) THEN
         normalized_error = HUGE(normalized_error)
         IF (PRESENT(coordinate_gradient)) coordinate_gradient = 0.0_dp
         RETURN
      END IF
      ! E_loc(norm) = (1/N_c) Σ_A [E_A / Σ_{P ∈ A, μν ∈ C_A} |(μν|P)|²] over the N_c
      ! representatives A of the translation orbits: with tied grids E_{A+t} = E_A, so this is the
      ! average over all atoms.
      ncenters = SIZE(ri_rs%grid_opt%grid_centers)
      CALL ri_rs%para_env%sum(errors)
      normalized_error = SUM(errors)/REAL(ncenters, dp)
      IF (PRESENT(coordinate_gradient)) THEN
         CALL ri_rs%para_env%sum(coordinate_gradient)
         coordinate_gradient = coordinate_gradient/REAL(ncenters, dp)
      END IF
      IF (PRESENT(max_abs_error)) CALL ri_rs%para_env%max(max_abs_error)
   END SUBROUTINE grid_objective

! **************************************************************************************************
!> \brief Drive L-BFGS, repeatedly evaluating E_loc and its gradient, and return the best trial.
!> \param ri_rs ...
!> \param atom_env ...
!> \param atom_blacs_env BLACS context of atom_env for the fit matrices
!> \param cluster_3c_int Rank-local cluster three-centre integrals.
! **************************************************************************************************
   SUBROUTINE optimize_grid_coordinates(ri_rs, atom_env, atom_blacs_env, cluster_3c_int)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      TYPE(cp_blacs_env_type), POINTER                   :: atom_blacs_env
      TYPE(local_cluster_3c_integrals_type), &
         DIMENSION(:), INTENT(IN)                        :: cluster_3c_int

      CHARACTER(LEN=*), PARAMETER :: routineN = 'optimize_grid_coordinates'
      INTEGER, PARAMETER                                 :: lbfgs_history = 7
      REAL(KIND=dp), PARAMETER                           :: lbfgs_factr = 0.0_dp

      CHARACTER(LEN=60)                                  :: line_search_state, optimizer_task
      INTEGER                                            :: evaluation_count, handle, iatom, &
                                                            npoints, unit_nr
      INTEGER, ALLOCATABLE                               :: atom_coordinate_offsets(:), &
                                                            bound_types(:), integer_workspace(:)
      INTEGER, DIMENSION(44)                             :: integer_state
      LOGICAL                                            :: evaluation_successful, have_best
      LOGICAL, DIMENSION(4)                              :: logical_state
      REAL(KIND=dp) :: best_normalized_error, evaluation_start, evaluation_time, lbfgs_pgtol, &
         max_abs_error, normalized_error, start_time
      REAL(KIND=dp), ALLOCATABLE :: best_grid_coordinates(:), coordinate_gradient(:), &
         grid_coordinates(:), lower_bounds(:), upper_bounds(:), workspace(:)
      REAL(KIND=dp), DIMENSION(29)                       :: real_state

      CALL timeset(routineN, handle)

      start_time = m_walltime()
      ! The objective is the average over the N_c representatives of the translation orbits
      ! (N_c = N_atom without translation images, see grid_objective), so every gradient component
      ! carries a factor 1/N_c; the stop threshold 1e-9 then holds per atom for every system size.
      lbfgs_pgtol = 1.0E-9_dp/REAL(SIZE(ri_rs%grid_opt%grid_centers), dp)

      CALL pack_lbfgs_grid_coordinates(ri_rs%atomic_grids, ri_rs%grid_opt%grid_rep, &
                                       grid_coordinates, atom_coordinate_offsets)
      CPASSERT(SIZE(grid_coordinates) > 0)

      ALLOCATE (best_grid_coordinates(SIZE(grid_coordinates)), &
                coordinate_gradient(SIZE(grid_coordinates)), &
                lower_bounds(SIZE(grid_coordinates)), &
                upper_bounds(SIZE(grid_coordinates)), &
                bound_types(SIZE(grid_coordinates)), &
                integer_workspace(3*SIZE(grid_coordinates)), &
                workspace(2*lbfgs_history*SIZE(grid_coordinates) + &
                          5*SIZE(grid_coordinates) + 11*lbfgs_history**2 + 8*lbfgs_history))
      ! L-BFGS-B ignores lower_bounds and upper_bounds when bound_types is zero.
      lower_bounds = 0.0_dp
      upper_bounds = 0.0_dp
      bound_types = 0
      optimizer_task = 'START'
      line_search_state = ''
      normalized_error = HUGE(normalized_error)
      coordinate_gradient = 0.0_dp
      workspace = 0.0_dp
      integer_workspace = 0
      logical_state = .FALSE.
      integer_state = 0
      real_state = 0.0_dp
      evaluation_count = 0
      have_best = .FALSE.
      best_normalized_error = HUGE(best_normalized_error)
      best_grid_coordinates(:) = grid_coordinates

      IF (ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs%unit_nr, '(T2,A,T69,I12)') &
            'RI-RS grid maximum evaluations (MAX_ITER):', ri_rs%grid_opt%max_iter
         CALL m_flush(ri_rs%unit_nr)
      END IF
      DO
         CALL setulb(SIZE(grid_coordinates), lbfgs_history, grid_coordinates, &
                     lower_bounds, upper_bounds, bound_types, &
                     normalized_error, coordinate_gradient, lbfgs_factr, lbfgs_pgtol, &
                     workspace, integer_workspace, optimizer_task, -1, line_search_state, &
                     logical_state, integer_state, real_state, -1.0_dp)
         IF (optimizer_task(1:2) == 'FG') THEN
            IF (evaluation_count >= ri_rs%grid_opt%max_iter) EXIT
            evaluation_start = m_walltime()
            CALL grid_objective(grid_coordinates, atom_coordinate_offsets, ri_rs, atom_env, &
                                atom_blacs_env, cluster_3c_int, normalized_error, &
                                coordinate_gradient, evaluation_successful)
            evaluation_time = m_walltime() - evaluation_start
            evaluation_count = evaluation_count + 1
            IF (evaluation_count == 1 .AND. ri_rs%unit_nr > 0) THEN
               WRITE (ri_rs%unit_nr, '(T2,A,T61,ES20.12)') &
                  'RI-RS grid initial normalized error', normalized_error
               WRITE (ri_rs%unit_nr, '(A)') ' '
            END IF
            IF (ri_rs%unit_nr > 0) THEN
               IF (ri_rs%grid_opt%max_iter < 50 .OR. &
                   ANY(evaluation_count == [1, 3, 10, 30, 100, 300, 1000, 3000, &
                                            10000, 30000, 100000, 300000, 1000000, &
                                            3000000, 10000000, 30000000, 100000000, &
                                            300000000, 1000000000]) .OR. &
                   evaluation_count == ri_rs%grid_opt%max_iter) THEN
                  CALL write_ri_rs_grid_progress(ri_rs%unit_nr, evaluation_count, &
                                                 ri_rs%grid_opt%max_iter, &
                                                 evaluation_time, normalized_error, evaluation_successful)
               END IF
            END IF
            IF (.NOT. evaluation_successful) EXIT
            IF (.NOT. have_best .OR. normalized_error < best_normalized_error) THEN
               have_best = .TRUE.
               best_normalized_error = normalized_error
               best_grid_coordinates(:) = grid_coordinates
            END IF
         ELSE IF (optimizer_task(1:5) == 'NEW_X') THEN
            CYCLE
         ELSE
            EXIT
         END IF
      END DO
      IF (.NOT. have_best) CPABORT("RI-RS grid optimization produced no regularized fit")
      ! grid_objective restores the best coordinates to atomic_grids and forms the explicit
      ! residual for the maximum error once.
      CALL grid_objective(best_grid_coordinates, atom_coordinate_offsets, ri_rs, atom_env, &
                          atom_blacs_env, cluster_3c_int, normalized_error, &
                          fit_successful=evaluation_successful, &
                          max_abs_error=max_abs_error)
      IF (.NOT. evaluation_successful) THEN
         CPABORT("RI-RS grid optimization produced no regularized fit")
      END IF

      DO iatom = 1, SIZE(ri_rs%atomic_grids)
         ri_rs%atomic_grids(iatom)%npts = &
            SIZE(ri_rs%atomic_grids(iatom)%raw_points, 2)
      END DO
      ri_rs%Z_lP_exists = .FALSE.

      unit_nr = ri_rs%unit_nr
      IF (unit_nr > 0) THEN
         npoints = 0
         DO iatom = 1, SIZE(ri_rs%atomic_grids)
            npoints = npoints + ri_rs%atomic_grids(iatom)%npts
         END DO
         WRITE (unit_nr, '(A)') ' '
         WRITE (unit_nr, '(T2,A,T72,ES9.1)') 'Normalized 3C error:', normalized_error
         WRITE (unit_nr, '(T2,A,T72,ES9.1)') 'Maximum absolute 3C error:', max_abs_error
         WRITE (unit_nr, '(A)') ' '
         WRITE (unit_nr, '(T2,A,T69,I12)') 'Total grid points used for RI-RS:', npoints
         WRITE (unit_nr, '(A)') ' '
         WRITE (unit_nr, '(T2,A,T58,A,F7.1,A)') &
            'RI-RS grid optimization completed,', 'Execution time', m_walltime() - start_time, ' s'
         WRITE (unit_nr, '(A)') ' '
         FLUSH (unit_nr)
      END IF

      CALL timestop(handle)

   END SUBROUTINE optimize_grid_coordinates

! **************************************************************************************************
!> \brief Choose the number of atom groups minimizing the estimated work of the busiest rank.
!>        A group never spans more than one node: the ScaLAPACK factorization and solve of the fit
!>        matrix exchange the whole matrix in every evaluation, which is slow between nodes. On
!>        more nodes than clusters, the groups without a cluster stay idle.
!> \param ri_rs ...
!> \param sizes_ri auxiliary basis size of each atom
!> \return number of round-robin atom groups
! **************************************************************************************************
   INTEGER FUNCTION grid_fit_groups(ri_rs, sizes_ri) RESULT(best)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      INTEGER, INTENT(IN)                                :: sizes_ri(:)

      INTEGER                                            :: center, group, group_size, jcenter, &
                                                            max_groups, ncenters, ngroups, nnodes, &
                                                            nranks, ranks_per_node
      INTEGER, ALLOCATABLE                               :: atoms(:)
      REAL(KIND=dp)                                      :: best_cost, cost, nao, ngrid, nri
      REAL(KIND=dp), ALLOCATABLE                         :: load(:), work(:, :)
      TYPE(mp_comm_type)                                 :: node_env

      ! the clusters are centred on the representatives of the translation orbits
      ncenters = SIZE(ri_rs%grid_opt%grid_centers)
      nranks = ri_rs%para_env%num_pe
      CALL node_env%from_split_type(ri_rs%para_env, mp_comm_split_type_shared, &
                                    key=ri_rs%para_env%mepos)
      ranks_per_node = node_env%num_pe
      CALL node_env%free()
      CALL ri_rs%para_env%min(ranks_per_node)
      nnodes = (nranks + ranks_per_node - 1)/ranks_per_node
      max_groups = MAX(MIN(nranks, ncenters), nnodes)
      best = max_groups
      IF (max_groups == 1) RETURN
      ALLOCATE (work(2, ncenters), load(max_groups))
      work = 0.0_dp
      DO jcenter = ri_rs%para_env%mepos + 1, ncenters, nranks
         center = ri_rs%grid_opt%grid_centers(jcenter)
         CALL atoms_of_ri_rs_cluster(ri_rs%particle_set, ri_rs%cell, center, &
                                     ri_rs%grid_opt%cutoff_atomic_cluster, atoms)
         nao = SUM(ri_rs%sizes_AO(atoms))
         ! an upper bound: keep_relevant_ri_combinations leaves out some of them later
         nri = sizes_ri(center)
         ngrid = SUM(ri_rs%atomic_grids(atoms)%npts)
         ! D_ll' and its Cholesky factor are distributed over the group, but these dense
         ! matrices of a few thousand grid points gain little from more ranks: they count
         ! as one rank's work.
         ! Pair contractions and the grid gradient split over the grid points.
         work(1, jcenter) = ngrid**2*(5.0_dp*nao + ngrid/3.0_dp)
         work(2, jcenter) = 2.0_dp*ngrid*(nao*(nao + 1.0_dp) + 3.0_dp*ngrid)*nri
      END DO
      CALL ri_rs%para_env%sum(work)
      best_cost = HUGE(best_cost)
      DO ngroups = max_groups, nnodes, -1
         ! consecutive ranks form a group; groups of equal size that divide the nodes
         IF (ngroups /= max_groups .AND. &
             (MOD(nranks, ngroups) /= 0 .OR. MOD(ngroups, nnodes) /= 0)) CYCLE
         load(:ngroups) = 0.0_dp
         DO jcenter = 1, ncenters
            group = MOD(jcenter - 1, ngroups) + 1
            ! ranks r = 0, ..., nranks-1 with group - 1 <= r*ngroups/nranks < group
            group_size = (group*nranks + ngroups - 1)/ngroups - &
                         ((group - 1)*nranks + ngroups - 1)/ngroups
            load(group) = load(group) + work(1, jcenter) + work(2, jcenter)/group_size
         END DO
         cost = MAXVAL(load(:ngroups))
         IF (cost < best_cost) THEN
            best_cost = cost
            best = ngroups
         END IF
      END DO
   END FUNCTION grid_fit_groups

! **************************************************************************************************
!> \brief Three-centre integrals (μν|P) of the atomic clusters, distributed over groups of MPI ranks.
!>        P are the functions of the centre atom, afterwards combined by keep_relevant_ri_combinations.
!> \param ri_rs ...
!> \param atom_env Communicator shared by the ranks processing the same atom clusters.
!> \param cluster_3c_int Clusters of the group of this rank, with the packed upper AO triangle.
! **************************************************************************************************
   SUBROUTINE build_cluster_3c_int(ri_rs, atom_env, cluster_3c_int)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      TYPE(local_cluster_3c_integrals_type), &
         ALLOCATABLE, INTENT(OUT)                        :: cluster_3c_int(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_cluster_3c_int'

      INTEGER :: handle, iatom, icenter, icluster, iimage, ij, ik, ikind, imu, inu, jatom, jsize, &
         katom, ksize, max_ao, my_group, n_ranks_over_memory, nao, ncenters, ngroups, nri, offset
      INTEGER, ALLOCATABLE                               :: ao_offset(:), cells(:, :), &
                                                            n_cluster_atoms(:), pair_offset(:), &
                                                            sizes_ri(:)
      REAL(KIND=dp)                                      :: available_GB, resident_bytes
      REAL(KIND=dp), ALLOCATABLE                         :: block(:, :, :)
      TYPE(three_centre_context_type)                    :: integral_context
      TYPE(three_centre_workspace_type)                  :: workspace

      CALL timeset(routineN, handle)

      ! These reference integrals use the full auxiliary basis, including with AUTO_RI.
      ALLOCATE (sizes_ri(ri_rs%n_atom))
      DO iatom = 1, ri_rs%n_atom
         ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         sizes_ri(iatom) = ri_rs%basis_set_RI(ikind)%gto_basis_set%nsgf
      END DO
      ! Clusters C_A only around the representatives A of the translation orbits: the clusters
      ! of the images are translated copies and contribute identical E_A.
      ncenters = SIZE(ri_rs%grid_opt%grid_centers)
      ngroups = grid_fit_groups(ri_rs, sizes_ri)
      ! Consecutive ranks form a group within one node, so the sums and the ScaLAPACK
      ! communication of the fit never cross the network.
      my_group = ri_rs%para_env%mepos*ngroups/ri_rs%para_env%num_pe
      ALLOCATE (atom_env)
      CALL atom_env%from_split(ri_rs%para_env, my_group)
      ! clusters my_group + 1, my_group + 1 + ngroups, ...; none if my_group >= ncenters
      ALLOCATE (cluster_3c_int((ncenters - my_group + ngroups - 1)/ngroups))
      CALL three_centre_context_create(integral_context, ri_rs%ri_metric, ri_rs%basis_set_AO, &
                                       ri_rs%basis_set_AO, ri_rs%basis_set_RI, &
                                       ri_rs%atomic_kind_set, ri_rs%cell, ri_rs%n_atom, &
                                       ri_rs%para_env, ri_rs%particle_set)
      CALL mp_mem_avail_per_rank_GB(ri_rs%para_env, available_GB)
      resident_bytes = 0.0_dp
      ALLOCATE (n_cluster_atoms(ri_rs%n_atom))
      n_cluster_atoms(:) = 0
      DO icluster = 1, SIZE(cluster_3c_int)
         icenter = ri_rs%grid_opt%grid_centers(1 + my_group + (icluster - 1)*ngroups)
         CALL atoms_of_ri_rs_cluster(ri_rs%particle_set, ri_rs%cell, icenter, &
                                     ri_rs%grid_opt%cutoff_atomic_cluster, &
                                     cluster_3c_int(icluster)%atom_indices, cells, &
                                     cluster_3c_int(icluster)%centers)
         IF (atom_env%mepos == 0) n_cluster_atoms(icenter) = SIZE(cells, 2)
         ALLOCATE (ao_offset(SIZE(cells, 2)))
         nao = 0
         DO iimage = 1, SIZE(cells, 2)
            iatom = cluster_3c_int(icluster)%atom_indices(iimage)
            ao_offset(iimage) = nao
            nao = nao + ri_rs%sizes_AO(iatom)
         END DO
         ! Only the RI functions P of the centre atom (image 1, cell 0) enter E_A; μ, ν run over the whole cluster.
         ! Every rank of atom_env keeps all P: the fit splits the grid points and AO pairs
         ! over the ranks.
         nri = sizes_ri(icenter)
         ! AO pairs are contiguous within each upper-triangle column.
         CPASSERT(INT(nao, int_8)*(nao + 1_int_8)/2 <= HUGE(nao))
         ALLOCATE (pair_offset(nao + 1))
         pair_offset(1) = 0
         DO inu = 1, nao
            pair_offset(inu + 1) = pair_offset(inu) + inu
         END DO
         ALLOCATE (cluster_3c_int(icluster)%Int_3c(nri, pair_offset(nao + 1)))
         max_ao = MAXVAL(ri_rs%sizes_AO(cluster_3c_int(icluster)%atom_indices))
         !$OMP PARALLEL DEFAULT(NONE) IF(SIZE(cells, 2) > 1) &
         !$OMP SHARED(ri_rs, cells, cluster_3c_int, icluster, icenter, ao_offset, nri, &
         !$OMP        max_ao, integral_context, pair_offset) &
         !$OMP PRIVATE(ij, ik, jatom, katom, jsize, ksize, imu, inu, offset, workspace, block)
         CALL three_centre_workspace_create(workspace, integral_context)
         ALLOCATE (block(max_ao, max_ao, nri))
         ! Each upper-triangle AO image pair writes distinct AO-pair columns of Int_3c.
         !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC)
         DO ik = 1, SIZE(cells, 2)
            DO ij = 1, SIZE(cells, 2)
               IF (ij > ik) CYCLE
               jatom = cluster_3c_int(icluster)%atom_indices(ij)
               katom = cluster_3c_int(icluster)%atom_indices(ik)
               jsize = ri_rs%sizes_AO(jatom)
               ksize = ri_rs%sizes_AO(katom)
               block(:jsize, :ksize, :) = 0.0_dp
               CALL three_centre_integrals_of_atom_triple(block, integral_context, workspace, &
                                                          atom_j=jatom, atom_k=katom, &
                                                          atom_i=icenter, cell_j=cells(:, ij), &
                                                          cell_k=cells(:, ik), &
                                                          cell_i=cells(:, 1))
               DO inu = 1, ksize
                  offset = pair_offset(ao_offset(ik) + inu) + ao_offset(ij)
                  DO imu = 1, MERGE(inu, jsize, ij == ik)
                     cluster_3c_int(icluster)%Int_3c(:, offset + imu) = block(imu, inu, :)
                  END DO
               END DO
            END DO
         END DO
         !$OMP END DO NOWAIT
         DEALLOCATE (block)
         CALL three_centre_workspace_release(workspace)
         !$OMP END PARALLEL
         CALL keep_relevant_ri_combinations(cluster_3c_int(icluster)%Int_3c, pair_offset, atom_env)
         ! ||B||² of the upper triangle with off-diagonal pairs counted twice.
         cluster_3c_int(icluster)%Int_3c_norm2 = 0.0_dp
         DO inu = 1, nao
            ASSOCIATE (block_3c => cluster_3c_int(icluster)%Int_3c)
               cluster_3c_int(icluster)%Int_3c_norm2 = cluster_3c_int(icluster)%Int_3c_norm2 + &
                                                       SUM(block_3c(:, pair_offset(inu + 1))**2) + &
                                                       2.0_dp*SUM(block_3c(:, pair_offset(inu) + 1:pair_offset(inu + 1) - 1)**2)
            END ASSOCIATE
         END DO
         DEALLOCATE (pair_offset)
         resident_bytes = resident_bytes + REAL(dp_size, dp)*SIZE(cluster_3c_int(icluster)%Int_3c, KIND=int_8)
         DEALLOCATE (ao_offset, cells)
      END DO
      n_ranks_over_memory = MERGE(1, 0, available_GB > 0.0_dp .AND. &
                                  resident_bytes > integral_memory_share*available_GB*bytes_per_GB)
      CALL ri_rs%para_env%sum(n_ranks_over_memory)
      IF (n_ranks_over_memory > 0) THEN
         CPWARN("RI-RS grid optimization: integrals exceed the available memory per rank")
      END IF
      CALL ri_rs%para_env%sum(n_cluster_atoms)
      ! The cluster of an image is the translated cluster of its representative.
      n_cluster_atoms(:) = n_cluster_atoms(ri_rs%grid_opt%grid_rep(:))
      IF (ri_rs%unit_nr > 0) THEN
         CALL write_cluster_size_line(ri_rs%unit_nr, 'Minimum', ri_rs%particle_set, &
                                      n_cluster_atoms, MINVAL(n_cluster_atoms))
         CALL write_cluster_size_line(ri_rs%unit_nr, 'Maximum', ri_rs%particle_set, &
                                      n_cluster_atoms, MAXVAL(n_cluster_atoms))
         CALL m_flush(ri_rs%unit_nr)
      END IF
      CALL three_centre_context_release(integral_context)

      CALL timestop(handle)

   END SUBROUTINE build_cluster_3c_int

! **************************************************************************************************
!> \brief Replaces (μν|P) by B_i,μν = Σ_P V_Pi (μν|P) with the eigenvectors V of G_PQ = Σ_μν (μν|P)(μν|Q).
!>        V is orthogonal: the fit error Σ_μνP [(μν|P) - Σ_l ϕ_μ(r_l) ϕ_ν(r_l) Z_lP]² minimized over Z_lP
!>        is the same for all B_i,μν as for all (μν|P). To save time, combinations i whose
!>        eigenvalues, Σ_μν B_i,μν², add up to less than
!>        eps_neglected_ri_combinations of the trace of G are left out, which changes the error by less than that.
!>        Eigenvalues whose relative difference is below eps_degenerate are kept or left out together;
!>        pair_block pairs μν are transformed at a time, so that the work array stays small.
!> \param int_3c (μν|P) on entry, B_i,μν on return, indexed (P, pair) with the pairs μ <= ν
!> \param pair_offset number of pairs before each ν; the last pair of each ν is μ = ν
!> \param atom_env MPI group in which every rank has all (μν|P)
! **************************************************************************************************
   SUBROUTINE keep_relevant_ri_combinations(int_3c, pair_offset, atom_env)
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: int_3c(:, :)
      INTEGER, INTENT(IN)                                :: pair_offset(:)
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'keep_relevant_ri_combinations'
      INTEGER, PARAMETER                                 :: pair_block = 256
      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-3_dp

      INTEGER                                            :: first, handle, last, n_left_out, &
                                                            n_pairs, n_ri, pair
      REAL(KIND=dp)                                      :: left_out
      REAL(KIND=dp), ALLOCATABLE                         :: B(:, :), eigenvalues(:), G(:, :), &
                                                            G_of_thread(:, :), weight(:), &
                                                            weighted(:, :)

      CALL timeset(routineN, handle)

      n_ri = SIZE(int_3c, 1)
      n_pairs = SIZE(int_3c, 2)
      ! off-diagonal pairs count for μν and νμ
      ALLOCATE (weight(n_pairs), SOURCE=2.0_dp)
      weight(pair_offset(2:)) = 1.0_dp

      ! G_PQ = Σ_μν (μν|P)(μν|Q)
      ALLOCATE (G(n_ri, n_ri), SOURCE=0.0_dp)
      !$OMP PARALLEL DEFAULT(NONE) SHARED(G, int_3c, weight, atom_env, n_pairs, n_ri) &
      !$OMP PRIVATE(G_of_thread, last, pair, weighted)
      ALLOCATE (G_of_thread(n_ri, n_ri), SOURCE=0.0_dp)
      ALLOCATE (weighted(n_ri, pair_block))
      !$OMP DO SCHEDULE(STATIC)
      DO first = 1 + atom_env%mepos*pair_block, n_pairs, atom_env%num_pe*pair_block
         last = MIN(first + pair_block - 1, n_pairs)
         DO pair = first, last
            weighted(:, pair - first + 1) = weight(pair)*int_3c(:, pair)
         END DO
         CALL dgemm('N', 'T', n_ri, n_ri, last - first + 1, 1.0_dp, weighted, n_ri, int_3c(1, first), n_ri, &
                    1.0_dp, G_of_thread, n_ri)
      END DO
      !$OMP END DO
      !$OMP CRITICAL(keep_relevant_ri_combinations_G)
      G(:, :) = G + G_of_thread
      !$OMP END CRITICAL(keep_relevant_ri_combinations_G)
      DEALLOCATE (G_of_thread, weighted)
      !$OMP END PARALLEL
      CALL atom_env%sum(G)

      ! G V = V Λ, eigenvalues in ascending order; V overwrites G
      ALLOCATE (eigenvalues(n_ri))
      IF (atom_env%mepos == 0) CALL diamat_all(G, eigenvalues)
      CALL atom_env%bcast(eigenvalues, 0)
      CALL atom_env%bcast(G, 0)
      n_left_out = 0
      left_out = MAX(eigenvalues(1), 0.0_dp)
      DO WHILE (left_out <= eps_neglected_ri_combinations*SUM(eigenvalues) .AND. n_left_out < n_ri - 1)
         n_left_out = n_left_out + 1
         left_out = left_out + MAX(eigenvalues(n_left_out + 1), 0.0_dp)
      END DO
      ! degenerate combinations stay together
      DO WHILE (n_left_out > 0)
         IF (eigenvalues(n_left_out + 1) > (1.0_dp + eps_degenerate)*eigenvalues(n_left_out)) EXIT
         n_left_out = n_left_out - 1
      END DO
      IF (n_left_out == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ! B_i,μν = Σ_P V_Pi (μν|P)
      ALLOCATE (B(n_ri - n_left_out, n_pairs))
      !$OMP PARALLEL DO DEFAULT(NONE) SHARED(int_3c, B, G, n_left_out, n_pairs, n_ri) PRIVATE(last) SCHEDULE(STATIC)
      DO first = 1, n_pairs, pair_block
         last = MIN(first + pair_block - 1, n_pairs)
         CALL dgemm('T', 'N', n_ri - n_left_out, last - first + 1, n_ri, 1.0_dp, G(1, n_left_out + 1), n_ri, &
                    int_3c(1, first), n_ri, 0.0_dp, B(1, first), n_ri - n_left_out)
      END DO
      !$OMP END PARALLEL DO
      CALL MOVE_ALLOC(B, int_3c)

      CALL timestop(handle)

   END SUBROUTINE keep_relevant_ri_combinations

! **************************************************************************************************
!> \brief Write one output line with a cluster size and the elements of all atoms whose cluster has
!>        this size; when the elements do not fit into the line, the first two are followed by ", ...".
!> \param unit_nr ...
!> \param minimum_or_maximum 'Minimum' or 'Maximum'
!> \param particle_set ...
!> \param n_cluster_atoms number of atoms in the atomic cluster of each atom
!> \param cluster_size the cluster size to report
! **************************************************************************************************
   SUBROUTINE write_cluster_size_line(unit_nr, minimum_or_maximum, particle_set, n_cluster_atoms, &
                                      cluster_size)
      INTEGER, INTENT(IN)                                :: unit_nr
      CHARACTER(LEN=*), INTENT(IN)                       :: minimum_or_maximum
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_cluster_atoms
      INTEGER, INTENT(IN)                                :: cluster_size

      INTEGER, PARAMETER                                 :: max_label_length = 73

      CHARACTER(LEN=2)                                   :: element
      CHARACTER(LEN=:), ALLOCATABLE                      :: elements, first_two_elements, label_start
      INTEGER                                            :: iatom, n_elements

      elements = ''
      first_two_elements = ''
      n_elements = 0
      DO iatom = 1, SIZE(particle_set)
         IF (n_cluster_atoms(iatom) /= cluster_size) CYCLE
         element = particle_set(iatom)%atomic_kind%element_symbol
         IF (INDEX(' '//elements//',', ' '//TRIM(element)//',') > 0) CYCLE
         IF (n_elements > 0) elements = elements//', '
         elements = elements//TRIM(element)
         n_elements = n_elements + 1
         IF (n_elements == 2) first_two_elements = elements
      END DO
      label_start = minimum_or_maximum//' number of atoms in cluster for grid optimization ('
      IF (LEN(label_start//elements//'):') > max_label_length) elements = first_two_elements//', ...'
      WRITE (unit_nr, '(T2,A,T75,I6)') label_start//elements//'):', cluster_size
   END SUBROUTINE write_cluster_size_line

! **************************************************************************************************
!> \brief Evaluate ϕ_μ(r_l) on G_A and compute the normalized local error E_A and its gradient.
!>        Every rank of atom_env evaluates the AO values and their derivatives on its own grid
!>        points first_row:last_row (rows_of_rank) and accumulates the gradient of these points.
!> \param cluster_3c_int Local atom indices and three-centre integrals B_i,μν.
!> \param ri_rs ...
!> \param atom_env ...
!> \param atom_blacs_env BLACS context of atom_env for the fit matrix
!> \param atom_coordinate_offsets Starting coordinate offset for each atom.
!> \param normalized_error Normalized squared three-centre-integral error.
!> \param fit_successful Whether the regularized fitting equations were solved.
!> \param coordinate_gradient Accumulated derivative on the atom-owned grid points.
!> \param max_abs_error Optional largest absolute three-centre-integral error.
! **************************************************************************************************
   SUBROUTINE evaluate_local_cluster(cluster_3c_int, ri_rs, atom_env, atom_blacs_env, &
                                     atom_coordinate_offsets, normalized_error, fit_successful, &
                                     coordinate_gradient, max_abs_error)
      TYPE(local_cluster_3c_integrals_type), INTENT(IN)  :: cluster_3c_int
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      TYPE(cp_blacs_env_type), POINTER                   :: atom_blacs_env
      INTEGER, INTENT(IN)                                :: atom_coordinate_offsets(:)
      REAL(KIND=dp), INTENT(OUT)                         :: normalized_error
      LOGICAL, INTENT(OUT)                               :: fit_successful
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: coordinate_gradient(:)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: max_abs_error

      INTEGER :: AO_offset, first_row, grid_point_offset, iatom, icartesian, icluster_atom, igrid, &
         ikind, ipoint, last_row, n_grid_points, nAO, nAO_atom, npts, xyz
      REAL(KIND=dp), ALLOCATABLE                         :: ao_gradient(:, :), grid_points(:, :), &
                                                            Phi_l_mu(:, :)
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: dPhi_alpha_l_mu(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: atom_derivatives(:, :, :)
      TYPE(gto_basis_set_type), POINTER                  :: AO_basis

      CALL collect_cluster_grid_points(ri_rs%atomic_grids, cluster_3c_int%atom_indices, cluster_3c_int%centers, grid_points)
      n_grid_points = SIZE(grid_points, 2)
      nAO = SUM(ri_rs%sizes_AO(cluster_3c_int%atom_indices))
      CALL rows_of_rank(n_grid_points, atom_env%mepos, atom_env%num_pe, first_row, last_row)
      ALLOCATE (Phi_l_mu(n_grid_points, nAO), SOURCE=0.0_dp)
      NULLIFY (atom_derivatives)
      IF (PRESENT(coordinate_gradient)) THEN
         ALLOCATE (ao_gradient(n_grid_points, nAO))
         ALLOCATE (dPhi_alpha_l_mu(3, first_row:last_row, nAO), SOURCE=0.0_dp)
      END IF
      AO_offset = 0
      DO icluster_atom = 1, SIZE(cluster_3c_int%atom_indices)
         iatom = cluster_3c_int%atom_indices(icluster_atom)
         ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         AO_basis => ri_rs%basis_set_AO(ikind)%gto_basis_set
         nAO_atom = AO_basis%nsgf
         IF (ALLOCATED(dPhi_alpha_l_mu)) atom_derivatives => dPhi_alpha_l_mu(:, :, AO_offset + 1:AO_offset + nAO_atom)
         CALL evaluate_ao_basis_on_grid(Phi_l_mu(first_row:last_row, &
                                                 AO_offset + 1:AO_offset + nAO_atom), &
                                        grid_points(:, first_row:last_row), AO_basis, &
                                        cluster_3c_int%centers(:, icluster_atom) - cluster_3c_int%centers(:, 1), &
                                        ri_rs%cell, dphi=atom_derivatives, minimum_image=.FALSE.)
         AO_offset = AO_offset + nAO_atom
      END DO
      ! The fit needs ϕ_μ(r_l) on all grid points of the cluster.
      CALL allgather_grid_point_rows(Phi_l_mu, atom_env)
      CALL ri_rs_fit_error_and_grid_gradient(Phi_l_mu, cluster_3c_int%Int_3c, &
                                             cluster_3c_int%Int_3c_norm2, ri_rs%tikhonov, &
                                             atom_env, atom_blacs_env, normalized_error, &
                                             fit_successful, &
                                             ao_gradient, max_abs_error)
      IF (.NOT. PRESENT(coordinate_gradient) .OR. .NOT. fit_successful) RETURN

      ! All periodic images of an atom add to the same coordinates; the barrier at the end of the
      ! worksharing loop separates the images.
      !$OMP PARALLEL DEFAULT(NONE) SHARED(cluster_3c_int, ri_rs, atom_coordinate_offsets, coordinate_gradient, &
      !$OMP    ao_gradient, dPhi_alpha_l_mu, first_row, last_row) &
      !$OMP    PRIVATE(grid_point_offset, icluster_atom, iatom, npts, ipoint, igrid, icartesian, &
      !$OMP    xyz)
      grid_point_offset = 0
      DO icluster_atom = 1, SIZE(cluster_3c_int%atom_indices)
         iatom = cluster_3c_int%atom_indices(icluster_atom)
         npts = ri_rs%atomic_grids(iatom)%npts
         !$OMP DO SCHEDULE(STATIC)
         DO igrid = MAX(first_row, grid_point_offset + 1), MIN(last_row, grid_point_offset + npts)
            ipoint = igrid - grid_point_offset
            DO icartesian = 1, 3
               xyz = atom_coordinate_offsets(iatom) + 3*(ipoint - 1) + icartesian
               coordinate_gradient(xyz) = coordinate_gradient(xyz) + &
                                          DOT_PRODUCT(ao_gradient(igrid, :), dPhi_alpha_l_mu(icartesian, igrid, :))
            END DO
         END DO
         !$OMP END DO
         grid_point_offset = grid_point_offset + npts
      END DO
      !$OMP END PARALLEL
   END SUBROUTINE evaluate_local_cluster

! **************************************************************************************************
!> \brief Pack the atom-centred grids into the single Cartesian vector required by L-BFGS.
!> \param grids Atom-centred RI-RS grids.
!> \param grid_rep Representative atom of the translation orbit of every atom.
!> \param grid_coordinates Flattened atom-relative grid coordinates.
!> \param atom_coordinate_offsets Starting coordinate offset for each atom.
!>
!> Only representatives A = grid_rep(A) own coordinates, SIZE(grid_coordinates) =
!> 3 Σ_{A=rep(A)} N_grid,A; an image shares the slot of its representative.
!> Coordinates are ordered Cartesian component first, then grid point, then atom, matching
!> the column-major layout of raw_points(3,N_grid,A).
! **************************************************************************************************
   SUBROUTINE pack_lbfgs_grid_coordinates(grids, grid_rep, grid_coordinates, atom_coordinate_offsets)
      TYPE(ri_rs_atomic_grid_type), DIMENSION(:), &
         INTENT(IN)                                      :: grids
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_rep
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: grid_coordinates(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: atom_coordinate_offsets(:)

      INTEGER                                            :: atom_coordinate_count, iatom, &
                                                            n_grid_coordinates

      CPASSERT(SIZE(grid_rep) == SIZE(grids))
      ALLOCATE (atom_coordinate_offsets(SIZE(grids)))
      n_grid_coordinates = 0
      DO iatom = 1, SIZE(grids)
         IF (grid_rep(iatom) /= iatom) CYCLE
         atom_coordinate_offsets(iatom) = n_grid_coordinates
         n_grid_coordinates = n_grid_coordinates + SIZE(grids(iatom)%raw_points)
      END DO
      ! grid_rep(A) <= A, so the representative's offset is already set.
      DO iatom = 1, SIZE(grids)
         atom_coordinate_offsets(iatom) = atom_coordinate_offsets(grid_rep(iatom))
      END DO
      ALLOCATE (grid_coordinates(n_grid_coordinates))

      DO iatom = 1, SIZE(grids)
         IF (grid_rep(iatom) /= iatom) CYCLE
         atom_coordinate_count = SIZE(grids(iatom)%raw_points)
         grid_coordinates(atom_coordinate_offsets(iatom) + 1: &
                          atom_coordinate_offsets(iatom) + atom_coordinate_count) = &
            RESHAPE(grids(iatom)%raw_points, [atom_coordinate_count])
      END DO
   END SUBROUTINE pack_lbfgs_grid_coordinates

! **************************************************************************************************
!> \brief Restore the optimized Cartesian vector to the persistent atom-centred RI-RS grids.
!> \param grid_coordinates Flattened atom-relative grid coordinates.
!> \param atom_coordinate_offsets Starting coordinate offset for each atom.
!> \param grids Atom-centred RI-RS grids to update.
! **************************************************************************************************
   SUBROUTINE unpack_lbfgs_grid_coordinates(grid_coordinates, atom_coordinate_offsets, grids)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: grid_coordinates
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_coordinate_offsets
      TYPE(ri_rs_atomic_grid_type), DIMENSION(:), &
         INTENT(INOUT)                                   :: grids

      INTEGER                                            :: atom_coordinate_count, iatom

      CPASSERT(SIZE(atom_coordinate_offsets) == SIZE(grids))
      DO iatom = 1, SIZE(grids)
         atom_coordinate_count = SIZE(grids(iatom)%raw_points)
         grids(iatom)%raw_points(:, :) = RESHAPE( &
                                         grid_coordinates(atom_coordinate_offsets(iatom) + 1: &
                                                          atom_coordinate_offsets(iatom) + &
                                                          atom_coordinate_count), &
                                         SHAPE(grids(iatom)%raw_points))
      END DO
   END SUBROUTINE unpack_lbfgs_grid_coordinates

! **************************************************************************************************
!> \brief Print one compact line for a grid-objective evaluation.
!> \param unit_nr ...
!> \param evaluation_count ...
!> \param max_iter ...
!> \param evaluation_time ...
!> \param normalized_error ...
!> \param evaluation_successful ...
! **************************************************************************************************
   SUBROUTINE write_ri_rs_grid_progress(unit_nr, evaluation_count, max_iter, &
                                        evaluation_time, normalized_error, evaluation_successful)
      INTEGER, INTENT(IN)                                :: unit_nr, evaluation_count, max_iter
      REAL(KIND=dp), INTENT(IN)                          :: evaluation_time, normalized_error
      LOGICAL, INTENT(IN)                                :: evaluation_successful

      CHARACTER(LEN=10)                                  :: count_text, error_text, max_iter_text
      CHARACTER(LEN=64)                                  :: progress_line
      CHARACTER(LEN=7)                                   :: evaluation_text
      INTEGER                                            :: iexponent

      WRITE (max_iter_text, '(I0)') max_iter
      WRITE (count_text, '(I10)') evaluation_count
      count_text = count_text(11 - LEN_TRIM(max_iter_text):)
      WRITE (evaluation_text, '(F7.1)') evaluation_time
      IF (INDEX(evaluation_text, '*') > 0) WRITE (evaluation_text, '(ES7.1)') evaluation_time
      IF (evaluation_successful) THEN
         WRITE (error_text, '(ES10.1E3)') normalized_error
         error_text = ADJUSTL(error_text)
         iexponent = INDEX(error_text, 'E')
         IF (iexponent > 0) THEN
            IF (error_text(iexponent + 2:iexponent + 2) == '0') THEN
               error_text = error_text(:iexponent + 1)//error_text(iexponent + 3:)
            END IF
         END IF
      ELSE
         error_text = 'no fit'
      END IF
      progress_line = 'RI-RS grid eval '//TRIM(count_text)//' / '//TRIM(max_iter_text)// &
                      ',   3C error: '//TRIM(ADJUSTL(error_text))
      IF (LEN_TRIM(progress_line) > 55) progress_line = 'RI-RS eval '//progress_line(16:)
      WRITE (unit_nr, '(T2,A,T58,A,A,A)') TRIM(progress_line), 'Execution time', evaluation_text, ' s'
      CALL m_flush(unit_nr)
   END SUBROUTINE write_ri_rs_grid_progress

! **************************************************************************************************
!> \brief Construct the initial RI-RS grid of every atom.
!>
!> For every atom B, the Lebedev grid points are
!>
!> (1)  r_l = R_B + ρ_s Ω_a,
!>
!> where ρ_s is a radial quadrature point and Ω_a is a Lebedev direction. Lebedev grids are
!> tabulated according to the angular degree L up to which they integrate exactly. To integrate a
!> three-centre integral (μν|P), the smallest available Lebedev grid satisfying
!>
!> (2)  L >= 2 l_AO,max + l_RI,max + ΔL
!>
!> is used. Here, l_AO,max is the maximum angular momentum of the atomic AO basis functions ϕ_μ,
!> l_RI,max is the maximum angular momentum of the auxiliary basis functions φ_P, and the internal
!> angular buffer is ΔL. Enough radial points ρ_s are used that the Lebedev grid of every atom B
!> contains at least
!>
!> (3)  N_initial^B >= α_initial N_AO^B,
!>
!> points, where N_AO^B is the number of atomic orbitals on atom B and
!> α_initial = max(30, 2 RS_AO_RATIO). The factor two provides candidates that can be discarded by
!> the atomic Voronoi filter. The requested initial RI-RS grid of atom A contains
!>
!> (4)  N_R^A = ceil(α N_AO^A)
!>
!> points, with α = RS_AO_RATIO of the atomic kind (rs_ao_ratio_of_kind). Around every atom A, a
!> cluster is defined as
!>
!> (5)  C_A contains all atoms and, for periodic systems, their images within the cluster radius.
!>
!> The Cholesky selection uses all Lebedev grid points of every atom image B in C_A. The
!> Voronoi cell of atom A is
!>
!> (6)  V_A = {r_l : |r_l - R_A| <= |r_l - R_B| for every atom image B}.
!>
!> For cluster C_A, Cholesky selection is performed on
!>
!> (7)  D_ll' = [Σ_(μ in C_A) ϕ_μ(r_l) ϕ_μ(r_l')]².
!>
!> The first grid point is the point with the largest diagonal element,
!>
!> (8)  d_l^(0) = D_ll,                 q_1 = arg max_l d_l^(0).
!>
!> For every selected point q_k, the Cholesky column and diagonal are updated according to
!>
!> (9)  L_lk = [D_lq_k - Σ_(j<k) L_lj L_q_kj]/sqrt(d_q_k^(k-1)),
!>
!> (10) d_l^(k) = max(0, d_l^(k-1) - L_lk²),
!>
!> and the next point q_(k+1) is the point with the largest d_l^(k). Points outside V_A take part
!> in Eqs. (7)-(10), but only selected points inside V_A are placed into the RI-RS grid of atom A.
!> If D_ll' reaches its numerical rank before N_R^A points have been retained, let S_A contain the
!> retained points. Every unused point r_l in V_A is assigned the distance
!>
!> (11) ρ_l = min_(q in S_A) |r_l - q|,
!>
!> and the point
!>
!> (12) q_new = arg max_(r_l in V_A and r_l not in S_A) ρ_l
!>
!> is appended to S_A. Equations (11)-(12) are repeated until Eq. (4) is satisfied. This maximin
!> distance is only a geometric selection criterion, not the three-centre-integral fitting error.
!> Clusters C_A are assigned to MPI groups; Cholesky rows are distributed within each group.
!> The completed atom grids are broadcast to all ranks.
!> \param ri_rs RI-RS environment
! **************************************************************************************************
   SUBROUTINE select_ri_rs_grid_by_cholesky(ri_rs)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'select_ri_rs_grid_by_cholesky'
      INTEGER, PARAMETER :: l_additional = 2, radial_quadrature = do_gapw_log
      REAL(KIND=dp), PARAMETER :: minimum_candidate_ratio = 30.0_dp

      INTEGER                                            :: handle, ikind
      REAL(KIND=dp)                                      :: candidate_ratio
      TYPE(ri_rs_atomic_grid_type), ALLOCATABLE          :: radial_lebedev_grids(:)

      CALL timeset(routineN, handle)

      ! Build the Lebedev grids of Eqs. (1)-(3) for all elements in the calculation
      ALLOCATE (radial_lebedev_grids(SIZE(ri_rs%basis_set_AO)))
      DO ikind = 1, SIZE(ri_rs%basis_set_AO)
         candidate_ratio = MAX(minimum_candidate_ratio, 2.0_dp*rs_ao_ratio_of_kind(ri_rs, ikind))
         IF (ri_rs%unit_nr > 0) THEN
            WRITE (ri_rs%unit_nr, '(T2,A,T69,F12.1)') 'RS_AO_RATIO of '// &
               TRIM(ri_rs%atomic_kind_set(ikind)%element_symbol)//' ('// &
               TRIM(ri_rs%basis_set_AO(ikind)%gto_basis_set%name)//')', rs_ao_ratio_of_kind(ri_rs, ikind)
         END IF
         CALL build_lebedev_grid(ri_rs%basis_set_AO(ikind)%gto_basis_set, &
                                 ri_rs%basis_set_RI(ikind)%gto_basis_set, &
                                 candidate_ratio, l_additional, radial_quadrature, &
                                 radial_lebedev_grids(ikind))
      END DO

      ! Apply Eqs. (5)-(12) for every atom and keep points inside Voronoi volume, Eq. (6)
      CALL cholesky_selection_and_voronoi_filtering(ri_rs, radial_lebedev_grids)

      CALL broadcast_ri_rs_grids(ri_rs)

      CALL timestop(handle)

   END SUBROUTINE select_ri_rs_grid_by_cholesky

! **************************************************************************************************
!> \brief Build one fixed-orientation Lebedev grid according to Eqs. (1)-(3).
!> \param ao ...
!> \param ri ...
!> \param ratio α_initial in Eq. (3).
!> \param l_additional ΔL in Eq. (2).
!> \param radial_quadrature ...
!> \param grid ...
! **************************************************************************************************
   SUBROUTINE build_lebedev_grid(ao, ri, ratio, l_additional, radial_quadrature, grid)
      TYPE(gto_basis_set_type), POINTER                  :: ao, ri
      REAL(KIND=dp), INTENT(IN)                          :: ratio
      INTEGER, INTENT(IN)                                :: l_additional, radial_quadrature
      TYPE(ri_rs_atomic_grid_type), INTENT(OUT)          :: grid

      INTEGER                                            :: degree, ir, nang, nrad, offset, rule
      TYPE(grid_atom_type), POINTER                      :: radial_grid

      CPASSERT(ASSOCIATED(ao) .AND. ASSOCIATED(ri))
      degree = 2*MAXVAL(ao%lmax) + MAXVAL(ri%lmax) + l_additional
      rule = get_number_of_lebedev_grid(l=degree)
      nang = lebedev_grid(rule)%n
      nrad = MAX(2, CEILING(ratio*REAL(ao%nsgf, dp)/REAL(nang, dp)))

      NULLIFY (radial_grid)
      CALL allocate_grid_atom(radial_grid)
      CALL create_grid_atom(radial_grid, nrad, nang, 0, rule, radial_quadrature)
      grid%npts = nrad*nang
      ALLOCATE (grid%raw_points(3, grid%npts))
      DO ir = 1, nrad
         offset = (ir - 1)*nang
         grid%raw_points(:, offset + 1:offset + nang) = &
            radial_grid%rad(ir)*lebedev_grid(rule)%r
      END DO
      CALL deallocate_grid_atom(radial_grid)
   END SUBROUTINE build_lebedev_grid

! **************************************************************************************************
!> \brief Apply Eqs. (5)-(12) independently for every atom and keep points inside Eq. (6).
!> \param ri_rs ...
!> \param radial_lebedev_grids ...
! **************************************************************************************************
   SUBROUTINE cholesky_selection_and_voronoi_filtering(ri_rs, radial_lebedev_grids)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(ri_rs_atomic_grid_type), INTENT(IN)           :: radial_lebedev_grids(:)

      INTEGER                                            :: iatom, icenter, ikind, my_group, &
                                                            ncenters, ngroups, npoints
      TYPE(mp_comm_type)                                 :: atom_env

      CPASSERT(.NOT. ALLOCATED(ri_rs%atomic_grids))
      ! Translation orbits: only the representative atoms (grid_centers) get their own
      ! Cholesky selection; images receive a copy in broadcast_ri_rs_grids.
      CALL find_translation_equivalent_atoms(ri_rs)
      ncenters = SIZE(ri_rs%grid_opt%grid_centers)
      ALLOCATE (ri_rs%atomic_grids(ri_rs%n_atom))
      ngroups = MIN(ncenters, ri_rs%para_env%num_pe)
      my_group = MOD(ri_rs%para_env%mepos, ngroups)
      CALL atom_env%from_split(ri_rs%para_env, my_group)
      DO iatom = 1, ri_rs%n_atom
         ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         npoints = CEILING(rs_ao_ratio_of_kind(ri_rs, ikind)* &
                           ri_rs%basis_set_AO(ikind)%gto_basis_set%nsgf)
         ri_rs%atomic_grids(iatom)%npts = npoints
         ALLOCATE (ri_rs%atomic_grids(iatom)%raw_points(3, npoints))
      END DO
      DO icenter = 1, ncenters
         IF (MOD(icenter - 1, ngroups) == my_group) THEN
            CALL select_cholesky_grid_iatom(ri_rs, radial_lebedev_grids, &
                                            ri_rs%grid_opt%grid_centers(icenter), atom_env)
         END IF
      END DO
      CALL atom_env%free()
   END SUBROUTINE cholesky_selection_and_voronoi_filtering

! **************************************************************************************************
!> \brief Select one atom grid with Eqs. (5)-(12) and the atomic Voronoi cell in Eq. (6).
!> \param ri_rs ...
!> \param radial_lebedev_grids ...
!> \param iatom ...
!> \param atom_env ...
! **************************************************************************************************
   SUBROUTINE select_cholesky_grid_iatom(ri_rs, radial_lebedev_grids, iatom, atom_env)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(ri_rs_atomic_grid_type), INTENT(IN)           :: radial_lebedev_grids(:)
      INTEGER, INTENT(IN)                                :: iatom
      TYPE(mp_comm_type), INTENT(IN)                     :: atom_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'select_cholesky_grid_iatom'

      CHARACTER(LEN=3*default_string_length)             :: failure
      INTEGER                                            :: handle, i, nretained
      INTEGER, ALLOCATABLE                               :: cluster_atoms(:), cluster_kinds(:), &
                                                            selected_indices(:)
      LOGICAL, ALLOCATABLE                               :: inside_voronoi(:)
      REAL(KIND=dp), ALLOCATABLE                         :: cluster_centers(:, :), &
                                                            cluster_points(:, :)
      TYPE(atom_ao_block_type), ALLOCATABLE              :: ao_blocks(:)

      CALL timeset(routineN, handle)

      CALL atoms_of_ri_rs_cluster(ri_rs%particle_set, ri_rs%cell, iatom, &
                                  ri_rs%grid_opt%cutoff_atomic_cluster, cluster_atoms, &
                                  centers=cluster_centers)
      ALLOCATE (cluster_kinds(SIZE(cluster_atoms)))
      cluster_kinds(:) = [(ri_rs%particle_set(cluster_atoms(i))%atomic_kind%kind_number, i=1, SIZE(cluster_atoms))]
      CALL collect_cluster_grid_points(radial_lebedev_grids, cluster_kinds, cluster_centers, cluster_points)
      ALLOCATE (inside_voronoi(SIZE(cluster_points, 2)))
      CALL filter_grid_to_voronoi(cluster_points, iatom, ri_rs%particle_set, &
                                  ri_rs%cell, mask=inside_voronoi)
      IF (COUNT(inside_voronoi) < ri_rs%atomic_grids(iatom)%npts) THEN
         WRITE (failure, '(A,I0,A,I0,A,I0,A)') 'Atom ', iatom, ': only ', COUNT(inside_voronoi), &
            ' Voronoi grid points for ', ri_rs%atomic_grids(iatom)%npts, &
            ' points; reduce RS_AO_RATIO.'
         CPABORT(TRIM(failure))
      END IF

      ALLOCATE (ao_blocks(SIZE(cluster_atoms)), selected_indices(ri_rs%atomic_grids(iatom)%npts))
      CALL evaluate_cluster_ao_values(ri_rs, cluster_kinds, cluster_centers, cluster_points, ao_blocks)
      CALL select_cholesky_grid_points(ao_blocks, cluster_points, inside_voronoi, selected_indices, &
                                       atom_env, ri_rs%grid_opt%reproducible_ties)
      nretained = COUNT(selected_indices > 0)
      IF (nretained == 0) THEN
         WRITE (failure, '(A,I0,A)') 'Atom ', iatom, &
            ': Cholesky selection found no numerically independent point.'
         CPABORT(TRIM(failure))
      ELSE IF (nretained < SIZE(selected_indices)) THEN
         CALL complete_grid_by_maximin_distance(cluster_points, inside_voronoi, selected_indices, &
                                                ri_rs%grid_opt%reproducible_ties)
      END IF
      ri_rs%atomic_grids(iatom)%raw_points(:, :) = cluster_points(:, selected_indices)

      CALL timestop(handle)

   END SUBROUTINE select_cholesky_grid_iatom

! **************************************************************************************************
!> \brief Complete a rank-saturated atom grid with the geometric maximin rule in Eqs. (11)-(12).
!> \param cluster_points Coordinates r_l of all existing cluster-grid points.
!> \param inside_voronoi True for points inside the atomic Voronoi cell V_A.
!> \param selected_indices Cholesky indices on entry and the completed indices on exit.
!> \param reproducible_ties Lexicographic tie rule (else the first point within 1e-8 of the maximum).
! **************************************************************************************************
   SUBROUTINE complete_grid_by_maximin_distance(cluster_points, inside_voronoi, selected_indices, &
                                                reproducible_ties)
      REAL(KIND=dp), INTENT(IN)                          :: cluster_points(:, :)
      LOGICAL, INTENT(IN)                                :: inside_voronoi(:)
      INTEGER, INTENT(INOUT)                             :: selected_indices(:)
      LOGICAL, INTENT(IN)                                :: reproducible_ties

      REAL(KIND=dp), PARAMETER :: tie_tolerance = 1.0E-8_dp, &
         tie_tolerance_reproducible = 1.0E-10_dp

      INTEGER                                            :: igrid_point, inew_point, iselected, &
                                                            nretained
      LOGICAL, ALLOCATABLE                               :: unselected_inside(:)
      REAL(KIND=dp)                                      :: distance_sq, largest_distance_sq
      REAL(KIND=dp), ALLOCATABLE                         :: nearest_distance_sq(:)

      CPASSERT(SIZE(cluster_points, 2) == SIZE(inside_voronoi))
      CPASSERT(COUNT(inside_voronoi) >= SIZE(selected_indices))

      nretained = COUNT(selected_indices > 0)
      CPASSERT(nretained > 0)
      ALLOCATE (unselected_inside(SIZE(inside_voronoi)), &
                nearest_distance_sq(SIZE(inside_voronoi)))
      unselected_inside(:) = inside_voronoi
      nearest_distance_sq(:) = HUGE(1.0_dp)

      DO iselected = 1, SIZE(selected_indices)
         IF (iselected > nretained) THEN
            largest_distance_sq = MAXVAL(nearest_distance_sq, MASK=unselected_inside)
            IF (reproducible_ties) THEN
               selected_indices(iselected) = pick_tied_point(nearest_distance_sq, unselected_inside, &
                                                             cluster_points, &
                                                             tie_tolerance_reproducible*largest_distance_sq)
            ELSE
               ! Ties up to rounding go to the first point, as in the Cholesky selection.
               selected_indices(iselected) = FINDLOC(unselected_inside .AND. &
                                                     nearest_distance_sq >= (1.0_dp - tie_tolerance)*largest_distance_sq, &
                                                     .TRUE., DIM=1)
            END IF
            CPASSERT(selected_indices(iselected) > 0)
         END IF
         inew_point = selected_indices(iselected)
         unselected_inside(inew_point) = .FALSE.
         DO igrid_point = 1, SIZE(inside_voronoi)
            IF (.NOT. unselected_inside(igrid_point)) CYCLE
            distance_sq = SUM((cluster_points(:, igrid_point) - cluster_points(:, inew_point))**2)
            nearest_distance_sq(igrid_point) = MIN(nearest_distance_sq(igrid_point), distance_sq)
         END DO
      END DO
   END SUBROUTINE complete_grid_by_maximin_distance

! **************************************************************************************************
!> \brief Store ϕ_μ(r_l) for the active points of each atom image in Eq. (7).
!> \param ri_rs ...
!> \param cluster_kinds Atomic kind of each image.
!> \param cluster_centers Positions of the cluster images, central atom first.
!> \param cluster_points Grid points relative to the central atom.
!> \param ao_blocks Atom-local AO values and the corresponding cluster-point indices.
! **************************************************************************************************
   SUBROUTINE evaluate_cluster_ao_values(ri_rs, cluster_kinds, cluster_centers, cluster_points, ao_blocks)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      INTEGER, INTENT(IN)                                :: cluster_kinds(:)
      REAL(KIND=dp), INTENT(IN)                          :: cluster_centers(:, :), &
                                                            cluster_points(:, :)
      TYPE(atom_ao_block_type), INTENT(OUT)              :: ao_blocks(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'evaluate_cluster_ao_values'

      INTEGER                                            :: handle, i, image, npoints
      INTEGER, ALLOCATABLE                               :: point_indices(:)
      REAL(KIND=dp), ALLOCATABLE                         :: atom_values(:, :), relative_points(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: ao

      CALL timeset(routineN, handle)
      npoints = SIZE(cluster_points, 2)
      ALLOCATE (relative_points(3, npoints), point_indices(npoints))
      point_indices(:) = [(i, i=1, npoints)]
      DO image = 1, SIZE(ao_blocks)
         ao => ri_rs%basis_set_AO(cluster_kinds(image))%gto_basis_set
         CPASSERT(ao%kind_radius > 0.0_dp)
         relative_points(:, :) = cluster_points + SPREAD(cluster_centers(:, 1) - cluster_centers(:, image), 2, npoints)
         ASSOCIATE (block => ao_blocks(image))
            ALLOCATE (block%point_indices, SOURCE=PACK(point_indices, SUM(relative_points**2, DIM=1) <= ao%kind_radius**2))
            IF (SIZE(block%point_indices) == 0) CYCLE
            ALLOCATE (atom_values(SIZE(block%point_indices), ao%nsgf), SOURCE=0.0_dp)
            CALL evaluate_ao_basis_on_grid(atom_values, relative_points(:, block%point_indices), ao, &
                                           [0.0_dp, 0.0_dp, 0.0_dp], ri_rs%cell, minimum_image=.FALSE.)
            ALLOCATE (block%values(ao%nsgf, SIZE(block%point_indices)))
            block%values(:, :) = TRANSPOSE(atom_values)
            DEALLOCATE (atom_values)
         END ASSOCIATE
      END DO
      CALL timestop(handle)
   END SUBROUTINE evaluate_cluster_ao_values

! **************************************************************************************************
!> \brief Apply the Cholesky selection of Eqs. (7)-(10) and retain selected points in V_A.
!> \param ao_blocks Atom-local AO blocks, with active point indices in ascending order.
!> \param cluster_points Coordinates r_l of the cluster Lebedev points, relative to the central atom.
!> \param inside_voronoi True for points inside the atomic Voronoi cell V_A.
!> \param selected_indices Selected indices in V_A; zero denotes rank exhaustion.
!> \param atom_env ...
!> \param reproducible_ties Lexicographic tie rule (else the first point within 1e-8 of the maximum).
! **************************************************************************************************
   SUBROUTINE select_cholesky_grid_points(ao_blocks, cluster_points, inside_voronoi, selected_indices, &
                                          atom_env, reproducible_ties)
      TYPE(atom_ao_block_type), INTENT(IN)               :: ao_blocks(:)
      REAL(KIND=dp), INTENT(IN)                          :: cluster_points(:, :)
      LOGICAL, INTENT(IN)                                :: inside_voronoi(:)
      INTEGER, INTENT(OUT)                               :: selected_indices(:)
      TYPE(mp_comm_type), INTENT(IN)                     :: atom_env
      LOGICAL, INTENT(IN)                                :: reproducible_ties

      CHARACTER(LEN=*), PARAMETER :: routineN = 'select_cholesky_grid_points'
      INTEGER, PARAMETER                                 :: row_block_size = 64
      REAL(KIND=dp), PARAMETER :: rank_eps_factor = 64.0_dp, tie_tolerance = 1.0E-8_dp, &
         tie_tolerance_reproducible = 1.0E-12_dp

      INTEGER :: capacity, first, first_local, handle, i_row_block, iblock, icol, igrid_point, &
         irow, last, last_local, n_row_blocks, new_capacity, npoints, nretained, nrows, nselected, &
         pivot_row, selected_point
      INTEGER, ALLOCATABLE                               :: pivot_rows(:), row_block_offsets(:, :)
      REAL(KIND=dp)                                      :: initial_max, projection(row_block_size), &
                                                            rank_tolerance, selected_diagonal, &
                                                            tie_tol
      REAL(KIND=dp), ALLOCATABLE :: cholesky_factor(:, :), diagonal(:), grown(:, :), &
         initial_diagonal(:), selected_cholesky_factor_values(:), selection_matrix_column(:)

      CALL timeset(routineN, handle)

      npoints = SIZE(inside_voronoi)
      CPASSERT(SIZE(cluster_points, 2) == npoints)
      ALLOCATE (diagonal(npoints), initial_diagonal(npoints), selection_matrix_column(npoints))

      ! d_l^(0) = D_ll = [Σ_μ ϕ_μ(r_l)²]².
      diagonal(:) = 0.0_dp
      DO iblock = 1, SIZE(ao_blocks)
         ASSOCIATE (block => ao_blocks(iblock))
            DO irow = 1, SIZE(block%point_indices)
               igrid_point = block%point_indices(irow)
               diagonal(igrid_point) = diagonal(igrid_point) + SUM(block%values(:, irow)**2)
            END DO
         END ASSOCIATE
      END DO
      diagonal(:) = diagonal**2
      IF (reproducible_ties) THEN
         ! Rank cut per point against d_l^(0) and tie tolerance against the initial maximum: the
         ! round-off of the residual d_l^(k) stays at about eps max_l d_l^(0) as d_l^(k) shrinks
         ! (eps: machine epsilon).
         initial_diagonal(:) = diagonal
         initial_max = MAXVAL(initial_diagonal)
         tie_tol = tie_tolerance_reproducible*initial_max
      ELSE
         ! Residuals below N eps max(D_ll) are rounding noise (rank tolerance of LAPACK DPSTRF);
         ! accepting them would let the compiler's rounding decide the grid.
         rank_tolerance = REAL(npoints, dp)*EPSILON(1.0_dp)*MAXVAL(diagonal)
      END IF

      selected_indices(:) = 0
      CALL rows_of_rank(npoints, atom_env%mepos, atom_env%num_pe, first_local, last_local)
      ! Every rank stores only its rows l of the Cholesky factor L_lk.
      capacity = MIN(32, npoints)
      ALLOCATE (cholesky_factor(first_local:last_local, capacity), selected_cholesky_factor_values(npoints))
      n_row_blocks = (last_local - first_local + row_block_size)/row_block_size
      ALLOCATE (row_block_offsets(n_row_blocks + 1, SIZE(ao_blocks)), pivot_rows(SIZE(ao_blocks)))
      ! Map the dense row blocks to contiguous slices of each atom's sorted active rows.
      DO iblock = 1, SIZE(ao_blocks)
         irow = 1
         DO i_row_block = 1, n_row_blocks + 1
            first = MIN(first_local + (i_row_block - 1)*row_block_size, last_local + 1)
            DO WHILE (irow <= SIZE(ao_blocks(iblock)%point_indices))
               IF (ao_blocks(iblock)%point_indices(irow) >= first) EXIT
               irow = irow + 1
            END DO
            row_block_offsets(i_row_block, iblock) = irow
         END DO
      END DO
      nselected = 0
      nretained = 0
      DO WHILE (nretained < SIZE(selected_indices) .AND. nselected < npoints)
         ! Pivot q_k = argmax_l d_l^(k-1) (Eq. (8)). Lebedev candidates on a symmetric site are
         ! degenerate over a symmetry orbit up to round-off, which must not decide the grid.
         selected_diagonal = MAXVAL(diagonal)
         IF (selected_diagonal <= 0.0_dp) EXIT
         IF (reproducible_ties) THEN
            ! T = {l : d_l > 0, d_l >= max - tol}; its lexicographically smallest relative r_l,
            ! independent of absolute coordinates and of the atom order of the supercell
            selected_point = pick_tied_point(diagonal, diagonal > 0.0_dp, cluster_points, tie_tol)
         ELSE
            ! the first point within the relative tolerance of the maximum
            selected_point = FINDLOC(diagonal >= (1.0_dp - tie_tolerance)*selected_diagonal, .TRUE., DIM=1)
         END IF
         selected_diagonal = diagonal(selected_point)

         IF (nselected == capacity) THEN
            new_capacity = MIN(npoints, capacity + MAX(32, capacity/2))
            ALLOCATE (grown(first_local:last_local, new_capacity))
            grown(:, :capacity) = cholesky_factor(:, :capacity)
            CALL MOVE_ALLOC(grown, cholesky_factor)
            capacity = new_capacity
         END IF

         ! Form D_lq from atom-local AO products without storing the dense D_ll' matrix.
         selection_matrix_column(:) = 0.0_dp
         DO iblock = 1, SIZE(ao_blocks)
            pivot_rows(iblock) = 0
            IF (SIZE(ao_blocks(iblock)%point_indices) == 0) CYCLE
            pivot_rows(iblock) = locate(ao_blocks(iblock)%point_indices, selected_point)
         END DO
         ! Row L_q_k,j of the selected point from the rank that stores it.
         selected_cholesky_factor_values(:nselected) = 0.0_dp
         IF (selected_point >= first_local .AND. selected_point <= last_local) THEN
            selected_cholesky_factor_values(:nselected) = cholesky_factor(selected_point, :nselected)
         END IF
         CALL atom_env%sum(selected_cholesky_factor_values(:nselected))
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(first_local, last_local, nselected, cholesky_factor, selected_cholesky_factor_values, &
         !$OMP        selection_matrix_column, n_row_blocks, ao_blocks, pivot_rows, row_block_offsets) &
         !$OMP PRIVATE(first, last, nrows, icol, projection, iblock, pivot_row, irow, igrid_point)
         DO i_row_block = 1, n_row_blocks
            first = first_local + (i_row_block - 1)*row_block_size
            last = MIN(first + row_block_size - 1, last_local)
            DO iblock = 1, SIZE(ao_blocks)
               pivot_row = pivot_rows(iblock)
               IF (pivot_row == 0) CYCLE
               DO irow = row_block_offsets(i_row_block, iblock), row_block_offsets(i_row_block + 1, iblock) - 1
                  igrid_point = ao_blocks(iblock)%point_indices(irow)
                  selection_matrix_column(igrid_point) = selection_matrix_column(igrid_point) + &
                                                         DOT_PRODUCT(ao_blocks(iblock)%values(:, irow), &
                                                                     ao_blocks(iblock)%values(:, pivot_row))
               END DO
            END DO
            ! Accumulate each row's AO products and Cholesky-factor projection in the original
            ! order.
            selection_matrix_column(first:last) = selection_matrix_column(first:last)**2
            nrows = last - first + 1
            projection(:nrows) = 0.0_dp
            DO icol = 1, nselected
               projection(:nrows) = projection(:nrows) + cholesky_factor(first:last, icol)*selected_cholesky_factor_values(icol)
            END DO
            selection_matrix_column(first:last) = selection_matrix_column(first:last) - projection(:nrows)
         END DO
         !$OMP END PARALLEL DO
         CALL atom_env%sum(selection_matrix_column)
         nselected = nselected + 1
         selection_matrix_column(:) = selection_matrix_column/SQRT(selected_diagonal)
         cholesky_factor(:, nselected) = selection_matrix_column(first_local:last_local)
         diagonal(:) = MAX(0.0_dp, diagonal - selection_matrix_column**2)
         IF (reproducible_ties) THEN
            WHERE (diagonal <= rank_eps_factor*EPSILON(1.0_dp)*initial_diagonal) diagonal = 0.0_dp
         ELSE
            WHERE (diagonal <= rank_tolerance) diagonal = 0.0_dp
         END IF
         diagonal(selected_point) = 0.0_dp

         IF (inside_voronoi(selected_point)) THEN
            nretained = nretained + 1
            selected_indices(nretained) = selected_point
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE select_cholesky_grid_points

! **************************************************************************************************
!> \brief Reproducible argmax: among T = {l : eligible_l, values_l >= max_l' values_l' - tol},
!>        return the point with the lexicographically smallest coordinate relative to the cluster
!>        centre (x, then y, then z; compared as integers in units of 1e-8 bohr).
!> \param values Quantity to maximize.
!> \param eligible Candidate mask.
!> \param points Relative coordinates r_l.
!> \param tol Absolute tie tolerance.
!> \return Selected index, 0 if no point is eligible.
! **************************************************************************************************
   FUNCTION pick_tied_point(values, eligible, points, tol) RESULT(ipick)
      REAL(KIND=dp), INTENT(IN)                          :: values(:)
      LOGICAL, INTENT(IN)                                :: eligible(:)
      REAL(KIND=dp), INTENT(IN)                          :: points(:, :), tol
      INTEGER                                            :: ipick

      REAL(KIND=dp), PARAMETER                           :: quantum = 1.0E-8_dp

      INTEGER                                            :: idim, l
      INTEGER(KIND=int_8)                                :: qbest(3), ql(3)
      LOGICAL                                            :: smaller
      REAL(KIND=dp)                                      :: vmax

      ipick = 0
      IF (.NOT. ANY(eligible)) RETURN
      vmax = MAXVAL(values, MASK=eligible)
      qbest(:) = 0
      DO l = 1, SIZE(values)
         IF (.NOT. eligible(l)) CYCLE
         IF (values(l) < vmax - tol) CYCLE
         ql(:) = NINT(points(:, l)/quantum, KIND=int_8)
         IF (ipick == 0) THEN
            smaller = .TRUE.
         ELSE
            smaller = .FALSE.
            DO idim = 1, 3
               IF (ql(idim) /= qbest(idim)) THEN
                  smaller = ql(idim) < qbest(idim)
                  EXIT
               END IF
            END DO
         END IF
         IF (smaller) THEN
            ipick = l
            qbest(:) = ql
         END IF
      END DO
   END FUNCTION pick_tied_point

! **************************************************************************************************
!> \brief Communicate the independently constructed atom grids after Eqs. (5)-(12).
!> \param ri_rs ...
! **************************************************************************************************
   SUBROUTINE broadcast_ri_rs_grids(ri_rs)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs

      INTEGER                                            :: atom_mpi_rank, iatom, icenter, ncenters, &
                                                            ngroups

      ncenters = SIZE(ri_rs%grid_opt%grid_centers)
      ngroups = MIN(ncenters, ri_rs%para_env%num_pe)
      DO icenter = 1, ncenters
         iatom = ri_rs%grid_opt%grid_centers(icenter)
         atom_mpi_rank = MOD(icenter - 1, ngroups)
         CALL ri_rs%para_env%bcast(ri_rs%atomic_grids(iatom)%raw_points, atom_mpi_rank)
      END DO
      ! Atom-relative grids are translation invariant: an image A = rep(A) + t gets the grid
      ! of its representative, r_l^A - R_A = r_l^rep(A) - R_rep(A).
      DO iatom = 1, ri_rs%n_atom
         IF (ri_rs%grid_opt%grid_rep(iatom) /= iatom) THEN
            ri_rs%atomic_grids(iatom)%raw_points(:, :) = &
               ri_rs%atomic_grids(ri_rs%grid_opt%grid_rep(iatom))%raw_points
         END IF
      END DO
   END SUBROUTINE broadcast_ri_rs_grids

! **************************************************************************************************
!> \brief RS_AO_RATIO α of one atomic kind in Eq. (4).
!>
!> A positive RS_AO_RATIO applies to every kind. The default (a negative value) is
!> default_rs_ao_ratio of the grid optimization: 7 points per AO function, 16 when the run
!> computes forces or the stress (read_ri_rs_input). With k-points (basis_specific_rs_ao_ratio),
!> the small augmented MOLOPT basis sets raise the default to at least 14 for
!> aug-SZV-MOLOPT-GTH-qN-tier-2, 9 for aug-DZVP-MOLOPT-GTH-qN-tier-1 and 8 for
!> aug-DZVP-MOLOPT-GTH-qN-tier-2, for every valence electron number N.
!> \param ri_rs RI-RS settings: RS_AO_RATIO, its default and the AO basis sets
!> \param ikind atomic kind
!> \return α of the kind
! **************************************************************************************************
   FUNCTION rs_ao_ratio_of_kind(ri_rs, ikind) RESULT(ratio)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      INTEGER, INTENT(IN)                                :: ikind
      REAL(KIND=dp)                                      :: ratio

      CHARACTER(LEN=default_string_length)               :: basis_name
      INTEGER                                            :: i_q, n_digits

      ratio = ri_rs%grid_opt%rs_ao_ratio
      IF (ratio > 0.0_dp) RETURN
      ratio = ri_rs%grid_opt%default_rs_ao_ratio
      IF (.NOT. ri_rs%basis_specific_rs_ao_ratio) RETURN
      basis_name = ri_rs%basis_set_AO(ikind)%gto_basis_set%name
      CALL uppercase(basis_name)
      ! the default does not depend on the valence electron number: remove -qN from the name
      i_q = INDEX(basis_name, "-Q")
      IF (i_q > 0) THEN
         n_digits = VERIFY(basis_name(i_q + 2:), "0123456789") - 1
         basis_name = basis_name(:i_q - 1)//basis_name(i_q + 2 + n_digits:)
      END IF
      SELECT CASE (TRIM(basis_name))
      CASE ("AUG-SZV-MOLOPT-GTH-TIER-2")
         ratio = MAX(ratio, 14.0_dp)
      CASE ("AUG-DZVP-MOLOPT-GTH-TIER-1")
         ratio = MAX(ratio, 9.0_dp)
      CASE ("AUG-DZVP-MOLOPT-GTH-TIER-2")
         ratio = MAX(ratio, 8.0_dp)
      END SELECT
   END FUNCTION rs_ao_ratio_of_kind

! **************************************************************************************************
!> \brief Translation orbits of the atoms (grids of a primitive-cell atom copied to its images).
!>
!> With fractional coordinates s_A = h^-1 R_A, a vector t is a lattice translation of the
!> structure if every atom A is mapped onto an atom B(A,t) of the same kind,
!>
!> (T1) | h (s_A + t - s_B) | < eps_trans,   s_A + t - s_B reduced modulo 1 along periodic
!>                                            directions only; t has no non-periodic component.
!>
!> The candidates are t = s_B - s_1 for every atom B of the kind of atom 1; the valid ones form
!> the translation group T (including t = 0). The orbit of A is {B(A,t) : t in T} and its
!> representative is the smallest atom index in it,
!>
!> (T2) grid_rep(A) = min_{t in T} B(A,t),
!>
!> so grid_rep(A) <= A. A Γ-only n1 x n2 x n3 supercell of a primitive cell has
!> |T| = n1 n2 n3 and the representatives are the primitive-cell atoms.
!> \param ri_rs ...
! **************************************************************************************************
   SUBROUTINE find_translation_equivalent_atoms(ri_rs)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs

      INTEGER                                            :: iatom, natom, ncenters, ntrans
      INTEGER, ALLOCATABLE                               :: images(:, :), rep(:)

      natom = ri_rs%n_atom
      CALL translation_equivalent_atom_images(ri_rs, images)
      ntrans = SIZE(images, 2)
      ! Eq. (T2)
      ALLOCATE (rep(natom))
      DO iatom = 1, natom
         rep(iatom) = MINVAL(images(iatom, :))
      END DO
      DEALLOCATE (images)

      ncenters = COUNT([(rep(iatom) == iatom, iatom=1, natom)])
      IF (ALLOCATED(ri_rs%grid_opt%grid_rep)) DEALLOCATE (ri_rs%grid_opt%grid_rep)
      IF (ALLOCATED(ri_rs%grid_opt%grid_centers)) DEALLOCATE (ri_rs%grid_opt%grid_centers)
      ALLOCATE (ri_rs%grid_opt%grid_centers(ncenters))
      ri_rs%grid_opt%grid_centers(:) = PACK([(iatom, iatom=1, natom)], &
                                            [(rep(iatom) == iatom, iatom=1, natom)])
      CALL MOVE_ALLOC(rep, ri_rs%grid_opt%grid_rep)
      ! The translations act freely, so every orbit has |T| atoms.
      CPASSERT(ncenters*ntrans == natom)

      IF (ri_rs%unit_nr > 0 .AND. ntrans > 1) THEN
         WRITE (ri_rs%unit_nr, '(T2,A,T71,I10)') &
            'RI-RS grid: primitive cells in the supercell (translations)', ntrans
      END IF

   END SUBROUTINE find_translation_equivalent_atoms

! **************************************************************************************************
!> \brief Atom maps B(A,t) of the lattice translations t in T of Eq. (T1).
!>
!> Atoms are binned on an m³ cell list in fractional coordinates (m ~ N^(1/3)), so each
!> candidate t = s_B - s_1 is checked in O(N_atom) and the whole search costs O(N_atom²).
!> \param ri_rs ...
!> \param images images(A, t) = B(A, t); column 1 is the identity t = 0
! **************************************************************************************************
   SUBROUTINE translation_equivalent_atom_images(ri_rs, images)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      INTEGER, ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: images

      REAL(KIND=dp), PARAMETER                           :: eps_trans = 1.0E-5_dp

      INTEGER                                            :: d1, d2, d3, iatom, icand, jatom, natom, &
                                                            nbin, ntrans
      INTEGER, ALLOCATABLE                               :: head(:), image(:), kinds(:), next(:), &
                                                            trans_images(:, :)
      INTEGER, DIMENSION(3)                              :: ib, jb
      LOGICAL                                            :: found, valid
      LOGICAL, DIMENSION(3)                              :: periodic
      REAL(KIND=dp), ALLOCATABLE                         :: s(:, :)
      REAL(KIND=dp), DIMENSION(3)                        :: d, q, t
      TYPE(cell_type), POINTER                           :: cell

      natom = ri_rs%n_atom
      ntrans = 1
      cell => ri_rs%cell
      periodic(:) = cell%perd(:) == 1
      IF (natom > 1 .AND. ANY(periodic)) THEN
         ALLOCATE (s(3, natom), kinds(natom), next(natom), image(natom))
         DO iatom = 1, natom
            s(:, iatom) = MATMUL(cell%h_inv, ri_rs%particle_set(iatom)%r)
            kinds(iatom) = ri_rs%particle_set(iatom)%atomic_kind%kind_number
         END DO
         ! each translation maps atom 1 onto a different atom of its kind
         ALLOCATE (trans_images(natom, COUNT(kinds == kinds(1))))
         trans_images(:, 1) = [(iatom, iatom=1, natom)]
         nbin = MAX(1, FLOOR(REAL(natom, dp)**(1.0_dp/3.0_dp)))
         ALLOCATE (head(nbin**3))
         head(:) = 0
         DO iatom = 1, natom
            ib(:) = MIN(nbin - 1, FLOOR(MODULO(s(:, iatom), 1.0_dp)*nbin))
            next(iatom) = head(1 + ib(1) + nbin*(ib(2) + nbin*ib(3)))
            head(1 + ib(1) + nbin*(ib(2) + nbin*ib(3))) = iatom
         END DO
         DO icand = 2, natom
            IF (kinds(icand) /= kinds(1)) CYCLE
            t(:) = s(:, icand) - s(:, 1)
            ! no translations along non-periodic directions
            IF (ANY(.NOT. periodic .AND. ABS(t)*NORM2(cell%hmat, DIM=1) > eps_trans)) CYCLE
            valid = .TRUE.
            DO iatom = 1, natom
               q(:) = s(:, iatom) + t
               ib(:) = MIN(nbin - 1, FLOOR(MODULO(q, 1.0_dp)*nbin))
               found = .FALSE.
               ! search the 27 neighbouring bins of q for B with Eq. (T1)
               DO d3 = -1, 1
                  DO d2 = -1, 1
                     DO d1 = -1, 1
                        jb(:) = MODULO(ib + [d1, d2, d3], nbin)
                        jatom = head(1 + jb(1) + nbin*(jb(2) + nbin*jb(3)))
                        DO WHILE (jatom > 0 .AND. .NOT. found)
                           IF (kinds(jatom) == kinds(iatom)) THEN
                              d(:) = q - s(:, jatom)
                              WHERE (periodic) d = d - ANINT(d)
                              IF (NORM2(MATMUL(cell%hmat, d)) < eps_trans) THEN
                                 found = .TRUE.
                                 image(iatom) = jatom
                              END IF
                           END IF
                           jatom = next(jatom)
                        END DO
                     END DO
                  END DO
               END DO
               IF (.NOT. found) THEN
                  valid = .FALSE.
                  EXIT
               END IF
            END DO
            IF (valid) THEN
               ntrans = ntrans + 1
               trans_images(:, ntrans) = image
            END IF
         END DO
         DEALLOCATE (s, kinds, next, image, head)
         ALLOCATE (images(natom, ntrans), SOURCE=trans_images(:, 1:ntrans))
         DEALLOCATE (trans_images)
      ELSE
         ALLOCATE (images(natom, 1))
         images(:, 1) = [(iatom, iatom=1, natom)]
      END IF

   END SUBROUTINE translation_equivalent_atom_images

! **************************************************************************************************
!> \brief Computes the regularized RI-RS fit from an AO collocation matrix and a replicated RHS.
!>
!>          D_ll' = [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]²,
!>          d_l = 1/sqrt(max(D_ll, jacobi_floor)),
!>          D'_ll' = d_l D_ll' d_l' + λ δ_ll',
!>          Σ_l' D'_ll' Z'_l'P = d_l d_lP,
!>          Z_lP = d_l Z'_lP.
!>
!>        The RI-RS least-squares construction and balancing are described by Duchemin and
!>        Blase, arXiv:1902.00066, Sec. II.3. Here jacobi_floor bounds D_ll from below in
!>        both the LAPACK and ScaLAPACK paths. The regularization λ is added after Jacobi
!>        scaling; in the unscaled system its diagonal contribution is λ/d_l².
!> \param phi_local AO values on the fitting grid, replicated within the solve subgroup
!> \param d_lp replicated RHS d_lP on entry and fitted coefficients Z_lP on return
!> \param tikhonov regularization parameter λ in the Jacobi-scaled space
!> \param para_env_sub optional subgroup communicator for the distributed solve
!> \param blacs_env_sub optional BLACS context, supplied together with para_env_sub
! **************************************************************************************************
   SUBROUTINE solve_Z_lP_of_cluster(phi_local, d_lp, tikhonov, para_env_sub, blacs_env_sub)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi_local
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: d_lp
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: para_env_sub
      TYPE(cp_blacs_env_type), OPTIONAL, POINTER         :: blacs_env_sub

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_Z_lP_of_cluster'

      INTEGER                                            :: handle, handle2, info, n_grid, n_rhs
      REAL(KIND=dp), ALLOCATABLE                         :: D_ll(:, :), jacobi_scale(:)

      CALL timeset(routineN, handle)

      n_grid = SIZE(phi_local, 1)
      n_rhs = SIZE(d_lp, 2)
      CPASSERT(SIZE(d_lp, 1) == n_grid)
      CPASSERT(PRESENT(para_env_sub) .EQV. PRESENT(blacs_env_sub))
      IF (PRESENT(para_env_sub)) THEN
         ! Only the row norms are replicated; the distributed solve builds D_ll' itself.
         ALLOCATE (jacobi_scale(n_grid))
         CALL jacobi_scale_of_ri_rs_fit(phi_local, jacobi_scale)
      ELSE
         CALL cholesky_factor_of_ri_rs_fit(phi_local, tikhonov, D_ll, jacobi_scale, info)
         IF (info /= 0) CPABORT('RI-RS Cholesky factorization failed')
      END IF

      ! Pre-scale the right-hand side: d_lP <- d_l d_lP.
      CALL scale_rows_by_diag(d_lp, jacobi_scale)
      IF (PRESENT(para_env_sub)) THEN
         CALL solve_D_lp_distributed(phi_local, jacobi_scale, d_lp, tikhonov, &
                                     para_env_sub, blacs_env_sub)
      ELSE
         ! Solve Σ_l' D'_ll' Z'_l'P = d_l d_lP, overwriting d_lp with Z'_lP.
         CALL timeset(routineN//'_dpotrs', handle2)
         CALL dpotrs('L', n_grid, n_rhs, D_ll, n_grid, d_lp, n_grid, info)
         CALL timestop(handle2)
         IF (info /= 0) CPABORT('RI-RS Cholesky solve failed')
      END IF
      ! Undo the conditioning on the solution: Z_lP = d_l Z'_lP.
      CALL scale_rows_by_diag(d_lp, jacobi_scale)

      CALL timestop(handle)

   END SUBROUTINE solve_Z_lP_of_cluster

! **************************************************************************************************
!> \brief Jacobi scaling of the distributed RI-RS fit from the replicated AO values,
!>          d_l = 1/max(Σ_μ ϕ_μ(r_l)², sqrt(jacobi_floor)) = 1/sqrt(max(D_ll, jacobi_floor)).
!> \param phi AO values ϕ_μ(r_l) indexed (grid point, AO)
!> \param jacobi_scale d_l
! **************************************************************************************************
   SUBROUTINE jacobi_scale_of_ri_rs_fit(phi, jacobi_scale)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: jacobi_scale

      INTEGER                                            :: i, n_grid

      n_grid = SIZE(phi, 1)
      CPASSERT(SIZE(jacobi_scale) == n_grid)
      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(n_grid, phi, jacobi_scale) &
      !$OMP PRIVATE(i) SCHEDULE(STATIC)
      DO i = 1, n_grid
         jacobi_scale(i) = 1.0_dp/MAX(DOT_PRODUCT(phi(i, :), phi(i, :)), SQRT(jacobi_floor))
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE jacobi_scale_of_ri_rs_fit

! **************************************************************************************************
!> \brief Build K = d D d + λ I and its Cholesky factor, with D_ll' = [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]² and
!>        scaling d_l.
!>        The lower triangle is used throughout; the Cholesky factor is kept for the later solves.
!>        See solve_Z_lP_of_cluster for the RI-RS balancing convention and reference.
!> \param phi AO values ϕ_μ(r_l) indexed (grid point, AO)
!> \param tikhonov regularization in the Jacobi-scaled space
!> \param cholesky_factor lower Cholesky factor of K on successful return
!> \param jacobi_scale pair-feature scales d_l
!> \param info LAPACK factorization status; the caller chooses how to handle failure
! **************************************************************************************************
   SUBROUTINE cholesky_factor_of_ri_rs_fit(phi, tikhonov, cholesky_factor, jacobi_scale, info)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cholesky_factor(:, :), jacobi_scale(:)
      INTEGER, INTENT(OUT)                               :: info

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cholesky_factor_of_ri_rs_fit'

      INTEGER                                            :: handle, handle2, i, j, n_grid

      CALL timeset(routineN, handle)
      n_grid = SIZE(phi, 1)
      ALLOCATE (cholesky_factor(n_grid, n_grid), jacobi_scale(n_grid))
      ! First form S_ll' = Σ_μ ϕ_μ(r_l) ϕ_μ(r_l'); D_ll' = S_ll'².
      CALL timeset(routineN//'_dsyrk', handle2)
      CALL dsyrk('L', 'N', n_grid, SIZE(phi, 2), 1.0_dp, phi, n_grid, 0.0_dp, cholesky_factor, n_grid)
      CALL timestop(handle2)
      DO i = 1, n_grid
         jacobi_scale(i) = 1.0_dp/MAX(cholesky_factor(i, i), SQRT(jacobi_floor))
      END DO
      ! Add λ after Jacobi scaling. Assign the shrinking columns cyclically.
      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(n_grid, cholesky_factor, jacobi_scale, tikhonov) &
      !$OMP PRIVATE(j, i) SCHEDULE(STATIC, 1)
      DO j = 1, n_grid
         DO i = j, n_grid
            cholesky_factor(i, j) = cholesky_factor(i, j)**2*jacobi_scale(i)*jacobi_scale(j)
         END DO
         cholesky_factor(j, j) = cholesky_factor(j, j) + tikhonov
      END DO
      !$OMP END PARALLEL DO
      CALL timeset(routineN//'_dpotrf', handle2)
      CALL dpotrf('L', n_grid, cholesky_factor, n_grid, info)
      CALL timestop(handle2)
      CALL timestop(handle)
   END SUBROUTINE cholesky_factor_of_ri_rs_fit

! **************************************************************************************************
!> \brief Balance independent panels across threads, keeping BLAS calls wide.
!> \param n local columns or rows
!> \param limit maximum panel width, a multiple of eight
!> \return panel width
! **************************************************************************************************
   INTEGER FUNCTION fit_block_size(n, limit) RESULT(width)
      INTEGER, INTENT(IN)                                :: n, limit

      INTEGER, PARAMETER                                 :: granularity = 8

      INTEGER                                            :: batches, threads

      ! Spread panels evenly over the team. Round widths up to multiples of
      ! eight to keep the BLAS kernels efficient for small local problems.
      threads = omp_get_num_threads()
      batches = ((n - 1)/limit/threads + 1)*threads
      width = ((n - 1)/batches/granularity + 1)*granularity
   END FUNCTION fit_block_size

! **************************************************************************************************
!> \brief Solve Σ_l' K_ll' Z'_l'P = b_lP with the Cholesky factor of K that every rank of atom_env
!>        holds. Every rank solves the RI columns P of its own (rows_of_rank), OpenMP threads take
!>        batches of these columns; Z' (and C) are then replicated within atom_env.
!>        With response_coefficients also Y = K^-1 Z' and C_lP = Z'_lP + λ Y_lP.
!> \param cholesky_factor lower Cholesky factor of K, indexed (grid point, grid point)
!> \param b right-hand sides b_lP, replicated within atom_env
!> \param tikhonov regularization λ in the Jacobi-scaled space
!> \param atom_env MPI group sharing the grid points of the cluster
!> \param z_prime fit coefficients Z'_lP
!> \param response_coefficients optional C_lP for the gradient
! **************************************************************************************************
   SUBROUTINE solve_ri_columns_with_cholesky_factor(cholesky_factor, b, tikhonov, atom_env, &
                                                    z_prime, response_coefficients)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: cholesky_factor, b
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(OUT)                                     :: z_prime
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(OUT), OPTIONAL                           :: response_coefficients

      INTEGER, PARAMETER                                 :: max_ri_batch_size = 32

      INTEGER                                            :: first, first_ri, info, irank, last, &
                                                            last_ri, n_grid, n_ri, n_ri_of_rank, &
                                                            ri_batch_size
      INTEGER, ALLOCATABLE                               :: counts(:), displacements(:)
      REAL(KIND=dp), ALLOCATABLE                         :: own_columns(:, :)

      n_grid = SIZE(b, 1)
      n_ri = SIZE(b, 2)
      CALL rows_of_rank(n_ri, atom_env%mepos, atom_env%num_pe, first_ri, last_ri)
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(first_ri, last_ri, n_grid, b, z_prime, cholesky_factor, tikhonov, &
      !$OMP        response_coefficients) &
      !$OMP PRIVATE(first, last, info, ri_batch_size)
      ri_batch_size = fit_block_size(last_ri - first_ri + 1, max_ri_batch_size)
      !$OMP DO SCHEDULE(STATIC)
      DO first = first_ri, last_ri, ri_batch_size
         last = MIN(first + ri_batch_size - 1, last_ri)
         z_prime(:, first:last) = b(:, first:last)
         CALL dpotrs('L', n_grid, last - first + 1, cholesky_factor, n_grid, &
                     z_prime(:, first:last), n_grid, info)
         IF (info /= 0) CPABORT("RI-RS grid fit Cholesky solve failed")
         IF (.NOT. PRESENT(response_coefficients)) CYCLE
         response_coefficients(:, first:last) = z_prime(:, first:last)
         IF (tikhonov > 0.0_dp) THEN
            CALL dpotrs('L', n_grid, last - first + 1, cholesky_factor, n_grid, &
                        response_coefficients(:, first:last), n_grid, info)
            IF (info /= 0) CPABORT("RI-RS grid fit response solve failed")
            response_coefficients(:, first:last) = z_prime(:, first:last) + &
                                                   tikhonov*response_coefficients(:, first:last)
         END IF
      END DO
      !$OMP END DO NOWAIT
      !$OMP END PARALLEL
      IF (atom_env%num_pe == 1) RETURN

      ! The columns of a rank are one contiguous block of the column-major matrix.
      ALLOCATE (counts(atom_env%num_pe), displacements(atom_env%num_pe))
      DO irank = 0, atom_env%num_pe - 1
         CALL rows_of_rank(n_ri, irank, atom_env%num_pe, first, n_rows=n_ri_of_rank)
         counts(irank + 1) = n_grid*n_ri_of_rank
         displacements(irank + 1) = n_grid*(first - 1)
      END DO
      ALLOCATE (own_columns(n_grid, first_ri:last_ri))
      own_columns(:, :) = z_prime(:, first_ri:last_ri)
      CALL atom_env%allgatherv(own_columns, z_prime, counts, displacements)
      IF (PRESENT(response_coefficients)) THEN
         own_columns(:, :) = response_coefficients(:, first_ri:last_ri)
         CALL atom_env%allgatherv(own_columns, response_coefficients, counts, displacements)
      END IF
   END SUBROUTINE solve_ri_columns_with_cholesky_factor

! **************************************************************************************************
!> \brief Evaluate the normalized cluster residual and its exact derivative in AO space.
!>
!>        V_lμ = sqrt(d_l) ϕ_μ(r_l), S = V V^T, K = S∘S + λI, and K Z' = b, with
!>        b_lP = V_l^T B_P V_l with the symmetric AO matrices B_P.
!>        The objective is ||B - A Z'||²/||B||², A_:l = svec(V_l V_l^T), without a penalty term.
!>        For λ>0 the derivative includes the response of the regularized coefficients.
!>        Every rank of atom_env holds all of B. K is distributed block-cyclically over atom_env
!>        and factored with ScaLAPACK; b, Z' and the response coefficients are replicated within
!>        atom_env. b and the derivative are computed on the grid points of this rank
!>        (rows_of_rank), the explicit residual on its AO pairs.
!>        The balancing convention and RI-RS reference are given in solve_Z_lP_of_cluster.
!> \param phi unscaled AO values ϕ_μ(r_l) indexed (grid point, AO), replicated within atom_env
!> \param int_3c upper-triangle three-center integrals indexed (combination i of RI functions of the centre, AO pair)
!> \param integral_norm2 ||B||² over all RI columns of the cluster
!> \param tikhonov regularization in the Jacobi-scaled space
!> \param atom_env MPI group sharing the grid points of the cluster
!> \param atom_blacs_env BLACS context of atom_env for K
!> \param normalized_error normalized squared residual
!> \param fit_successful false if the target is empty or the regularized fit cannot be solved
!> \param ao_gradient derivative with respect to the unscaled AO values; complete on the grid points
!>        of this rank (rows_of_rank), the other rows are not used
!> \param max_abs_error optional largest absolute unweighted integral error
! **************************************************************************************************
   SUBROUTINE ri_rs_fit_error_and_grid_gradient(phi, int_3c, integral_norm2, tikhonov, &
                                                atom_env, atom_blacs_env, normalized_error, &
                                                fit_successful, ao_gradient, max_abs_error)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: int_3c
      REAL(KIND=dp), INTENT(IN)                          :: integral_norm2, tikhonov
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      TYPE(cp_blacs_env_type), POINTER                   :: atom_blacs_env
      REAL(KIND=dp), INTENT(OUT)                         :: normalized_error
      LOGICAL, INTENT(OUT)                               :: fit_successful
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT), &
         OPTIONAL                                        :: ao_gradient
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: max_abs_error

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_rs_fit_error_and_grid_gradient'

      INTEGER                                            :: first_pair, first_row, handle, handle2, &
                                                            i, imu, info, inu, ip, j, last_pair, &
                                                            last_row, n_ao, n_grid, n_pair, n_ri, &
                                                            nrow_block
      INTEGER, ALLOCATABLE                               :: mu(:), nu(:)
      LOGICAL                                            :: replicated_K
      REAL(KIND=dp)                                      :: error_scale, projection, residual_max, &
                                                            residual_norm2, roundoff_estimate, &
                                                            row_norm2, value, weight
      REAL(KIND=dp), ALLOCATABLE                         :: b(:, :), cholesky_factor(:, :), &
                                                            coefficient_work(:, :), &
                                                            jacobi_scale(:), v(:, :), z_prime(:, :)
      REAL(KIND=dp), DIMENSION(2)                        :: fit_terms
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_b, fm_struct_K
      TYPE(cp_fm_type)                                   :: fm_b, fm_K

      CALL timeset(routineN, handle)
      n_grid = SIZE(phi, 1)
      n_ao = SIZE(phi, 2)
      n_pair = SIZE(int_3c, 2)
      n_ri = SIZE(int_3c, 1)
      CPASSERT(n_pair == INT(n_ao, int_8)*(n_ao + 1_int_8)/2)
      IF (PRESENT(ao_gradient)) THEN
         CPASSERT(ALL(SHAPE(ao_gradient) == SHAPE(phi)))
         ao_gradient = 0.0_dp
      END IF
      CPASSERT(tikhonov >= 0.0_dp)
      normalized_error = HUGE(normalized_error)
      IF (PRESENT(max_abs_error)) max_abs_error = HUGE(max_abs_error)
      fit_successful = .FALSE.
      IF (n_grid < 1 .OR. integral_norm2 <= TINY(1.0_dp)) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ! K_ll' = d_l D_ll' d_l' + λ δ_ll' and its Cholesky factor. Up to a few thousand grid points
      ! (molecules, small cells) every rank factors K with LAPACK and solves for the RI columns of
      ! its own, with OpenMP over column batches: ScaLAPACK with one thread per rank is slower
      ! there. A larger K is distributed over atom_env and factored with ScaLAPACK.
      ! All ranks of atom_env get the same info and return together on failure.
      replicated_K = atom_env%num_pe == 1 .OR. n_grid <= max_grid_points_of_replicated_K
      CALL timeset(routineN//'_cholesky', handle2)
      IF (replicated_K) THEN
         CALL cholesky_factor_of_ri_rs_fit(phi, tikhonov, cholesky_factor, jacobi_scale, info)
      ELSE
         ALLOCATE (jacobi_scale(n_grid))
         !$OMP PARALLEL DO DEFAULT(NONE) SHARED(n_grid, phi, jacobi_scale) PRIVATE(i) &
         !$OMP SCHEDULE(STATIC)
         DO i = 1, n_grid
            jacobi_scale(i) = 1.0_dp/MAX(DOT_PRODUCT(phi(i, :), phi(i, :)), SQRT(jacobi_floor))
         END DO
         !$OMP END PARALLEL DO
         NULLIFY (fm_struct_K, fm_struct_b)
         ! Blocks of 128 grid points: pdpotrf and pdpotrs of a few thousand grid points are
         ! 15-30 % faster than with the default 64 on 1-16 ranks.
         CALL cp_fm_struct_create(fm_struct_K, para_env=atom_env, context=atom_blacs_env, &
                                  nrow_global=n_grid, ncol_global=n_grid, &
                                  nrow_block=128, ncol_block=128)
         CALL cp_fm_struct_get(fm_struct_K, nrow_block=nrow_block)
         CALL cp_fm_struct_create(fm_struct_b, para_env=atom_env, context=atom_blacs_env, &
                                  nrow_global=n_grid, ncol_global=n_ri, &
                                  nrow_block=nrow_block, ncol_block=nrow_block, &
                                  square_blocks=.FALSE., force_block=.TRUE.)
         CALL cp_fm_create(fm_K, fm_struct_K)
         CALL cp_fm_create(fm_b, fm_struct_b)
         CALL build_ri_rs_fit_matrix(phi, jacobi_scale, tikhonov, fm_K)
         CALL cp_fm_cholesky_decompose(fm_K, n=n_grid, info_out=info)
      END IF
      CALL timestop(handle2)
      IF (info /= 0) THEN
         IF (.NOT. replicated_K) THEN
            CALL cp_fm_release(fm_K)
            CALL cp_fm_release(fm_b)
            CALL cp_fm_struct_release(fm_struct_K)
            CALL cp_fm_struct_release(fm_struct_b)
         END IF
         CALL timestop(handle)
         RETURN
      END IF
      ALLOCATE (v(n_grid, n_ao))
      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(n_ao, v, jacobi_scale, phi) PRIVATE(imu) SCHEDULE(STATIC)
      DO imu = 1, n_ao
         v(:, imu) = SQRT(jacobi_scale)*phi(:, imu)
      END DO
      !$OMP END PARALLEL DO

      ! Keep the fitted coefficients and their response for the grid-space gradient.
      fit_terms(:) = 0.0_dp
      CALL timeset(routineN//'_ri_panels', handle2)
      ALLOCATE (mu(n_pair), nu(n_pair), b(n_grid, n_ri), z_prime(n_grid, n_ri))
      j = 0
      DO inu = 1, n_ao
         DO imu = 1, inu
            j = j + 1
            mu(j) = imu
            nu(j) = inu
         END DO
      END DO
      ! b_lP on the grid points of this rank, then replicated within atom_env for the solve.
      CALL rows_of_rank(n_grid, atom_env%mepos, atom_env%num_pe, first_row, last_row)
      CALL contract_ao_pairs(v(first_row:last_row, :), int_3c, mu, nu, n_ri, &
                             b(first_row:last_row, :))
      CALL allgather_grid_point_rows(b, atom_env)
      ! Z' = K^-1 b; for the gradient also Y = K^-1 Z' and C = Z' + λY (λ=0 needs no Y).
      IF (PRESENT(ao_gradient)) ALLOCATE (coefficient_work(n_grid, n_ri))
      IF (replicated_K) THEN
         IF (PRESENT(ao_gradient)) THEN
            CALL solve_ri_columns_with_cholesky_factor(cholesky_factor, b, tikhonov, atom_env, &
                                                       z_prime, coefficient_work)
         ELSE
            CALL solve_ri_columns_with_cholesky_factor(cholesky_factor, b, tikhonov, atom_env, &
                                                       z_prime)
         END IF
         DEALLOCATE (cholesky_factor)
      ELSE
         CALL cp_fm_set_submatrix(fm_b, b)
         CALL cp_fm_cholesky_solve(fm_K, fm_b, n=n_grid, info_out=info)
         IF (info /= 0) CPABORT("RI-RS grid fit Cholesky solve failed")
         CALL cp_fm_get_submatrix(fm_b, z_prime)
         IF (PRESENT(ao_gradient)) THEN
            IF (tikhonov > 0.0_dp) THEN
               CALL cp_fm_cholesky_solve(fm_K, fm_b, n=n_grid, info_out=info)
               IF (info /= 0) CPABORT("RI-RS grid fit response solve failed")
               CALL cp_fm_get_submatrix(fm_b, coefficient_work)
               coefficient_work(:, :) = z_prime + tikhonov*coefficient_work
            ELSE
               coefficient_work(:, :) = z_prime
            END IF
         END IF
         CALL cp_fm_release(fm_K)
         CALL cp_fm_release(fm_b)
         CALL cp_fm_struct_release(fm_struct_K)
         CALL cp_fm_struct_release(fm_struct_b)
      END IF
      ! b and Z' are replicated: every rank sums the objective in the same order.
      DO ip = 1, n_ri
         fit_terms(1) = fit_terms(1) + DOT_PRODUCT(z_prime(:, ip), b(:, ip))
         fit_terms(2) = fit_terms(2) + DOT_PRODUCT(z_prime(:, ip), z_prime(:, ip))
      END DO
      DEALLOCATE (b)
      CALL timestop(handle2)
      ! K Z' = b implies ||B-AZ'||² = ||B||² - tr(Z'^T b) - λ ||Z'||².
      value = fit_terms(1)
      weight = tikhonov*fit_terms(2)
      residual_norm2 = integral_norm2 - value - weight
      error_scale = integral_norm2 + ABS(value) + weight
      ! Large coefficients can also amplify the factorization's backward error. The matrix
      ! d D d has diagonal <= 1, hence ||K||_2 <= n_grid + λ; use a conservative roundoff estimate.
      roundoff_estimate = 8.0_dp*EPSILON(1.0_dp)*REAL(n_grid, dp)* &
                          (REAL(n_grid, dp) + tikhonov)*fit_terms(2)
      ! Near an exact fit, use bounded AO-pair blocks to avoid cancellation. This path also
      ! supplies the final maximum-error diagnostic, without storing a pair-by-RI residual.
      IF (PRESENT(max_abs_error) .OR. &
          residual_norm2 <= MAX(SQRT(EPSILON(1.0_dp))*error_scale, roundoff_estimate)) THEN
         CALL timeset(routineN//'_residual', handle2)
         CALL rows_of_rank(n_pair, atom_env%mepos, atom_env%num_pe, first_pair, last_pair)
         CALL explicit_residual(v, int_3c(:, first_pair:last_pair), z_prime, &
                                mu(first_pair:last_pair), &
                                nu(first_pair:last_pair), residual_norm2, residual_max)
         CALL atom_env%sum(residual_norm2)
         IF (PRESENT(max_abs_error)) THEN
            max_abs_error = residual_max
            CALL atom_env%max(max_abs_error)
         END IF
         CALL timestop(handle2)
      END IF
      normalized_error = residual_norm2/integral_norm2

      fit_successful = .TRUE.
      IF (.NOT. PRESENT(ao_gradient)) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL timeset(routineN//'_gradient', handle2)
      ! Pair part on the grid points of this rank.
      CALL contract_ao_pairs(v(first_row:last_row, :), int_3c, mu, nu, n_ri, &
                             coefficient_work(first_row:last_row, :), &
                             ao_gradient(first_row:last_row, :))
      CALL add_grid_gradient(n_grid, n_ao, n_ri, first_row, last_row, v, z_prime, &
                             coefficient_work, ao_gradient)
      ! V_lμ = sqrt(d_l) ϕ_μ(r_l). Differentiate the normalization only above the floor;
      ! on the clamped branch d_l is constant, including at the branch boundary.
      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(first_row, last_row, integral_norm2, phi, ao_gradient, jacobi_scale) &
      !$OMP PRIVATE(i, row_norm2, projection) SCHEDULE(STATIC)
      DO i = first_row, last_row
         ao_gradient(i, :) = (4.0_dp/integral_norm2)*ao_gradient(i, :)
         row_norm2 = DOT_PRODUCT(phi(i, :), phi(i, :))
         IF (row_norm2 > SQRT(jacobi_floor)) THEN
            projection = DOT_PRODUCT(phi(i, :), ao_gradient(i, :))/row_norm2
            ao_gradient(i, :) = ao_gradient(i, :) - projection*phi(i, :)
         END IF
         ao_gradient(i, :) = SQRT(jacobi_scale(i))*ao_gradient(i, :)
      END DO
      !$OMP END PARALLEL DO
      CALL timestop(handle2)
      CALL timestop(handle)
   END SUBROUTINE ri_rs_fit_error_and_grid_gradient

! **************************************************************************************************
!> \brief Form b_lP = V_l^T B_P V_l, or accumulate -Σ_P C_lP (V B_P)_l for its derivative.
!>        Each worker owns grid rows and streams blocks of packed AO pairs through GEMM.
!> \param v scaled AO values
!> \param int_3c upper triangle of the target integrals
!> \param mu first AO of each pair
!> \param nu second AO of each pair
!> \param n_ri number of RI functions
!> \param coefficients fitted RHS on output, or response coefficients C on input for the gradient
!> \param gradient optional rank-local AO derivative accumulator
! **************************************************************************************************
   SUBROUTINE contract_ao_pairs(v, int_3c, mu, nu, n_ri, coefficients, gradient)
      REAL(KIND=dp), INTENT(IN)                          :: v(:, :)
      INTEGER, INTENT(IN)                                :: mu(:), nu(:), n_ri
      REAL(KIND=dp), INTENT(IN)                          :: int_3c(n_ri, *)
      REAL(KIND=dp), INTENT(INOUT)                       :: coefficients(SIZE(v, 1), n_ri)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: gradient(:, :)

      INTEGER, PARAMETER                                 :: pair_block = 256

      INTEGER                                            :: a, b, first, grid_block, l, last, &
                                                            last_row, n_grid, npairs, nrows, p, q
      REAL(KIND=dp)                                      :: weight
      REAL(KIND=dp), ALLOCATABLE                         :: ao_pair_block(:, :)

      n_grid = SIZE(v, 1)
      IF (n_grid == 0 .OR. n_ri == 0) RETURN
      !$OMP PARALLEL DEFAULT(NONE) IF(n_grid > 32) SHARED(v, int_3c, coefficients, gradient, mu, nu, n_grid, n_ri) &
      !$OMP PRIVATE(ao_pair_block, l, last_row, grid_block, nrows, first, last, npairs, p, q, A, b, weight)
      grid_block = (n_grid - 1)/omp_get_num_threads() + 1
      ALLOCATE (ao_pair_block(grid_block, MIN(pair_block, SIZE(mu))))
      !$OMP DO SCHEDULE(STATIC)
      DO l = 1, n_grid, grid_block
         last_row = MIN(l + grid_block - 1, n_grid)
         nrows = last_row - l + 1
         DO first = 1, SIZE(mu), pair_block
            last = MIN(first + pair_block - 1, SIZE(mu))
            npairs = last - first + 1
            IF (PRESENT(gradient)) THEN
               ! W_l,(μν) = Σ_P C_lP B_(μν),P. No scatter between workers.
               CALL dgemm('N', 'N', nrows, npairs, n_ri, 1.0_dp, coefficients(l, 1), n_grid, &
                          int_3c(1, first), n_ri, 0.0_dp, ao_pair_block, SIZE(ao_pair_block, 1))
               DO p = first, last
                  q = p - first + 1
                  a = mu(p)
                  b = nu(p)
                  gradient(l:last_row, a) = gradient(l:last_row, a) - ao_pair_block(:nrows, q)*v(l:last_row, b)
                  IF (a /= b) gradient(l:last_row, b) = gradient(l:last_row, b) - ao_pair_block(:nrows, q)*v(l:last_row, a)
               END DO
            ELSE
               DO p = first, last
                  weight = MERGE(1.0_dp, 2.0_dp, mu(p) == nu(p))
                  ao_pair_block(:nrows, p - first + 1) = weight*v(l:last_row, mu(p))*v(l:last_row, nu(p))
               END DO
               CALL dgemm('N', 'T', nrows, n_ri, npairs, 1.0_dp, ao_pair_block, SIZE(ao_pair_block, 1), &
                          int_3c(1, first), n_ri, MERGE(0.0_dp, 1.0_dp, first == 1), coefficients(l, 1), n_grid)
            END IF
         END DO
      END DO
      !$OMP END DO NOWAIT
      DEALLOCATE (ao_pair_block)
      !$OMP END PARALLEL
   END SUBROUTINE contract_ao_pairs

! **************************************************************************************************
!> \brief Add the rows first_row:last_row of [(Z'T^T + TZ'^T) ∘ (VV^T)] V, T = C - Z'/2, to the
!>        AO gradient, in blocks of grid points.
!> \param n_grid number of grid points
!> \param n_ao number of AO columns
!> \param n_ri number of RI columns
!> \param first_row first grid point of this rank
!> \param last_row last grid point of this rank
!> \param v scaled AO values
!> \param z fitted coefficients Z'
!> \param c response coefficients C on entry, T = C - Z'/2 on return
!> \param gradient AO gradient accumulator
! **************************************************************************************************
   SUBROUTINE add_grid_gradient(n_grid, n_ao, n_ri, first_row, last_row, v, z, c, gradient)
      INTEGER, INTENT(IN)                                :: n_grid, n_ao, n_ri, first_row, last_row
      REAL(KIND=dp), INTENT(IN)                          :: v(n_grid, n_ao), z(n_grid, n_ri)
      REAL(KIND=dp), INTENT(INOUT)                       :: c(n_grid, n_ri), gradient(n_grid, n_ao)

      INTEGER, PARAMETER                                 :: max_grid_block = 64

      INTEGER                                            :: first, grid_block, ip, width
      REAL(KIND=dp), ALLOCATABLE                         :: cross(:, :), overlap(:, :)

      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(n_grid, n_ao, n_ri, first_row, last_row, v, z, c, gradient) &
      !$OMP PRIVATE(first, width, ip, grid_block, overlap, cross)
      !$OMP DO SCHEDULE(STATIC)
      DO ip = 1, n_ri
         c(:, ip) = c(:, ip) - 0.5_dp*z(:, ip)
      END DO
      !$OMP END DO
      grid_block = fit_block_size(last_row - first_row + 1, max_grid_block)
      ALLOCATE (overlap(n_grid, grid_block), cross(n_grid, grid_block))
      !$OMP DO SCHEDULE(STATIC)
      DO first = first_row, last_row, grid_block
         width = MIN(grid_block, last_row - first + 1)
         ! (Z'T^T)_lj and (TZ'^T)_lj for the grid points j of this block
         CALL dgemm('N', 'T', n_grid, width, n_ri, 1.0_dp, z, n_grid, c(first, 1), n_grid, &
                    0.0_dp, cross, n_grid)
         CALL dgemm('N', 'T', n_grid, width, n_ri, 1.0_dp, c, n_grid, z(first, 1), n_grid, &
                    0.0_dp, overlap, n_grid)
         ! Sum the two products before reusing the second buffer for the AO overlap.
         cross(:, :width) = cross(:, :width) + overlap(:, :width)
         CALL dgemm('N', 'T', n_grid, width, n_ao, 1.0_dp, v, n_grid, v(first, 1), n_grid, &
                    0.0_dp, overlap, n_grid)
         overlap(:, :width) = overlap(:, :width)*cross(:, :width)
         CALL dgemm('T', 'N', width, n_ao, n_grid, 1.0_dp, overlap, n_grid, v, n_grid, &
                    1.0_dp, gradient(first, 1), n_grid)
      END DO
      !$OMP END DO NOWAIT
      DEALLOCATE (overlap, cross)
      !$OMP END PARALLEL
   END SUBROUTINE add_grid_gradient

! **************************************************************************************************
!> \brief Replicate a matrix within atom_env of which every rank has computed its own rows
!>        (rows_of_rank). The rows are sent as columns of the transposed matrix, so every rank
!>        sends one contiguous block.
!> \param matrix rows of this rank on input, all rows on output, indexed (grid point, column)
!> \param atom_env MPI group sharing the grid points
! **************************************************************************************************
   SUBROUTINE allgather_grid_point_rows(matrix, atom_env)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: matrix
      TYPE(mp_para_env_type), POINTER                    :: atom_env

      INTEGER                                            :: first_row, icol, irank, last_row, n_col, &
                                                            n_row, n_rows_of_rank
      INTEGER, ALLOCATABLE                               :: counts(:), displacements(:)
      REAL(KIND=dp), ALLOCATABLE                         :: all_rows_transposed(:, :), &
                                                            own_rows_transposed(:, :)

      IF (atom_env%num_pe == 1) RETURN
      n_row = SIZE(matrix, 1)
      n_col = SIZE(matrix, 2)
      ALLOCATE (counts(atom_env%num_pe), displacements(atom_env%num_pe))
      DO irank = 0, atom_env%num_pe - 1
         CALL rows_of_rank(n_row, irank, atom_env%num_pe, first_row, n_rows=n_rows_of_rank)
         counts(irank + 1) = n_col*n_rows_of_rank
         displacements(irank + 1) = n_col*(first_row - 1)
      END DO
      CALL rows_of_rank(n_row, atom_env%mepos, atom_env%num_pe, first_row, last_row)
      ALLOCATE (own_rows_transposed(n_col, first_row:last_row), all_rows_transposed(n_col, n_row))
      own_rows_transposed(:, :) = TRANSPOSE(matrix(first_row:last_row, :))
      CALL atom_env%allgatherv(own_rows_transposed, all_rows_transposed, counts, displacements)
      !$OMP PARALLEL DO DEFAULT(NONE) SHARED(n_col, matrix, all_rows_transposed) &
      !$OMP PRIVATE(icol) SCHEDULE(STATIC)
      DO icol = 1, n_col
         matrix(:, icol) = all_rows_transposed(icol, :)
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE allgather_grid_point_rows

! **************************************************************************************************
!> \brief Reconstruct integral residuals in upper-triangle blocks for the near-exact and diagnostic paths.
!> \param v scaled AO values
!> \param int_3c upper triangle of target integrals
!> \param z fitted coefficients
!> \param mu first AO of each pair
!> \param nu second AO of each pair
!> \param norm2 rank-local squared Frobenius norm
!> \param maximum rank-local maximum absolute residual
! **************************************************************************************************
   SUBROUTINE explicit_residual(v, int_3c, z, mu, nu, norm2, maximum)
      REAL(KIND=dp), INTENT(IN)                          :: v(:, :), int_3c(:, :), z(:, :)
      INTEGER, INTENT(IN)                                :: mu(:), nu(:)
      REAL(KIND=dp), INTENT(OUT)                         :: norm2, maximum

      INTEGER, PARAMETER                                 :: pair_block = 64

      INTEGER                                            :: first, last, n_grid, n_ri, p
      REAL(KIND=dp)                                      :: block_norm, weight
      REAL(KIND=dp), ALLOCATABLE                         :: fitted(:, :), partial_norm2(:), &
                                                            products(:, :)

      n_grid = SIZE(v, 1)
      n_ri = SIZE(z, 2)
      norm2 = 0.0_dp
      maximum = 0.0_dp
      IF (SIZE(mu) == 0 .OR. n_ri == 0) RETURN
      ALLOCATE (partial_norm2((SIZE(mu) - 1)/pair_block + 1))
      !$OMP PARALLEL DEFAULT(NONE) IF(SIZE(mu) > pair_block) SHARED(v, int_3c, z, mu, nu, n_grid, n_ri, partial_norm2) &
      !$OMP PRIVATE(first, last, products, fitted, p, weight, block_norm) REDUCTION(MAX:maximum)
      ALLOCATE (products(n_grid, MIN(pair_block, SIZE(mu))), fitted(n_ri, MIN(pair_block, SIZE(mu))))
      !$OMP DO SCHEDULE(STATIC)
      DO first = 1, SIZE(mu), pair_block
         last = MIN(first + pair_block - 1, SIZE(mu))
         DO p = first, last
            products(:, p - first + 1) = v(:, mu(p))*v(:, nu(p))
         END DO
         CALL dgemm('T', 'N', n_ri, last - first + 1, n_grid, 1.0_dp, z, n_grid, products, n_grid, &
                    0.0_dp, fitted, n_ri)
         block_norm = 0.0_dp
         DO p = first, last
            fitted(:, p - first + 1) = int_3c(:, p) - fitted(:, p - first + 1)
            weight = MERGE(1.0_dp, 2.0_dp, mu(p) == nu(p))
            block_norm = block_norm + weight*SUM(fitted(:, p - first + 1)**2)
            maximum = MAX(maximum, MAXVAL(ABS(fitted(:, p - first + 1))))
         END DO
         partial_norm2(1 + (first - 1)/pair_block) = block_norm
      END DO
      !$OMP END DO NOWAIT
      DEALLOCATE (products, fitted)
      !$OMP END PARALLEL
      norm2 = SUM(partial_norm2)
   END SUBROUTINE explicit_residual

! **************************************************************************************************
!> \brief Multiplies every matrix row by the corresponding diagonal entry:
!>        A(l, :) <- d_l A(l, :).
!> \param matrix ...
!> \param diagonal ...
! **************************************************************************************************
   SUBROUTINE scale_rows_by_diag(matrix, diagonal)

      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: diagonal

      CHARACTER(LEN=*), PARAMETER :: routineN = 'scale_rows_by_diag'

      INTEGER                                            :: handle, i, j

      CALL timeset(routineN, handle)
      CPASSERT(SIZE(diagonal) == SIZE(matrix, 1))

      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(matrix, diagonal) &
      !$OMP PRIVATE(j, i) &
      !$OMP SCHEDULE(STATIC)
      DO j = 1, SIZE(matrix, 2)
         DO i = 1, SIZE(matrix, 1)
            matrix(i, j) = matrix(i, j)*diagonal(i)
         END DO
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE scale_rows_by_diag

! **************************************************************************************************
!> \brief Buffers dense Z_lP column blocks locally before scattering them to DBCSR owner ranks.
!> \param buf local block buffer
!> \param Z_local ...
!> \param local_grid_idx ...
!> \param n_local_grid ...
!> \param n_loc_ri ...
!> \param atom_P ...
!> \param r_blk_sizes ...
!> \param row_offset ...
!> \param eps_filter ...
! **************************************************************************************************
   SUBROUTINE store_Z_lP_columns(buf, Z_local, local_grid_idx, n_local_grid, n_loc_ri, &
                                 atom_P, r_blk_sizes, row_offset, eps_filter)

      TYPE(z_lp_block_buffer_type), INTENT(INOUT)        :: buf
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: Z_local
      INTEGER, DIMENSION(:), INTENT(IN)                  :: local_grid_idx
      INTEGER, INTENT(IN)                                :: n_local_grid, n_loc_ri, atom_P
      INTEGER, DIMENSION(:), INTENT(IN)                  :: r_blk_sizes, row_offset
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'store_Z_lP_columns'

      INTEGER                                            :: blk_size, current_chunk_size, g_pt, &
                                                            handle, i_blk, loc_ptr, new_cap, &
                                                            r_end, r_start
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: tmp_i
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: tmp_r
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Z_blk

      CALL timeset(routineN, handle)

      ALLOCATE (Z_blk(MAXVAL(r_blk_sizes), n_loc_ri))
      ! local_grid_idx is ascending, so one walking pointer maps sphere rows to global grid blocks.
      loc_ptr = 1

      DO i_blk = 1, SIZE(r_blk_sizes)
         r_start = row_offset(i_blk) + 1
         r_end = row_offset(i_blk) + r_blk_sizes(i_blk)
         current_chunk_size = r_blk_sizes(i_blk)
         Z_blk = 0.0_dp

         DO WHILE (loc_ptr <= n_local_grid)
            g_pt = local_grid_idx(loc_ptr)
            IF (g_pt > r_end) EXIT
            Z_blk(g_pt - r_start + 1, 1:n_loc_ri) = Z_local(loc_ptr, 1:n_loc_ri)
            loc_ptr = loc_ptr + 1
         END DO

         IF (MAXVAL(ABS(Z_blk(1:current_chunk_size, 1:n_loc_ri))) > eps_filter) THEN
            blk_size = current_chunk_size*n_loc_ri
            IF (.NOT. ALLOCATED(buf%rows)) THEN
               ALLOCATE (buf%rows(64), buf%cols(64), buf%sizes(64))
            ELSE IF (buf%nblks + 1 > SIZE(buf%rows)) THEN
               new_cap = 2*SIZE(buf%rows)
               ALLOCATE (tmp_i(new_cap))
               tmp_i(1:buf%nblks) = buf%rows(1:buf%nblks)
               CALL MOVE_ALLOC(tmp_i, buf%rows)
               ALLOCATE (tmp_i(new_cap))
               tmp_i(1:buf%nblks) = buf%cols(1:buf%nblks)
               CALL MOVE_ALLOC(tmp_i, buf%cols)
               ALLOCATE (tmp_i(new_cap))
               tmp_i(1:buf%nblks) = buf%sizes(1:buf%nblks)
               CALL MOVE_ALLOC(tmp_i, buf%sizes)
            END IF
            IF (.NOT. ALLOCATED(buf%data)) THEN
               ALLOCATE (buf%data(MAX(1024, blk_size)))
            ELSE IF (buf%ndata + blk_size > SIZE(buf%data)) THEN
               new_cap = MAX(2*SIZE(buf%data), buf%ndata + blk_size)
               ALLOCATE (tmp_r(new_cap))
               tmp_r(1:buf%ndata) = buf%data(1:buf%ndata)
               CALL MOVE_ALLOC(tmp_r, buf%data)
            END IF
            buf%nblks = buf%nblks + 1
            buf%rows(buf%nblks) = i_blk
            buf%cols(buf%nblks) = atom_P
            buf%sizes(buf%nblks) = blk_size
            buf%data(buf%ndata + 1:buf%ndata + blk_size) = &
               RESHAPE(Z_blk(1:current_chunk_size, 1:n_loc_ri), [blk_size])
            buf%ndata = buf%ndata + blk_size
         END IF
      END DO

      DEALLOCATE (Z_blk)

      CALL timestop(handle)

   END SUBROUTINE store_Z_lP_columns

! **************************************************************************************************
!> \brief Scatters buffered Z_lP blocks to their DBCSR owner ranks and finalizes mat_Z_lP.
!> \param buf local block buffer (released on exit)
!> \param mat_Z_lP destination DBCSR matrix
!> \param r_blk_sizes row block sizes
!> \param ri_blk_sizes column block sizes
! **************************************************************************************************
   SUBROUTINE scatter_Z_lP_blocks(buf, mat_Z_lP, r_blk_sizes, ri_blk_sizes)

      TYPE(z_lp_block_buffer_type), INTENT(INOUT)        :: buf
      TYPE(dbcsr_type), INTENT(INOUT)                    :: mat_Z_lP
      INTEGER, DIMENSION(:), INTENT(IN)                  :: r_blk_sizes, ri_blk_sizes

      CHARACTER(LEN=*), PARAMETER :: routineN = 'scatter_Z_lP_blocks'

      INTEGER                                            :: blk_size, c, handle, iblk, ncols, npe, &
                                                            nrecv_blks, nrows, p, pos, r, src_pos
      INTEGER, ALLOCATABLE, DIMENSION(:) :: cur_blk, cur_data, owners, rcount_blks, rcount_data, &
         rcount_rc, rdisp_blks, rdisp_data, rdisp_rc, recv_rc, scount_blks, scount_data, &
         scount_rc, sdisp_blks, sdisp_data, sdisp_rc, send_rc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: recv_data, send_data
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)

      CALL dbcsr_get_info(mat_Z_lP, group=group)
      npe = group%num_pe

      ALLOCATE (owners(buf%nblks))
      ALLOCATE (scount_blks(npe), rcount_blks(npe), sdisp_blks(npe), rdisp_blks(npe))
      ALLOCATE (scount_data(npe), rcount_data(npe), sdisp_data(npe), rdisp_data(npe))
      scount_blks = 0
      scount_data = 0

      DO iblk = 1, buf%nblks
         CALL dbcsr_get_stored_coordinates(mat_Z_lP, buf%rows(iblk), buf%cols(iblk), p)
         owners(iblk) = p + 1
         scount_blks(p + 1) = scount_blks(p + 1) + 1
         scount_data(p + 1) = scount_data(p + 1) + buf%sizes(iblk)
      END DO

      CALL group%alltoall(scount_blks, rcount_blks, 1)
      CALL group%alltoall(scount_data, rcount_data, 1)

      sdisp_blks(1) = 0
      rdisp_blks(1) = 0
      sdisp_data(1) = 0
      rdisp_data(1) = 0
      DO p = 2, npe
         sdisp_blks(p) = sdisp_blks(p - 1) + scount_blks(p - 1)
         rdisp_blks(p) = rdisp_blks(p - 1) + rcount_blks(p - 1)
         sdisp_data(p) = sdisp_data(p - 1) + scount_data(p - 1)
         rdisp_data(p) = rdisp_data(p - 1) + rcount_data(p - 1)
      END DO

      ALLOCATE (scount_rc(npe), rcount_rc(npe), sdisp_rc(npe), rdisp_rc(npe))
      scount_rc(:) = 2*scount_blks(:)
      rcount_rc(:) = 2*rcount_blks(:)
      sdisp_rc(:) = 2*sdisp_blks(:)
      rdisp_rc(:) = 2*rdisp_blks(:)

      nrecv_blks = SUM(rcount_blks)
      ALLOCATE (send_rc(2*buf%nblks), recv_rc(2*nrecv_blks))
      ALLOCATE (send_data(buf%ndata), recv_data(SUM(rcount_data)))
      ALLOCATE (cur_blk(npe), cur_data(npe))
      cur_blk(:) = sdisp_blks(:)
      cur_data(:) = sdisp_data(:)

      src_pos = 0
      DO iblk = 1, buf%nblks
         p = owners(iblk)
         blk_size = buf%sizes(iblk)
         cur_blk(p) = cur_blk(p) + 1
         send_rc(2*cur_blk(p) - 1) = buf%rows(iblk)
         send_rc(2*cur_blk(p)) = buf%cols(iblk)
         send_data(cur_data(p) + 1:cur_data(p) + blk_size) = buf%data(src_pos + 1:src_pos + blk_size)
         cur_data(p) = cur_data(p) + blk_size
         src_pos = src_pos + blk_size
      END DO

      IF (ALLOCATED(buf%rows)) DEALLOCATE (buf%rows, buf%cols, buf%sizes)
      IF (ALLOCATED(buf%data)) DEALLOCATE (buf%data)
      buf%nblks = 0
      buf%ndata = 0

      CALL group%alltoall(send_rc, scount_rc, sdisp_rc, recv_rc, rcount_rc, rdisp_rc)
      CALL group%alltoall(send_data, scount_data, sdisp_data, recv_data, rcount_data, rdisp_data)

      DEALLOCATE (owners, scount_blks, rcount_blks, sdisp_blks, rdisp_blks)
      DEALLOCATE (scount_data, rcount_data, sdisp_data, rdisp_data)
      DEALLOCATE (scount_rc, rcount_rc, sdisp_rc, rdisp_rc, cur_blk, cur_data)
      DEALLOCATE (send_rc, send_data)

      pos = 0
      DO iblk = 1, nrecv_blks
         r = recv_rc(2*iblk - 1)
         c = recv_rc(2*iblk)
         nrows = r_blk_sizes(r)
         ncols = ri_blk_sizes(c)
         blk_size = nrows*ncols
         CALL dbcsr_put_block(mat_Z_lP, row=r, col=c, &
                              block=RESHAPE(recv_data(pos + 1:pos + blk_size), [nrows, ncols]))
         pos = pos + blk_size
      END DO
      CALL dbcsr_finalize(mat_Z_lP)

      DEALLOCATE (recv_rc, recv_data)

      CALL timestop(handle)

   END SUBROUTINE scatter_Z_lP_blocks

! **************************************************************************************************
!> \brief Solves the Jacobi-scaled, regularized RI-RS system with ScaLAPACK.
!>
!>        Each rank builds its block-cyclic part of
!>
!>          D'_ll' = d_l [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]² d_l' + λ δ_ll'.
!>
!>        The Cholesky solution Z'_lP is gathered into the replicated right-hand side.
!>        The caller then restores Z_lP = d_l Z'_lP.
!> \param phi_local replicated AO values on the fitting grid
!> \param d_vec Jacobi scaling vector d_l, with the same floor as in the dense solve
!> \param d_lp replicated scaled RHS d_l d_lP on entry, intermediate solution Z'_lP on return
!> \param tikhonov ...
!> \param para_env_sub ...
!> \param blacs_env_sub ...
! **************************************************************************************************
   SUBROUTINE solve_D_lp_distributed(phi_local, d_vec, d_lp, tikhonov, para_env_sub, blacs_env_sub)

      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi_local
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: d_vec
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: d_lp
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(mp_para_env_type), POINTER                    :: para_env_sub
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env_sub

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_D_lp_distributed'

      INTEGER                                            :: handle, info, n_loc
      TYPE(cp_fm_type)                                   :: fm_b, fm_D

      CALL timeset(routineN, handle)
      n_loc = SIZE(phi_local, 1)

      CALL factorize_ri_rs_fit_matrix(phi_local, d_vec, tikhonov, para_env_sub, blacs_env_sub, fm_D)

      ! Distribute the pre-scaled RHS and solve for Z'_lP within the BLACS subgroup.
      CALL create_ri_rs_fit_rhs(fm_D, SIZE(d_lp, 2), fm_b)
      CALL cp_fm_set_submatrix(fm_b, d_lp)

      CALL cp_fm_cholesky_solve(fm_D, fm_b, n=n_loc, info_out=info)
      IF (info /= 0) CPABORT("pdpotrs failed in solve_D_lp_distributed")

      ! Replicate Z'_lP within the subgroup; the caller applies the final Jacobi rescaling.
      CALL cp_fm_get_submatrix(fm_b, d_lp)

      CALL cp_fm_release(fm_D)
      CALL cp_fm_release(fm_b)

      CALL timestop(handle)

   END SUBROUTINE solve_D_lp_distributed

! **************************************************************************************************
!> \brief Builds the distributed Jacobi-scaled, regularized RI-RS fit matrix and factorizes it,
!>        D'_ll' = d_l [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]² d_l' + λ δ_ll' = U^T U.
!> \param phi replicated AO values ϕ_μ(r_l) on the fitting grid
!> \param d_vec Jacobi scaling vector d_l
!> \param tikhonov regularization λ in the Jacobi-scaled space
!> \param para_env ranks of the distributed matrix
!> \param blacs_env BLACS context of these ranks
!> \param fm_D Cholesky factor of D'_ll', created here; the caller releases it
! **************************************************************************************************
   SUBROUTINE factorize_ri_rs_fit_matrix(phi, d_vec, tikhonov, para_env, blacs_env, fm_D)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: d_vec
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_D

      CHARACTER(LEN=*), PARAMETER :: routineN = 'factorize_ri_rs_fit_matrix'

      INTEGER                                            :: handle, info, n_grid
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_D

      CALL timeset(routineN, handle)
      n_grid = SIZE(phi, 1)
      NULLIFY (fm_struct_D)
      CALL cp_fm_struct_create(fm_struct_D, para_env=para_env, context=blacs_env, &
                               nrow_global=n_grid, ncol_global=n_grid)
      CALL cp_fm_create(fm_D, fm_struct_D)
      CALL cp_fm_struct_release(fm_struct_D)

      CALL build_ri_rs_fit_matrix(phi, d_vec, tikhonov, fm_D)

      CALL cp_fm_cholesky_decompose(fm_D, n=n_grid, info_out=info)
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "RI-RS: the Cholesky factorization of the fit "// &
                       "matrix of Z_lP failed. Increase RI_RS%TIKHONOV.")
      END IF

      CALL timestop(handle)

   END SUBROUTINE factorize_ri_rs_fit_matrix

! **************************************************************************************************
!> \brief Creates a distributed matrix of right-hand sides b_lP of the fit, n_grid × n_rhs, with
!>        the row blocking of the fit matrix fm_D.
!> \param fm_D distributed fit matrix (factorize_ri_rs_fit_matrix)
!> \param n_rhs number of right-hand sides
!> \param fm_b right-hand sides, created here; the caller releases it
! **************************************************************************************************
   SUBROUTINE create_ri_rs_fit_rhs(fm_D, n_rhs, fm_b)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_D
      INTEGER, INTENT(IN)                                :: n_rhs
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_b

      INTEGER                                            :: n_grid, nrow_block_D
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_b
      TYPE(mp_para_env_type), POINTER                    :: para_env

      NULLIFY (fm_struct_b, blacs_env, para_env)
      CALL cp_fm_get_info(fm_D, nrow_global=n_grid, nrow_block=nrow_block_D, &
                          context=blacs_env, para_env=para_env)
      CALL cp_fm_struct_create(fm_struct_b, para_env=para_env, context=blacs_env, &
                               nrow_global=n_grid, ncol_global=n_rhs, &
                               nrow_block=nrow_block_D, ncol_block=nrow_block_D, &
                               square_blocks=.FALSE., force_block=.TRUE.)
      CALL cp_fm_create(fm_b, fm_struct_b)
      CALL cp_fm_struct_release(fm_struct_b)

   END SUBROUTINE create_ri_rs_fit_rhs

! **************************************************************************************************
!> \brief Builds the blocks owned by this rank of the block-cyclic, Jacobi-scaled, regularized
!>        RI-RS fit matrix
!>
!>          D'_ll' = d_l [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]² d_l' + λ δ_ll',
!>
!>        without a replicated n_grid × n_grid matrix. Blocks strictly below the diagonal are
!>        skipped: the Cholesky factorization (pdpotrf, 'U') reads only the upper triangle.
!> \param phi replicated AO values ϕ_μ(r_l) on the fitting grid
!> \param d_vec Jacobi scaling vector d_l
!> \param tikhonov regularization λ in the Jacobi-scaled space
!> \param fm_D distributed matrix D'_ll'
! **************************************************************************************************
   SUBROUTINE build_ri_rs_fit_matrix(phi, d_vec, tikhonov, fm_D)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: d_vec
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_D

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_ri_rs_fit_matrix'
      INTEGER, PARAMETER                                 :: points_per_block = 1024

      INTEGER                                            :: handle, handle_dgemm, i_loc, ib, ie, ig, &
                                                            j_loc, jb, je, jg, kb, mb, n_ao, &
                                                            ncol_local, nrow_local, ti, tj
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE                         :: D_ll_block(:, :), phi_cols_t(:, :), &
                                                            phi_rows_t(:, :)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data

      CALL timeset(routineN, handle)
      n_ao = SIZE(phi, 2)
      CALL cp_fm_get_info(fm_D, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices, &
                          local_data=local_data)
      ALLOCATE (phi_rows_t(points_per_block, n_ao), phi_cols_t(n_ao, points_per_block), &
                D_ll_block(points_per_block, points_per_block))
      ! Pack AO values for the grid rows/columns selected by the block-cyclic FM layout.
      DO ib = 1, nrow_local, points_per_block
         ie = MIN(ib + points_per_block - 1, nrow_local)
         mb = ie - ib + 1
         !$OMP PARALLEL DO DEFAULT(NONE) &
         !$OMP SHARED(mb, n_ao, phi_rows_t, phi, row_indices, ib) &
         !$OMP PRIVATE(ti, j_loc) SCHEDULE(STATIC)
         DO j_loc = 1, n_ao
            DO ti = 1, mb
               phi_rows_t(ti, j_loc) = phi(row_indices(ib + ti - 1), j_loc)
            END DO
         END DO
         !$OMP END PARALLEL DO
         DO jb = 1, ncol_local, points_per_block
            je = MIN(jb + points_per_block - 1, ncol_local)
            kb = je - jb + 1
            ! The global indices increase with the local ones.
            IF (row_indices(ib) > col_indices(je)) CYCLE
            !$OMP PARALLEL DO DEFAULT(NONE) &
            !$OMP SHARED(kb, n_ao, phi_cols_t, phi, col_indices, jb) &
            !$OMP PRIVATE(tj, i_loc) SCHEDULE(STATIC)
            DO tj = 1, kb
               DO i_loc = 1, n_ao
                  phi_cols_t(i_loc, tj) = phi(col_indices(jb + tj - 1), i_loc)
               END DO
            END DO
            !$OMP END PARALLEL DO
            CALL timeset(routineN//'_dgemm', handle_dgemm)
            CALL dgemm('N', 'N', mb, kb, n_ao, &
                       1.0_dp, phi_rows_t, points_per_block, phi_cols_t, n_ao, &
                       0.0_dp, D_ll_block, points_per_block)
            CALL timestop(handle_dgemm)
            ! Square Σ_μ ϕ_μ(r_l) ϕ_μ(r_l') to D_ll', apply d_l d_l', and add λ on the
            ! global diagonal.
            !$OMP PARALLEL DO DEFAULT(NONE) &
            !$OMP SHARED(mb, kb, D_ll_block, d_vec, row_indices, col_indices, ib, jb) &
            !$OMP SHARED(local_data, tikhonov) &
            !$OMP PRIVATE(ti, tj, ig, jg) SCHEDULE(STATIC)
            DO tj = 1, kb
               jg = col_indices(jb + tj - 1)
               DO ti = 1, mb
                  ig = row_indices(ib + ti - 1)
                  local_data(ib + ti - 1, jb + tj - 1) = &
                     D_ll_block(ti, tj)*D_ll_block(ti, tj)*d_vec(ig)*d_vec(jg)
                  IF (ig == jg) THEN
                     local_data(ib + ti - 1, jb + tj - 1) = &
                        local_data(ib + ti - 1, jb + tj - 1) + tikhonov
                  END IF
               END DO
            END DO
            !$OMP END PARALLEL DO
         END DO
      END DO
      DEALLOCATE (phi_rows_t, phi_cols_t, D_ll_block)
      CALL timestop(handle)
   END SUBROUTINE build_ri_rs_fit_matrix

END MODULE ri_rs_grid_optimization
