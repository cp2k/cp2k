!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Optimize automatically initialized atom-centred RI-RS grids.
!> \par History
!>      09.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE ri_rs_grid_optimization
   USE OMP_LIB,                         ONLY: omp_get_num_threads,&
                                              omp_get_thread_num
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cp_lbfgs,                        ONLY: setulb
   USE gw_utils_compute_integrals,      ONLY: build_3c_integral_block_ctx,&
                                              gw_3c_ctx_create,&
                                              gw_3c_ctx_release,&
                                              gw_3c_ctx_type,&
                                              gw_3c_ws_create,&
                                              gw_3c_ws_release,&
                                              gw_3c_ws_type
   USE kinds,                           ONLY: dp,&
                                              dp_size,&
                                              int_8
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_para_env_release,&
                                              mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE ri_rs_fitting,                   ONLY: evaluate_ri_rs_fit
   USE ri_rs_grid_initialization,       ONLY: initialize_ri_rs_grid
   USE ri_rs_types,                     ONLY: rirs_grid_type
   USE ri_rs_utils,                     ONLY: collect_cluster_grid_points,&
                                              evaluate_ao_basis_on_points,&
                                              get_local_l_range,&
                                              get_rirs_cluster_atoms
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: optimize_ri_rs_grid

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_grid_optimization'

   ! Share of the available memory (in GB of 1.0E9 bytes) for the cluster integrals.
   REAL(KIND=dp), PARAMETER :: integral_memory_share = 0.8_dp, bytes_per_GB = 1.0E9_dp

   TYPE, PRIVATE :: local_cluster_3c_integrals_type
      INTEGER, ALLOCATABLE                 :: atom_indices(:)
      REAL(KIND=dp), ALLOCATABLE           :: centers(:, :), Int_3c(:, :)
      REAL(KIND=dp)                        :: Int_3c_norm2
   END TYPE local_cluster_3c_integrals_type

CONTAINS

! **************************************************************************************************
!> \brief Initialize Lebedev grids and subsequently optimize their grid-point coordinates.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE optimize_ri_rs_grid(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'optimize_ri_rs_grid'

      INTEGER                                            :: handle
      TYPE(local_cluster_3c_integrals_type), ALLOCATABLE :: cluster_3c_int(:)
      TYPE(mp_para_env_type), POINTER                    :: atom_env

      CALL timeset(routineN, handle)

      ! Validate all state and user input before the initialization consumes them.
      CALL validate_ri_rs_grid_optimization_input(bs_env)

      ! setup Lebedev initial grid inside Voronoi volume, select points with Cholesky decomp.
      CALL initialize_ri_rs_grid(bs_env)

      ! Validate the initialized RI-RS state and report the start of the optimization.
      CALL prepare_ri_rs_grid_optimization(bs_env)

      ! C_A contains atom images within R_cut; distribute (μν|P) within its MPI group.
      CALL build_cluster_3c_int(bs_env, atom_env, cluster_3c_int)

      ! E_A = Σ_{μνP∈C_A} [(μν|P) - Σ_{l∈G_A} ϕ_μ(r_l) ϕ_ν(r_l) Z_lP^(A)]².
      ! Minimize E_loc(norm) = N_atom^(-1) Σ_A [E_A / Σ_{μνP∈C_A} |(μν|P)|²].
      CALL optimize_grid_coordinates(bs_env, atom_env, cluster_3c_int)
      CALL mp_para_env_release(atom_env)

      CALL timestop(handle)

   END SUBROUTINE optimize_ri_rs_grid

! **************************************************************************************************
!> \brief Validate state and user input needed to initialize and optimize RI-RS grids.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE validate_ri_rs_grid_optimization_input(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      INTEGER                                            :: iatom, ikind

      CPASSERT(ASSOCIATED(bs_env%ri_rs%cell))
      CPASSERT(ASSOCIATED(bs_env%ri_rs%particle_set))
      CPASSERT(ASSOCIATED(bs_env%para_env))
      CPASSERT(ALLOCATED(bs_env%basis_set_AO))
      CPASSERT(ALLOCATED(bs_env%basis_set_RI))
      CPASSERT(ALLOCATED(bs_env%sizes_AO))
      CPASSERT(SIZE(bs_env%ri_rs%particle_set) == bs_env%n_atom)
      CPASSERT(SIZE(bs_env%sizes_AO) == bs_env%n_atom)
      CPASSERT(SIZE(bs_env%basis_set_AO) == SIZE(bs_env%basis_set_RI))

      IF (bs_env%ri_rs%grid_opt%rs_ao_ratio == 0.0_dp) THEN
         CPABORT("GRID_OPTIMIZATION%RS_AO_RATIO must be nonzero")
      END IF
      IF (bs_env%ri_rs%grid_opt%cutoff_atomic_cluster == 0.0_dp) THEN
         CPABORT("GRID_OPTIMIZATION%CUTOFF_ATOMIC_CLUSTER must be nonzero")
      END IF
      IF (bs_env%ri_rs%grid_opt%max_iter < 1) THEN
         CPABORT("GRID_OPTIMIZATION%MAX_ITER must be positive")
      END IF

      DO iatom = 1, bs_env%n_atom
         ikind = bs_env%ri_rs%particle_set(iatom)%atomic_kind%kind_number
         CPASSERT(ikind >= 1 .AND. ikind <= SIZE(bs_env%basis_set_AO))
         CPASSERT(ASSOCIATED(bs_env%basis_set_AO(ikind)%gto_basis_set))
         CPASSERT(ASSOCIATED(bs_env%basis_set_RI(ikind)%gto_basis_set))
         IF (bs_env%sizes_AO(iatom) < 1 .OR. &
             bs_env%basis_set_RI(ikind)%gto_basis_set%nsgf < 1) THEN
            CPABORT("Every atom in GRID_OPTIMIZATION needs ORB and RI_AUX functions")
         END IF
      END DO
   END SUBROUTINE validate_ri_rs_grid_optimization_input

! **************************************************************************************************
!> \brief Validate initialized RI-RS state and announce the grid optimization.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE prepare_ri_rs_grid_optimization(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      INTEGER                                            :: iatom, unit_nr

      CPASSERT(ALLOCATED(bs_env%ri_rs%atomic_grids))
      CPASSERT(SIZE(bs_env%ri_rs%atomic_grids) == bs_env%n_atom)

      DO iatom = 1, bs_env%n_atom
         CPASSERT(ALLOCATED(bs_env%ri_rs%atomic_grids(iatom)%raw_points))
         CPASSERT(SIZE(bs_env%ri_rs%atomic_grids(iatom)%raw_points, 1) == 3)
         CPASSERT(SIZE(bs_env%ri_rs%atomic_grids(iatom)%raw_points, 2) > 0)
      END DO

      unit_nr = bs_env%unit_nr
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(/,T2,A)') 'Started RI-RS grid optimization'
         CALL m_flush(unit_nr)
      END IF
   END SUBROUTINE prepare_ri_rs_grid_optimization

! **************************************************************************************************
!> \brief Evaluate the normalized local objective E_loc and its gradient for one L-BFGS trial vector.
!> \param grid_coordinates Flattened atom-relative grid coordinates.
!> \param atom_coordinate_offsets Starting coordinate offset for each atom.
!> \param bs_env ...
!> \param atom_env ...
!> \param cluster_3c_int Rank-local cluster three-centre integrals.
!> \param normalized_error Mean normalized squared three-centre-integral error.
!> \param coordinate_gradient Optional derivative of normalized_error with respect to coordinates.
!> \param fit_successful Whether every local-cluster evaluation succeeded.
!> \param max_abs_error Optional largest absolute three-centre-integral error.
! **************************************************************************************************
   SUBROUTINE grid_objective(grid_coordinates, atom_coordinate_offsets, bs_env, atom_env, &
                             cluster_3c_int, normalized_error, coordinate_gradient, &
                             fit_successful, max_abs_error)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: grid_coordinates
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_coordinate_offsets
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(mp_para_env_type), POINTER                    :: atom_env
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
                                         bs_env%ri_rs%atomic_grids)
      IF (PRESENT(coordinate_gradient)) THEN
         CPASSERT(SIZE(coordinate_gradient) == SIZE(grid_coordinates))
         coordinate_gradient = 0.0_dp
      END IF
      largest_error = 0.0_dp
      ALLOCATE (errors(bs_env%n_atom), SOURCE=0.0_dp)
      failed = 0
      DO icluster = 1, SIZE(cluster_3c_int)
         CALL evaluate_local_cluster(cluster_3c_int(icluster), bs_env, atom_env, atom_coordinate_offsets, &
                                     cluster_normalized_error, cluster_fit_successful, coordinate_gradient, max_abs_error)
         IF (PRESENT(max_abs_error)) largest_error = MAX(largest_error, max_abs_error)
         IF (.NOT. cluster_fit_successful) THEN
            failed = 1
            EXIT
         END IF
         ! The cluster error is already summed over its RI columns. Its gradient is still rank-local.
         IF (atom_env%mepos == 0) errors(cluster_3c_int(icluster)%atom_indices(1)) = cluster_normalized_error
      END DO
      IF (PRESENT(max_abs_error)) max_abs_error = largest_error
      CALL bs_env%para_env%max(failed)
      fit_successful = failed == 0
      IF (.NOT. fit_successful) THEN
         normalized_error = HUGE(normalized_error)
         IF (PRESENT(coordinate_gradient)) coordinate_gradient = 0.0_dp
         RETURN
      END IF
      ! E_loc(norm) = (1/N_c) Σ_A [E_A / Σ_{P ∈ A, μν ∈ C_A} |(μν|P)|²] over the N_c
      ! representatives A of the translation orbits: with tied grids E_{A+t} = E_A, so this is the
      ! average over all atoms.
      ncenters = SIZE(bs_env%ri_rs%grid_opt%grid_centers)
      CALL bs_env%para_env%sum(errors)
      normalized_error = SUM(errors)/REAL(ncenters, dp)
      IF (PRESENT(coordinate_gradient)) THEN
         CALL bs_env%para_env%sum(coordinate_gradient)
         coordinate_gradient = coordinate_gradient/REAL(ncenters, dp)
      END IF
      IF (PRESENT(max_abs_error)) CALL bs_env%para_env%max(max_abs_error)
   END SUBROUTINE grid_objective

! **************************************************************************************************
!> \brief Drive L-BFGS, repeatedly evaluating E_loc and its gradient, and return the best trial.
!> \param bs_env ...
!> \param atom_env ...
!> \param cluster_3c_int Rank-local cluster three-centre integrals.
! **************************************************************************************************
   SUBROUTINE optimize_grid_coordinates(bs_env, atom_env, cluster_3c_int)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(mp_para_env_type), POINTER                    :: atom_env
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
      lbfgs_pgtol = 1.0E-9_dp/REAL(SIZE(bs_env%ri_rs%grid_opt%grid_centers), dp)

      CALL pack_lbfgs_grid_coordinates(bs_env%ri_rs%atomic_grids, bs_env%ri_rs%grid_opt%grid_rep, &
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

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T69,I12)') &
            'RI-RS grid maximum evaluations (MAX_ITER):', bs_env%ri_rs%grid_opt%max_iter
         CALL m_flush(bs_env%unit_nr)
      END IF
      DO
         CALL setulb(SIZE(grid_coordinates), lbfgs_history, grid_coordinates, &
                     lower_bounds, upper_bounds, bound_types, &
                     normalized_error, coordinate_gradient, lbfgs_factr, lbfgs_pgtol, &
                     workspace, integer_workspace, optimizer_task, -1, line_search_state, &
                     logical_state, integer_state, real_state, -1.0_dp)
         IF (optimizer_task(1:2) == 'FG') THEN
            IF (evaluation_count >= bs_env%ri_rs%grid_opt%max_iter) EXIT
            evaluation_start = m_walltime()
            CALL grid_objective(grid_coordinates, atom_coordinate_offsets, bs_env, atom_env, &
                                cluster_3c_int, normalized_error, coordinate_gradient, &
                                evaluation_successful)
            evaluation_time = m_walltime() - evaluation_start
            evaluation_count = evaluation_count + 1
            IF (evaluation_count == 1 .AND. bs_env%unit_nr > 0) THEN
               WRITE (bs_env%unit_nr, '(T2,A,T61,ES20.12)') &
                  'RI-RS grid initial normalized error', normalized_error
               WRITE (bs_env%unit_nr, '(A)') ' '
            END IF
            IF (bs_env%unit_nr > 0) THEN
               IF (bs_env%ri_rs%grid_opt%max_iter < 50 .OR. &
                   ANY(evaluation_count == [1, 3, 10, 30, 100, 300, 1000, 3000, &
                                            10000, 30000, 100000, 300000, 1000000, &
                                            3000000, 10000000, 30000000, 100000000, &
                                            300000000, 1000000000]) .OR. &
                   evaluation_count == bs_env%ri_rs%grid_opt%max_iter) THEN
                  CALL write_ri_rs_grid_progress(bs_env%unit_nr, evaluation_count, &
                                                 bs_env%ri_rs%grid_opt%max_iter, &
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
      CALL grid_objective(best_grid_coordinates, atom_coordinate_offsets, bs_env, atom_env, &
                          cluster_3c_int, normalized_error, fit_successful=evaluation_successful, &
                          max_abs_error=max_abs_error)
      IF (.NOT. evaluation_successful) THEN
         CPABORT("RI-RS grid optimization produced no regularized fit")
      END IF

      DO iatom = 1, SIZE(bs_env%ri_rs%atomic_grids)
         bs_env%ri_rs%atomic_grids(iatom)%npts = &
            SIZE(bs_env%ri_rs%atomic_grids(iatom)%raw_points, 2)
      END DO
      bs_env%ri_rs%Z_lP_exists = .FALSE.

      unit_nr = bs_env%unit_nr
      IF (unit_nr > 0) THEN
         npoints = 0
         DO iatom = 1, SIZE(bs_env%ri_rs%atomic_grids)
            npoints = npoints + bs_env%ri_rs%atomic_grids(iatom)%npts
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
!> \param bs_env ...
!> \param sizes_ri auxiliary basis size of each atom
!> \return number of round-robin atom groups
! **************************************************************************************************
   INTEGER FUNCTION grid_fit_groups(bs_env, sizes_ri) RESULT(best)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: sizes_ri(:)

      INTEGER                                            :: center, group, group_size, jcenter, &
                                                            max_groups, ncenters, ngroups, nranks
      INTEGER, ALLOCATABLE                               :: atoms(:)
      REAL(KIND=dp)                                      :: best_cost, cost, nao, ngrid, nri
      REAL(KIND=dp), ALLOCATABLE                         :: load(:), work(:, :)

      ! the clusters are centred on the representatives of the translation orbits
      ncenters = SIZE(bs_env%ri_rs%grid_opt%grid_centers)
      nranks = bs_env%para_env%num_pe
      max_groups = MIN(nranks, ncenters)
      best = max_groups
      IF (max_groups == 1) RETURN
      ALLOCATE (work(2, ncenters), load(max_groups))
      work = 0.0_dp
      DO jcenter = bs_env%para_env%mepos + 1, ncenters, nranks
         center = bs_env%ri_rs%grid_opt%grid_centers(jcenter)
         CALL get_rirs_cluster_atoms(bs_env%ri_rs%particle_set, bs_env%ri_rs%cell, center, &
                                     bs_env%ri_rs%grid_opt%cutoff_atomic_cluster, atoms)
         nao = SUM(bs_env%sizes_AO(atoms))
         nri = sizes_ri(center)
         ngrid = SUM(bs_env%ri_rs%atomic_grids(atoms)%npts)
         ! D_ll' and its Cholesky factor are replicated. Pair contractions and solves split over RI columns.
         work(1, jcenter) = ngrid**2*(5.0_dp*nao + ngrid/3.0_dp)
         work(2, jcenter) = 2.0_dp*ngrid*(nao*(nao + 1.0_dp) + 3.0_dp*ngrid)*nri
      END DO
      CALL bs_env%para_env%sum(work)
      best_cost = HUGE(best_cost)
      DO ngroups = max_groups, 1, -1
         IF (ngroups /= max_groups .AND. MOD(nranks, ngroups) /= 0) CYCLE
         load(:ngroups) = 0.0_dp
         DO jcenter = 1, ncenters
            group = MOD(jcenter - 1, ngroups) + 1
            group_size = 1 + (nranks - group)/ngroups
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
!> \brief Distribute the cluster integrals over the RI columns of each atom's MPI group.
!> \param bs_env ...
!> \param atom_env Communicator shared by the ranks processing the same atom clusters.
!> \param cluster_3c_int Packed upper AO triangle of the RI columns held by this rank.
! **************************************************************************************************
   SUBROUTINE build_cluster_3c_int(bs_env, atom_env, cluster_3c_int)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      TYPE(local_cluster_3c_integrals_type), &
         ALLOCATABLE, INTENT(OUT)                        :: cluster_3c_int(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_cluster_3c_int'

      INTEGER :: first_ri, handle, iatom, icenter, icluster, iimage, ij, ik, ikind, imu, inu, &
         jatom, jsize, katom, ksize, last_ri, max_ao, my_group, n_ranks_over_memory, nao, &
         ncenters, ngroups, nri, offset
      INTEGER, ALLOCATABLE                               :: ao_offset(:), cells(:, :), &
                                                            n_cluster_atoms(:), pair_offset(:), &
                                                            sizes_ri(:)
      REAL(KIND=dp)                                      :: available_GB, resident_bytes
      REAL(KIND=dp), ALLOCATABLE                         :: block(:, :, :)
      TYPE(gw_3c_ctx_type)                               :: integral_context
      TYPE(gw_3c_ws_type)                                :: workspace

      CALL timeset(routineN, handle)

      ! These reference integrals use the full auxiliary basis, including with AUTO_RI.
      ALLOCATE (sizes_ri(bs_env%n_atom))
      DO iatom = 1, bs_env%n_atom
         ikind = bs_env%ri_rs%particle_set(iatom)%atomic_kind%kind_number
         sizes_ri(iatom) = bs_env%basis_set_RI(ikind)%gto_basis_set%nsgf
      END DO
      ! Clusters C_A only around the representatives A of the translation orbits: the clusters
      ! of the images are translated copies and contribute identical E_A.
      ncenters = SIZE(bs_env%ri_rs%grid_opt%grid_centers)
      ngroups = grid_fit_groups(bs_env, sizes_ri)
      my_group = MOD(bs_env%para_env%mepos, ngroups)
      ALLOCATE (atom_env)
      CALL atom_env%from_split(bs_env%para_env, my_group)
      ALLOCATE (cluster_3c_int(1 + (ncenters - 1 - my_group)/ngroups))
      CALL gw_3c_ctx_create(integral_context, bs_env, bs_env%ri_metric, &
                            basis_j=bs_env%basis_set_AO, basis_k=bs_env%basis_set_AO, &
                            basis_i=bs_env%basis_set_RI)
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      resident_bytes = 0.0_dp
      ALLOCATE (n_cluster_atoms(bs_env%n_atom))
      n_cluster_atoms(:) = 0
      DO icluster = 1, SIZE(cluster_3c_int)
         icenter = bs_env%ri_rs%grid_opt%grid_centers(1 + my_group + (icluster - 1)*ngroups)
         CALL get_rirs_cluster_atoms(bs_env%ri_rs%particle_set, bs_env%ri_rs%cell, icenter, &
                                     bs_env%ri_rs%grid_opt%cutoff_atomic_cluster, &
                                     cluster_3c_int(icluster)%atom_indices, cells, &
                                     cluster_3c_int(icluster)%centers)
         IF (atom_env%mepos == 0) n_cluster_atoms(icenter) = SIZE(cells, 2)
         ALLOCATE (ao_offset(SIZE(cells, 2)))
         nao = 0
         DO iimage = 1, SIZE(cells, 2)
            iatom = cluster_3c_int(icluster)%atom_indices(iimage)
            ao_offset(iimage) = nao
            nao = nao + bs_env%sizes_AO(iatom)
         END DO
         ! Only the RI functions P of the centre atom (image 1, cell 0) enter E_A; μ, ν run over the whole cluster.
         nri = sizes_ri(icenter)
         first_ri = INT(INT(nri, int_8)*atom_env%mepos/atom_env%num_pe) + 1
         last_ri = INT(INT(nri, int_8)*(atom_env%mepos + 1)/atom_env%num_pe)
         ! AO pairs are contiguous within each upper-triangle column.
         CPASSERT(INT(nao, int_8)*(nao + 1_int_8)/2 <= HUGE(nao))
         ALLOCATE (pair_offset(nao + 1))
         pair_offset(1) = 0
         DO inu = 1, nao
            pair_offset(inu + 1) = pair_offset(inu) + inu
         END DO
         ALLOCATE (cluster_3c_int(icluster)%Int_3c(first_ri:last_ri, pair_offset(nao + 1)))
         max_ao = MAXVAL(bs_env%sizes_AO(cluster_3c_int(icluster)%atom_indices))
         !$OMP PARALLEL DEFAULT(NONE) IF(SIZE(cells, 2) > 1 .AND. first_ri <= last_ri) &
         !$OMP SHARED(bs_env, cells, cluster_3c_int, icluster, icenter, ao_offset, nri, &
         !$OMP        first_ri, last_ri, max_ao, integral_context, pair_offset) &
         !$OMP PRIVATE(ij, ik, jatom, katom, jsize, ksize, imu, inu, offset, workspace, block)
         CALL gw_3c_ws_create(workspace, integral_context)
         IF (first_ri <= last_ri) THEN
            ALLOCATE (block(max_ao, max_ao, nri))
            ! Each upper-triangle AO image pair writes a distinct part of these RI columns.
            !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC)
            DO ik = 1, SIZE(cells, 2)
               DO ij = 1, SIZE(cells, 2)
                  IF (ij > ik) CYCLE
                  jatom = cluster_3c_int(icluster)%atom_indices(ij)
                  katom = cluster_3c_int(icluster)%atom_indices(ik)
                  jsize = bs_env%sizes_AO(jatom)
                  ksize = bs_env%sizes_AO(katom)
                  block(:jsize, :ksize, :) = 0.0_dp
                  CALL build_3c_integral_block_ctx(block, integral_context, workspace, &
                                                   atom_j=jatom, atom_k=katom, atom_i=icenter, &
                                                   cell_j=cells(:, ij), cell_k=cells(:, ik), cell_i=cells(:, 1))
                  DO inu = 1, ksize
                     offset = pair_offset(ao_offset(ik) + inu) + ao_offset(ij)
                     DO imu = 1, MERGE(inu, jsize, ij == ik)
                        cluster_3c_int(icluster)%Int_3c(first_ri:last_ri, offset + imu) = &
                           block(imu, inu, first_ri:last_ri)
                     END DO
                  END DO
               END DO
            END DO
            !$OMP END DO NOWAIT
            DEALLOCATE (block)
         END IF
         CALL gw_3c_ws_release(workspace)
         !$OMP END PARALLEL
         ! ||B||² of the upper triangle with off-diagonal pairs counted twice.
         cluster_3c_int(icluster)%Int_3c_norm2 = 0.0_dp
         DO inu = 1, nao
            ASSOCIATE (block_3c => cluster_3c_int(icluster)%Int_3c)
               cluster_3c_int(icluster)%Int_3c_norm2 = cluster_3c_int(icluster)%Int_3c_norm2 + &
                                                       SUM(block_3c(:, pair_offset(inu + 1))**2) + &
                                                       2.0_dp*SUM(block_3c(:, pair_offset(inu) + 1:pair_offset(inu + 1) - 1)**2)
            END ASSOCIATE
         END DO
         CALL atom_env%sum(cluster_3c_int(icluster)%Int_3c_norm2)
         DEALLOCATE (pair_offset)
         resident_bytes = resident_bytes + REAL(dp_size, dp)*SIZE(cluster_3c_int(icluster)%Int_3c, KIND=int_8)
         DEALLOCATE (ao_offset, cells)
      END DO
      n_ranks_over_memory = MERGE(1, 0, available_GB > 0.0_dp .AND. &
                                  resident_bytes > integral_memory_share*available_GB*bytes_per_GB)
      CALL bs_env%para_env%sum(n_ranks_over_memory)
      IF (n_ranks_over_memory > 0) THEN
         CPWARN("RI-RS grid optimization: integrals exceed the available memory per rank")
      END IF
      CALL bs_env%para_env%sum(n_cluster_atoms)
      ! The cluster of an image is the translated cluster of its representative.
      n_cluster_atoms(:) = n_cluster_atoms(bs_env%ri_rs%grid_opt%grid_rep(:))
      IF (bs_env%unit_nr > 0) THEN
         CALL write_cluster_size_line(bs_env%unit_nr, 'Minimum', bs_env%ri_rs%particle_set, &
                                      n_cluster_atoms, MINVAL(n_cluster_atoms))
         CALL write_cluster_size_line(bs_env%unit_nr, 'Maximum', bs_env%ri_rs%particle_set, &
                                      n_cluster_atoms, MAXVAL(n_cluster_atoms))
         CALL m_flush(bs_env%unit_nr)
      END IF
      CALL gw_3c_ctx_release(integral_context)

      CALL timestop(handle)

   END SUBROUTINE build_cluster_3c_int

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
!> \param cluster_3c_int Local atom indices and exact three-centre integrals.
!> \param bs_env ...
!> \param atom_env ...
!> \param atom_coordinate_offsets Starting coordinate offset for each atom.
!> \param normalized_error Normalized squared three-centre-integral error.
!> \param fit_successful Whether the regularized fitting equations were solved.
!> \param coordinate_gradient Accumulated derivative on the atom-owned grid points.
!> \param max_abs_error Optional largest absolute three-centre-integral error.
! **************************************************************************************************
   SUBROUTINE evaluate_local_cluster(cluster_3c_int, bs_env, atom_env, atom_coordinate_offsets, &
                                     normalized_error, fit_successful, coordinate_gradient, max_abs_error)
      TYPE(local_cluster_3c_integrals_type), INTENT(IN)  :: cluster_3c_int
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      INTEGER, INTENT(IN)                                :: atom_coordinate_offsets(:)
      REAL(KIND=dp), INTENT(OUT)                         :: normalized_error
      LOGICAL, INTENT(OUT)                               :: fit_successful
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: coordinate_gradient(:)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: max_abs_error

      INTEGER :: AO_offset, first, grid_point_offset, iatom, icartesian, icluster_atom, igrid, &
         ikind, ipoint, last, n_grid_points, nAO, nAO_atom, npts, xyz
      REAL(KIND=dp), ALLOCATABLE                         :: ao_gradient(:, :), grid_points(:, :), &
                                                            Phi_l_mu(:, :)
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: dPhi_alpha_l_mu(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: atom_derivatives(:, :, :)
      TYPE(gto_basis_set_type), POINTER                  :: AO_basis

      CALL collect_cluster_grid_points(bs_env%ri_rs%atomic_grids, cluster_3c_int%atom_indices, cluster_3c_int%centers, grid_points)
      n_grid_points = SIZE(grid_points, 2)
      nAO = SUM(bs_env%sizes_AO(cluster_3c_int%atom_indices))
      ALLOCATE (Phi_l_mu(n_grid_points, nAO), SOURCE=0.0_dp)
      NULLIFY (atom_derivatives)
      IF (PRESENT(coordinate_gradient)) THEN
         ALLOCATE (ao_gradient(n_grid_points, nAO))
         ALLOCATE (dPhi_alpha_l_mu(3, n_grid_points, nAO), SOURCE=0.0_dp)
      END IF
      AO_offset = 0
      DO icluster_atom = 1, SIZE(cluster_3c_int%atom_indices)
         iatom = cluster_3c_int%atom_indices(icluster_atom)
         ikind = bs_env%ri_rs%particle_set(iatom)%atomic_kind%kind_number
         AO_basis => bs_env%basis_set_AO(ikind)%gto_basis_set
         nAO_atom = AO_basis%nsgf
         IF (ALLOCATED(dPhi_alpha_l_mu)) atom_derivatives => dPhi_alpha_l_mu(:, :, AO_offset + 1:AO_offset + nAO_atom)
         CALL evaluate_ao_basis_on_points(Phi_l_mu(:, AO_offset + 1:AO_offset + nAO_atom), &
                                          grid_points, AO_basis, &
                                          cluster_3c_int%centers(:, icluster_atom) - cluster_3c_int%centers(:, 1), &
                                          bs_env%ri_rs%cell, dphi=atom_derivatives, minimum_image=.FALSE.)
         AO_offset = AO_offset + nAO_atom
      END DO
      CALL evaluate_ri_rs_fit(Phi_l_mu, cluster_3c_int%Int_3c, cluster_3c_int%Int_3c_norm2, &
                              bs_env%ri_rs%tikhonov, atom_env, normalized_error, fit_successful, &
                              ao_gradient, max_abs_error)
      IF (.NOT. PRESENT(coordinate_gradient) .OR. .NOT. fit_successful) RETURN

      ! A thread owns the same atom-grid rows in every periodic image, so it can accumulate
      ! their contributions in cluster order without synchronization between images.
      !$OMP PARALLEL DEFAULT(NONE) SHARED(cluster_3c_int, bs_env, atom_coordinate_offsets, coordinate_gradient, &
      !$OMP    ao_gradient, dPhi_alpha_l_mu) PRIVATE(grid_point_offset, icluster_atom, iatom, npts, first, last, &
      !$OMP    ipoint, igrid, icartesian, xyz)
      grid_point_offset = 0
      DO icluster_atom = 1, SIZE(cluster_3c_int%atom_indices)
         iatom = cluster_3c_int%atom_indices(icluster_atom)
         npts = bs_env%ri_rs%atomic_grids(iatom)%npts
         CALL get_local_l_range(npts, omp_get_num_threads(), omp_get_thread_num(), first, last)
         DO ipoint = first, last
            igrid = grid_point_offset + ipoint
            DO icartesian = 1, 3
               xyz = atom_coordinate_offsets(iatom) + 3*(ipoint - 1) + icartesian
               coordinate_gradient(xyz) = coordinate_gradient(xyz) + &
                                          DOT_PRODUCT(ao_gradient(igrid, :), dPhi_alpha_l_mu(icartesian, igrid, :))
            END DO
         END DO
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
      TYPE(rirs_grid_type), DIMENSION(:), INTENT(IN)     :: grids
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
      TYPE(rirs_grid_type), DIMENSION(:), INTENT(INOUT)  :: grids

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

END MODULE ri_rs_grid_optimization
