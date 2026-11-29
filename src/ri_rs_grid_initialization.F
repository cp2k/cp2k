!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Initialize atom-owned molecular or periodic RI-RS grids by Cholesky selection.
! **************************************************************************************************
MODULE ri_rs_grid_initialization
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE input_constants,                 ONLY: do_gapw_log,&
                                              ri_rs_small_cell_full_kp
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              int_8
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              lebedev_grid
   USE message_passing,                 ONLY: mp_comm_type
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_grid_atom,                    ONLY: allocate_grid_atom,&
                                              create_grid_atom,&
                                              deallocate_grid_atom,&
                                              grid_atom_type
   USE ri_rs_types,                     ONLY: rirs_grid_type
   USE ri_rs_utils,                     ONLY: evaluate_ao_basis_on_points,&
                                              filter_grid_to_voronoi,&
                                              get_rirs_cluster_atoms
   USE string_utilities,                ONLY: uppercase
   USE util,                            ONLY: locate
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_grid_initialization'

   PUBLIC :: initialize_ri_rs_grid

CONTAINS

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
!> (4)  N_R^A = ceil(α * N_AO^A)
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
!> (7)  D_ll' = [Σ_(μ in C_A) ϕ_μ(r_l) ϕ_μ(r_l')]^2.
!>
!> The first grid point is the point with the largest diagonal element,
!>
!> (8)  d_l^(0) = D_ll,                 q_1 = arg max_l d_l^(0).
!>
!> For every selected point q_k, the Cholesky column and diagonal are updated according to
!>
!> (9)  L_lk = [D_lq_k - Σ_(j<k) L_lj L_q_kj]/sqrt(d_q_k^(k-1)),
!>
!> (10) d_l^(k) = max(0, d_l^(k-1) - L_lk^2),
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
!> \param bs_env Band-structure environment containing GW parameters.
! **************************************************************************************************
   SUBROUTINE initialize_ri_rs_grid(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_ri_rs_grid'
      INTEGER, PARAMETER :: l_additional = 2, radial_quadrature = do_gapw_log
      REAL(KIND=dp), PARAMETER :: minimum_candidate_ratio = 30.0_dp

      INTEGER                                            :: handle, ikind
      REAL(KIND=dp)                                      :: candidate_ratio
      TYPE(rirs_grid_type), ALLOCATABLE                  :: radial_lebedev_grids(:)

      CALL timeset(routineN, handle)

      ! Build the Lebedev grids of Eqs. (1)-(3) for all elements in the calculation
      ALLOCATE (radial_lebedev_grids(SIZE(bs_env%basis_set_AO)))
      DO ikind = 1, SIZE(bs_env%basis_set_AO)
         candidate_ratio = MAX(minimum_candidate_ratio, 2.0_dp*rs_ao_ratio_of_kind(bs_env, ikind))
         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,T69,F12.1)') 'RS_AO_RATIO of '// &
               TRIM(bs_env%ri_rs%atomic_kind_set(ikind)%element_symbol)//' ('// &
               TRIM(bs_env%basis_set_AO(ikind)%gto_basis_set%name)//')', rs_ao_ratio_of_kind(bs_env, ikind)
         END IF
         CALL build_lebedev_grid(bs_env%basis_set_AO(ikind)%gto_basis_set, &
                                 bs_env%basis_set_RI(ikind)%gto_basis_set, &
                                 candidate_ratio, l_additional, radial_quadrature, &
                                 radial_lebedev_grids(ikind))
      END DO

      ! Apply Eqs. (5)-(12) for every atom and keep points inside Voronoi volume, Eq. (6)
      CALL cholesky_selection_and_voronoi_filtering(bs_env, radial_lebedev_grids)

      CALL broadcast_ri_rs_grids(bs_env)

      CALL timestop(handle)

   END SUBROUTINE initialize_ri_rs_grid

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
      TYPE(rirs_grid_type), INTENT(OUT)                  :: grid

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
!> \param bs_env ...
!> \param radial_lebedev_grids ...
! **************************************************************************************************
   SUBROUTINE cholesky_selection_and_voronoi_filtering(bs_env, radial_lebedev_grids)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(rirs_grid_type), INTENT(IN)                   :: radial_lebedev_grids(:)

      INTEGER                                            :: iatom, ikind, my_group, ngroups, npoints
      TYPE(mp_comm_type)                                 :: atom_env

      CPASSERT(.NOT. ALLOCATED(bs_env%ri_rs%atomic_grids))
      ALLOCATE (bs_env%ri_rs%atomic_grids(bs_env%n_atom))
      ngroups = MIN(bs_env%n_atom, bs_env%para_env%num_pe)
      my_group = MOD(bs_env%para_env%mepos, ngroups)
      CALL atom_env%from_split(bs_env%para_env, my_group)
      DO iatom = 1, bs_env%n_atom
         ikind = bs_env%ri_rs%particle_set(iatom)%atomic_kind%kind_number
         npoints = CEILING(rs_ao_ratio_of_kind(bs_env, ikind)* &
                           bs_env%basis_set_AO(ikind)%gto_basis_set%nsgf)
         bs_env%ri_rs%atomic_grids(iatom)%npts = npoints
         ALLOCATE (bs_env%ri_rs%atomic_grids(iatom)%raw_points(3, npoints))

         IF (MOD(iatom - 1, ngroups) == my_group) THEN
            CALL select_cholesky_grid_iatom(bs_env, radial_lebedev_grids, iatom, atom_env)
         END IF
      END DO
      CALL atom_env%free()
   END SUBROUTINE cholesky_selection_and_voronoi_filtering

! **************************************************************************************************
!> \brief Select one atom grid with Eqs. (5)-(12) and the atomic Voronoi cell in Eq. (6).
!> \param bs_env ...
!> \param radial_lebedev_grids ...
!> \param iatom ...
!> \param atom_env ...
! **************************************************************************************************
   SUBROUTINE select_cholesky_grid_iatom(bs_env, radial_lebedev_grids, iatom, atom_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(rirs_grid_type), INTENT(IN)                   :: radial_lebedev_grids(:)
      INTEGER, INTENT(IN)                                :: iatom
      TYPE(mp_comm_type), INTENT(IN)                     :: atom_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'select_cholesky_grid_iatom'

      CHARACTER(LEN=3*default_string_length)             :: failure
      INTEGER                                            :: handle, igrid_point, npoints, nretained
      INTEGER, ALLOCATABLE :: ao_point_indices(:), atom_n_ao(:), atom_point_offsets(:), &
         atom_value_offsets(:), cluster_atoms(:), cluster_cells(:, :), selected_indices(:)
      LOGICAL, ALLOCATABLE                               :: inside_voronoi(:)
      REAL(KIND=dp)                                      :: center(3)
      REAL(KIND=dp), ALLOCATABLE                         :: ao_values(:), cluster_centers(:, :), &
                                                            cluster_points(:, :)

      CALL timeset(routineN, handle)

      CALL get_rirs_cluster_atoms(bs_env%ri_rs%particle_set, bs_env%ri_rs%cell, iatom, &
                                  bs_env%ri_rs%grid_opt%cutoff_atomic_cluster, cluster_atoms, &
                                  cluster_cells, cluster_centers)
      center = cluster_centers(:, 1)
      CALL collect_cluster_lebedev_points(bs_env, radial_lebedev_grids, cluster_atoms, &
                                          cluster_centers, center, cluster_points)
      npoints = SIZE(cluster_points, 2)
      ALLOCATE (inside_voronoi(npoints))
      CALL filter_grid_to_voronoi(cluster_points, iatom, bs_env%ri_rs%particle_set, &
                                  bs_env%ri_rs%cell, mask=inside_voronoi)
      IF (COUNT(inside_voronoi) < bs_env%ri_rs%atomic_grids(iatom)%npts) THEN
         WRITE (failure, '(A,I0,A,I0,A,I0,A)') 'Atom ', iatom, ': only ', COUNT(inside_voronoi), &
            ' Voronoi grid points for ', bs_env%ri_rs%atomic_grids(iatom)%npts, &
            ' points; reduce RS_AO_RATIO.'
         CPABORT(TRIM(failure))
      END IF

      CALL evaluate_cluster_ao_values(bs_env, cluster_atoms, cluster_centers, center, cluster_points, &
                                      ao_point_indices, atom_point_offsets, atom_value_offsets, &
                                      atom_n_ao, ao_values)
      ALLOCATE (selected_indices(bs_env%ri_rs%atomic_grids(iatom)%npts))
      CALL select_cholesky_grid_points(ao_point_indices, atom_point_offsets, atom_value_offsets, &
                                       atom_n_ao, ao_values, npoints, &
                                       inside_voronoi, selected_indices, atom_env)
      nretained = COUNT(selected_indices > 0)
      IF (nretained == 0) THEN
         WRITE (failure, '(A,I0,A)') 'Atom ', iatom, &
            ': Cholesky selection found no numerically independent point.'
         CPABORT(TRIM(failure))
      ELSE IF (nretained < SIZE(selected_indices)) THEN
         CALL complete_grid_by_maximin_distance(cluster_points, inside_voronoi, selected_indices)
      END IF
      DO igrid_point = 1, SIZE(selected_indices)
         bs_env%ri_rs%atomic_grids(iatom)%raw_points(:, igrid_point) = &
            cluster_points(:, selected_indices(igrid_point))
      END DO

      CALL timestop(handle)

   END SUBROUTINE select_cholesky_grid_iatom

! **************************************************************************************************
!> \brief Complete a rank-saturated atom grid with the geometric maximin rule in Eqs. (11)-(12).
!> \param cluster_points Coordinates r_l of all existing cluster-grid points.
!> \param inside_voronoi True for points inside the atomic Voronoi cell V_A.
!> \param selected_indices Cholesky indices on entry and the completed indices on exit.
! **************************************************************************************************
   SUBROUTINE complete_grid_by_maximin_distance(cluster_points, inside_voronoi, selected_indices)
      REAL(KIND=dp), INTENT(IN)                          :: cluster_points(:, :)
      LOGICAL, INTENT(IN)                                :: inside_voronoi(:)
      INTEGER, INTENT(INOUT)                             :: selected_indices(:)

      REAL(KIND=dp), PARAMETER                           :: tie_tolerance = 1.0E-8_dp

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

      ! Initialize ρ_l^2 in Eq. (11) from all retained Cholesky points.
      DO iselected = 1, nretained
         unselected_inside(selected_indices(iselected)) = .FALSE.
         DO igrid_point = 1, SIZE(inside_voronoi)
            IF (.NOT. unselected_inside(igrid_point)) CYCLE
            distance_sq = SUM((cluster_points(:, igrid_point) - &
                               cluster_points(:, selected_indices(iselected)))**2)
            nearest_distance_sq(igrid_point) = &
               MIN(nearest_distance_sq(igrid_point), distance_sq)
         END DO
      END DO

      DO WHILE (nretained < SIZE(selected_indices))
         inew_point = 0
         largest_distance_sq = MAXVAL(nearest_distance_sq, MASK=unselected_inside)
         DO igrid_point = 1, SIZE(inside_voronoi)
            IF (.NOT. unselected_inside(igrid_point)) CYCLE
            ! Ties up to rounding go to the first point, independent of the compiler.
            IF (nearest_distance_sq(igrid_point) >= (1.0_dp - tie_tolerance)*largest_distance_sq) THEN
               inew_point = igrid_point
               EXIT
            END IF
         END DO
         CPASSERT(inew_point > 0)

         nretained = nretained + 1
         selected_indices(nretained) = inew_point
         unselected_inside(inew_point) = .FALSE.
         DO igrid_point = 1, SIZE(inside_voronoi)
            IF (.NOT. unselected_inside(igrid_point)) CYCLE
            distance_sq = SUM((cluster_points(:, igrid_point) - &
                               cluster_points(:, inew_point))**2)
            nearest_distance_sq(igrid_point) = &
               MIN(nearest_distance_sq(igrid_point), distance_sq)
         END DO
      END DO
   END SUBROUTINE complete_grid_by_maximin_distance

! **************************************************************************************************
!> \brief Collect all cluster Lebedev points used in Eqs. (5) and (7).
!> \param bs_env ...
!> \param radial_lebedev_grids ...
!> \param cluster_atoms ...
!> \param cluster_centers ...
!> \param center Position of the central atom, defining atom-relative grid coordinates.
!> \param cluster_points ...
! **************************************************************************************************
   SUBROUTINE collect_cluster_lebedev_points(bs_env, radial_lebedev_grids, cluster_atoms, &
                                             cluster_centers, center, cluster_points)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(rirs_grid_type), INTENT(IN)                   :: radial_lebedev_grids(:)
      INTEGER, INTENT(IN)                                :: cluster_atoms(:)
      REAL(KIND=dp), INTENT(IN)                          :: cluster_centers(:, :), center(3)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cluster_points(:, :)

      INTEGER                                            :: cluster_iatom, i_cluster_atom, ikind, n, &
                                                            npoints, offset

      npoints = 0
      DO i_cluster_atom = 1, SIZE(cluster_atoms)
         ikind = bs_env%ri_rs%particle_set(cluster_atoms(i_cluster_atom))%atomic_kind%kind_number
         npoints = npoints + radial_lebedev_grids(ikind)%npts
      END DO
      ALLOCATE (cluster_points(3, npoints))

      offset = 0
      DO i_cluster_atom = 1, SIZE(cluster_atoms)
         cluster_iatom = cluster_atoms(i_cluster_atom)
         ikind = bs_env%ri_rs%particle_set(cluster_iatom)%atomic_kind%kind_number
         n = radial_lebedev_grids(ikind)%npts
         cluster_points(:, offset + 1:offset + n) = radial_lebedev_grids(ikind)%raw_points + &
                                                    SPREAD(cluster_centers(:, i_cluster_atom) - &
                                                           center, 2, n)
         offset = offset + n
      END DO
   END SUBROUTINE collect_cluster_lebedev_points

! **************************************************************************************************
!> \brief Evaluate ϕ_μ(r_l) needed for D_ll' in Eq. (7), using AO locality. Atom b uses the
!>        point rows atom_point_offsets(b):atom_point_offsets(b+1)-1. Its column-major block
!>        ϕ_μ(r_l) has shape (atom_n_ao(b), number of point rows) and starts at
!>        atom_value_offsets(b) in ao_values.
!> \param bs_env ...
!> \param cluster_atoms ...
!> \param cluster_centers ...
!> \param center Position of the central atom, defining atom-relative grid coordinates.
!> \param cluster_points ...
!> \param ao_point_indices Cluster-point index for every stored point row.
!> \param atom_point_offsets First stored point row for each atom, followed by the final bound.
!> \param atom_value_offsets First AO value for each atom, followed by the final bound.
!> \param atom_n_ao Number of AO functions for each atom.
!> \param ao_values Compact atom-local values ϕ_μ(r_l).
! **************************************************************************************************
   SUBROUTINE evaluate_cluster_ao_values(bs_env, cluster_atoms, cluster_centers, center, cluster_points, &
                                         ao_point_indices, atom_point_offsets, atom_value_offsets, &
                                         atom_n_ao, ao_values)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cluster_atoms(:)
      REAL(KIND=dp), INTENT(IN)                          :: cluster_centers(:, :), center(3), &
                                                            cluster_points(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: ao_point_indices(:), &
                                                            atom_point_offsets(:), &
                                                            atom_value_offsets(:), atom_n_ao(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: ao_values(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'evaluate_cluster_ao_values'

      INTEGER :: cluster_iatom, first_point, first_value, handle, i_cluster_atom, igrid_point, &
         ikind, last_point, last_value, nactive, npoints
      INTEGER, ALLOCATABLE                               :: point_indices(:)
      LOGICAL, ALLOCATABLE                               :: active(:)
      REAL(KIND=dp)                                      :: source_position(3)
      REAL(KIND=dp), ALLOCATABLE                         :: atom_points(:, :), atom_values(:, :), &
                                                            relative_points(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: ao

      CALL timeset(routineN, handle)

      npoints = SIZE(cluster_points, 2)
      ALLOCATE (relative_points(3, npoints))
      ALLOCATE (point_indices(npoints))
      point_indices(:) = [(igrid_point, igrid_point=1, npoints)]
      ALLOCATE (active(npoints), atom_n_ao(SIZE(cluster_atoms)), &
                atom_point_offsets(SIZE(cluster_atoms) + 1), &
                atom_value_offsets(SIZE(cluster_atoms) + 1))

      atom_point_offsets(1) = 1
      atom_value_offsets(1) = 1
      DO i_cluster_atom = 1, SIZE(cluster_atoms)
         cluster_iatom = cluster_atoms(i_cluster_atom)
         ikind = bs_env%ri_rs%particle_set(cluster_iatom)%atomic_kind%kind_number
         ao => bs_env%basis_set_AO(ikind)%gto_basis_set
         CPASSERT(ao%kind_radius > 0.0_dp)
         relative_points(:, :) = cluster_points + &
                                 SPREAD(center - cluster_centers(:, i_cluster_atom), 2, npoints)

         active(:) = SUM(relative_points**2, DIM=1) &
                     <= ao%kind_radius**2
         nactive = COUNT(active)
         atom_n_ao(i_cluster_atom) = ao%nsgf
         atom_point_offsets(i_cluster_atom + 1) = atom_point_offsets(i_cluster_atom) + nactive
         atom_value_offsets(i_cluster_atom + 1) = atom_value_offsets(i_cluster_atom) + &
                                                  nactive*atom_n_ao(i_cluster_atom)
      END DO

      ALLOCATE (ao_point_indices(atom_point_offsets(SIZE(cluster_atoms) + 1) - 1), &
                ao_values(atom_value_offsets(SIZE(cluster_atoms) + 1) - 1))
      DO i_cluster_atom = 1, SIZE(cluster_atoms)
         cluster_iatom = cluster_atoms(i_cluster_atom)
         ikind = bs_env%ri_rs%particle_set(cluster_iatom)%atomic_kind%kind_number
         ao => bs_env%basis_set_AO(ikind)%gto_basis_set
         relative_points(:, :) = cluster_points + &
                                 SPREAD(center - cluster_centers(:, i_cluster_atom), 2, npoints)

         active(:) = SUM(relative_points**2, DIM=1) &
                     <= ao%kind_radius**2
         first_point = atom_point_offsets(i_cluster_atom)
         last_point = atom_point_offsets(i_cluster_atom + 1) - 1
         first_value = atom_value_offsets(i_cluster_atom)
         last_value = atom_value_offsets(i_cluster_atom + 1) - 1
         nactive = last_point - first_point + 1
         ao_point_indices(first_point:last_point) = PACK(point_indices, active)
         ALLOCATE (atom_points(3, nactive), atom_values(nactive, ao%nsgf))
         atom_points(:, :) = RESHAPE(PACK(relative_points, SPREAD(active, 1, 3)), [3, nactive])
         atom_values(:, :) = 0.0_dp
         source_position = 0.0_dp
         CALL evaluate_ao_basis_on_points(atom_values, atom_points, ao, source_position, &
                                          bs_env%ri_rs%cell, minimum_image=.FALSE.)
         ao_values(first_value:last_value) = RESHAPE(TRANSPOSE(atom_values), [nactive*ao%nsgf])
         DEALLOCATE (atom_points, atom_values)
      END DO

      CALL timestop(handle)

   END SUBROUTINE evaluate_cluster_ao_values

! **************************************************************************************************
!> \brief Apply the Cholesky selection of Eqs. (7)-(10) and retain selected points in V_A.
!> \param ao_point_indices Cluster-point index for every stored point row.
!> \param atom_point_offsets First stored point row for each atom, followed by the final bound.
!> \param atom_value_offsets First AO value for each atom, followed by the final bound.
!> \param atom_n_ao Number of AO functions for each atom.
!> \param ao_values Compact atom-local values ϕ_μ(r_l).
!> \param npoints Number of points in the cluster Lebedev grids.
!> \param inside_voronoi True for points inside the atomic Voronoi cell V_A.
!> \param selected_indices Selected indices in V_A; zero denotes rank exhaustion.
!> \param atom_env ...
! **************************************************************************************************
   SUBROUTINE select_cholesky_grid_points(ao_point_indices, atom_point_offsets, atom_value_offsets, &
                                          atom_n_ao, ao_values, npoints, inside_voronoi, &
                                          selected_indices, atom_env)
      INTEGER, INTENT(IN)                                :: ao_point_indices(:), &
                                                            atom_point_offsets(:), &
                                                            atom_value_offsets(:), atom_n_ao(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET      :: ao_values(:)
      INTEGER, INTENT(IN)                                :: npoints
      LOGICAL, INTENT(IN)                                :: inside_voronoi(npoints)
      INTEGER, INTENT(OUT)                               :: selected_indices(:)
      TYPE(mp_comm_type), INTENT(IN)                     :: atom_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'select_cholesky_grid_points'
      INTEGER, PARAMETER                                 :: row_block_size = 64
      REAL(KIND=dp), PARAMETER                           :: tie_tolerance = 1.0E-8_dp

      INTEGER :: capacity, first, first_local, first_point, first_value, handle, iblock, icol, &
         igrid_point, irow, itile, last, last_local, last_point, last_value, new_capacity, &
         nretained, nrows, nselected, ntiles, pivot_row, selected_point
      INTEGER, ALLOCATABLE                               :: pivot_rows(:), tile_offsets(:, :)
      REAL(KIND=dp)                                      :: projection(row_block_size), &
                                                            rank_tolerance, selected_diagonal
      REAL(KIND=dp), ALLOCATABLE                         :: diagonal(:), factor(:, :), grown(:, :), &
                                                            selected_factor_values(:), &
                                                            selection_matrix_column(:)
      REAL(KIND=dp), POINTER                             :: atom_ao_values(:, :)

      CALL timeset(routineN, handle)

      ALLOCATE (diagonal(npoints), selection_matrix_column(npoints))

      ! d_l^(0) = D_ll = [Σ_μ ϕ_μ(r_l)^2]^2.
      diagonal(:) = 0.0_dp
      DO iblock = 1, SIZE(atom_n_ao)
         first_point = atom_point_offsets(iblock)
         last_point = atom_point_offsets(iblock + 1) - 1
         first_value = atom_value_offsets(iblock)
         last_value = atom_value_offsets(iblock + 1) - 1
         nrows = last_point - first_point + 1
         atom_ao_values(1:atom_n_ao(iblock), 1:nrows) => ao_values(first_value:last_value)
         DO irow = 1, nrows
            igrid_point = ao_point_indices(first_point + irow - 1)
            diagonal(igrid_point) = diagonal(igrid_point) + SUM(atom_ao_values(:, irow)**2)
         END DO
      END DO
      diagonal(:) = diagonal**2
      ! Residuals below N*eps*max(D_ll) are rounding noise (rank tolerance of LAPACK DPSTRF);
      ! accepting them would let the compiler's rounding decide the grid.
      rank_tolerance = REAL(npoints, dp)*EPSILON(1.0_dp)*MAXVAL(diagonal)

      capacity = MIN(32, npoints)
      ALLOCATE (factor(npoints, capacity), selected_factor_values(npoints))
      selected_indices(:) = 0
      first_local = 1 + INT((INT(npoints, int_8)*atom_env%mepos)/atom_env%num_pe)
      last_local = INT((INT(npoints, int_8)*(atom_env%mepos + 1))/atom_env%num_pe)
      ntiles = (last_local - first_local + row_block_size)/row_block_size
      ALLOCATE (tile_offsets(ntiles + 1, SIZE(atom_n_ao)), pivot_rows(SIZE(atom_n_ao)))
      ! Map the dense row tiles to contiguous slices of each atom's sorted active rows.
      DO iblock = 1, SIZE(atom_n_ao)
         first_point = atom_point_offsets(iblock)
         last_point = atom_point_offsets(iblock + 1) - 1
         irow = first_point
         DO itile = 1, ntiles + 1
            first = MIN(first_local + (itile - 1)*row_block_size, last_local + 1)
            DO WHILE (irow <= last_point)
               IF (ao_point_indices(irow) >= first) EXIT
               irow = irow + 1
            END DO
            tile_offsets(itile, iblock) = irow - first_point + 1
         END DO
      END DO
      nselected = 0
      nretained = 0
      DO WHILE (nretained < SIZE(selected_indices) .AND. nselected < npoints)
         ! Symmetry-equivalent points tie up to rounding; take the first of them so that the
         ! grid does not depend on the compiler's floating-point evaluation (e.g. FMA).
         selected_diagonal = MAXVAL(diagonal)
         IF (selected_diagonal <= 0.0_dp) EXIT
         selected_point = FINDLOC(diagonal >= (1.0_dp - tie_tolerance)*selected_diagonal, .TRUE., DIM=1)
         selected_diagonal = diagonal(selected_point)

         IF (nselected == capacity) THEN
            new_capacity = MIN(npoints, capacity + MAX(32, capacity/2))
            ALLOCATE (grown(npoints, new_capacity))
            grown(:, :capacity) = factor(:, :capacity)
            CALL MOVE_ALLOC(grown, factor)
            capacity = new_capacity
         END IF

         ! Form D_lq from atom-local AO products without storing the dense D_ll' matrix.
         selection_matrix_column(:) = 0.0_dp
         DO iblock = 1, SIZE(atom_n_ao)
            first_point = atom_point_offsets(iblock)
            last_point = atom_point_offsets(iblock + 1) - 1
            pivot_rows(iblock) = 0
            IF (last_point < first_point) CYCLE
            pivot_rows(iblock) = locate(ao_point_indices(first_point:last_point), selected_point)
         END DO
         selected_factor_values(:nselected) = factor(selected_point, :nselected)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(first_local, last_local, nselected, factor, selected_factor_values, selection_matrix_column, &
         !$OMP        ntiles, atom_n_ao, ao_point_indices, atom_point_offsets, atom_value_offsets, ao_values, &
         !$OMP        pivot_rows, tile_offsets) &
         !$OMP PRIVATE(first, last, nrows, icol, projection, iblock, pivot_row, first_point, first_value, last_value, &
         !$OMP         atom_ao_values, irow, igrid_point)
         DO itile = 1, ntiles
            first = first_local + (itile - 1)*row_block_size
            last = MIN(first + row_block_size - 1, last_local)
            DO iblock = 1, SIZE(atom_n_ao)
               pivot_row = pivot_rows(iblock)
               IF (pivot_row == 0) CYCLE
               first_point = atom_point_offsets(iblock)
               nrows = atom_point_offsets(iblock + 1) - first_point
               first_value = atom_value_offsets(iblock)
               last_value = atom_value_offsets(iblock + 1) - 1
               atom_ao_values(1:atom_n_ao(iblock), 1:nrows) => ao_values(first_value:last_value)
               DO irow = tile_offsets(itile, iblock), tile_offsets(itile + 1, iblock) - 1
                  igrid_point = ao_point_indices(first_point + irow - 1)
                  selection_matrix_column(igrid_point) = selection_matrix_column(igrid_point) + &
                                                         DOT_PRODUCT(atom_ao_values(:, irow), atom_ao_values(:, pivot_row))
               END DO
            END DO
            ! Accumulate each row's AO products and factor projection in the original order.
            selection_matrix_column(first:last) = selection_matrix_column(first:last)**2
            nrows = last - first + 1
            projection(:nrows) = 0.0_dp
            DO icol = 1, nselected
               projection(:nrows) = projection(:nrows) + factor(first:last, icol)*selected_factor_values(icol)
            END DO
            selection_matrix_column(first:last) = selection_matrix_column(first:last) - projection(:nrows)
         END DO
         !$OMP END PARALLEL DO
         CALL atom_env%sum(selection_matrix_column)
         nselected = nselected + 1
         factor(:, nselected) = selection_matrix_column/SQRT(selected_diagonal)
         diagonal(:) = MAX(0.0_dp, diagonal - factor(:, nselected)**2)
         WHERE (diagonal <= rank_tolerance) diagonal = 0.0_dp
         diagonal(selected_point) = 0.0_dp

         IF (inside_voronoi(selected_point)) THEN
            nretained = nretained + 1
            selected_indices(nretained) = selected_point
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE select_cholesky_grid_points

! **************************************************************************************************
!> \brief Communicate the independently constructed atom grids after Eqs. (5)-(12).
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE broadcast_ri_rs_grids(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      INTEGER                                            :: atom_mpi_rank, iatom, ngroups

      ngroups = MIN(bs_env%n_atom, bs_env%para_env%num_pe)
      DO iatom = 1, bs_env%n_atom
         atom_mpi_rank = MOD(iatom - 1, ngroups)
         CALL bs_env%para_env%bcast(bs_env%ri_rs%atomic_grids(iatom)%raw_points, atom_mpi_rank)
      END DO
   END SUBROUTINE broadcast_ri_rs_grids

! **************************************************************************************************
!> \brief RS_AO_RATIO α of one atomic kind in Eq. (4).
!>
!> A positive RS_AO_RATIO applies to every kind. The default (a negative value) is 7 points per AO
!> function, except for full-k periodic GW with the small augmented MOLOPT basis sets: 14 for
!> aug-SZV-MOLOPT-GTH-qN-tier-2, 9 for aug-DZVP-MOLOPT-GTH-qN-tier-1 and 8 for
!> aug-DZVP-MOLOPT-GTH-qN-tier-2, for every valence electron number N.
!> \param bs_env ...
!> \param ikind ...
!> \return α of the kind
! **************************************************************************************************
   FUNCTION rs_ao_ratio_of_kind(bs_env, ikind) RESULT(ratio)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: ikind
      REAL(KIND=dp)                                      :: ratio

      CHARACTER(LEN=default_string_length)               :: basis_name
      INTEGER                                            :: i_q, n_digits

      ratio = bs_env%ri_rs%grid_opt%rs_ao_ratio
      IF (ratio > 0.0_dp) RETURN
      ratio = 7.0_dp
      IF (bs_env%gw_implementation /= ri_rs_small_cell_full_kp) RETURN
      basis_name = bs_env%basis_set_AO(ikind)%gto_basis_set%name
      CALL uppercase(basis_name)
      ! the default does not depend on the valence electron number: remove -qN from the name
      i_q = INDEX(basis_name, "-Q")
      IF (i_q > 0) THEN
         n_digits = VERIFY(basis_name(i_q + 2:), "0123456789") - 1
         basis_name = basis_name(:i_q - 1)//basis_name(i_q + 2 + n_digits:)
      END IF
      SELECT CASE (TRIM(basis_name))
      CASE ("AUG-SZV-MOLOPT-GTH-TIER-2")
         ratio = 14.0_dp
      CASE ("AUG-DZVP-MOLOPT-GTH-TIER-1")
         ratio = 9.0_dp
      CASE ("AUG-DZVP-MOLOPT-GTH-TIER-2")
         ratio = 8.0_dp
      END SELECT
   END FUNCTION rs_ao_ratio_of_kind

END MODULE ri_rs_grid_initialization
