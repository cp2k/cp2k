!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Three-centre integrals d_lP(T) of periodic RI-RS with k-points, evaluated analytically or
!>        on a uniform grid (keyword D_LP_COMPUTATION).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_compute_d_lP
   USE cell_types,                      ONLY: pbc
   USE input_constants,                 ONLY: ri_rs_d_lP_numeric
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_print_mem_per_rank
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom
   USE ri_rs_kp_compute_d_lP_analytic,  ONLY: compute_d_lP_R_analytic
   USE ri_rs_kp_compute_d_lP_fft,       ONLY: compute_d_lP_R_fft
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: compute_d_lP_cutoffs,&
                                              map_cells_under_lattice_translations
   USE ri_rs_kp_types,                  ONLY: ri_rs_kp_type,&
                                              ri_rs_translation_map_type
   USE ri_rs_memory_budget,             ONLY: budget_after_reserve,&
                                              bytes_per_GB
   USE ri_rs_types,                     ONLY: rows_of_rank
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_compute_d_lP'

   PUBLIC :: cells_R_of_d_lP, &
             compute_d_lP_R

CONTAINS

! **************************************************************************************************
!> \brief d_lP(T) = (f_l | v | φ_P,T) on the cells T within the cutoff R_cut^(lP) and the charges
!>        Q_l at q = 0. AUTO uses the faster method that fits the per-rank memory budget.
!>        If neither fits, it uses the smaller estimated peak. With no memory information
!>        only the estimated times (including derivatives when requested) are compared.
!> \param ri_rs_kp RI-RS k-point data.
!> \param grid_points Reference-cell RI-RS points r_l.
!> \param cells_R_d_lP Integer cell vectors T of d_lP(T), indexed (3,T).
!> \param d_lP_R d_lP(T) indexed by local point l, RI function P and cell T.
!> \param qpoints Must hold the single point q = 0.
!> \param charge_lq Q_l at q = 0.
!> \param mesh_qpoints Optional regular q points. When folded, cells_R_d_lP holds mesh representatives
!>        and the last d_lP_R block holds the sum over all T without signs (q = 0, the Γ-point)
!>        if q = 0 is not a point of the mesh.
! **************************************************************************************************
   SUBROUTINE compute_d_lP_R(ri_rs_kp, grid_points, cells_R_d_lP, d_lP_R, qpoints, charge_lq, mesh_qpoints)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: grid_points
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: cells_R_d_lP(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: d_lP_R(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: qpoints(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: charge_lq(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: mesh_qpoints(:, :)

      INTEGER                                            :: first_l, last_l
      LOGICAL                                            :: analytic_d_lP
      REAL(dp)                                           :: available_GB, block_mib, budget_GB
      TYPE(ri_rs_translation_map_type)                   :: map, map_of_quadrature

      CALL cells_R_of_d_lP(ri_rs_kp, grid_points, cells_R_d_lP)
      CPASSERT(SIZE(cells_R_d_lP, 2) > 0)
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') 'RI-RS d_lP^R cells R:', &
            SIZE(cells_R_d_lP, 2)
      END IF
      IF (PRESENT(mesh_qpoints)) THEN
         CALL map_cells_under_lattice_translations(cells_R_d_lP, map, ri_rs_kp%kpoints%nkp_grid, mesh_qpoints)
         ! The derivative of d_lP on the uniform grid uses the q mesh for any number of cells
         CALL map_cells_under_lattice_translations(cells_R_d_lP, map_of_quadrature, &
                                                   ri_rs_kp%kpoints%nkp_grid, mesh_qpoints, &
                                                   fold_few_cells=.TRUE.)
      ELSE
         CALL map_cells_under_lattice_translations(cells_R_d_lP, map)
         CALL map_cells_under_lattice_translations(cells_R_d_lP, map_of_quadrature)
      END IF
      IF (ALLOCATED(map%cells) .AND. ri_rs_kp%ri_rs%unit_nr > 0) THEN
         CALL rows_of_rank(SIZE(grid_points, 2), ri_rs_kp%ri_rs%para_env%mepos, &
                           ri_rs_kp%ri_rs%para_env%num_pe, first_l, last_l)
         block_mib = REAL(STORAGE_SIZE(0.0_dp)/8, dp)*(last_l - first_l + 1)*ri_rs_kp%n_RI/1024.0_dp**2
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,I0,A,I0,A,I0)') "RI-RS d_lP translations: ", &
            SIZE(cells_R_d_lP, 2), &
            " folded into ", SIZE(map%cells, 2), " mesh blocks. Extra Gamma blocks: ", MERGE(1, 0, map%separate_gamma)
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,F10.2,A,F10.2)') &
            "d_lP output storage on rank 0 [MiB], explicit / folded: ", &
            block_mib*SIZE(cells_R_d_lP, 2), " / ", block_mib*map%n_stored
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF

      ! Take one snapshot before either method allocates its work arrays. A negative budget
      ! means the OS did not report free memory, distinct from zero after the reserve.
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      budget_GB = budget_after_reserve(available_GB)/bytes_per_GB
      IF (available_GB <= 0.0_dp) budget_GB = -1.0_dp
      IF (ri_rs_kp%ri_rs%unit_nr > 0 .AND. budget_GB >= 0.0_dp) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F9.3,A)') 'd_lP memory budget per rank after reserve:', budget_GB, ' GB'
      END IF

      IF (ri_rs_kp%ri_rs%d_lP_computation == ri_rs_d_lP_numeric) THEN
         analytic_d_lP = .FALSE.
      ELSE
         CALL compute_d_lP_R_analytic(ri_rs_kp, grid_points, cells_R_d_lP, d_lP_R, qpoints, &
                                      charge_lq, map, map_of_quadrature, budget_GB, analytic_d_lP)
      END IF
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,A9)') 'RI-RS d_lP computation:', &
            MERGE('ANALYTIC', ' NUMERIC', analytic_d_lP)
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF
      ri_rs_kp%ri_rs%d_lP_by_quadrature = .NOT. analytic_d_lP
      IF (analytic_d_lP) THEN
         IF (ALLOCATED(map%cells)) CALL MOVE_ALLOC(map%cells, cells_R_d_lP)
      ELSE
         CALL compute_d_lP_R_fft(ri_rs_kp, grid_points, cells_R_d_lP, d_lP_R, charge_lq, map_of_quadrature, budget_GB)
         IF (ALLOCATED(map_of_quadrature%cells)) CALL MOVE_ALLOC(map_of_quadrature%cells, cells_R_d_lP)
      END IF
      CALL mp_print_mem_per_rank(ri_rs_kp%ri_rs%para_env, ri_rs_kp%ri_rs%unit_nr, &
                                 'After RI-RS d_lP computation')

   END SUBROUTINE compute_d_lP_R

! **************************************************************************************************
!> \brief Enumerate translations T that survive the R_cut^(lP) criterion for at least one (l,P).
!> \param ri_rs_kp ...
!> \param grid_points ...
!> \param cells_R_d_lP ...
! **************************************************************************************************
   SUBROUTINE cells_R_of_d_lP(ri_rs_kp, grid_points, cells_R_d_lP)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: grid_points
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: cells_R_d_lP(:, :)

      INTEGER                                            :: cell_index(3), i_atom, i_l, ix, iy, iz, &
                                                            n_max(3), n_RI, n_work
      INTEGER, ALLOCATABLE                               :: cells_work(:, :)
      LOGICAL                                            :: keep
      REAL(KIND=dp)                                      :: center(3), cutoff, max_cutoff
      REAL(KIND=dp), ALLOCATABLE                         :: automatic_cutoffs(:)
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      particle_set => ri_rs_kp%ri_rs%particle_set
      CALL compute_d_lP_cutoffs(ri_rs_kp, automatic_cutoffs)
      max_cutoff = MAXVAL(automatic_cutoffs)
      DO ix = 1, 3
         IF (ri_rs_kp%ri_rs%cell%perd(ix) == 1) THEN
            ! If |h T + δ| <= R, then every fractional component obeys
            ! |T_i| <= R*|(h^-1)_i| + |(h^-1 δ)_i|.  Both the atom and the
            ! grid point are mapped into the reference cell, so the last term
            ! is smaller than one.  This reciprocal-vector bound remains safe
            ! for skewed cells, unlike a bound based on direct-vector lengths.
            n_max(ix) = CEILING(max_cutoff*NORM2(ri_rs_kp%ri_rs%cell%h_inv(ix, :))) + 1
         ELSE
            n_max(ix) = 0
         END IF
      END DO

      n_work = PRODUCT(2*n_max + 1)
      ALLOCATE (cells_work(3, n_work))
      n_RI = 0
      DO ix = -n_max(1), n_max(1)
         DO iy = -n_max(2), n_max(2)
            DO iz = -n_max(3), n_max(3)
               cell_index = [ix, iy, iz]
               keep = .FALSE.
               DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
                  cutoff = automatic_cutoffs(i_atom)
                  center = pbc(particle_set(i_atom)%r, ri_rs_kp%ri_rs%cell) + &
                           MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(cell_index, dp))
                  DO i_l = 1, ri_rs_kp%ri_rs%n_grid_points
                     IF (NORM2(center - grid_points(:, i_l)) <= cutoff) THEN
                        keep = .TRUE.
                        EXIT
                     END IF
                  END DO
                  IF (keep) EXIT
               END DO
               IF (.NOT. keep) CYCLE
               n_RI = n_RI + 1
               cells_work(:, n_RI) = cell_index
            END DO
         END DO
      END DO

      ALLOCATE (cells_R_d_lP(3, n_RI))
      cells_R_d_lP(:, :) = cells_work(:, 1:n_RI)
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
            'Periodic RI-RS automatic R_cut^(lP):', &
            max_cutoff*angstrom, ' Å'
      END IF
      DEALLOCATE (automatic_cutoffs, cells_work)

   END SUBROUTINE cells_R_of_d_lP

END MODULE ri_rs_kp_compute_d_lP
