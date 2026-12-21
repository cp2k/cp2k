!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Workspaces and lookup tables for analytic d_lP contractions in periodic RI-RS.
! **************************************************************************************************
MODULE ri_rs_kp_d_lP_analytic_types
   USE kinds,                           ONLY: dp,&
                                              int_8

   IMPLICIT NONE
   PRIVATE

   INTEGER, PARAMETER, PUBLIC :: max_batch_rows = 256

   ! One per thread. A batch never spans two integral blocks. Chunks retain their
   ! signed slots and row order even when their products share a DGEMM.
   TYPE contraction_batch_type
      INTEGER :: n_rows = 0, n_chunks = 0, n_groups = 0
      INTEGER :: chunk_end(0:max_batch_rows) = 0, slot(max_batch_rows) = 0, group(max_batch_rows) = 0
      INTEGER :: grid_row(max_batch_rows) = 0, result_row(max_batch_rows) = 0
      INTEGER(int_8), ALLOCATABLE :: mask(:), group_mask(:, :)
      INTEGER, ALLOCATABLE :: row_order(:), last_pair(:), pair_order(:), product_end(:), counts(:)
      INTEGER, ALLOCATABLE :: mu(:), nu(:), product_index(:)
      REAL(dp), ALLOCATABLE :: norm_1(:, :), norm_2(:, :), ao_1(:), ao_2(:), rotated(:)
      ! For every row of the segment and of the batch: the shell pairs that pass the
      ! screening at that row, one bit per pair
      INTEGER(int_8), ALLOCATABLE :: row_mask(:, :), batch_row_mask(:, :)
      REAL(dp), ALLOCATABLE :: packed(:), products(:), values(:, :)
   END TYPE contraction_batch_type

   TYPE pair_lookup_type
      INTEGER(int_8), ALLOCATABLE :: code(:)
      INTEGER, ALLOCATABLE :: index(:)
   END TYPE pair_lookup_type

   TYPE rotation_type
      REAL(dp), ALLOCATABLE :: adjoint(:, :, :)
   END TYPE rotation_type

   TYPE ri_projection_type
      INTEGER :: atom = 0, op = 0
      REAL(dp), ALLOCATABLE :: coefficients(:, :)
   END TYPE ri_projection_type

   PUBLIC :: contraction_batch_type, pair_lookup_type, rotation_type, ri_projection_type

END MODULE ri_rs_kp_d_lP_analytic_types
