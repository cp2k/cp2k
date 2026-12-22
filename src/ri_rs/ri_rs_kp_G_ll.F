!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief G_ll'(k) = Σ_n w_nk ψ_n(k,r_l) ψ_n*(k,r_l') between the RI-RS grid points r_l, r_l' from
!>        the Bloch orbitals ψ_n(k,r_l) on the grid and band weights w_nk: the Green's function
!>        G_ll'(k,iτ) for w_nk = f_nk exp(τ(ε_nk-μ)), the density matrix D_ll'(k) for the
!>        occupations w_nk = f_nk. Designed for general use (currently used by GW, RPA and the
!>        exact-exchange energy).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_G_ll
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_lattice_fft,              ONLY: fft_profile_enabled
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE ri_rs_kp_X_ll_fft,               ONLY: fill_conjugate_ll,&
                                              ll_batch_cols,&
                                              mpi_batches_of_ll,&
                                              pack_ll_columns,&
                                              send_receive_ll_batch
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: write_ri_rs_progress
   USE ri_rs_kp_types,                  ONLY: X_ll_fft_type

!$ USE omp_lib, ONLY: omp_get_max_threads
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_G_ll'

   PUBLIC :: compute_G_ll_k_from_MOs, G_ll_minus_k_from_conjugate_G_ll_k

CONTAINS

! **************************************************************************************************
!> \brief G_ll'(k) = Σ_n w_nk ψ_n(k,r_l) ψ_n*(k,r_l') on the unordered (r_l, r_l') of the batch for
!>        all k points, e.g. the Green's function G_ll'(k,iτ) with the band weights
!>        w_nk = f_nk exp(τ(ε_nk-μ)) or the density matrix D_ll'(k) with the occupations
!>        w_nk = f_nk. Every rank forms the upper-triangular grid columns of its
!>        k points and sends each column segment to the rank that owns it, a bounded number
!>        of k points per exchange. Of k and -k with G_ll'(-k) = G_ll'(k)*
!>        (G_ll_minus_k_from_conjugate_G_ll_k) only one is computed.
!> \param plan (r_l, r_l') of the batch, their owners and the order of the k points
!>        (X_ll_fft_create)
!> \param env ranks that share the (r_l, r_l') of the batch and the k points
!> \param orbitals ψ_n(k,r_l) of the k points owned in env, MOD(k-1,P), indexed (l, n, (k-1)/P+1)
!> \param band_weights signed w_nk of the same k points, indexed (n, (k-1)/P+1); bands with
!>        w_nk = 0 are left out
!> \param G_ll_k G_ll'(k), indexed ((l,l') of this rank, 1, k in the order of the plan)
!> \param progress_unit output unit of the progress lines; without the progress arguments no
!>        progress lines are written
!> \param progress_label text of the progress lines
!> \param k_points_done k points counted so far in the loop of the caller; the k points of every
!>        exchange are added
!> \param k_points_total k points the loop of the caller counts in total; 0: no progress lines
!> \param next_progress next milestone of write_ri_rs_progress
!> \param progress_start wall time at the start of the loop of the caller
! **************************************************************************************************
   SUBROUTINE compute_G_ll_k_from_MOs(plan, env, orbitals, band_weights, G_ll_k, progress_unit, &
                                      progress_label, k_points_done, k_points_total, &
                                      next_progress, progress_start)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: plan
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      COMPLEX(KIND=dp), INTENT(IN)                       :: orbitals(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: band_weights(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT), TARGET  :: G_ll_k(:, :, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: progress_unit
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: progress_label
      INTEGER(KIND=int_8), INTENT(INOUT), OPTIONAL       :: k_points_done
      INTEGER(KIND=int_8), INTENT(IN), OPTIONAL          :: k_points_total
      INTEGER, INTENT(INOUT), OPTIONAL                   :: next_progress
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: progress_start

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_G_ll_k_from_MOs'
      REAL(KIND=dp), PARAMETER                           :: signs(2) = [1.0_dp, -1.0_dp]

      COMPLEX(KIND=dp), ALLOCATABLE                      :: G_ll(:, :), scaled_orbitals(:, :, :), &
                                                            sent(:)
      INTEGER :: chunk_first, first, handle, i_band, i_batch, i_col, i_first, i_job, i_k_local, &
         i_sign, k_batch, n_active, n_active_max, n_bands, n_chunk, n_cols, n_grid, n_jobs, n_k, &
         n_ll, n_owned, n_rank, n_round, n_scheduled, unit_nr
      INTEGER(KIND=int_8)                                :: active_bands, possible_bands
      INTEGER, ALLOCATABLE                               :: active_columns(:, :), k_jobs(:), &
                                                            recv_counts(:), recv_displs(:)
      REAL(KIND=dp)                                      :: beta, seconds(4), started, total_started

      CALL timeset(routineN, handle)
      IF (fft_profile_enabled) total_started = m_walltime()
      seconds = 0.0_dp
      active_bands = 0_int_8
      possible_bands = 0_int_8

      n_grid = SIZE(orbitals, 1)
      n_bands = SIZE(orbitals, 2)
      n_k = SIZE(plan%G_ll_source_k)
      n_rank = env%num_pe
      k_batch = plan%k_batch
      n_ll = SUM(plan%ll_counts)
      CPASSERT(SIZE(G_ll_k, 1) == plan%ll_counts(env%mepos))
      CPASSERT(SIZE(G_ll_k, 3) == n_k)
      CPASSERT(SIZE(band_weights, 1) == n_bands)
      n_chunk = 1
!$    n_chunk = MIN(k_batch, omp_get_max_threads())
      ! Group ψ_n(k,r_l) √|w_nk| by sign so both contributions can be packed and sent together.
      n_active_max = MAX(1, MAXVAL(COUNT(band_weights /= 0.0_dp, DIM=1)))
      ALLOCATE (scaled_orbitals(n_grid, n_active_max, n_chunk), active_columns(0:2, n_chunk))
      active_columns(0, :) = 0
      IF (n_rank > 1) ALLOCATE (sent(MAX(1, n_ll*k_batch)))
      ALLOCATE (k_jobs(k_batch), recv_counts(0:n_rank - 1), recv_displs(0:n_rank - 1))
      IF (fft_profile_enabled) seconds(1) = m_walltime() - total_started
      DO i_first = 1, n_k, n_rank*k_batch
         n_round = MIN(n_rank*k_batch, n_k - i_first + 1)
         CALL mpi_batches_of_ll(plan, plan%G_ll_source_k, env, i_first, n_round, 0, &
                                k_jobs, n_owned, n_scheduled, recv_counts, recv_displs, &
                                plan%input_to_native)
         IF (n_scheduled > 0) THEN
            IF (fft_profile_enabled) started = m_walltime()
            ! Scale at most one k point per thread, then distribute the blocks of grid columns
            ! independently so one owned k point can occupy the whole team.
            !$OMP PARALLEL DEFAULT(NONE) IF(n_owned > 0) &
            !$OMP SHARED(band_weights, k_jobs, n_bands, n_chunk, n_grid, n_owned, n_rank) &
            !$OMP SHARED(active_columns, orbitals, scaled_orbitals, sent, plan, G_ll_k) &
            !$OMP PRIVATE(chunk_first, G_ll, i_band, i_batch, i_col, i_job, i_k_local, n_active) &
            !$OMP PRIVATE(beta, first, i_sign, n_cols, n_jobs) &
            !$OMP REDUCTION(+:active_bands, possible_bands)
            ALLOCATE (G_ll(n_grid, MIN(n_grid, ll_batch_cols)))
            DO chunk_first = 1, n_owned, n_chunk
               n_jobs = MIN(n_chunk, n_owned - chunk_first + 1)
               !$OMP DO SCHEDULE(STATIC)
               DO i_job = 1, n_jobs
                  i_k_local = (k_jobs(chunk_first + i_job - 1) - 1)/n_rank + 1
                  n_active = 0
                  DO i_sign = 1, 2
                     DO i_band = 1, n_bands
                        IF (.NOT. (signs(i_sign)*band_weights(i_band, i_k_local) > 0.0_dp)) CYCLE
                        n_active = n_active + 1
                        scaled_orbitals(:, n_active, i_job) = &
                           orbitals(:, i_band, i_k_local)*SQRT(ABS(band_weights(i_band, i_k_local)))
                     END DO
                     active_columns(i_sign, i_job) = n_active
                  END DO
                  IF (fft_profile_enabled) THEN
                     active_bands = active_bands + INT(n_active, int_8)
                     possible_bands = possible_bands + INT(n_bands, int_8)
                  END IF
               END DO
               !$OMP END DO
               ! Successive blocks of grid columns grow in cost. Interleave them among threads.
               ! Only the grid columns of the batch, rows up to the diagonal, are formed.
               !$OMP DO COLLAPSE(2) SCHEDULE(STATIC, 1)
               DO i_job = 1, n_jobs
                  DO i_col = plan%first_col, plan%last_col, ll_batch_cols
                     i_batch = chunk_first + i_job - 1
                     n_cols = MIN(ll_batch_cols, plan%last_col - i_col + 1)
                     beta = 0.0_dp
                     DO i_sign = 1, 2
                        first = active_columns(i_sign - 1, i_job) + 1
                        n_active = active_columns(i_sign, i_job) - first + 1
                        IF (n_active == 0) CYCLE
                        CALL zherk('U', 'N', n_cols, n_active, signs(i_sign), &
                                   scaled_orbitals(i_col, first, i_job), n_grid, beta, G_ll(i_col, 1), n_grid)
                        IF (i_col > 1) THEN
                           ! Reuse the host orbitals and pack this panel immediately after the diagonal HERK.
                           CALL zgemm('N', 'C', i_col - 1, n_cols, n_active, signs(i_sign)*z_one, &
                                      scaled_orbitals(1, first, i_job), n_grid, &
                                      scaled_orbitals(i_col, first, i_job), n_grid, beta*z_one, G_ll, n_grid)
                        END IF
                        beta = 1.0_dp
                     END DO
                     IF (active_columns(2, i_job) == 0) G_ll(:, :) = z_zero
                     IF (n_rank == 1) THEN
                        ! With one rank the FFT input is in native k order, including gaps for -k.
                        CALL pack_ll_columns(plan, i_col, n_cols, G_ll, 1, 1, G_ll_k(:, 1, k_jobs(i_batch)))
                     ELSE
                        CALL pack_ll_columns(plan, i_col, n_cols, G_ll, n_owned, i_batch, sent)
                     END IF
                  END DO
               END DO
               !$OMP END DO
            END DO
            DEALLOCATE (G_ll)
            !$OMP END PARALLEL
            IF (fft_profile_enabled) seconds(2) = seconds(2) + m_walltime() - started
            IF (fft_profile_enabled) started = m_walltime()
            IF (n_rank > 1) CALL send_receive_ll_batch(plan, plan%G_ll_source_k, env, i_first, n_round, 0, &
                                                       n_owned, sent, recv_counts, recv_displs, G_ll_k)
            IF (fft_profile_enabled) seconds(3) = seconds(3) + m_walltime() - started
         END IF
         IF (PRESENT(k_points_total)) THEN
            IF (k_points_total > 0) THEN
               k_points_done = k_points_done + INT(n_round, int_8)
               CALL write_ri_rs_progress(progress_unit, progress_label, k_points_done, &
                                         k_points_total, next_progress, progress_start)
            END IF
         END IF
      END DO
      IF (plan%n_G_ll_from_conjugate > 0) THEN
         IF (fft_profile_enabled) started = m_walltime()
         CALL fill_conjugate_ll(plan%G_ll_source_k, G_ll_k)
         IF (fft_profile_enabled) seconds(3) = seconds(3) + m_walltime() - started
      END IF
      IF (fft_profile_enabled) seconds(4) = m_walltime() - total_started
      unit_nr = 0
      IF (fft_profile_enabled) unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') 'G_LL_PROFILE| logger-rank wall seconds, no MPI reduction'
         WRITE (unit_nr, '(T2,A,2I12)') 'G_LL_PROFILE| k points / local (l,l''): ', n_k, &
            SIZE(G_ll_k, 1)
         WRITE (unit_nr, '(T2,A,2I16)') 'G_LL_PROFILE| active / possible local band columns: ', &
            active_bands, possible_bands
         WRITE (unit_nr, '(T2,A,I12)') 'G_LL_PROFILE| k points per rank / exchange: ', k_batch
         WRITE (unit_nr, '(T2,A,I12)') 'G_LL_PROFILE| conjugate k points reused: ', &
            plan%n_G_ll_from_conjugate
         WRITE (unit_nr, '(T2,A,4F12.6)') 'G_LL_PROFILE| setup/build/transfer/total: ', seconds
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_G_ll_k_from_MOs

! **************************************************************************************************
!> \brief Marks in the plan the k points -k whose G_ll'(-k) compute_G_ll_k_from_MOs takes as the
!>        complex conjugate of G_ll'(k). Without spin-orbit coupling, H(-k) = H(k)* and
!>        S(-k) = S(k)*, so ε_n(-k) = ε_n(k) and ψ_n(-k,r_l) = ψ_n(k,r_l)* up to a unitary
!>        matrix inside every set of degenerate bands, and
!>
!>          G_ll'(-k) = Σ_n w_n(-k) ψ_n(-k,r_l) ψ_n*(-k,r_l') = G_ll'(k)*
!>
!>        when w_n(-k) = w_n(k) and degenerate bands have the same weight. The caller states for
!>        which k points its band weights fulfil this; here ε_n(-k) = ε_n(k) is checked. Without
!>        the optional arguments, every -k is marked (X_ll'(k) of a real matrix of images, such as
!>        a density matrix P_μν(R)).
!> \param plan (r_l, r_l') of the batch with the k points paired with -k (X_ll_fft_create)
!> \param eigenvalues ε_n(k) of all k points of the mesh, indexed (n, k)
!> \param weights_follow_eigenvalues of every k point: the band weights w_n(k) are a function of
!>        ε_n(k) alone, the same at k and -k, and do not change when ε_n(k) changes by its
!>        numerical noise 1024 ε_machine max(1, max_n |ε_n(k)|)
! **************************************************************************************************
   SUBROUTINE G_ll_minus_k_from_conjugate_G_ll_k(plan, eigenvalues, weights_follow_eigenvalues)
      TYPE(X_ll_fft_type), INTENT(INOUT)                 :: plan
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: eigenvalues(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: weights_follow_eigenvalues(:)

      INTEGER                                            :: i_k, i_minus_k, i_source, &
                                                            i_source_minus_k

      CPASSERT(PRESENT(eigenvalues) .EQV. PRESENT(weights_follow_eigenvalues))
      DO i_source = 1, SIZE(plan%input_to_native)
         i_source_minus_k = plan%inverse%k_partner(i_source)
         i_k = plan%input_to_native(i_source)
         i_minus_k = plan%input_to_native(i_source_minus_k)
         ! Native mesh indices are distributed cyclically. FFT input order would favour low ranks.
         IF (i_k >= i_minus_k) CYCLE
         IF (PRESENT(eigenvalues)) THEN
            IF (.NOT. (weights_follow_eigenvalues(i_k) .AND. weights_follow_eigenvalues(i_minus_k))) CYCLE
            IF (MAXVAL(ABS(eigenvalues(:, i_k) - eigenvalues(:, i_minus_k))) > &
                1024.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(eigenvalues(:, i_k))), &
                                              MAXVAL(ABS(eigenvalues(:, i_minus_k))))) CYCLE
         END IF
         plan%G_ll_source_k(i_source_minus_k) = i_source
         plan%n_G_ll_from_conjugate = plan%n_G_ll_from_conjugate + 1
      END DO

   END SUBROUTINE G_ll_minus_k_from_conjugate_G_ll_k

END MODULE ri_rs_kp_G_ll
