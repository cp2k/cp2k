!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief RT-BSE RI-RS kernels: SEX and Hartree evaluated by collocation on grid points r_l.
!>        Once-built grid objects:
!>          ϕ_µ(r_l)  [grid×AO],   Z_lP  [grid×RI],
!>          V^aux_PQ = [M^-1 V^tr M^-1]_PQ  [RI×RI],  W^0_ll' = sum_PQ Z_lP W^aux_PQ Z_l'Q,
!>          W^aux = V + W^c(ω=0) under SCREENED, else V.
!>        Per-call kernels, collocation X = ϕ_µ(r_l) (AO domain, written ϕ_lµ below):
!>          SEX:      ρ^grid_ll' = sum_µν ϕ_lµ Δρ_µν ϕ_l'ν ;
!>                    Σ_µν = pref * α sum_ll' ϕ_lµ [ρ^grid ∘ W^0]_ll' ϕ_l'ν,
!>                    α = ALPHA under SCREENING ALPHA, else 1
!>          Hartree:  n_l = sum_µν ϕ_lµ Δρ_µν ϕ_lν ;
!>                    v_l = sum_PQl' Z_lP V^aux_PQ Z_l'Q n_l'   (applied factorized, stage 2) ;
!>                    V^H_µν = sum_l ϕ_lµ v_l ϕ_lν      (diagonal-only, no grid×grid)
!>        Independent of which GW variant produced rtbse_env%bs_env%fm_W_MIC_freq_zero.
!> \author Maximilian Graml (05.26)
! **************************************************************************************************
MODULE rt_bse_ri_rs
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_scale_and_add
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_to_fm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_copy, dbcsr_create, dbcsr_distribution_type, dbcsr_filter, &
        dbcsr_get_info, dbcsr_get_occupation, dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block, dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, &
        dbcsr_multiply, dbcsr_release, dbcsr_scale, dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_contract_ABA,&
                                              dbcsr_frobenius_norm,&
                                              dbcsr_get_diag,&
                                              dbcsr_hadamard_product_inplace,&
                                              dbcsr_scale_by_vector
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE input_constants,                 ONLY: rtp_bse_screening_alpha,&
                                              rtp_bse_screening_screened
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_para_env_type
   USE physcon,                         ONLY: angstrom
   USE qs_environment_types,            ONLY: qs_environment_type
   USE ri_rs_api,                       ONLY: build_ri_rs_grid_and_Z_lP_gamma
   USE ri_rs_gamma_dbcsr_matrices,      ONLY: build_coulomb_matrix_in_ri_basis,&
                                              create_square_dbcsr_distribution,&
                                              release_dbcsr_distribution_and_matrices,&
                                              reserve_blocks_within_radius
   USE rt_bse_types,                    ONLY: rtbse_env_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rt_bse_ri_rs'

   PUBLIC :: rt_bse_ri_rs_ensure_V_aux, &
             rt_bse_ri_rs_ensure_W0_grid, &
             compute_sigma_ri_rs_complex, &
             compute_hartree_ri_rs, &
             compute_hartree_ri_rs_complex, &
             compute_hartree_ri_rs_from_diag_complex

CONTAINS

! **************************************************************************************************
!> \brief Build V^aux_PQ = [M^-1 V^tr M^-1]_PQ (truncated Coulomb in the RI basis, M^-1-sandwiched
!>        to match the W^MIC convention). The grid Coulomb V_ll' = sum_PQ Z_lP V^aux_PQ Z_l'Q is
!>        never materialized -- the Hartree stage applies it factorized:
!>          v_l = sum_PQl' Z_lP V^aux_PQ Z_l'Q n_l'
!>        Needed by RT-BSE RI-RS Hartree.
!> \param rtbse_env RT-BSE environment: the RI-RS kernel matrices, GW data in rtbse_env%bs_env
!> \param qs_env Quickstep environment, for the RI-RS grid and the RI 2c integrals
! **************************************************************************************************
   SUBROUTINE rt_bse_ri_rs_ensure_V_aux(rtbse_env, qs_env)

      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rt_bse_ri_rs_ensure_V_aux'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: t1

      CALL timeset(routineN, handle)

      IF (rtbse_env%V_aux_built) THEN
         CALL timestop(handle)
         RETURN
      END IF

      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, rtbse_env%bs_env%ri_rs, rtbse_env%bs_env%auto_ri, &
                                           rtbse_env%bs_env%mat_ao_ao%matrix)
      t1 = m_walltime()

      ! Store the M^-1-sandwiched RI-basis Coulomb M^-1(k=0) V^tr M^-1(k=0), in the AUTO_RI basis
      ! if AUTO_RI is active; the grid kernel Z V Z^T is applied factorized.
      CALL build_coulomb_matrix_in_ri_basis(qs_env, rtbse_env%bs_env%fm_Minv_Gamma, &
                                            rtbse_env%bs_env%trunc_coulomb, rtbse_env%bs_env%auto_ri, &
                                            rtbse_env%bs_env%ri_rs%mat_Z_lP, rtbse_env%mat_V_aux)

      rtbse_env%V_aux_built = .TRUE.

      IF (rtbse_env%bs_env%unit_nr > 0) THEN
         WRITE (rtbse_env%bs_env%unit_nr, '(A,T57,A,F7.1,A)') &
            ' RTBSE| Precomputed RT-BSE RI-RS V_aux kernel,', ' Execution time', &
            m_walltime() - t1, ' s'
         WRITE (rtbse_env%bs_env%unit_nr, '(A)') ' '
      END IF

      CALL timestop(handle)

   END SUBROUTINE rt_bse_ri_rs_ensure_V_aux

! **************************************************************************************************
!> \brief Build W^0_ll' = sum_PQ Z_lP W^aux_PQ Z_l'Q on the grid, with W^aux of KERNEL%SCREENING:
!>        V + W^c(ω=0) under SCREENED (the statically screened W), V under BARE and ALPHA, whose
!>        α compute_sigma_ri_rs applies to the self-energy.
!>        Needed by RT-BSE RI-RS SEX. Under SCREENED it reuses rtbse_env%bs_env%fm_W_MIC_freq_zero,
!>        which must already hold M^-1 W^c(ω=0) M^-1, kept for an RT-BSE run by the GW variants of
!>        PROPERTIES%BANDSTRUCTURE%GW that build it; the static COHSEX does not, and the caller
!>        initialize_sex_selfenergy refuses a run without it.
!>        W^0 enters only through the Hadamard ρ^grid ∘ W^0 -- its elements are needed, so it is
!>        the one persistent grid×grid object of the kernel layer.
!>        RTBSE%CUTOFF_RADIUS_W0 > 0 keeps only block pairs whose grid centroids lie within that
!>        radius; the per-step ρ^grid inherits the pattern, so both grid×grid objects shrink.
!> \param rtbse_env RT-BSE environment: the RI-RS kernel matrices, GW data in rtbse_env%bs_env
!> \param qs_env Quickstep environment, for the RI-RS grid and the RI 2c integrals
! **************************************************************************************************
   SUBROUTINE rt_bse_ri_rs_ensure_W0_grid(rtbse_env, qs_env)

      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rt_bse_ri_rs_ensure_W0_grid'

      INTEGER                                            :: handle
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_grid, dist_col_grid
      LOGICAL                                            :: use_cutoff_w0
      REAL(KIND=dp)                                      :: fnorm_w0, occ_w0, t1
      TYPE(dbcsr_distribution_type)                      :: dist_grid_grid
      TYPE(dbcsr_type)                                   :: matrix_V_aux, matrix_W_aux

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. RI-RS representation and the grid×grid topology
      !   2. Bare interaction V^aux in the RI basis
      !   3. W^aux of KERNEL%SCREENING: W^c(ω=0) + V^aux, else V^aux
      !   4. Project W^aux onto the grid, inside CUTOFF_RADIUS_W0 if set
      !   5. Print the occupancy and Frobenius norm of W^0, the radius when cut, and the build summary
      !   6. Release the temporaries

      IF (rtbse_env%W0_grid_built) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ! 1. RI-RS representation and the grid×grid topology
      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, rtbse_env%bs_env%ri_rs, rtbse_env%bs_env%auto_ri, &
                                           rtbse_env%bs_env%mat_ao_ao%matrix)
      t1 = m_walltime()

      CALL create_square_dbcsr_distribution(rtbse_env%bs_env%ri_rs%mat_phi_mu_l, 'ROW', dist_grid_grid, &
                                            blk_grid, dist_col_grid)

      ! 2. Bare interaction V^aux in the RI basis
      ! M^-1(k=0) V^tr M^-1(k=0), in the AUTO_RI basis if AUTO_RI is active
      CALL build_coulomb_matrix_in_ri_basis(qs_env, rtbse_env%bs_env%fm_Minv_Gamma, &
                                            rtbse_env%bs_env%trunc_coulomb, rtbse_env%bs_env%auto_ri, &
                                            rtbse_env%bs_env%ri_rs%mat_Z_lP, matrix_V_aux)

      ! 3. W^aux of KERNEL%SCREENING: W^c(ω=0) + V^aux, else V^aux
      ! BARE and ALPHA build the V^aux grid, ALPHA's α scaling the self-energy in compute_sigma_ri_rs;
      ! NONE and IPA run no SEX kernel and never build the grid
      CALL dbcsr_create(matrix_W_aux, name="W_aux_rtbse", template=matrix_V_aux)
      IF (rtbse_env%screening == rtp_bse_screening_screened) THEN
         CALL copy_fm_to_dbcsr(rtbse_env%bs_env%fm_W_MIC_freq_zero, matrix_W_aux, keep_sparsity=.FALSE.)
         CALL dbcsr_add(matrix_W_aux, matrix_V_aux, 1.0_dp, 1.0_dp)
      ELSE
         CALL dbcsr_copy(matrix_W_aux, matrix_V_aux)
      END IF

      ! 4. Project W^aux onto the grid, inside CUTOFF_RADIUS_W0 if set
      CALL dbcsr_create(rtbse_env%mat_W0_grid, "W0_grid_rtbse", dist_grid_grid, &
                        dbcsr_type_no_symmetry, blk_grid, blk_grid)

      ! CUTOFF_RADIUS_W0: pre-seed only the in-radius block pairs, then let retain_sparsity confine
      ! the contraction to them. Gate on the value: the GW's own grid cutoff builds the centroids too.
      use_cutoff_w0 = rtbse_env%cutoff_radius_w0 > 0.0_dp

      IF (use_cutoff_w0) THEN
         ! the input check refuses a periodic cell for linearized RT-BSE, and on a non-periodic one the RI-RS
         ! setup builds the centroids
         IF (.NOT. ALLOCATED(rtbse_env%bs_env%ri_rs%chunk_centroids)) THEN
            CPABORT("CUTOFF_RADIUS_W0: RI-RS built no grid-block centroids")
         END IF
         CALL reserve_blocks_within_radius(rtbse_env%mat_W0_grid, &
                                           rtbse_env%bs_env%ri_rs%chunk_centroids, &
                                           rtbse_env%cutoff_radius_w0)
         ! under retain_sparsity DBCSR does not filter the second multiply (dbcsr_mm_multrec.F),
         ! so a radius wider than the cell equals the uncut build only while eps_filter prunes nothing on W0
         CALL dbcsr_contract_ABA("N", rtbse_env%bs_env%ri_rs%mat_Z_lP, matrix_W_aux, &
                                 rtbse_env%mat_W0_grid, rtbse_env%bs_env%eps_filter, &
                                 retain_sparsity=.TRUE.)
      ELSE
         CALL dbcsr_contract_ABA("N", rtbse_env%bs_env%ri_rs%mat_Z_lP, matrix_W_aux, &
                                 rtbse_env%mat_W0_grid, rtbse_env%bs_env%eps_filter)
      END IF

      rtbse_env%W0_grid_built = .TRUE.

      ! 5. Print the occupancy and Frobenius norm of W^0, the radius when cut, and the build summary
      ! Occupancy is a storage statistic with no magnitude, so pair it with the retained Frobenius
      ! weight: the two, printed uncut as the reference, are the x-axis of a CUTOFF_RADIUS_W0
      ! convergence scan. Both reduce over all ranks.
      occ_w0 = dbcsr_get_occupation(rtbse_env%mat_W0_grid)
      fnorm_w0 = dbcsr_frobenius_norm(rtbse_env%mat_W0_grid)
      IF (rtbse_env%bs_env%unit_nr > 0) THEN
         IF (use_cutoff_w0) THEN
            WRITE (rtbse_env%bs_env%unit_nr, '(A,T67,F14.4)') &
               ' RTBSE| W0 cutoff radius [angstrom]', rtbse_env%cutoff_radius_w0*angstrom
         END IF
         WRITE (rtbse_env%bs_env%unit_nr, '(A,T67,F14.6)') &
            ' RTBSE| W0 retained block fraction', occ_w0
         WRITE (rtbse_env%bs_env%unit_nr, '(A,T59,ES22.8)') &
            ' RTBSE| W0 retained Frobenius norm', fnorm_w0
      END IF

      IF (rtbse_env%bs_env%unit_nr > 0) THEN
         WRITE (rtbse_env%bs_env%unit_nr, '(A,T57,A,F7.1,A)') &
            ' RTBSE| Precomputed RT-BSE RI-RS W0_grid kernel,', ' Execution time', &
            m_walltime() - t1, ' s'
         WRITE (rtbse_env%bs_env%unit_nr, '(A)') ' '
      END IF

      ! 6. Release the temporaries
      CALL release_dbcsr_distribution_and_matrices(dist=dist_grid_grid, mapped_dist=dist_col_grid, &
                                                   m1=matrix_V_aux, m2=matrix_W_aux)

      CALL timestop(handle)

   END SUBROUTINE rt_bse_ri_rs_ensure_W0_grid

! **************************************************************************************************
!> \brief AO-domain SEX:  Σ_µν = pref * α sum_ll' ϕ_lµ [ρ^grid ∘ W^0]_ll' ϕ_l'ν,
!>        ρ^grid_ll' = sum_µν ϕ_lµ Δρ_µν ϕ_l'ν, α = ALPHA under SCREENING ALPHA, whose W^0 holds
!>        V, else 1.
!>        The grid×grid ρ^grid is intrinsic to SEX -- the Hadamard needs W^0's elements, so no
!>        factorized application exists (unlike the Hartree V_ll'). Real input, real output;
!>        the Re/Im worker of compute_sigma_ri_rs_complex, its only caller.
!>        Mirrors the AO-RI get_sigma(rtbse_env, sigma_fm, prefactor, rho_fm) API.
!> \param rtbse_env RT-BSE environment: the RI-RS kernel matrices, GW data in rtbse_env%bs_env
!> \param sigma_AO_fm result, AO x AO
!> \param prefactor scaling applied to the final result, times ALPHA under SCREENING ALPHA
!> \param rho_AO_fm input density-like matrix, AO x AO
!> \param grid_diag_accum optional: accumulate diag(ρ^grid) = n_l (bare; for the Hartree reuse)
! **************************************************************************************************
   SUBROUTINE compute_sigma_ri_rs(rtbse_env, sigma_AO_fm, prefactor, rho_AO_fm, &
                                  grid_diag_accum)

      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_fm_type), INTENT(INOUT)                    :: sigma_AO_fm
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      TYPE(cp_fm_type), INTENT(IN)                       :: rho_AO_fm
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: grid_diag_accum(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_sigma_ri_rs'

      INTEGER                                            :: handle, n_grid
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_ao, dist_row_ao
      REAL(KIND=dp)                                      :: sigma_scale
      REAL(KIND=dp), ALLOCATABLE                         :: diag_local(:)
      TYPE(dbcsr_distribution_type)                      :: dist_ao_ao
      TYPE(dbcsr_type)                                   :: matrix_rho_AO, matrix_rho_grid, &
                                                            matrix_Sigma_AO

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Δρ as an AO DBCSR matrix, filtered by EPS_FILTER_RHO
      !   2. Project Δρ onto the grid, on the block pattern of W^0
      !   3. Harvest the grid density n_l for the Hartree
      !   4. Multiply element-wise by W^0
      !   5. Project back to the AO basis and scale by the prefactor and, under SCREENING ALPHA, by α
      !   6. Release the temporaries

      ! rt_bse_ri_rs_ensure_W0_grid builds W^0 during initialization, before any SEX call
      IF (.NOT. rtbse_env%W0_grid_built) THEN
         CPABORT("RI-RS screened exchange needs the W0 kernel built at init")
      END IF

      ! 1. Δρ as an AO DBCSR matrix, filtered by EPS_FILTER_RHO
      ! Only the AO×AO topology is built here; ρ^grid takes its grid×grid one from W^0's template.
      CALL create_square_dbcsr_distribution(rtbse_env%bs_env%ri_rs%mat_phi_mu_l, 'COL', dist_ao_ao, blk_ao, &
                                            dist_row_ao)

      CALL dbcsr_create(matrix_rho_AO, "rho_AO_ri_rs", dist_ao_ao, dbcsr_type_no_symmetry, &
                        blk_ao, blk_ao)
      CALL copy_fm_to_dbcsr(rho_AO_fm, matrix_rho_AO, keep_sparsity=.FALSE.)

      ! The projection below is shared with the Hartree, so this cuts SEX and Hartree alike.
      IF (rtbse_env%eps_filter_rho >= 0.0_dp) THEN
         CALL dbcsr_filter(matrix_rho_AO, rtbse_env%eps_filter_rho)
      END IF

      ! 2. Project Δρ onto the grid, on the block pattern of W^0
      ! ρ^grid_ll' = sum_µν ϕ_lµ Δρ_µν ϕ_l'ν   (the SEX-intrinsic grid×grid transient),
      ! built directly into W^0's block pattern. Exact: the Hadamard below zeroes every block
      ! without a W^0 partner anyway, so restricting the multiply drops only computed zeros.
      ! No eps_filter on the SEX projections either -- a Δρ-dependent block drop breaks kernel
      ! self-adjointness (L non-Hermitian); W^0's pattern is symmetric and Δρ-independent.
      ! TODO: seeds the pattern by copying W0's values and discarding them every RK4 substep --
      ! unquantified overhead, paid even when no cut is set. Cache the zeroed pattern instead.
      CALL dbcsr_create(matrix_rho_grid, template=rtbse_env%mat_W0_grid)
      CALL dbcsr_copy(matrix_rho_grid, rtbse_env%mat_W0_grid)
      CALL dbcsr_set(matrix_rho_grid, 0.0_dp)
      CALL dbcsr_contract_ABA("N", rtbse_env%bs_env%ri_rs%mat_phi_mu_l, matrix_rho_AO, &
                              matrix_rho_grid, 0.0_dp, retain_sparsity=.TRUE.)

      ! 3. Harvest the grid density n_l for the Hartree
      ! Harvest n_l = diag(ρ^grid) BEFORE the in-place Hadamard destroys it; the Hartree reuses it
      ! (compute_hartree_ri_rs_from_diag_complex) instead of rebuilding ϕρϕ^T. Bare accumulate (caller
      ! pre-zeroes): the cross-spin Hartree density is the spin SUM of these, and the consumer
      ! applies spin_degeneracy to the V_H output, as on the AO-RI path.
      IF (PRESENT(grid_diag_accum)) THEN
         n_grid = SIZE(grid_diag_accum)
         ALLOCATE (diag_local(n_grid))
         diag_local = 0.0_dp
         CALL dbcsr_get_diag(matrix_rho_grid, diag_local)
         CALL rtbse_env%bs_env%para_env%sum(diag_local)
         grid_diag_accum(:) = grid_diag_accum(:) + diag_local(:)
         DEALLOCATE (diag_local)
      END IF

      ! 4. Multiply element-wise by W^0
      ! ρ^grid_ll' <- ρ^grid_ll' * W^0_ll'   (in place; blocks without a W^0 partner zeroed)
      CALL dbcsr_hadamard_product_inplace(matrix_rho_grid, rtbse_env%mat_W0_grid, &
                                          1.0_dp)

      ! 5. Project back to the AO basis and scale by the prefactor and, under SCREENING ALPHA, by α
      ! Σ_µν = sum_ll' ϕ_lµ [ρ^grid ∘ W^0]_ll' ϕ_l'ν
      CALL dbcsr_create(matrix_Sigma_AO, template=matrix_rho_AO)
      ! Unfiltered for self-adjointness, as the forward projection above.
      CALL dbcsr_contract_ABA("T", rtbse_env%bs_env%ri_rs%mat_phi_mu_l, matrix_rho_grid, &
                              matrix_Sigma_AO, 0.0_dp)

      ! Σ is linear in W, so ALPHA scales Σ here and its W^0 keeps V's block pattern, which the
      ! Hartree's harvest above reads; a grid of αV would lose its blocks to eps_filter as α -> 0
      IF (rtbse_env%screening == rtp_bse_screening_alpha) THEN
         sigma_scale = prefactor*rtbse_env%alpha_screening
      ELSE
         sigma_scale = prefactor
      END IF
      CALL dbcsr_scale(matrix_Sigma_AO, sigma_scale)
      CALL copy_dbcsr_to_fm(matrix_Sigma_AO, sigma_AO_fm)

      ! 6. Release the temporaries
      CALL release_dbcsr_distribution_and_matrices(dist=dist_ao_ao, mapped_dist=dist_row_ao, &
                                                   m1=matrix_rho_AO, m2=matrix_Sigma_AO)
      CALL release_dbcsr_distribution_and_matrices(m1=matrix_rho_grid)

      CALL timestop(handle)

   END SUBROUTINE compute_sigma_ri_rs

! **************************************************************************************************
!> \brief Complex-input AO SEX via Re/Im split: the kernel is real, so complex linearity holds as
!>        Σ[Δρ] = Σ[Re Δρ] + i Σ[Im Δρ].  Required for any Δρ with an imaginary part,
!>        Hermitian (ABBA OV+VO) or not (TDA OV-only).
!> \param rtbse_env RT-BSE environment: the RI-RS kernel matrices, GW data in rtbse_env%bs_env
!> \param sigma_AO_cfm result, AO x AO (complex)
!> \param prefactor scaling applied to the final result
!> \param rho_AO_cfm input AO x AO complex matrix
!> \param grid_diag_re_accum optional: accumulate diag(ϕ.Re(ρ).ϕ^T) (bare; for the Hartree reuse)
!> \param grid_diag_im_accum optional: accumulate diag(ϕ.Im(ρ).ϕ^T) (bare; for the Hartree reuse)
! **************************************************************************************************
   SUBROUTINE compute_sigma_ri_rs_complex(rtbse_env, sigma_AO_cfm, prefactor, rho_AO_cfm, &
                                          grid_diag_re_accum, grid_diag_im_accum)

      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: sigma_AO_cfm
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      TYPE(cp_cfm_type), INTENT(IN)                      :: rho_AO_cfm
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: grid_diag_re_accum(:), &
                                                            grid_diag_im_accum(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_sigma_ri_rs_complex'

      INTEGER                                            :: handle
      TYPE(cp_cfm_type)                                  :: cfm_real_part
      TYPE(cp_fm_type)                                   :: fm_rho, fm_sigma

      CALL timeset(routineN, handle)

      CALL cp_fm_create(fm_rho, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_sigma, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_cfm_create(cfm_real_part, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)

      ! Re/Im each harvest into their own accumulator; absent optionals propagate as absent.
      CALL cp_cfm_to_fm(msource=rho_AO_cfm, mtargetr=fm_rho)
      CALL compute_sigma_ri_rs(rtbse_env, fm_sigma, prefactor, fm_rho, &
                               grid_diag_accum=grid_diag_re_accum)
      CALL cp_fm_to_cfm(msourcer=fm_sigma, mtarget=cfm_real_part)

      CALL cp_cfm_to_fm(msource=rho_AO_cfm, mtargeti=fm_rho)
      CALL compute_sigma_ri_rs(rtbse_env, fm_sigma, prefactor, fm_rho, &
                               grid_diag_accum=grid_diag_im_accum)
      CALL cp_fm_to_cfm(msourcei=fm_sigma, mtarget=sigma_AO_cfm)

      CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), sigma_AO_cfm, &
                                CMPLX(1.0_dp, 0.0_dp, KIND=dp), cfm_real_part)

      CALL cp_fm_release(fm_rho)
      CALL cp_fm_release(fm_sigma)
      CALL cp_cfm_release(cfm_real_part)

      CALL timestop(handle)

   END SUBROUTINE compute_sigma_ri_rs_complex

! **************************************************************************************************
!> \brief AO-domain Hartree via RI-RS:
!>          n_l = sum_µν ϕ_lµ Δρ_µν ϕ_lν = (ϕ ρ ϕ^T)_ll  (diagonal of materialized grid×grid) ;
!>          v_l = sum_PQl' Z_lP V^aux_PQ Z_l'Q n_l'   (factorized, stage 2) ;
!>          V^H_µν = sum_l ϕ_lµ v_l ϕ_lν   (diagonal-only row-scale, stage 3)
!>        Real input, real output; complex inputs go through compute_hartree_ri_rs_complex.
!> \param rtbse_env RT-BSE environment: the RI-RS kernel matrices, GW data in rtbse_env%bs_env
!> \param rho_AO_fm input AO x AO density matrix
!> \param V_H_AO_fm output AO x AO Hartree potential
! **************************************************************************************************
   SUBROUTINE compute_hartree_ri_rs(rtbse_env, rho_AO_fm, V_H_AO_fm)

      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_fm_type), INTENT(IN)                       :: rho_AO_fm
      TYPE(cp_fm_type), INTENT(INOUT)                    :: V_H_AO_fm

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_hartree_ri_rs'

      INTEGER                                            :: handle, n_grid
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_ao, blk_grid, dist_col_grid, &
                                                            dist_row_ao
      REAL(KIND=dp), ALLOCATABLE                         :: n_vec(:)
      TYPE(dbcsr_distribution_type)                      :: dist_ao_ao, dist_grid_grid
      TYPE(dbcsr_type)                                   :: matrix_rho_AO, matrix_rho_grid

      CALL timeset(routineN, handle)

      ! rt_bse_ri_rs_ensure_V_aux builds V^aux during initialization, before any Hartree call
      IF (.NOT. rtbse_env%V_aux_built) THEN
         CPABORT("RI-RS Hartree needs the V_aux kernel built at init")
      END IF

      CALL create_square_dbcsr_distribution(rtbse_env%bs_env%ri_rs%mat_phi_mu_l, 'COL', dist_ao_ao, blk_ao, &
                                            dist_row_ao)
      CALL create_square_dbcsr_distribution(rtbse_env%bs_env%ri_rs%mat_phi_mu_l, 'ROW', dist_grid_grid, &
                                            blk_grid, dist_col_grid)

      CALL dbcsr_create(matrix_rho_AO, "rho_AO_hartree", dist_ao_ao, dbcsr_type_no_symmetry, &
                        blk_ao, blk_ao)
      CALL copy_fm_to_dbcsr(rho_AO_fm, matrix_rho_AO, keep_sparsity=.FALSE.)

      n_grid = SUM(blk_grid)
      ALLOCATE (n_vec(n_grid))

      ! stage 1: n_l = (ϕ ρ ϕ^T)_ll. A grid×AO row-dot (iterate ϕρ, look up ϕ) silently drops
      ! off-rank pairs at ≥2 ranks — ϕ is sparse and the product is not co-located with ϕ — so
      ! materialize ϕρϕ^T and take its diagonal, co-location-safe like the SEX grid kernel.
      CALL dbcsr_create(matrix_rho_grid, "rho_grid_hartree", dist_grid_grid, &
                        dbcsr_type_no_symmetry, blk_grid, blk_grid)
      ! No eps_filter: a Δρ-dependent diagonal-block drop zeroes n_l inconsistently between OV
      ! pairs and breaks Hartree self-adjointness (L non-Hermitian).
      ! TODO: this full grid×grid is built only for its diagonal n_l; a diagonal-only build would
      ! avoid it, once a performance test confirms the gain.
      CALL dbcsr_contract_ABA("N", rtbse_env%bs_env%ri_rs%mat_phi_mu_l, matrix_rho_AO, &
                              matrix_rho_grid, 0.0_dp)
      n_vec = 0.0_dp
      CALL dbcsr_get_diag(matrix_rho_grid, n_vec)
      CALL rtbse_env%bs_env%para_env%sum(n_vec)
      CALL release_dbcsr_distribution_and_matrices(dist=dist_grid_grid, mapped_dist=dist_col_grid, &
                                                   m1=matrix_rho_grid)
      CALL release_dbcsr_distribution_and_matrices(dist=dist_ao_ao, mapped_dist=dist_row_ao, &
                                                   m1=matrix_rho_AO)

      ! stages 2-3: factorized Coulomb v = Z V^aux Z^T n, then V^H = ϕ^T diag(v) ϕ.
      CALL compute_hartree_ri_rs_from_diag_real(rtbse_env, n_vec, V_H_AO_fm)

      DEALLOCATE (n_vec)

      CALL timestop(handle)

   END SUBROUTINE compute_hartree_ri_rs

! **************************************************************************************************
!> \brief Hartree stages 2-3 from a precomputed grid density n_l (skips the stage-1 ϕρϕ^T build):
!>          v_l = sum_PQl' Z_lP V^aux_PQ Z_l'Q n_l'   (factorized Coulomb) ;
!>          V^H_µν = sum_l ϕ_lµ v_l ϕ_lν   (Φ_lν = v_l ϕ_lν rowscale, then V^H = ϕ^T Φ).
!>        n_l is harvested as diag(ϕρϕ^T) inside compute_sigma_ri_rs (the SEX grid kernel), so the
!>        Hartree never rebuilds the grid×grid product. Real in/out.
!> \param rtbse_env RT-BSE environment: the RI-RS kernel matrices, GW data in rtbse_env%bs_env
!> \param n_vec grid density n_l (length n_grid, replicated)
!> \param V_H_AO_fm output AO x AO Hartree potential
! **************************************************************************************************
   SUBROUTINE compute_hartree_ri_rs_from_diag_real(rtbse_env, n_vec, V_H_AO_fm)

      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      REAL(KIND=dp), INTENT(IN)                          :: n_vec(:)
      TYPE(cp_fm_type), INTENT(INOUT)                    :: V_H_AO_fm

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_hartree_ri_rs_from_diag_real'

      INTEGER                                            :: handle
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_ao, dist_row_ao
      REAL(KIND=dp), ALLOCATABLE                         :: u_ri(:), v_vec(:), w_ri(:)
      TYPE(dbcsr_distribution_type)                      :: dist_ao_ao
      TYPE(dbcsr_type)                                   :: matrix_Phi, matrix_V_H_AO

      CALL timeset(routineN, handle)

      ! rt_bse_ri_rs_ensure_V_aux builds V^aux during initialization, before any grid-density use
      IF (.NOT. rtbse_env%V_aux_built) THEN
         CPABORT("RI-RS Hartree needs the V_aux kernel built at init")
      END IF

      CALL create_square_dbcsr_distribution(rtbse_env%bs_env%ri_rs%mat_phi_mu_l, 'COL', dist_ao_ao, blk_ao, &
                                            dist_row_ao)
      ALLOCATE (v_vec(SIZE(n_vec)))

      ! stage 2: v_l = sum_PQl' Z_lP V^aux_PQ Z_l'Q n_l'  (factorized; helper zeroes each output)
      ALLOCATE (w_ri(rtbse_env%bs_env%n_RI), u_ri(rtbse_env%bs_env%n_RI))
      ! w_Q = sum_l Z_lQ n_l
      CALL matvec_replicated(rtbse_env%bs_env%ri_rs%mat_Z_lP, n_vec, w_ri, &
                             rtbse_env%bs_env%para_env, transposed=.TRUE.)
      ! u_P = sum_Q V^aux_PQ w_Q
      CALL matvec_replicated(rtbse_env%mat_V_aux, w_ri, u_ri, rtbse_env%bs_env%para_env)
      ! v_l = sum_P Z_lP u_P
      CALL matvec_replicated(rtbse_env%bs_env%ri_rs%mat_Z_lP, u_ri, v_vec, &
                             rtbse_env%bs_env%para_env)
      DEALLOCATE (w_ri, u_ri)

      ! stage 3: V^H_µν = sum_l ϕ_lµ v_l ϕ_lν  (Φ_lν = v_l ϕ_lν rowscale, then V^H = ϕ^T Φ)
      CALL dbcsr_create(matrix_Phi, template=rtbse_env%bs_env%ri_rs%mat_phi_mu_l)
      CALL dbcsr_copy(matrix_Phi, rtbse_env%bs_env%ri_rs%mat_phi_mu_l)
      CALL dbcsr_scale_by_vector(matrix_Phi, v_vec, side='left')

      CALL dbcsr_create(matrix_V_H_AO, "V_H_AO_hartree", dist_ao_ao, dbcsr_type_no_symmetry, &
                        blk_ao, blk_ao)
      ! V^H_µν = sum_l ϕ_lµ Φ_lν
      ! No eps_filter: a Δρ-dependent block drop breaks Hartree kernel self-adjointness.
      CALL dbcsr_multiply("T", "N", 1.0_dp, rtbse_env%bs_env%ri_rs%mat_phi_mu_l, matrix_Phi, &
                          0.0_dp, matrix_V_H_AO, filter_eps=0.0_dp)
      CALL dbcsr_release(matrix_Phi)

      CALL copy_dbcsr_to_fm(matrix_V_H_AO, V_H_AO_fm)

      DEALLOCATE (v_vec)

      CALL release_dbcsr_distribution_and_matrices(dist=dist_ao_ao, mapped_dist=dist_row_ao, &
                                                   m1=matrix_V_H_AO)

      CALL timestop(handle)

   END SUBROUTINE compute_hartree_ri_rs_from_diag_real

! **************************************************************************************************
!> \brief Complex Hartree from precomputed grid diagonals: V^H = V^H[n_re] + i V^H[n_im], each via
!>        compute_hartree_ri_rs_from_diag_real (stages 2-3 only). n_re/n_im are the spin-summed grid
!>        densities harvested in the SEX kernel; this is the cross-spin / TDA complex consumer that
!>        replaces compute_hartree_ri_rs_complex when SEX already built the grid. n_im optional: when
!>        absent the result is purely real (matches the Re-only real-input Hartree).
!> \param rtbse_env RT-BSE environment: the RI-RS kernel matrices, GW data in rtbse_env%bs_env
!> \param n_re grid density Re part (length n_grid, replicated)
!> \param V_H_AO_cfm output AO x AO complex Hartree potential
!> \param n_im optional grid density Im part (length n_grid, replicated)
! **************************************************************************************************
   SUBROUTINE compute_hartree_ri_rs_from_diag_complex(rtbse_env, n_re, V_H_AO_cfm, n_im)

      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      REAL(KIND=dp), INTENT(IN)                          :: n_re(:)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: V_H_AO_cfm
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: n_im(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_hartree_ri_rs_from_diag_complex'

      INTEGER                                            :: handle
      TYPE(cp_cfm_type)                                  :: cfm_real_part
      TYPE(cp_fm_type)                                   :: fm_v

      CALL timeset(routineN, handle)

      CALL cp_fm_create(fm_v, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)

      CALL compute_hartree_ri_rs_from_diag_real(rtbse_env, n_re, fm_v)
      IF (PRESENT(n_im)) THEN
         CALL cp_cfm_create(cfm_real_part, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_fm_to_cfm(msourcer=fm_v, mtarget=cfm_real_part)
         CALL compute_hartree_ri_rs_from_diag_real(rtbse_env, n_im, fm_v)
         CALL cp_fm_to_cfm(msourcei=fm_v, mtarget=V_H_AO_cfm)
         CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), V_H_AO_cfm, &
                                   CMPLX(1.0_dp, 0.0_dp, KIND=dp), cfm_real_part)
         CALL cp_cfm_release(cfm_real_part)
      ELSE
         CALL cp_fm_to_cfm(msourcer=fm_v, mtarget=V_H_AO_cfm)
      END IF

      CALL cp_fm_release(fm_v)

      CALL timestop(handle)

   END SUBROUTINE compute_hartree_ri_rs_from_diag_complex

! **************************************************************************************************
!> \brief Complex-input Hartree potential via RI-RS, V^H[Δρ]_µν = V^H[Re Δρ]_µν + i V^H[Im Δρ]_µν
!>        with Δρ = rho_AO_cfm and V^H = V_H_AO_cfm. Re/Im split: feed each part to the real
!>        compute_hartree_ri_rs and reassemble. Real-input Hartree on a non-Hermitian input
!>        would silently drop Im and break Hermitian conjugacy of OV+VO contributions in TDA.
!> \param rtbse_env RT-BSE environment: the RI-RS kernel matrices, GW data in rtbse_env%bs_env
!> \param rho_AO_cfm input AO x AO complex density-like matrix
!> \param V_H_AO_cfm output AO x AO complex Hartree potential
! **************************************************************************************************
   SUBROUTINE compute_hartree_ri_rs_complex(rtbse_env, rho_AO_cfm, V_H_AO_cfm)

      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), INTENT(IN)                      :: rho_AO_cfm
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: V_H_AO_cfm

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_hartree_ri_rs_complex'

      INTEGER                                            :: handle
      TYPE(cp_cfm_type)                                  :: cfm_real_part
      TYPE(cp_fm_type)                                   :: fm_rho, fm_v

      CALL timeset(routineN, handle)

      CALL cp_fm_create(fm_rho, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_v, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_cfm_create(cfm_real_part, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)

      CALL cp_cfm_to_fm(msource=rho_AO_cfm, mtargetr=fm_rho)
      CALL compute_hartree_ri_rs(rtbse_env, fm_rho, fm_v)
      CALL cp_fm_to_cfm(msourcer=fm_v, mtarget=cfm_real_part)

      CALL cp_cfm_to_fm(msource=rho_AO_cfm, mtargeti=fm_rho)
      CALL compute_hartree_ri_rs(rtbse_env, fm_rho, fm_v)
      CALL cp_fm_to_cfm(msourcei=fm_v, mtarget=V_H_AO_cfm)

      CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), V_H_AO_cfm, &
                                CMPLX(1.0_dp, 0.0_dp, KIND=dp), cfm_real_part)

      CALL cp_fm_release(fm_rho)
      CALL cp_fm_release(fm_v)
      CALL cp_cfm_release(cfm_real_part)

      CALL timestop(handle)

   END SUBROUTINE compute_hartree_ri_rs_complex

! **************************************************************************************************
!> \brief Replicated matvec: vec_out = matrix * vec_in (or matrix^T * vec_in if transposed) for a
!>        possibly rectangular distributed dbcsr matrix and replicated full-length vectors.
!>        Iterates over local blocks and reduces.
!> \param matrix distributed dbcsr matrix (may be rectangular)
!> \param vec_in full input vector, replicated on all ranks (column length, or row length if transposed)
!> \param vec_out full output vector, replicated on all ranks (zeroed on entry; sum-reduced on exit)
!> \param para_env parallel environment of matrix, over which vec_out is sum-reduced
!> \param transposed if .TRUE. compute vec_out = matrix^T * vec_in
! **************************************************************************************************
   SUBROUTINE matvec_replicated(matrix, vec_in, vec_out, para_env, transposed)

      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: vec_in(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: vec_out(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      LOGICAL, INTENT(IN), OPTIONAL                      :: transposed

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'matvec_replicated'

      INTEGER                                            :: col_blk, col_off, handle, i_col, i_row, &
                                                            nblkcols_total, nblkrows_total, &
                                                            row_blk, row_off
      INTEGER, ALLOCATABLE                               :: col_offset(:), row_offset(:)
      INTEGER, DIMENSION(:), POINTER                     :: col_blk_size, row_blk_size
      LOGICAL                                            :: my_trans
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Block offsets into the replicated vectors
      !   2. Accumulate the products of the local blocks, transposed if asked
      !   3. Sum over the ranks

      ! 1. Block offsets into the replicated vectors
      my_trans = .FALSE.
      IF (PRESENT(transposed)) my_trans = transposed

      CALL dbcsr_get_info(matrix, nblkrows_total=nblkrows_total, &
                          nblkcols_total=nblkcols_total, &
                          row_blk_size=row_blk_size, col_blk_size=col_blk_size)

      ALLOCATE (row_offset(nblkrows_total + 1), col_offset(nblkcols_total + 1))
      row_offset(1) = 0
      DO i_row = 1, nblkrows_total
         row_offset(i_row + 1) = row_offset(i_row) + row_blk_size(i_row)
      END DO
      col_offset(1) = 0
      DO i_col = 1, nblkcols_total
         col_offset(i_col + 1) = col_offset(i_col) + col_blk_size(i_col)
      END DO

      ! 2. Accumulate the products of the local blocks, transposed if asked
      vec_out(:) = 0.0_dp

      CALL dbcsr_iterator_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row_blk, col_blk, block)
         row_off = row_offset(row_blk)
         col_off = col_offset(col_blk)
         IF (my_trans) THEN
            DO i_col = 1, SIZE(block, 2)
               DO i_row = 1, SIZE(block, 1)
                  vec_out(col_off + i_col) = vec_out(col_off + i_col) + &
                                             block(i_row, i_col)*vec_in(row_off + i_row)
               END DO
            END DO
         ELSE
            DO i_col = 1, SIZE(block, 2)
               DO i_row = 1, SIZE(block, 1)
                  vec_out(row_off + i_row) = vec_out(row_off + i_row) + &
                                             block(i_row, i_col)*vec_in(col_off + i_col)
               END DO
            END DO
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)

      ! 3. Sum over the ranks
      DEALLOCATE (row_offset, col_offset)

      CALL para_env%sum(vec_out)

      CALL timestop(handle)

   END SUBROUTINE matvec_replicated

END MODULE rt_bse_ri_rs
