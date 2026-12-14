!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Data of the Γ-point (q→0) head-and-wing correction of W in the Γ-only GW implementations
!>        (RI-RS and tensor-based)
! **************************************************************************************************
MODULE gw_gamma_q0_corr_types
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_gamma_q0_corr_types'

   PUBLIC :: gamma_corr_release, gamma_corr_type

   TYPE gamma_corr_type
      LOGICAL                                          :: enabled = .FALSE.
      LOGICAL                                          :: slab = .TRUE.
      ! wire: exactly one periodic direction, the Cartesian axis i_wire; bulk: PERIODIC XYZ
      LOGICAL                                          :: wire = .FALSE.
      LOGICAL                                          :: bulk = .FALSE.
      INTEGER                                          :: i_wire = 0
      ! slab: exactly two periodic directions; Cartesian axis i_normal of the layer normal and
      ! periodic axes i_par, (i_par(1), i_par(2), i_normal) a cyclic permutation of (1, 2, 3);
      ! the layer is spanned by the cell vectors a_{i_par(1)}, a_{i_par(2)}; 0 if not a slab
      INTEGER                                          :: i_normal = 0
      INTEGER, DIMENSION(2)                            :: i_par = 0
      LOGICAL                                          :: ready = .FALSE.
      ! Frequency set of the correction (gamma_corr_init): ω_k, k = 1 .. n_w, with
      !   f(iω_k) = Σ_t t2w(k, t) f(iτ_t)   and   f_out(i) = Σ_k w2t(i, k) f(iω_k) .
      ! Dynamic (G0W0, evGW0): the minimax grid, outputs at the τ points. Static (static COHSEX):
      ! n_w = 1, ω = 0, t2w(1, t) = w⁰_t, w2t = 1, the output is ω = 0.
      LOGICAL                                          :: static = .FALSE.
      INTEGER                                          :: n_w = 0
      REAL(KIND=dp), ALLOCATABLE                       :: freq(:)
      REAL(KIND=dp), ALLOCATABLE                       :: t2w(:, :), w2t(:, :)
      REAL(KIND=dp)                                    :: wall_time = 0.0_dp
      REAL(KIND=dp)                                    :: measure = 0.0_dp
      REAL(KIND=dp), DIMENSION(3, 3)                   :: b_recip = 0.0_dp
      LOGICAL                                          :: V_zero_cached = .FALSE.
      TYPE(cp_fm_type)                                 :: fm_V_zero = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE                       :: charge(:)
      REAL(KIND=dp)                                    :: charge_norm = 0.0_dp
      TYPE(cp_fm_type)                                 :: fm_F_density = cp_fm_type()
      TYPE(cp_fm_type)                                 :: fm_G_extern = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE                       :: T_RI(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: S_head(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: K_head(:, :), K_wing(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: K_head1(:, :), K_head2(:, :), &
                                                          K_wing1(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: q_par(:, :)
      INTEGER                                          :: n_class = 0
      INTEGER, ALLOCATABLE                             :: atom_class(:)
      REAL(KIND=dp), ALLOCATABLE                       :: K_rem_head(:, :, :), K_rem_wing(:, :, :, :)
      REAL(KIND=dp), ALLOCATABLE                       :: dir_hat(:, :), dir_radius(:)
      REAL(KIND=dp), ALLOCATABLE                       :: head_pot_freq(:)
      REAL(KIND=dp)                                    :: q_max = 0.0_dp
      REAL(KIND=dp), ALLOCATABLE                       :: A_wing(:, :, :), B_hd(:, :, :)
      LOGICAL                                          :: tail_3d = .TRUE.
      REAL(KIND=dp), ALLOCATABLE                       :: tail_factor(:)
      TYPE(cp_fm_type)                                 :: fm_K_tail = cp_fm_type()
      ! M⁺_c, smooth inverse of the RI metric with ε_c = 1.0E-4 (compute_Minv_Gamma); only created if larger
      ! than REGULARIZATION_RI, otherwise the correction uses M⁺ = fm_Minv_Gamma
      TYPE(cp_fm_type)                                 :: fm_Minv_corr = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE                       :: eigenval_dipole(:, :)
      REAL(KIND=dp), ALLOCATABLE                       :: head_gamma(:)
      ! Wire: profile p (n_RI), π̂(P, iω), C_eff(iω) and the kernel tables K_i(R, iω),
      ! K_wire(n_tab, 5, n_freq)
      REAL(KIND=dp), ALLOCATABLE                       :: profile(:)
      REAL(KIND=dp), ALLOCATABLE                       :: pi_hat(:, :)
      REAL(KIND=dp), ALLOCATABLE                       :: C_eff(:)
      REAL(KIND=dp), ALLOCATABLE                       :: K_wire(:, :, :)
      ! AO matrices of [H, r^α] = −∂^α + [V_nl, r^α], α = x, y, z, built before GW releases the
      ! SCF environment (needs the neighbor list sap_ppnl)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER        :: mat_commutator => NULL()
   END TYPE gamma_corr_type

CONTAINS

! **************************************************************************************************
!> \brief Releases all data owned by the Γ-point (q→0) correction of W
!> \param gamma_corr data of the Γ-point correction
! **************************************************************************************************
   SUBROUTINE gamma_corr_release(gamma_corr)
      TYPE(gamma_corr_type), INTENT(INOUT)               :: gamma_corr

      IF (gamma_corr%V_zero_cached) THEN
         CALL cp_fm_release(gamma_corr%fm_V_zero)
         gamma_corr%V_zero_cached = .FALSE.
      END IF
      IF (ALLOCATED(gamma_corr%charge)) DEALLOCATE (gamma_corr%charge)
      CALL cp_fm_release(gamma_corr%fm_F_density)
      CALL cp_fm_release(gamma_corr%fm_G_extern)
      IF (ALLOCATED(gamma_corr%T_RI)) DEALLOCATE (gamma_corr%T_RI)
      IF (ALLOCATED(gamma_corr%S_head)) DEALLOCATE (gamma_corr%S_head)
      IF (ALLOCATED(gamma_corr%K_head)) DEALLOCATE (gamma_corr%K_head)
      IF (ALLOCATED(gamma_corr%K_wing)) DEALLOCATE (gamma_corr%K_wing)
      IF (ALLOCATED(gamma_corr%K_head1)) DEALLOCATE (gamma_corr%K_head1)
      IF (ALLOCATED(gamma_corr%K_head2)) DEALLOCATE (gamma_corr%K_head2)
      IF (ALLOCATED(gamma_corr%K_wing1)) DEALLOCATE (gamma_corr%K_wing1)
      IF (ALLOCATED(gamma_corr%q_par)) DEALLOCATE (gamma_corr%q_par)
      IF (ALLOCATED(gamma_corr%atom_class)) DEALLOCATE (gamma_corr%atom_class)
      IF (ALLOCATED(gamma_corr%K_rem_head)) DEALLOCATE (gamma_corr%K_rem_head)
      IF (ALLOCATED(gamma_corr%K_rem_wing)) DEALLOCATE (gamma_corr%K_rem_wing)
      IF (ALLOCATED(gamma_corr%dir_hat)) DEALLOCATE (gamma_corr%dir_hat)
      IF (ALLOCATED(gamma_corr%dir_radius)) DEALLOCATE (gamma_corr%dir_radius)
      IF (ALLOCATED(gamma_corr%head_pot_freq)) DEALLOCATE (gamma_corr%head_pot_freq)
      IF (ALLOCATED(gamma_corr%A_wing)) DEALLOCATE (gamma_corr%A_wing)
      IF (ALLOCATED(gamma_corr%B_hd)) DEALLOCATE (gamma_corr%B_hd)
      IF (ALLOCATED(gamma_corr%tail_factor)) DEALLOCATE (gamma_corr%tail_factor)
      CALL cp_fm_release(gamma_corr%fm_K_tail)
      IF (ASSOCIATED(gamma_corr%mat_commutator)) THEN
         CALL dbcsr_deallocate_matrix_set(gamma_corr%mat_commutator)
      END IF
      CALL cp_fm_release(gamma_corr%fm_Minv_corr)
      IF (ALLOCATED(gamma_corr%eigenval_dipole)) DEALLOCATE (gamma_corr%eigenval_dipole)
      IF (ALLOCATED(gamma_corr%head_gamma)) DEALLOCATE (gamma_corr%head_gamma)
      IF (ALLOCATED(gamma_corr%profile)) DEALLOCATE (gamma_corr%profile)
      IF (ALLOCATED(gamma_corr%pi_hat)) DEALLOCATE (gamma_corr%pi_hat)
      IF (ALLOCATED(gamma_corr%C_eff)) DEALLOCATE (gamma_corr%C_eff)
      IF (ALLOCATED(gamma_corr%K_wire)) DEALLOCATE (gamma_corr%K_wire)
      IF (ALLOCATED(gamma_corr%freq)) DEALLOCATE (gamma_corr%freq)
      IF (ALLOCATED(gamma_corr%t2w)) DEALLOCATE (gamma_corr%t2w)
      IF (ALLOCATED(gamma_corr%w2t)) DEALLOCATE (gamma_corr%w2t)
      gamma_corr%n_w = 0
      gamma_corr%static = .FALSE.
      gamma_corr%ready = .FALSE.

   END SUBROUTINE gamma_corr_release

END MODULE gw_gamma_q0_corr_types
