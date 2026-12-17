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

   PUBLIC :: q0_corr_bulk, q0_corr_release, q0_corr_slab, q0_corr_type, q0_corr_unset, q0_corr_wire

   ! Geometry of the correction (q0_corr_type%geometry, set by q0_corr_init): not set, wire
   ! (one periodic direction), slab (two periodic directions) or bulk (PERIODIC XYZ)
   INTEGER, PARAMETER :: q0_corr_unset = 0, q0_corr_wire = 1, q0_corr_slab = 2, q0_corr_bulk = 3

   TYPE q0_corr_type
      LOGICAL                                          :: enabled = .FALSE.
      ! q0_corr_wire: exactly one periodic direction, the Cartesian axis i_wire;
      ! q0_corr_slab: two periodic directions (i_normal, i_par); q0_corr_bulk: PERIODIC XYZ
      INTEGER                                          :: geometry = q0_corr_unset
      INTEGER                                          :: i_wire = 0
      ! slab: exactly two periodic directions; Cartesian axis i_normal of the layer normal and
      ! periodic axes i_par, (i_par(1), i_par(2), i_normal) a cyclic permutation of (1, 2, 3);
      ! the layer is spanned by the cell vectors a_{i_par(1)}, a_{i_par(2)}; 0 if not a slab
      INTEGER                                          :: i_normal = 0
      INTEGER, DIMENSION(2)                            :: i_par = 0
      LOGICAL                                          :: ready = .FALSE.
      ! Frequency set of the correction (q0_corr_init): ω_k, k = 1 .. n_w, with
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
      ! slab: fractional in-plane atom positions along a_{i_par(1)}, a_{i_par(2)} (2, n_atom)
      REAL(KIND=dp), ALLOCATABLE                       :: frac_atom(:, :)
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
      ! M⁺_c = M⁺ without the eigenvectors of the RI metric with λ < x_c λ_max (compute_Minv_Gamma);
      ! created only if there are such eigenvectors, otherwise M⁺_c = fm_Minv_Gamma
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
      ! slab with GPW: the head and zone remainder enter Σ^c in the AO basis, not W
      LOGICAL                                          :: ao_head = .FALSE.
      ! head tables K_head, K_head1, K_head2, K_rem_head at the outputs i instead of the ω_k
      LOGICAL                                          :: tables_at_outputs = .FALSE.
      ! interpolation node κ = sqrt(π/A) of e^{−q|z−z_s|}, nodes q_n = nκ, n = 0, 1, 2
      REAL(KIND=dp)                                    :: q_node = 0.0_dp
      ! E^n_λσ = ⟨ϕ_λ| e^{−nκ|z − z_s|} |ϕ_σ⟩, n = 1, 2, layout of fm_s_Gamma
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)      :: fm_ao_form
      ! E^n C, n = 0, 1, 2 (E^0 = S), per spin, layout of fm_mo_coeff_Gamma
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)   :: fm_ao_form_mo
   END TYPE q0_corr_type

CONTAINS

! **************************************************************************************************
!> \brief Releases all data owned by the Γ-point (q→0) correction of W
!> \param q0_corr data of the Γ-point correction
! **************************************************************************************************
   SUBROUTINE q0_corr_release(q0_corr)
      TYPE(q0_corr_type), INTENT(INOUT)                  :: q0_corr

      IF (q0_corr%V_zero_cached) THEN
         CALL cp_fm_release(q0_corr%fm_V_zero)
         q0_corr%V_zero_cached = .FALSE.
      END IF
      IF (ALLOCATED(q0_corr%charge)) DEALLOCATE (q0_corr%charge)
      CALL cp_fm_release(q0_corr%fm_F_density)
      CALL cp_fm_release(q0_corr%fm_G_extern)
      IF (ALLOCATED(q0_corr%T_RI)) DEALLOCATE (q0_corr%T_RI)
      IF (ALLOCATED(q0_corr%S_head)) DEALLOCATE (q0_corr%S_head)
      IF (ALLOCATED(q0_corr%K_head)) DEALLOCATE (q0_corr%K_head)
      IF (ALLOCATED(q0_corr%K_wing)) DEALLOCATE (q0_corr%K_wing)
      IF (ALLOCATED(q0_corr%K_head1)) DEALLOCATE (q0_corr%K_head1)
      IF (ALLOCATED(q0_corr%K_head2)) DEALLOCATE (q0_corr%K_head2)
      IF (ALLOCATED(q0_corr%K_wing1)) DEALLOCATE (q0_corr%K_wing1)
      IF (ALLOCATED(q0_corr%q_par)) DEALLOCATE (q0_corr%q_par)
      IF (ALLOCATED(q0_corr%frac_atom)) DEALLOCATE (q0_corr%frac_atom)
      IF (ALLOCATED(q0_corr%fm_ao_form)) CALL cp_fm_release(q0_corr%fm_ao_form)
      IF (ALLOCATED(q0_corr%fm_ao_form_mo)) CALL cp_fm_release(q0_corr%fm_ao_form_mo)
      q0_corr%tables_at_outputs = .FALSE.
      q0_corr%q_node = 0.0_dp
      q0_corr%ao_head = .FALSE.
      IF (ALLOCATED(q0_corr%atom_class)) DEALLOCATE (q0_corr%atom_class)
      IF (ALLOCATED(q0_corr%K_rem_head)) DEALLOCATE (q0_corr%K_rem_head)
      IF (ALLOCATED(q0_corr%K_rem_wing)) DEALLOCATE (q0_corr%K_rem_wing)
      IF (ALLOCATED(q0_corr%dir_hat)) DEALLOCATE (q0_corr%dir_hat)
      IF (ALLOCATED(q0_corr%dir_radius)) DEALLOCATE (q0_corr%dir_radius)
      IF (ALLOCATED(q0_corr%head_pot_freq)) DEALLOCATE (q0_corr%head_pot_freq)
      IF (ALLOCATED(q0_corr%A_wing)) DEALLOCATE (q0_corr%A_wing)
      IF (ALLOCATED(q0_corr%B_hd)) DEALLOCATE (q0_corr%B_hd)
      IF (ALLOCATED(q0_corr%tail_factor)) DEALLOCATE (q0_corr%tail_factor)
      CALL cp_fm_release(q0_corr%fm_K_tail)
      IF (ASSOCIATED(q0_corr%mat_commutator)) THEN
         CALL dbcsr_deallocate_matrix_set(q0_corr%mat_commutator)
      END IF
      CALL cp_fm_release(q0_corr%fm_Minv_corr)
      IF (ALLOCATED(q0_corr%eigenval_dipole)) DEALLOCATE (q0_corr%eigenval_dipole)
      IF (ALLOCATED(q0_corr%head_gamma)) DEALLOCATE (q0_corr%head_gamma)
      IF (ALLOCATED(q0_corr%profile)) DEALLOCATE (q0_corr%profile)
      IF (ALLOCATED(q0_corr%pi_hat)) DEALLOCATE (q0_corr%pi_hat)
      IF (ALLOCATED(q0_corr%C_eff)) DEALLOCATE (q0_corr%C_eff)
      IF (ALLOCATED(q0_corr%K_wire)) DEALLOCATE (q0_corr%K_wire)
      IF (ALLOCATED(q0_corr%freq)) DEALLOCATE (q0_corr%freq)
      IF (ALLOCATED(q0_corr%t2w)) DEALLOCATE (q0_corr%t2w)
      IF (ALLOCATED(q0_corr%w2t)) DEALLOCATE (q0_corr%w2t)
      q0_corr%n_w = 0
      q0_corr%static = .FALSE.
      q0_corr%ready = .FALSE.

   END SUBROUTINE q0_corr_release

END MODULE gw_gamma_q0_corr_types
