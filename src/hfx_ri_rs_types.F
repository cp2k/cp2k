!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief RI-RS Hartree-Fock exchange data for one geometry, with and without k-points
! **************************************************************************************************
MODULE hfx_ri_rs_types
   USE auto_ri_types,                   ONLY: auto_ri_release,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: deallocate_gto_basis_set,&
                                              gto_basis_set_p_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: kpoint_release,&
                                              kpoint_type
   USE ri_rs_kp_types,                  ONLY: X_ll_fft_release,&
                                              X_ll_fft_type,&
                                              ri_matrix_of_q_type,&
                                              ri_rs_kp_release,&
                                              ri_rs_kp_type,&
                                              steep_exchange_type
   USE ri_rs_types,                     ONLY: grid_panel_cache_release,&
                                              grid_panel_cache_type,&
                                              ri_rs_env,&
                                              ri_rs_release
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_types'

   PUBLIC :: hfx_ri_rs_base_type, hfx_ri_rs_gamma_type, hfx_ri_rs_kp_type
   PUBLIC :: hfx_ri_rs_gamma_release, hfx_ri_rs_kp_release

   ! memory per rank of one batch of k points in X_μν(k) = Σ_R e^{ik·R} X_μν(R)
   REAL(KIND=dp), PARAMETER, PUBLIC :: bloch_batch_bytes = 128.0_dp*1024.0_dp**2
   ! memory per rank of Y_ll'(k′) of one batch of band-structure k points k′
   REAL(KIND=dp), PARAMETER, PUBLIC :: band_batch_bytes = 1024.0_dp**3
   ! eigenvalues λ of P_μν(k) with |λ| below this fraction of max |λ| do not enter D_ll'(k)
   REAL(KIND=dp), PARAMETER, PUBLIC :: eps_density_matrix_eigenvalue = 1.0E-12_dp

   ! A batch owns its grid columns and their local part of the Coulomb interaction.
   TYPE hfx_ll_batch_type
      TYPE(X_ll_fft_type)                                :: plan
      REAL(KIND=dp), ALLOCATABLE                         :: V_R(:, :, :)
   END TYPE hfx_ll_batch_type

   ! Both implementations own their AO and RI basis lists. The RI-RS grid borrows them.
   TYPE hfx_ri_rs_base_type
      TYPE(ri_rs_env)                                    :: ri_rs = ri_rs_env()
      TYPE(auto_ri_type)                                 :: auto_ri = auto_ri_type()
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO => NULL(), &
                                                            basis_set_RI => NULL()
      REAL(KIND=dp)                                      :: regularization_RI = 0.0_dp
      ! AUTO_RI refits the basis every rebuild_interval KS builds until the SCF is close to convergence.
      INTEGER                                            :: n_ks_builds = 0, rebuild_interval = 0
      REAL(KIND=dp)                                      :: rebuild_eps_scf_factor = 0.0_dp
   END TYPE hfx_ri_rs_base_type

   ! Molecules and periodic cells without DFT%KPOINTS
   TYPE, EXTENDS(hfx_ri_rs_base_type) :: hfx_ri_rs_gamma_type
      ! Ṽ = M⁺ V M⁺ (exchange_interaction_in_ri_basis)
      TYPE(dbcsr_type)                                   :: matrix_V_aux = dbcsr_type()
      ! panels Z_p Ṽ Zᵀ kept between the exchange builds
      TYPE(grid_panel_cache_type)                        :: panel_cache = grid_panel_cache_type()
      ! m = (a + b) ξ − κ of the G = 0 term m S P S (zero for 1D cells and molecules)
      REAL(KIND=dp)                                      :: madelung_scale = 0.0_dp
   END TYPE hfx_ri_rs_gamma_type

   ! Full k mesh and Bloch sums of the AOs on the grid
   TYPE, EXTENDS(hfx_ri_rs_base_type) :: hfx_ri_rs_kp_type
      INTEGER                                            :: nspins = 0, nimages = 0, n_ao = 0
      ! full N1 x N2 x N3 k mesh of the SCF and the Γ-centred N1 x N2 x N3 mesh of the momentum
      ! transfers q = k - k'
      TYPE(kpoint_type), POINTER                         :: kpoints => NULL(), qpoints => NULL()
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp => NULL()
      TYPE(cp_fm_struct_type), POINTER                   :: ri_matrix_struct => NULL()
      TYPE(cp_fm_struct_type), POINTER                   :: ao_local => NULL()
      ! (r_l, r_l') and cells R of V_ll'(R) and D_ll'(R)
      TYPE(hfx_ll_batch_type), ALLOCATABLE              :: ll(:)
      ! number of k points owned by each rank, k on rank MODULO(k-1, ranks), indexed (rank) from 0
      INTEGER, ALLOCATABLE                               :: k_counts(:)
      ! RI Coulomb matrix M(q)⁺ V(q) M(q)⁺ of the owned q points, kept for the forces
      TYPE(ri_matrix_of_q_type), ALLOCATABLE             :: coulomb_q(:)
      ! ϕ_μ(k,r_l) of the owned k points, indexed (l, μ, local k)
      COMPLEX(KIND=dp), ALLOCATABLE                      :: ao_on_grid(:, :, :)
      ! S_μν(k) of the owned k points, indexed (μ, ν, local k)
      COMPLEX(KIND=dp), ALLOCATABLE                      :: overlap_k(:, :, :)
      ! Coefficient of the AO overlap term and its finite erf part, which scales as 1/Ω or 1/A.
      REAL(KIND=dp)                                      :: overlap_coefficient = 0.0_dp, erf_coefficient = 0.0_dp
      ! Charges Q_l of the grid points, fitted to the AO overlap matrix: Σ_l Q_l ϕ_μ(k,r_l)* ϕ_ν(k,r_l) ≈ S_μν(k)
      REAL(KIND=dp), ALLOCATABLE                         :: charges_fitted_to_overlap(:)
      ! HFX matrix K_μν(R) of the last Kohn-Sham build, indexed (spin, image): a band structure
      ! replaces its Fourier sum by K_μν(k′) at its k points k′
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: hfx_matrix_images => NULL()
      ! density matrix P_μν(R) of that build, indexed (spin, image)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_matrix_images => NULL()
      ! interaction v(r) = a/r + b erf(ω r)/r: COULOMB a = 1, b = 0; SHORTRANGE erfc(ω r)/r
      ! a = 1, b = -1; MIX_CL a = SCALE_COULOMB, b = SCALE_LONGRANGE
      REAL(KIND=dp)                                      :: scale_coulomb = 1.0_dp, &
                                                            scale_long_range = 0.0_dp, &
                                                            omega_long_range = 0.0_dp
      ! s = 1/2 for the density matrix of both spins, 1 for the density matrix of one spin
      REAL(KIND=dp)                                      :: spin_factor = 0.0_dp
      ! image blocks X(R) of this rank: (image, row atom, column atom, s) with row <= column, sorted
      ! by atom pair; the block enters X(k) at (row, column) with e^{s ik·R}, s = -1 for a pair
      ! stored transposed
      INTEGER, ALLOCATABLE                               :: image_blocks(:, :)
      ! weight of every image block in the Born-von Karman supercell, for images of the k mesh
      ! (density and HFX matrices); 0 for an image that does not enter
      REAL(KIND=dp), ALLOCATABLE                         :: supercell_weights(:)
      ! cell s·R of every image block in units of the cell vectors, indexed (1:3, block)
      REAL(KIND=dp), ALLOCATABLE                         :: block_cells(:, :)
      ! first and last AO ϕ_μ of every atom
      INTEGER, ALLOCATABLE                               :: i_ao_start_from_atom(:), &
                                                            i_ao_end_from_atom(:)
      ! All-electron basis sets: diffuse and steep parts ϕ_μ = v_μ + h_μ of the AOs (allocated only
      ! with exponents above HF%RI_RS%SEPARATE_CORE_VALENCE_BASIS). The RI-RS grid, ao_on_grid and
      ! the AUTO_RI basis then have the diffuse parts only, valence_aos(i) is the AO μ of the i-th
      ! diffuse part. basis_set_AO_mean: v_μ + ½ h_μ, for the products h_μ h_ν of two atoms
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: basis_set_AO_valence(:), &
                                                            basis_set_AO_steep(:), &
                                                            basis_set_AO_mean(:)
      INTEGER, ALLOCATABLE                               :: valence_aos(:), steep_aos(:)
      TYPE(steep_exchange_type)                          :: steep_exchange = steep_exchange_type()
      ! potential W_lc(q) of the compensation Gaussians c of the steep parts at the grid points l of
      ! this rank, the first of which is first_own_point, indexed (l, c, q)
      COMPLEX(KIND=dp), ALLOCATABLE                      :: potential_of_compensation(:, :, :)
      ! forces: fit coefficients of this potential in the RI basis at the owned q points,
      ! Σ_Q [M(q)⁺]_PQ (φ_Q|v|g_c)(q), indexed (P, c, owned q)
      COMPLEX(KIND=dp), ALLOCATABLE                      :: compensation_potential_fit(:, :, :)
      INTEGER                                            :: first_own_point = 0
   END TYPE hfx_ri_rs_kp_type

CONTAINS

! **************************************************************************************************
!> \brief Release the RI-RS grid before the basis lists it refers to
!> \param hfx exchange data of this geometry
! **************************************************************************************************
   SUBROUTINE release_basis_and_grid(hfx)
      CLASS(hfx_ri_rs_base_type), INTENT(INOUT)          :: hfx

      CALL ri_rs_release(hfx%ri_rs)
      CALL auto_ri_release(hfx%auto_ri)
      IF (ASSOCIATED(hfx%basis_set_AO)) DEALLOCATE (hfx%basis_set_AO)
      IF (ASSOCIATED(hfx%basis_set_RI)) DEALLOCATE (hfx%basis_set_RI)
   END SUBROUTINE release_basis_and_grid

! **************************************************************************************************
!> \brief Releases the RI-RS exchange data without k-points
!> \param ri_rs_hfx the data, deallocated and nullified
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_release(ri_rs_hfx)
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx

      IF (.NOT. ASSOCIATED(ri_rs_hfx)) RETURN
      CALL dbcsr_release(ri_rs_hfx%matrix_V_aux)
      CALL grid_panel_cache_release(ri_rs_hfx%panel_cache)
      CALL release_basis_and_grid(ri_rs_hfx)
      DEALLOCATE (ri_rs_hfx)

   END SUBROUTINE hfx_ri_rs_gamma_release

! **************************************************************************************************
!> \brief Releases the RI-RS HFX data of a geometry
!> \param ri_rs_hfx RI-RS HFX data, deallocated
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_kp_release(ri_rs_hfx)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx

      INTEGER                                            :: i

      IF (.NOT. ASSOCIATED(ri_rs_hfx)) RETURN
      IF (ALLOCATED(ri_rs_hfx%ll)) THEN
         DO i = SIZE(ri_rs_hfx%ll), 1, -1
            CALL X_ll_fft_release(ri_rs_hfx%ll(i)%plan)
         END DO
      END IF
      CALL ri_rs_kp_release(ri_rs_hfx%ri_rs_kp)
      CALL kpoint_release(ri_rs_hfx%kpoints)
      CALL kpoint_release(ri_rs_hfx%qpoints)
      CALL cp_fm_struct_release(ri_rs_hfx%ri_matrix_struct)
      CALL cp_fm_struct_release(ri_rs_hfx%ao_local)
      IF (ASSOCIATED(ri_rs_hfx%hfx_matrix_images)) THEN
         CALL dbcsr_deallocate_matrix_set(ri_rs_hfx%hfx_matrix_images)
      END IF
      IF (ASSOCIATED(ri_rs_hfx%density_matrix_images)) THEN
         CALL dbcsr_deallocate_matrix_set(ri_rs_hfx%density_matrix_images)
      END IF
      IF (ALLOCATED(ri_rs_hfx%basis_set_AO_valence)) THEN
         DO i = 1, SIZE(ri_rs_hfx%basis_set_AO_valence)
            CALL deallocate_gto_basis_set(ri_rs_hfx%basis_set_AO_valence(i)%gto_basis_set)
            CALL deallocate_gto_basis_set(ri_rs_hfx%basis_set_AO_steep(i)%gto_basis_set)
            CALL deallocate_gto_basis_set(ri_rs_hfx%basis_set_AO_mean(i)%gto_basis_set)
         END DO
      END IF
      IF (ASSOCIATED(ri_rs_hfx%steep_exchange%one_centre_expansions)) THEN
         DEALLOCATE (ri_rs_hfx%steep_exchange%one_centre_expansions, &
                     ri_rs_hfx%steep_exchange%compensation_coulomb)
      END IF
      CALL release_basis_and_grid(ri_rs_hfx)
      DEALLOCATE (ri_rs_hfx)

   END SUBROUTINE hfx_ri_rs_kp_release

END MODULE hfx_ri_rs_types
