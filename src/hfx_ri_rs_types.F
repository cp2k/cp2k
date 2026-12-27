!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief RI-RS Hartree-Fock exchange data for one geometry, with and without k-points
! **************************************************************************************************
MODULE hfx_ri_rs_types
   USE auto_ri_types,                   ONLY: auto_ri_release,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: kpoint_release,&
                                              kpoint_type
   USE ri_rs_kp_types,                  ONLY: X_ll_fft_release,&
                                              X_ll_fft_type,&
                                              ri_matrix_of_q_type,&
                                              ri_rs_kp_release,&
                                              ri_rs_kp_type
   USE ri_rs_types,                     ONLY: interaction_on_grid_release,&
                                              interaction_on_grid_type,&
                                              ri_rs_env,&
                                              ri_rs_release,&
                                              steep_products_release,&
                                              steep_products_type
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
      ! all-electron basis sets: diffuse and steep parts of ϕ_µ and the products with a steep part.
      ! basis_set_AO belongs to ϕ_µ, ri_rs to the diffuse parts
      TYPE(steep_products_type)                          :: steep = steep_products_type()
      ! M⁺ and V M⁺ (exchange_interaction_in_ri_basis)
      TYPE(dbcsr_type)                                   :: matrix_M_inverse = dbcsr_type(), &
                                                            matrix_VM = dbcsr_type()
      ! W = Z M⁺ V M⁺ Zᵀ of all grid points, kept for the exchange matrices of one geometry
      TYPE(interaction_on_grid_type)                     :: interaction_on_grid = interaction_on_grid_type()
      ! m = (a + b) ξ − κ of the G = 0 term m S P S (zero for 1D cells and molecules)
      REAL(KIND=dp)                                      :: madelung_scale = 0.0_dp
      ! V_PQ and the eigenvectors X_Pi and eigenvalues λ_i of M_PQ, kept if the run computes forces
      ! (a molecule with AUTO_RI has X_Pi and λ_i in auto_ri)
      TYPE(cp_fm_type)                                   :: interaction = cp_fm_type(), &
                                                            metric_eigenvectors = cp_fm_type()
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: metric_eigenvalues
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
      ! HFX energy of the 1/q² singularity per unit of (s/N_k) Σ_σ,nk f_nk²
      REAL(KIND=dp)                                      :: singular_energy_per_occupation = &
                                                            0.0_dp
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
      CALL dbcsr_release(ri_rs_hfx%matrix_M_inverse)
      CALL dbcsr_release(ri_rs_hfx%matrix_VM)
      CALL cp_fm_release(ri_rs_hfx%interaction)
      CALL cp_fm_release(ri_rs_hfx%metric_eigenvectors)
      CALL interaction_on_grid_release(ri_rs_hfx%interaction_on_grid)
      CALL release_basis_and_grid(ri_rs_hfx)
      CALL steep_products_release(ri_rs_hfx%steep)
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
      CALL release_basis_and_grid(ri_rs_hfx)
      DEALLOCATE (ri_rs_hfx)

   END SUBROUTINE hfx_ri_rs_kp_release

END MODULE hfx_ri_rs_types
