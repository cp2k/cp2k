!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Data of the Hartree-Fock exchange with k-points and the real-space resolution of the
!>        identity (RI-RS) for one geometry
! **************************************************************************************************
MODULE hfx_ri_rs_kp_types
   USE auto_ri_types,                   ONLY: auto_ri_type
   USE basis_set_types,                 ONLY: deallocate_gto_basis_set,&
                                              gto_basis_set_p_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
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
                                              ri_rs_kp_type
   USE ri_rs_types,                     ONLY: ri_rs_env,&
                                              ri_rs_release
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_kp_types'

   PUBLIC :: hfx_ri_rs_kp_type, hfx_ri_rs_kp_release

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

   ! RI-RS HFX of the current geometry: RI-RS grid, AUTO_RI basis, Coulomb interaction
   ! V_ll'(R) of the grid points and the AO Bloch sums ϕ_μ(k,r_l) on the full k mesh
   TYPE hfx_ri_rs_kp_type
      TYPE(ri_rs_env)                                    :: ri_rs = ri_rs_env()
      TYPE(auto_ri_type)                                 :: auto_ri = auto_ri_type()
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO => NULL(), &
                                                            basis_set_RI => NULL()
      ! Privately generated reference functions when a subsequent fit uses a different basis.
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: local_ri_pool(:)
      ! number of spins, of cells R of the matrices X_μν(R) of the SCF and of AOs ϕ_μ in the
      ! unit cell
      INTEGER                                            :: nspins = 0, &
                                                            nimages = 0, &
                                                            n_ao = 0
      ! EPS_FILTER and REGULARIZATION_RI of the input section DFT%XC%HF%RI_RS
      REAL(KIND=dp)                                      :: eps_filter = 0.0_dp, &
                                                            regularization_RI = 0.0_dp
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
      ! AUTO_RI%REBUILD_INTERVAL (0: never) and AUTO_RI%REBUILD_EPS_SCF_FACTOR
      INTEGER                                            :: auto_ri_rebuild_interval = 0
      REAL(KIND=dp)                                      :: auto_ri_rebuild_eps_scf_factor = 0.0_dp
      ! number of Kohn-Sham builds of the SCF with the present AUTO_RI basis
      INTEGER                                            :: n_ks_builds = 0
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
      CALL ri_rs_release(ri_rs_hfx%ri_rs)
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
      IF (ASSOCIATED(ri_rs_hfx%basis_set_AO)) DEALLOCATE (ri_rs_hfx%basis_set_AO)
      IF (ASSOCIATED(ri_rs_hfx%basis_set_RI)) DEALLOCATE (ri_rs_hfx%basis_set_RI)
      IF (ALLOCATED(ri_rs_hfx%local_ri_pool)) THEN
         DO i = 1, SIZE(ri_rs_hfx%local_ri_pool)
            IF (ASSOCIATED(ri_rs_hfx%local_ri_pool(i)%gto_basis_set)) THEN
               CALL deallocate_gto_basis_set(ri_rs_hfx%local_ri_pool(i)%gto_basis_set)
            END IF
         END DO
      END IF
      DEALLOCATE (ri_rs_hfx)

   END SUBROUTINE hfx_ri_rs_kp_release

END MODULE hfx_ri_rs_kp_types
