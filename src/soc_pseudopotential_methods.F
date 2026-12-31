!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE soc_pseudopotential_methods
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE core_ppnl,                       ONLY: build_core_ppnl
   USE cp_cfm_types,                    ONLY: cp_cfm_get_info,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_desymmetrize,&
                                              dbcsr_p_type,&
                                              dbcsr_scale,&
                                              dbcsr_type_antisymmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_create_set_from_nbl
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE grpp_methods,                    ONLY: build_core_grpp,&
                                              has_grpp
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE smearing_utils,                  ONLY: fermi_dirac_occupation
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'soc_pseudopotential_methods'

   PUBLIC :: V_SOC_xyz_from_pseudopotential, &
             apply_soc_energy_window

CONTAINS

! **************************************************************************************************
!> \brief V^SOC_µν^(α),R = ħ/2 < ϕ_µ cell O | sum_ℓ ΔV_ℓ^SO(r,r') L^(α) | ϕ_ν cell R>, α = x,y,z
!>        see Hartwigsen, Goedecker, Hutter, Eq.(18), (19) (doi.org/10.1103/PhysRevB.58.3641)
!>        The real coefficients of the imaginary operator satisfy L(R) = -L(-R)^T.
!>        Store triangular blocks for k points and the full antisymmetric matrix at Gamma.
!> \param qs_env ...
!> \param mat_V_SOC_xyz ...
!> \par History
!>    * 09.2023 created
!> \author Jan Wilhelm
! **************************************************************************************************
   SUBROUTINE V_SOC_xyz_from_pseudopotential(qs_env, mat_V_SOC_xyz)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_V_SOC_xyz

      CHARACTER(LEN=*), PARAMETER :: routineN = 'V_SOC_xyz_from_pseudopotential'

      INTEGER                                            :: handle, img, nimages, xyz
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: do_grpp, do_kp
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_l, mat_pot_dummy, matrix_dummy, &
                                                            matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb, sac_ppl, sap_ppnl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)

      NULLIFY (qs_kind_set, dft_control, sab_orb, sap_ppnl, particle_set, atomic_kind_set, &
               cell_to_index)
      CALL get_qs_env(qs_env=qs_env, qs_kind_set=qs_kind_set, dft_control=dft_control, &
                      matrix_s_kp=matrix_s, kpoints=kpoints, atomic_kind_set=atomic_kind_set, &
                      particle_set=particle_set, sab_orb=sab_orb, sap_ppnl=sap_ppnl, sac_ppl=sac_ppl, do_kpoints=do_kp)

      do_grpp = has_grpp(qs_kind_set)
      IF (.NOT. ASSOCIATED(sap_ppnl) .AND. .NOT. do_grpp) THEN
         CPABORT("SOC requires SOC-enabled GTH, NC UPF or GRPP data")
      END IF
      nimages = dft_control%nimages
      CALL get_kpoint_info(kpoint=kpoints, cell_to_index=cell_to_index)

      NULLIFY (mat_l, mat_pot_dummy, matrix_dummy, force, virial)
      CALL cp_dbcsr_create_set_from_nbl(mat_l, 3, nimages, matrix_s(1, 1)%matrix, sab_orb, dbcsr_type_antisymmetric)
      IF (ASSOCIATED(sap_ppnl)) THEN
         CALL cp_dbcsr_create_set_from_nbl(mat_pot_dummy, 1, nimages, matrix_s(1, 1)%matrix, sab_orb)
         CALL build_core_ppnl(mat_pot_dummy, matrix_dummy, force, virial, .FALSE., .FALSE., 0, &
                              qs_kind_set, atomic_kind_set, particle_set, sab_orb, sap_ppnl, &
                              dft_control%qs_control%eps_ppnl, nimages=nimages, cell_to_index=cell_to_index, &
                              basis_type="ORB", matrix_l=mat_l)
         CALL dbcsr_deallocate_matrix_set(mat_pot_dummy)
      END IF
      IF (do_grpp) THEN
         CALL build_core_grpp(mat_l, matrix_dummy, force, virial, .FALSE., .FALSE., qs_kind_set, &
                              atomic_kind_set, sab_orb, sac_ppl, nimages, cell_to_index, "ORB", .TRUE.)
      END IF

      ! Apply the spin prefactor once to the sum of the projector contributions.
      DO img = 1, nimages
         DO xyz = 1, 3
            CALL dbcsr_scale(mat_l(xyz, img)%matrix, 0.5_dp)
         END DO
      END DO

      IF (do_kp) THEN
         ! Even for one image, rskp_transform needs the original neighbour-list owners.
         mat_V_SOC_xyz => mat_l
      ELSE
         NULLIFY (mat_V_SOC_xyz)
         CALL dbcsr_allocate_matrix_set(mat_V_SOC_xyz, 3, nimages)
         DO img = 1, nimages
            DO xyz = 1, 3
               ALLOCATE (mat_V_SOC_xyz(xyz, img)%matrix)
               CALL dbcsr_desymmetrize(mat_l(xyz, img)%matrix, mat_V_SOC_xyz(xyz, img)%matrix)
            END DO
         END DO
         CALL dbcsr_deallocate_matrix_set(mat_l)
      END IF

      CALL timestop(handle)

   END SUBROUTINE V_SOC_xyz_from_pseudopotential

! **************************************************************************************************
!> \brief Smoothly switches off the SOC of states outside of the energy window
!>
!>        <i|V_SOC|j> sqrt(w_i w_j)
!>
!>        occupied states:  w_i = 1/(exp((e_vbm - ε_i - e_window_occ)/temp_smear) + 1)
!>        empty states:     w_i = 1/(exp((ε_i - e_cbm - e_window_virt)/temp_smear) + 1)
!>
!> \param cfm_soc_spinor SOC matrix in the basis of the molecular orbitals
!> \param eigenval eigenvalues ε_i of the molecular orbitals
!> \param e_vbm valence band maximum
!> \param e_cbm conduction band minimum
!> \param e_window_occ window below e_vbm; no window for occupied states if not positive
!> \param e_window_virt window above e_cbm; no window for empty states if not positive
!> \param temp_smear width of the smooth cut
! **************************************************************************************************
   SUBROUTINE apply_soc_energy_window(cfm_soc_spinor, eigenval, e_vbm, e_cbm, &
                                      e_window_occ, e_window_virt, temp_smear)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: cfm_soc_spinor
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      REAL(KIND=dp), INTENT(IN)                          :: e_vbm, e_cbm, e_window_occ, &
                                                            e_window_virt, temp_smear

      CHARACTER(LEN=*), PARAMETER :: routineN = 'apply_soc_energy_window'

      INTEGER                                            :: handle, i_mo, iiB, jjB, ncol_local, &
                                                            nrow_global, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: e_from_band_edge, e_window, entropy_term
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: weight

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(matrix=cfm_soc_spinor, nrow_global=nrow_global, &
                           nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)
      CPASSERT(nrow_global == SIZE(eigenval))

      ALLOCATE (weight(nrow_global), SOURCE=1.0_dp)
      DO i_mo = 1, nrow_global
         IF (eigenval(i_mo) <= 0.5_dp*(e_vbm + e_cbm)) THEN
            e_window = e_window_occ
            e_from_band_edge = e_vbm - eigenval(i_mo)
         ELSE
            e_window = e_window_virt
            e_from_band_edge = eigenval(i_mo) - e_cbm
         END IF
         IF (e_window > 0.0_dp) THEN
            CALL fermi_dirac_occupation(e_from_band_edge - e_window, temp_smear, weight(i_mo), entropy_term)
         END IF
      END DO

      DO jjB = 1, ncol_local
         DO iiB = 1, nrow_local
            cfm_soc_spinor%local_data(iiB, jjB) = cfm_soc_spinor%local_data(iiB, jjB)* &
                                                  SQRT(weight(row_indices(iiB))*weight(col_indices(jjB)))
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE apply_soc_energy_window

END MODULE soc_pseudopotential_methods
