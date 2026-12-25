!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \par History
!>      09.2005 created [fawzi]
!> \author fawzi
! **************************************************************************************************
MODULE pw_poisson_methods

   USE cp_log_handling,                 ONLY: cp_to_string
   USE dielectric_methods,              ONLY: dielectric_compute
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi
   USE mt_util,                         ONLY: MT0D,&
                                              MT1D,&
                                              MT2D,&
                                              slab_kernel_strain
   USE ps_implicit_methods,             ONLY: implicit_poisson_solver_mixed,&
                                              implicit_poisson_solver_mixed_periodic,&
                                              implicit_poisson_solver_neumann,&
                                              implicit_poisson_solver_periodic,&
                                              ps_implicit_create
   USE ps_implicit_types,               ONLY: MIXED_BC,&
                                              MIXED_PERIODIC_BC,&
                                              NEUMANN_BC,&
                                              PERIODIC_BC
   USE ps_wavelet_methods,              ONLY: cp2k_distribution_to_z_slices,&
                                              ps_wavelet_create,&
                                              ps_wavelet_solve,&
                                              z_slices_to_cp2k_distribution
   USE ps_wavelet_types,                ONLY: WAVELET0D,&
                                              WAVELET1D,&
                                              WAVELET2D,&
                                              WAVELET3D,&
                                              ps_wavelet_type
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE pw_grids,                        ONLY: pw_grid_compare,&
                                              pw_grid_release,&
                                              pw_grid_retain
   USE pw_methods,                      ONLY: pw_copy,&
                                              pw_derive,&
                                              pw_integral_ab,&
                                              pw_multiply_with,&
                                              pw_transfer
   USE pw_poisson_types,                ONLY: &
        ANALYTIC0D, ANALYTIC1D, ANALYTIC2D, MULTIPOLE0D, PERIODIC3D, PS_IMPLICIT, do_ewald_spme, &
        greens_fn_type, pw_green_create, pw_green_release, pw_poisson_analytic, &
        pw_poisson_implicit, pw_poisson_mt, pw_poisson_multipole, pw_poisson_none, &
        pw_poisson_parameter_type, pw_poisson_periodic, pw_poisson_type, pw_poisson_wavelet
   USE pw_pool_types,                   ONLY: pw_pool_p_type,&
                                              pw_pool_type,&
                                              pw_pools_copy,&
                                              pw_pools_dealloc
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .TRUE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'pw_poisson_methods'

   PUBLIC :: pw_poisson_rebuild, &
             pw_poisson_solve, pw_poisson_set, pw_func_u_convolution, ewald_gaussian_stress

   INTEGER, PARAMETER                       :: use_rs_grid = 0, &
                                               use_gs_grid = 1

   INTERFACE pw_poisson_rebuild
      MODULE PROCEDURE pw_poisson_rebuild_nodens
      MODULE PROCEDURE pw_poisson_rebuild_c1d_gs, pw_poisson_rebuild_r3d_rs
   END INTERFACE

   INTERFACE pw_poisson_solve
      #:for kindd in ['r3d_rs', 'c1d_gs']
         MODULE PROCEDURE pw_poisson_solve_nov_nodv_${kindd}$
         #:for kindv in ['r3d_rs', 'c1d_gs']
            MODULE PROCEDURE pw_poisson_solve_v_nodv_${kindd}$_${kindv}$
         #:endfor
         #:for kindg in ['r3d_rs', 'c1d_gs']
            MODULE PROCEDURE pw_poisson_solve_nov_dv_${kindd}$_${kindg}$
            #:for kindv in ['r3d_rs', 'c1d_gs']
               MODULE PROCEDURE pw_poisson_solve_v_dv_${kindd}$_${kindv}$_${kindg}$
            #:endfor
         #:endfor
      #:endfor
   END INTERFACE

   INTERFACE slab_hartree_stress
      MODULE PROCEDURE slab_hartree_stress_r3d_rs, slab_hartree_stress_c1d_gs
   END INTERFACE

CONTAINS

! **************************************************************************************************
!> \brief removes all the object created from the parameters pw_pools and cell
!>      and used to solve the poisson equation like the green function and
!>      all the things allocated in pw_poisson_rebuild
!> \param poisson_env ...
!> \par History
!>      none
! **************************************************************************************************
   SUBROUTINE pw_poisson_cleanup(poisson_env)
      TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env

      TYPE(pw_pool_type), POINTER                        :: pw_pool

      NULLIFY (pw_pool)
      IF (ASSOCIATED(poisson_env%pw_pools)) THEN
         pw_pool => poisson_env%pw_pools(poisson_env%pw_level)%pool
      END IF
      IF (ASSOCIATED(poisson_env%green_fft)) THEN
         CALL pw_green_release(poisson_env%green_fft, pw_pool=pw_pool)
         DEALLOCATE (poisson_env%green_fft)
      END IF
      poisson_env%rebuild = .TRUE.

   END SUBROUTINE pw_poisson_cleanup

! **************************************************************************************************
!> \brief checks if pw_poisson_rebuild has to be called and calls it if needed
!> \param poisson_env the object to be checked
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE pw_poisson_check(poisson_env)
      TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env

      LOGICAL                                            :: rebuild
      TYPE(greens_fn_type), POINTER                      :: green
      TYPE(ps_wavelet_type), POINTER                     :: wavelet

      CPASSERT(ASSOCIATED(poisson_env%pw_pools))
      CPASSERT(poisson_env%pw_level >= LBOUND(poisson_env%pw_pools, 1))
      CPASSERT(poisson_env%pw_level <= UBOUND(poisson_env%pw_pools, 1))
      green => poisson_env%green_fft
      wavelet => poisson_env%wavelet
      rebuild = poisson_env%rebuild
      rebuild = rebuild .OR. (poisson_env%method /= poisson_env%parameters%solver) &
                .OR. .NOT. ASSOCIATED(green)
      poisson_env%method = poisson_env%parameters%solver

      IF (poisson_env%method == pw_poisson_wavelet) THEN
         poisson_env%used_grid = use_rs_grid
      ELSE
         poisson_env%used_grid = use_gs_grid
      END IF
      IF (.NOT. rebuild) THEN
         IF (poisson_env%parameters%ewald_type == do_ewald_spme) THEN
            rebuild = (poisson_env%parameters%ewald_alpha /= green%p3m_alpha) .OR. rebuild
            rebuild = (poisson_env%parameters%ewald_o_spline /= green%p3m_order) .OR. rebuild
         END IF
         SELECT CASE (poisson_env%method)
         CASE (pw_poisson_analytic)
            SELECT CASE (green%method)
            CASE (ANALYTIC0D, ANALYTIC1D, ANALYTIC2D, PERIODIC3D)
            CASE default
               rebuild = .TRUE.
            END SELECT
         CASE (pw_poisson_mt)
            SELECT CASE (green%method)
            CASE (MT0D, MT1D, MT2D)
            CASE default
               rebuild = .TRUE.
            END SELECT
            rebuild = (poisson_env%parameters%mt_alpha /= green%mt_alpha) .OR. rebuild
         CASE (pw_poisson_wavelet)
            rebuild = (poisson_env%parameters%wavelet_scf_type /= wavelet%itype_scf) .OR. rebuild
         CASE default
            CPABORT("Unknown Poisson solver")
         END SELECT
      END IF
      IF (rebuild) THEN
         poisson_env%rebuild = .TRUE.
         CALL pw_poisson_cleanup(poisson_env)
      END IF
   END SUBROUTINE pw_poisson_check

! **************************************************************************************************
!> \brief rebuilds all the internal values needed to use the poisson solver
!> \param poisson_env the environment to rebuild
!> \param density ...
!> \author fawzi
!> \note
!>      rebuilds if poisson_env%rebuild is true
! **************************************************************************************************
   SUBROUTINE pw_poisson_rebuild_nodens(poisson_env)
      TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'pw_poisson_rebuild_nodens'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(poisson_env%pw_pools))

      IF (poisson_env%rebuild) THEN
         CALL pw_poisson_cleanup(poisson_env)
         SELECT CASE (poisson_env%parameters%solver)
         CASE (pw_poisson_periodic, pw_poisson_analytic, pw_poisson_mt, pw_poisson_multipole)
            ALLOCATE (poisson_env%green_fft)
            CALL pw_green_create(poisson_env%green_fft, cell_hmat=poisson_env%cell_hmat, &
                                 pw_pool=poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                 poisson_params=poisson_env%parameters, &
                                 mt_super_ref_pw_grid=poisson_env%mt_super_ref_pw_grid, &
                                 dct_pw_grid=poisson_env%dct_pw_grid)
         CASE (pw_poisson_wavelet)
            CPABORT("Wavelet solver requires a density!")
         CASE (pw_poisson_implicit)
            ALLOCATE (poisson_env%green_fft)
            CALL pw_green_create(poisson_env%green_fft, cell_hmat=poisson_env%cell_hmat, &
                                 pw_pool=poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                 poisson_params=poisson_env%parameters, &
                                 mt_super_ref_pw_grid=poisson_env%mt_super_ref_pw_grid, &
                                 dct_pw_grid=poisson_env%dct_pw_grid)
            CALL ps_implicit_create(poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                    poisson_env%parameters, &
                                    poisson_env%dct_pw_grid, &
                                    poisson_env%green_fft, poisson_env%implicit_env)
         CASE (pw_poisson_none)
         CASE default
            CPABORT("Unknown Poisson solver")
         END SELECT
         poisson_env%rebuild = .FALSE.
      END IF

      CALL timestop(handle)

   END SUBROUTINE pw_poisson_rebuild_nodens

   #:for kindd in ["r3d_rs", "c1d_gs"]
! **************************************************************************************************
!> \brief rebuilds all the internal values needed to use the poisson solver
!> \param poisson_env the environment to rebuild
!> \param density ...
!> \author fawzi
!> \note
!>      rebuilds if poisson_env%rebuild is true
! **************************************************************************************************
      SUBROUTINE pw_poisson_rebuild_${kindd}$ (poisson_env, density)
         TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env
         TYPE(pw_${kindd}$_type), INTENT(IN)                :: density

         CHARACTER(LEN=*), PARAMETER :: routineN = 'pw_poisson_rebuild'

         INTEGER                                            :: handle

         CALL timeset(routineN, handle)

         CPASSERT(ASSOCIATED(poisson_env%pw_pools))

         IF (poisson_env%rebuild) THEN
            CALL pw_poisson_cleanup(poisson_env)
            SELECT CASE (poisson_env%parameters%solver)
            CASE (pw_poisson_periodic, pw_poisson_analytic, pw_poisson_mt, pw_poisson_multipole)
               ALLOCATE (poisson_env%green_fft)
               CALL pw_green_create(poisson_env%green_fft, cell_hmat=poisson_env%cell_hmat, &
                                    pw_pool=poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                    poisson_params=poisson_env%parameters, &
                                    mt_super_ref_pw_grid=poisson_env%mt_super_ref_pw_grid, &
                                    dct_pw_grid=poisson_env%dct_pw_grid)
            CASE (pw_poisson_wavelet)
               CPASSERT(ASSOCIATED(density%pw_grid))
               CALL ps_wavelet_create(poisson_env%parameters, poisson_env%wavelet, &
                                      density%pw_grid)
            CASE (pw_poisson_implicit)
               ALLOCATE (poisson_env%green_fft)
               CALL pw_green_create(poisson_env%green_fft, cell_hmat=poisson_env%cell_hmat, &
                                    pw_pool=poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                    poisson_params=poisson_env%parameters, &
                                    mt_super_ref_pw_grid=poisson_env%mt_super_ref_pw_grid, &
                                    dct_pw_grid=poisson_env%dct_pw_grid)
               CALL ps_implicit_create(poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                       poisson_env%parameters, &
                                       poisson_env%dct_pw_grid, &
                                       poisson_env%green_fft, poisson_env%implicit_env)
            CASE (pw_poisson_none)
            CASE default
               CPABORT("Unknown Poisson solver")
            END SELECT
            poisson_env%rebuild = .FALSE.
         END IF

         CALL timestop(handle)

      END SUBROUTINE pw_poisson_rebuild_${kindd}$
   #:endfor

   #:for kindd in ['r3d_rs', 'c1d_gs']
! **************************************************************************************************
!> \brief Solve Poisson equation in a plane wave basis set
!>      Obtains electrostatic potential and its derivatives with respect to r
!>      from the density
!> \param poisson_env ...
!> \param density ...
!> \param ehartree ...
!> \param h_stress ...
!> \param rho_core ...
!> \param greenfn ...
!> \param aux_density Hartree energy and stress tensor between 2 different densities
!> \par History
!>      JGH (13-Mar-2001) : completely revised
!> \author apsi
! **************************************************************************************************
      SUBROUTINE pw_poisson_solve_nov_nodv_${kindd}$ (poisson_env, density, ehartree, &
                                                      h_stress, rho_core, greenfn, aux_density)

         TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env
         TYPE(pw_${kindd}$_type), INTENT(IN)                :: density
         REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: ehartree
         REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT), &
            OPTIONAL                                        :: h_stress
         TYPE(pw_c1d_gs_type), INTENT(IN), OPTIONAL         :: rho_core, greenfn
         TYPE(pw_${kindd}$_type), INTENT(IN), OPTIONAL      :: aux_density

         CHARACTER(LEN=*), PARAMETER                        :: routineN = 'pw_poisson_solve'

         INTEGER                                            :: handle
         LOGICAL                                            :: has_dielectric
         TYPE(pw_grid_type), POINTER                        :: pw_grid
         TYPE(pw_pool_type), POINTER                        :: pw_pool
         TYPE(pw_r3d_rs_type)                               :: rhor, vhartree_rs
         TYPE(pw_c1d_gs_type)                               :: influence_fn, rhog, rhog_aux, tmpg

         CALL timeset(routineN, handle)

         CALL pw_poisson_rebuild(poisson_env, density)

         has_dielectric = poisson_env%parameters%has_dielectric

         ! point pw
         pw_pool => poisson_env%pw_pools(poisson_env%pw_level)%pool
         pw_grid => pw_pool%pw_grid
         ! density in G space
         CALL pw_pool%create_pw(rhog)
         IF (PRESENT(aux_density)) THEN
            CALL pw_pool%create_pw(rhog_aux)
         END IF

         SELECT CASE (poisson_env%used_grid)
         CASE (use_gs_grid)

            SELECT CASE (poisson_env%green_fft%method)
            CASE (PERIODIC3D, ANALYTIC2D, ANALYTIC1D, ANALYTIC0D, MT2D, MT1D, MT0D, MULTIPOLE0D)

               #:if kindd == "c1d_gs"
                  CALL pw_copy(density, rhog)
               #:else
                  CALL pw_transfer(density, rhog)
               #:endif
               IF (PRESENT(aux_density)) THEN
                  #:if kindd == "c1d_gs"
                     CALL pw_copy(aux_density, rhog_aux)
                  #:else
                     CALL pw_transfer(aux_density, rhog_aux)
                  #:endif
               END IF
               IF (PRESENT(ehartree)) THEN
                  CALL pw_pool%create_pw(tmpg)
                  CALL pw_copy(rhog, tmpg)
               END IF
               IF (PRESENT(greenfn)) THEN
                  influence_fn = greenfn
               ELSE
                  influence_fn = poisson_env%green_fft%influence_fn
               END IF
               CALL pw_multiply_with(rhog, influence_fn)
               IF (PRESENT(aux_density)) THEN
                  CALL pw_multiply_with(rhog_aux, influence_fn)
               END IF
               IF (PRESENT(ehartree)) THEN
                  IF (PRESENT(aux_density)) THEN
                     ehartree = 0.5_dp*pw_integral_ab(rhog_aux, tmpg)
                  ELSE
                     ehartree = 0.5_dp*pw_integral_ab(rhog, tmpg)
                  END IF
                  CALL pw_pool%give_back_pw(tmpg)
               END IF

            CASE (PS_IMPLICIT)

               IF (PRESENT(h_stress)) THEN
                  CPABORT("No stress tensor is implemented for the implicit Poisson solver.")
               END IF

               IF (has_dielectric .AND. PRESENT(rho_core)) THEN
                  SELECT CASE (poisson_env%parameters%ps_implicit_params%boundary_condition)
                  CASE (PERIODIC_BC, MIXED_PERIODIC_BC)
                     CALL dielectric_compute(poisson_env%implicit_env%dielectric, &
                                             poisson_env%diel_rs_grid, &
                                             poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                             density, rho_core=rho_core)
                  CASE (NEUMANN_BC, MIXED_BC)
                     CALL dielectric_compute(poisson_env%implicit_env%dielectric, &
                                             poisson_env%diel_rs_grid, &
                                             poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                             poisson_env%dct_pw_grid, &
                                             poisson_env%parameters%ps_implicit_params%neumann_directions, &
                                             poisson_env%implicit_env%dct_env%recv_msgs_bnds, &
                                             poisson_env%implicit_env%dct_env%dests_expand, &
                                             poisson_env%implicit_env%dct_env%srcs_expand, &
                                             poisson_env%implicit_env%dct_env%flipg_stat, &
                                             poisson_env%implicit_env%dct_env%bounds_shftd, &
                                             density, rho_core=rho_core)
                  END SELECT
               END IF

               CALL pw_pool%create_pw(rhor)
               CALL pw_pool%create_pw(vhartree_rs)
               #:if kindd == "r3d_rs"
                  CALL pw_copy(density, rhor)
               #:else
                  #:if kindd == "r3d_rs"
                     CALL pw_copy(density, rhor)
                  #:else
                     CALL pw_transfer(density, rhor)
                  #:endif
               #:endif

               SELECT CASE (poisson_env%parameters%ps_implicit_params%boundary_condition)
               CASE (PERIODIC_BC)
                  CALL implicit_poisson_solver_periodic(poisson_env, rhor, vhartree_rs, &
                                                        ehartree=ehartree)
               CASE (NEUMANN_BC)
                  CALL implicit_poisson_solver_neumann(poisson_env, rhor, vhartree_rs, &
                                                       ehartree=ehartree)
               CASE (MIXED_PERIODIC_BC)
                  CALL implicit_poisson_solver_mixed_periodic(poisson_env, rhor, vhartree_rs, &
                                                              electric_enthalpy=ehartree)
               CASE (MIXED_BC)
                  CALL implicit_poisson_solver_mixed(poisson_env, rhor, vhartree_rs, &
                                                     electric_enthalpy=ehartree)
               END SELECT

               IF (PRESENT(aux_density)) THEN
                  #:if kindd == "r3d_rs"
                     CALL pw_copy(aux_density, rhor)
                  #:else
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(aux_density, rhor)
                     #:else
                        CALL pw_transfer(aux_density, rhor)
                     #:endif
                  #:endif
                  ehartree = 0.5_dp*pw_integral_ab(rhor, vhartree_rs)
               END IF

               CALL pw_pool%give_back_pw(rhor)
               CALL pw_pool%give_back_pw(vhartree_rs)

            CASE DEFAULT
               CALL cp_abort(__LOCATION__, &
                             "unknown poisson method "// &
                             cp_to_string(poisson_env%green_fft%method))
            END SELECT

         CASE (use_rs_grid)

            CALL pw_pool%create_pw(rhor)
            #:if kindd == "r3d_rs"
               CALL pw_copy(density, rhor)
            #:else
               CALL pw_transfer(density, rhor)
            #:endif
            CALL cp2k_distribution_to_z_slices(rhor, poisson_env%wavelet, rhor%pw_grid)
            CALL ps_wavelet_solve(poisson_env%wavelet, rhor%pw_grid)
            CALL z_slices_to_cp2k_distribution(rhor, poisson_env%wavelet, rhor%pw_grid)
            IF (PRESENT(ehartree)) THEN
               IF (PRESENT(aux_density)) THEN
                  #:if kindd=="r3d_rs"
                     ehartree = 0.5_dp*pw_integral_ab(aux_density, rhor)
                  #:else
                     IF (.NOT. PRESENT(h_stress)) CALL pw_pool%create_pw(rhog)
                     CALL pw_transfer(rhor, rhog)
                     ehartree = 0.5_dp*pw_integral_ab(aux_density, rhog)
                     IF (.NOT. PRESENT(h_stress)) CALL pw_pool%give_back_pw(rhog)
                  #:endif
               ELSE
                  #:if kindd=="r3d_rs"
                     ehartree = 0.5_dp*pw_integral_ab(density, rhor)
                  #:else
                     IF (.NOT. PRESENT(h_stress)) CALL pw_pool%create_pw(rhog)
                     CALL pw_transfer(rhor, rhog)
                     ehartree = 0.5_dp*pw_integral_ab(density, rhog)
                     IF (.NOT. PRESENT(h_stress)) CALL pw_pool%give_back_pw(rhog)
                  #:endif
               END IF
            END IF
            IF (PRESENT(h_stress)) THEN
               CALL pw_transfer(rhor, rhog)
               IF (PRESENT(aux_density)) THEN
                  #:if kindd == "r3d_rs"
                     CALL pw_copy(aux_density, rhor)
                  #:else
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(aux_density, rhor)
                     #:else
                        CALL pw_transfer(aux_density, rhor)
                     #:endif
                  #:endif
                  CALL cp2k_distribution_to_z_slices(rhor, poisson_env%wavelet, rhor%pw_grid)
                  CALL ps_wavelet_solve(poisson_env%wavelet, rhor%pw_grid)
                  CALL z_slices_to_cp2k_distribution(rhor, poisson_env%wavelet, rhor%pw_grid)
                  CALL pw_transfer(rhor, rhog_aux)
               END IF
            END IF
            CALL pw_pool%give_back_pw(rhor)

         END SELECT

         IF (PRESENT(aux_density)) THEN
            CALL calc_stress_and_gradient_${kindd}$ (poisson_env, rhog, ehartree, rhog_aux, h_stress)
         ELSE
            CALL calc_stress_and_gradient_${kindd}$ (poisson_env, rhog, ehartree, h_stress=h_stress)
         END IF
         CALL slab_hartree_stress(poisson_env, density, ehartree, h_stress, aux_density, greenfn)

         CALL pw_pool%give_back_pw(rhog)
         IF (PRESENT(aux_density)) THEN
            CALL pw_pool%give_back_pw(rhog_aux)
         END IF

         CALL timestop(handle)

      END SUBROUTINE pw_poisson_solve_nov_nodv_${kindd}$
   #:endfor

   #:for kindd in ['r3d_rs', 'c1d_gs']
      #:for kindv in ['r3d_rs', 'c1d_gs']
! **************************************************************************************************
!> \brief Solve Poisson equation in a plane wave basis set
!>      Obtains electrostatic potential and its derivatives with respect to r
!>      from the density
!> \param poisson_env ...
!> \param density ...
!> \param ehartree ...
!> \param vhartree ...
!> \param h_stress ...
!> \param rho_core ...
!> \param greenfn ...
!> \param aux_density Hartree energy and stress tensor between 2 different densities
!> \par History
!>      JGH (13-Mar-2001) : completely revised
!> \author apsi
! **************************************************************************************************
         SUBROUTINE pw_poisson_solve_v_nodv_${kindd}$_${kindv}$ (poisson_env, density, ehartree, vhartree, &
                                                                 h_stress, rho_core, greenfn, aux_density)

            TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env
            TYPE(pw_${kindd}$_type), INTENT(IN)                :: density
            REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: ehartree
            TYPE(pw_${kindv}$_type), INTENT(INOUT)             :: vhartree
            REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT), &
               OPTIONAL                                        :: h_stress
            TYPE(pw_c1d_gs_type), INTENT(IN), OPTIONAL         :: rho_core, greenfn
            TYPE(pw_${kindd}$_type), INTENT(IN), OPTIONAL      :: aux_density

            CHARACTER(LEN=*), PARAMETER                        :: routineN = 'pw_poisson_solve'

            INTEGER                                            :: handle
            LOGICAL                                            :: has_dielectric
            TYPE(pw_grid_type), POINTER                        :: pw_grid
            TYPE(pw_pool_type), POINTER                        :: pw_pool
            TYPE(pw_r3d_rs_type)                                      :: &
               rhor, vhartree_rs
            TYPE(pw_c1d_gs_type)                               :: influence_fn, rhog, rhog_aux

            CALL timeset(routineN, handle)

            CALL pw_poisson_rebuild(poisson_env, density)

            has_dielectric = poisson_env%parameters%has_dielectric

            ! point pw
            pw_pool => poisson_env%pw_pools(poisson_env%pw_level)%pool
            pw_grid => pw_pool%pw_grid
            IF (.NOT. pw_grid_compare(pw_pool%pw_grid, vhartree%pw_grid)) THEN
               CPABORT("vhartree has a different grid than the poisson solver")
            END IF
            ! density in G space
            CALL pw_pool%create_pw(rhog)
            IF (PRESENT(aux_density)) THEN
               CALL pw_pool%create_pw(rhog_aux)
            END IF

            SELECT CASE (poisson_env%used_grid)
            CASE (use_gs_grid)

               SELECT CASE (poisson_env%green_fft%method)
               CASE (PERIODIC3D, ANALYTIC2D, ANALYTIC1D, ANALYTIC0D, MT2D, MT1D, MT0D, MULTIPOLE0D)

                  #:if kindd == "c1d_gs"
                     CALL pw_copy(density, rhog)
                  #:else
                     CALL pw_transfer(density, rhog)
                  #:endif
                  IF (PRESENT(aux_density)) THEN
                     #:if kindd == "c1d_gs"
                        CALL pw_copy(aux_density, rhog_aux)
                     #:else
                        CALL pw_transfer(aux_density, rhog_aux)
                     #:endif
                  END IF
                  IF (PRESENT(greenfn)) THEN
                     influence_fn = greenfn
                  ELSE
                     influence_fn = poisson_env%green_fft%influence_fn
                  END IF
                  CALL pw_multiply_with(rhog, influence_fn)
                  IF (PRESENT(aux_density)) THEN
                     CALL pw_multiply_with(rhog_aux, influence_fn)
                  END IF
                  #:if kindv == "c1d_gs"
                     CALL pw_copy(rhog, vhartree)
                  #:else
                     CALL pw_transfer(rhog, vhartree)
                  #:endif
                  IF (PRESENT(ehartree)) THEN
                     IF (PRESENT(aux_density)) THEN
                        #:if kindd==kindv
                           ehartree = 0.5_dp*pw_integral_ab(aux_density, vhartree)
                        #:elif kindd=="c1d_gs"
                           ehartree = 0.5_dp*pw_integral_ab(aux_density, rhog)
                        #:else
                           CALL pw_transfer(aux_density, rhog)
                           ehartree = 0.5_dp*pw_integral_ab(rhog, vhartree)
                        #:endif
                     ELSE
                        #:if kindd==kindv
                           ehartree = 0.5_dp*pw_integral_ab(density, vhartree)
                        #:elif kindd=="c1d_gs"
                           ehartree = 0.5_dp*pw_integral_ab(density, rhog)
                        #:else
                           CALL pw_transfer(density, rhog)
                           ehartree = 0.5_dp*pw_integral_ab(rhog, vhartree)
                        #:endif
                     END IF
                  END IF

               CASE (PS_IMPLICIT)
                  IF (PRESENT(h_stress)) THEN
                     CPABORT("No stress tensor is implemented for the implicit Poisson solver.")
                  END IF

                  IF (has_dielectric .AND. PRESENT(rho_core)) THEN
                     SELECT CASE (poisson_env%parameters%ps_implicit_params%boundary_condition)
                     CASE (PERIODIC_BC, MIXED_PERIODIC_BC)
                        CALL dielectric_compute(poisson_env%implicit_env%dielectric, &
                                                poisson_env%diel_rs_grid, &
                                                poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                                density, rho_core=rho_core)
                     CASE (NEUMANN_BC, MIXED_BC)
                        CALL dielectric_compute(poisson_env%implicit_env%dielectric, &
                                                poisson_env%diel_rs_grid, &
                                                poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                                poisson_env%dct_pw_grid, &
                                                poisson_env%parameters%ps_implicit_params%neumann_directions, &
                                                poisson_env%implicit_env%dct_env%recv_msgs_bnds, &
                                                poisson_env%implicit_env%dct_env%dests_expand, &
                                                poisson_env%implicit_env%dct_env%srcs_expand, &
                                                poisson_env%implicit_env%dct_env%flipg_stat, &
                                                poisson_env%implicit_env%dct_env%bounds_shftd, &
                                                density, rho_core=rho_core)
                     END SELECT
                  END IF

                  CALL pw_pool%create_pw(rhor)
                  CALL pw_pool%create_pw(vhartree_rs)
                  #:if kindd == "r3d_rs"
                     CALL pw_copy(density, rhor)
                  #:else
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(density, rhor)
                     #:else
                        CALL pw_transfer(density, rhor)
                     #:endif
                  #:endif

                  SELECT CASE (poisson_env%parameters%ps_implicit_params%boundary_condition)
                  CASE (PERIODIC_BC)
                     CALL implicit_poisson_solver_periodic(poisson_env, rhor, vhartree_rs, &
                                                           ehartree=ehartree)
                  CASE (NEUMANN_BC)
                     CALL implicit_poisson_solver_neumann(poisson_env, rhor, vhartree_rs, &
                                                          ehartree=ehartree)
                  CASE (MIXED_PERIODIC_BC)
                     CALL implicit_poisson_solver_mixed_periodic(poisson_env, rhor, vhartree_rs, &
                                                                 electric_enthalpy=ehartree)
                  CASE (MIXED_BC)
                     CALL implicit_poisson_solver_mixed(poisson_env, rhor, vhartree_rs, &
                                                        electric_enthalpy=ehartree)
                  END SELECT

                  IF (PRESENT(aux_density)) THEN
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(aux_density, rhor)
                     #:else
                        #:if kindd == "r3d_rs"
                           CALL pw_copy(aux_density, rhor)
                        #:else
                           CALL pw_transfer(aux_density, rhor)
                        #:endif
                     #:endif
                     ehartree = 0.5_dp*pw_integral_ab(rhor, vhartree_rs)
                  END IF

                  #:if kindv == "r3d_rs"
                     CALL pw_copy(vhartree_rs, vhartree)
                  #:else
                     CALL pw_transfer(vhartree_rs, vhartree)
                  #:endif

                  CALL pw_pool%give_back_pw(rhor)
                  CALL pw_pool%give_back_pw(vhartree_rs)

               CASE DEFAULT
                  CALL cp_abort(__LOCATION__, &
                                "unknown poisson method "// &
                                cp_to_string(poisson_env%green_fft%method))
               END SELECT

            CASE (use_rs_grid)

               CALL pw_pool%create_pw(rhor)
               #:if kindd == "r3d_rs"
                  CALL pw_copy(density, rhor)
               #:else
                  #:if kindd == "r3d_rs"
                     CALL pw_copy(density, rhor)
                  #:else
                     CALL pw_transfer(density, rhor)
                  #:endif
               #:endif
               CALL cp2k_distribution_to_z_slices(rhor, poisson_env%wavelet, rhor%pw_grid)
               CALL ps_wavelet_solve(poisson_env%wavelet, rhor%pw_grid)
               CALL z_slices_to_cp2k_distribution(rhor, poisson_env%wavelet, rhor%pw_grid)
               #:if kindv == "r3d_rs"
                  CALL pw_copy(rhor, vhartree)
               #:else
                  CALL pw_transfer(rhor, vhartree)
               #:endif
               IF (PRESENT(ehartree)) THEN
                  IF (PRESENT(aux_density)) THEN
                     #:if kindd==kindv
                        ehartree = 0.5_dp*pw_integral_ab(aux_density, vhartree)
                     #:elif kindd=="r3d_rs"
                        ehartree = 0.5_dp*pw_integral_ab(aux_density, rhor)
                     #:else
                        CALL pw_transfer(vhartree, rhog)
                        ehartree = 0.5_dp*pw_integral_ab(aux_density, rhog)
                     #:endif
                  ELSE
                     #:if kindd==kindv
                        ehartree = 0.5_dp*pw_integral_ab(density, vhartree)
                     #:elif kindd=="r3d_rs"
                        ehartree = 0.5_dp*pw_integral_ab(density, rhor)
                     #:else
                        CALL pw_transfer(vhartree, rhog)
                        ehartree = 0.5_dp*pw_integral_ab(density, rhog)
                     #:endif
                  END IF
               END IF
               IF (PRESENT(h_stress)) THEN
                  CALL pw_transfer(rhor, rhog)
                  IF (PRESENT(aux_density)) THEN
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(aux_density, rhor)
                     #:else
                        #:if kindd == "r3d_rs"
                           CALL pw_copy(aux_density, rhor)
                        #:else
                           CALL pw_transfer(aux_density, rhor)
                        #:endif
                     #:endif
                     CALL cp2k_distribution_to_z_slices(rhor, poisson_env%wavelet, rhor%pw_grid)
                     CALL ps_wavelet_solve(poisson_env%wavelet, rhor%pw_grid)
                     CALL z_slices_to_cp2k_distribution(rhor, poisson_env%wavelet, rhor%pw_grid)
                     CALL pw_transfer(rhor, rhog_aux)
                  END IF
               END IF
               CALL pw_pool%give_back_pw(rhor)

            END SELECT

            IF (PRESENT(aux_density)) THEN
               CALL calc_stress_and_gradient_${kindd}$ (poisson_env, rhog, ehartree, rhog_aux, h_stress)
            ELSE
               CALL calc_stress_and_gradient_${kindd}$ (poisson_env, rhog, ehartree, h_stress=h_stress)
            END IF
            CALL slab_hartree_stress(poisson_env, density, ehartree, h_stress, aux_density, greenfn)

            CALL pw_pool%give_back_pw(rhog)
            IF (PRESENT(aux_density)) THEN
               CALL pw_pool%give_back_pw(rhog_aux)
            END IF

            CALL timestop(handle)

         END SUBROUTINE pw_poisson_solve_v_nodv_${kindd}$_${kindv}$
      #:endfor
   #:endfor

   #:for kindd in ['r3d_rs', 'c1d_gs']
      #:for kindg in ['r3d_rs', 'c1d_gs']
! **************************************************************************************************
!> \brief Solve Poisson equation in a plane wave basis set
!>      Obtains electrostatic potential and its derivatives with respect to r
!>      from the density
!> \param poisson_env ...
!> \param density ...
!> \param ehartree ...
!> \param dvhartree ...
!> \param h_stress ...
!> \param rho_core ...
!> \param greenfn ...
!> \param aux_density Hartree energy and stress tensor between 2 different densities
!> \par History
!>      JGH (13-Mar-2001) : completely revised
!> \author apsi
! **************************************************************************************************
         SUBROUTINE pw_poisson_solve_nov_dv_${kindd}$_${kindg}$ (poisson_env, density, ehartree, &
                                                                 dvhartree, h_stress, rho_core, greenfn, aux_density)

            TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env
            TYPE(pw_${kindd}$_type), INTENT(IN)                :: density
            REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: ehartree
            TYPE(pw_${kindg}$_type), DIMENSION(3)              :: dvhartree
            REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT), &
               OPTIONAL                                        :: h_stress
            TYPE(pw_c1d_gs_type), INTENT(IN), OPTIONAL         :: rho_core, greenfn
            TYPE(pw_${kindd}$_type), INTENT(IN), OPTIONAL      :: aux_density

            CHARACTER(LEN=*), PARAMETER                        :: routineN = 'pw_poisson_solve'

            INTEGER                                            :: handle
            LOGICAL                                            :: has_dielectric
            TYPE(pw_grid_type), POINTER                        :: pw_grid
            TYPE(pw_pool_type), POINTER                        :: pw_pool
            TYPE(pw_r3d_rs_type)                                      :: &
               rhor, vhartree_rs
            TYPE(pw_c1d_gs_type)                               :: influence_fn, rhog, rhog_aux, &
                                                                  tmpg

            CALL timeset(routineN, handle)

            CALL pw_poisson_rebuild(poisson_env, density)

            has_dielectric = poisson_env%parameters%has_dielectric

            ! point pw
            pw_pool => poisson_env%pw_pools(poisson_env%pw_level)%pool
            pw_grid => pw_pool%pw_grid
            ! density in G space
            CALL pw_pool%create_pw(rhog)
            IF (PRESENT(aux_density)) THEN
               CALL pw_pool%create_pw(rhog_aux)
            END IF

            SELECT CASE (poisson_env%used_grid)
            CASE (use_gs_grid)

               SELECT CASE (poisson_env%green_fft%method)
               CASE (PERIODIC3D, ANALYTIC2D, ANALYTIC1D, ANALYTIC0D, MT2D, MT1D, MT0D, MULTIPOLE0D)

                  #:if kindd == "c1d_gs"
                     CALL pw_copy(density, rhog)
                  #:else
                     CALL pw_transfer(density, rhog)
                  #:endif
                  IF (PRESENT(aux_density)) THEN
                     #:if kindd == "c1d_gs"
                        CALL pw_copy(aux_density, rhog_aux)
                     #:else
                        CALL pw_transfer(aux_density, rhog_aux)
                     #:endif
                  END IF
                  IF (PRESENT(ehartree)) THEN
                     CALL pw_pool%create_pw(tmpg)
                     CALL pw_copy(rhog, tmpg)
                  END IF
                  IF (PRESENT(greenfn)) THEN
                     influence_fn = greenfn
                  ELSE
                     influence_fn = poisson_env%green_fft%influence_fn
                  END IF
                  CALL pw_multiply_with(rhog, influence_fn)
                  IF (PRESENT(aux_density)) THEN
                     CALL pw_multiply_with(rhog_aux, influence_fn)
                  END IF
                  IF (PRESENT(ehartree)) THEN
                     IF (PRESENT(aux_density)) THEN
                        ehartree = 0.5_dp*pw_integral_ab(rhog_aux, tmpg)
                     ELSE
                        ehartree = 0.5_dp*pw_integral_ab(rhog, tmpg)
                     END IF
                     CALL pw_pool%give_back_pw(tmpg)
                  END IF

               CASE (PS_IMPLICIT)
                  IF (PRESENT(h_stress)) THEN
                     CPABORT("No stress tensor is implemented for the implicit Poisson solver.")
                  END IF

                  IF (has_dielectric .AND. PRESENT(rho_core)) THEN
                     SELECT CASE (poisson_env%parameters%ps_implicit_params%boundary_condition)
                     CASE (PERIODIC_BC, MIXED_PERIODIC_BC)
                        CALL dielectric_compute(poisson_env%implicit_env%dielectric, &
                                                poisson_env%diel_rs_grid, &
                                                poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                                density, rho_core=rho_core)
                     CASE (NEUMANN_BC, MIXED_BC)
                        CALL dielectric_compute(poisson_env%implicit_env%dielectric, &
                                                poisson_env%diel_rs_grid, &
                                                poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                                poisson_env%dct_pw_grid, &
                                                poisson_env%parameters%ps_implicit_params%neumann_directions, &
                                                poisson_env%implicit_env%dct_env%recv_msgs_bnds, &
                                                poisson_env%implicit_env%dct_env%dests_expand, &
                                                poisson_env%implicit_env%dct_env%srcs_expand, &
                                                poisson_env%implicit_env%dct_env%flipg_stat, &
                                                poisson_env%implicit_env%dct_env%bounds_shftd, &
                                                density, rho_core=rho_core)
                     END SELECT
                  END IF

                  CALL pw_pool%create_pw(rhor)
                  CALL pw_pool%create_pw(vhartree_rs)
                  #:if kindd == "r3d_rs"
                     CALL pw_copy(density, rhor)
                  #:else
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(density, rhor)
                     #:else
                        CALL pw_transfer(density, rhor)
                     #:endif
                  #:endif

                  SELECT CASE (poisson_env%parameters%ps_implicit_params%boundary_condition)
                  CASE (PERIODIC_BC)
                     CALL implicit_poisson_solver_periodic(poisson_env, rhor, vhartree_rs, &
                                                           ehartree=ehartree)
                  CASE (NEUMANN_BC)
                     CALL implicit_poisson_solver_neumann(poisson_env, rhor, vhartree_rs, &
                                                          ehartree=ehartree)
                  CASE (MIXED_PERIODIC_BC)
                     CALL implicit_poisson_solver_mixed_periodic(poisson_env, rhor, vhartree_rs, &
                                                                 electric_enthalpy=ehartree)
                  CASE (MIXED_BC)
                     CALL implicit_poisson_solver_mixed(poisson_env, rhor, vhartree_rs, &
                                                        electric_enthalpy=ehartree)
                  END SELECT

                  CALL pw_transfer(rhor, rhog)

                  IF (PRESENT(aux_density)) THEN
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(aux_density, rhor)
                     #:else
                        #:if kindd == "r3d_rs"
                           CALL pw_copy(aux_density, rhor)
                        #:else
                           CALL pw_transfer(aux_density, rhor)
                        #:endif
                     #:endif
                     ehartree = 0.5_dp*pw_integral_ab(rhor, vhartree_rs)
                  END IF

                  CALL pw_pool%give_back_pw(rhor)
                  CALL pw_pool%give_back_pw(vhartree_rs)

               CASE DEFAULT
                  CALL cp_abort(__LOCATION__, &
                                "unknown poisson method "// &
                                cp_to_string(poisson_env%green_fft%method))
               END SELECT

            CASE (use_rs_grid)

               CALL pw_pool%create_pw(rhor)
               #:if kindd == "r3d_rs"
                  CALL pw_copy(density, rhor)
               #:else
                  #:if kindd == "r3d_rs"
                     CALL pw_copy(density, rhor)
                  #:else
                     CALL pw_transfer(density, rhor)
                  #:endif
               #:endif
               CALL cp2k_distribution_to_z_slices(rhor, poisson_env%wavelet, rhor%pw_grid)
               CALL ps_wavelet_solve(poisson_env%wavelet, rhor%pw_grid)
               CALL z_slices_to_cp2k_distribution(rhor, poisson_env%wavelet, rhor%pw_grid)
               CALL pw_transfer(rhor, rhog)
               IF (PRESENT(ehartree)) THEN
                  #! This is actually not consequent but to keep it working, I leave it that way
                  #! Correctly, one checks the spaces but in CP2K, there is a separation in r-space/3D and g-space/1D in most cases
                  #:if kindd=="r3d_rs"
                     ehartree = 0.5_dp*pw_integral_ab(density, rhor)
                  #:else
                     ehartree = 0.5_dp*pw_integral_ab(density, rhog)
                  #:endif
               END IF
               CALL pw_pool%give_back_pw(rhor)

            END SELECT

            IF (PRESENT(aux_density)) THEN
               CALL calc_stress_and_gradient_${kindg}$ (poisson_env, rhog, ehartree, rhog_aux, h_stress, dvhartree=dvhartree)
            ELSE
               CALL calc_stress_and_gradient_${kindg}$ (poisson_env, rhog, ehartree, h_stress=h_stress, dvhartree=dvhartree)
            END IF
            CALL slab_hartree_stress(poisson_env, density, ehartree, h_stress, aux_density, greenfn)

            CALL pw_pool%give_back_pw(rhog)
            IF (PRESENT(aux_density)) THEN
               CALL pw_pool%give_back_pw(rhog_aux)
            END IF

            CALL timestop(handle)

         END SUBROUTINE pw_poisson_solve_nov_dv_${kindd}$_${kindg}$
      #:endfor
   #:endfor

   #:for kindd in ['r3d_rs', 'c1d_gs']
      #:for kindg in ['r3d_rs', 'c1d_gs']
         #:for kindv in ['r3d_rs', 'c1d_gs']
! **************************************************************************************************
!> \brief Solve Poisson equation in a plane wave basis set
!>      Obtains electrostatic potential and its derivatives with respect to r
!>      from the density
!> \param poisson_env ...
!> \param density ...
!> \param ehartree ...
!> \param vhartree ...
!> \param dvhartree ...
!> \param h_stress ...
!> \param rho_core ...
!> \param greenfn ...
!> \param aux_density Hartree energy and stress tensor between 2 different densities
!> \par History
!>      JGH (13-Mar-2001) : completely revised
!> \author apsi
! **************************************************************************************************
            SUBROUTINE pw_poisson_solve_v_dv_${kindd}$_${kindv}$_${kindg}$ (poisson_env, density, ehartree, vhartree, &
                                                                            dvhartree, h_stress, rho_core, greenfn, aux_density)

               TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env
               TYPE(pw_${kindd}$_type), INTENT(IN)                :: density
               REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: ehartree
               TYPE(pw_${kindv}$_type), INTENT(INOUT)             :: vhartree
               TYPE(pw_${kindg}$_type), DIMENSION(3)              :: dvhartree
               REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT), &
                  OPTIONAL                                        :: h_stress
               TYPE(pw_c1d_gs_type), INTENT(IN), OPTIONAL         :: rho_core, greenfn
               TYPE(pw_${kindd}$_type), INTENT(IN), OPTIONAL      :: aux_density

               CHARACTER(LEN=*), PARAMETER                        :: routineN = 'pw_poisson_solve'

               INTEGER                                            :: handle
               LOGICAL                                            :: has_dielectric
               TYPE(pw_grid_type), POINTER                        :: pw_grid
               TYPE(pw_pool_type), POINTER                        :: pw_pool
               TYPE(pw_r3d_rs_type)                               :: rhor, vhartree_rs
               TYPE(pw_c1d_gs_type)                               :: influence_fn, rhog, rhog_aux

               CALL timeset(routineN, handle)

               CALL pw_poisson_rebuild(poisson_env, density)

               has_dielectric = poisson_env%parameters%has_dielectric

               ! point pw
               pw_pool => poisson_env%pw_pools(poisson_env%pw_level)%pool
               pw_grid => pw_pool%pw_grid
               IF (.NOT. pw_grid_compare(pw_pool%pw_grid, vhartree%pw_grid)) THEN
                  CPABORT("vhartree has a different grid than the poisson solver")
               END IF
               ! density in G space
               CALL pw_pool%create_pw(rhog)
               IF (PRESENT(aux_density)) THEN
                  CALL pw_pool%create_pw(rhog_aux)
               END IF

               SELECT CASE (poisson_env%used_grid)
               CASE (use_gs_grid)

                  SELECT CASE (poisson_env%green_fft%method)
                  CASE (PERIODIC3D, ANALYTIC2D, ANALYTIC1D, ANALYTIC0D, MT2D, MT1D, MT0D, MULTIPOLE0D)

                     #:if kindd == "c1d_gs"
                        CALL pw_copy(density, rhog)
                     #:else
                        CALL pw_transfer(density, rhog)
                     #:endif
                     IF (PRESENT(aux_density)) THEN
                        #:if kindd == "c1d_gs"
                           CALL pw_copy(aux_density, rhog_aux)
                        #:else
                           CALL pw_transfer(aux_density, rhog_aux)
                        #:endif
                     END IF
                     IF (PRESENT(greenfn)) THEN
                        influence_fn = greenfn
                     ELSE
                        influence_fn = poisson_env%green_fft%influence_fn
                     END IF
                     CALL pw_multiply_with(rhog, influence_fn)
                     IF (PRESENT(aux_density)) THEN
                        CALL pw_multiply_with(rhog_aux, influence_fn)
                     END IF
                     #:if kindv == "c1d_gs"
                        CALL pw_copy(rhog, vhartree)
                     #:else
                        CALL pw_transfer(rhog, vhartree)
                     #:endif
                     IF (PRESENT(ehartree)) THEN
                        IF (PRESENT(aux_density)) THEN
                           #:if kindd==kindv
                              ehartree = 0.5_dp*pw_integral_ab(aux_density, vhartree)
                           #:elif kindd=="c1d_gs"
                              ehartree = 0.5_dp*pw_integral_ab(aux_density, rhog)
                           #:else
                              CALL pw_transfer(aux_density, rhog)
                              ehartree = 0.5_dp*pw_integral_ab(rhog, vhartree)
                           #:endif
                        ELSE
                           #:if kindd==kindv
                              ehartree = 0.5_dp*pw_integral_ab(density, vhartree)
                           #:elif kindd=="c1d_gs"
                              ehartree = 0.5_dp*pw_integral_ab(density, rhog)
                           #:else
                              CALL pw_transfer(density, rhog)
                              ehartree = 0.5_dp*pw_integral_ab(rhog, vhartree)
                           #:endif
                        END IF
                     END IF

                  CASE (PS_IMPLICIT)
                     IF (PRESENT(h_stress)) THEN
                        CALL cp_abort(__LOCATION__, &
                                      "No stress tensor is implemented for the implicit Poisson solver.")
                     END IF

                     IF (has_dielectric .AND. PRESENT(rho_core)) THEN
                        SELECT CASE (poisson_env%parameters%ps_implicit_params%boundary_condition)
                        CASE (PERIODIC_BC, MIXED_PERIODIC_BC)
                           CALL dielectric_compute(poisson_env%implicit_env%dielectric, &
                                                   poisson_env%diel_rs_grid, &
                                                   poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                                   density, rho_core=rho_core)
                        CASE (NEUMANN_BC, MIXED_BC)
                           CALL dielectric_compute(poisson_env%implicit_env%dielectric, &
                                                   poisson_env%diel_rs_grid, &
                                                   poisson_env%pw_pools(poisson_env%pw_level)%pool, &
                                                   poisson_env%dct_pw_grid, &
                                                   poisson_env%parameters%ps_implicit_params%neumann_directions, &
                                                   poisson_env%implicit_env%dct_env%recv_msgs_bnds, &
                                                   poisson_env%implicit_env%dct_env%dests_expand, &
                                                   poisson_env%implicit_env%dct_env%srcs_expand, &
                                                   poisson_env%implicit_env%dct_env%flipg_stat, &
                                                   poisson_env%implicit_env%dct_env%bounds_shftd, &
                                                   density, rho_core=rho_core)
                        END SELECT
                     END IF

                     CALL pw_pool%create_pw(rhor)
                     CALL pw_pool%create_pw(vhartree_rs)
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(density, rhor)
                     #:else
                        #:if kindd == "r3d_rs"
                           CALL pw_copy(density, rhor)
                        #:else
                           CALL pw_transfer(density, rhor)
                        #:endif
                     #:endif

                     SELECT CASE (poisson_env%parameters%ps_implicit_params%boundary_condition)
                     CASE (PERIODIC_BC)
                        CALL implicit_poisson_solver_periodic(poisson_env, rhor, vhartree_rs, &
                                                              ehartree=ehartree)
                     CASE (NEUMANN_BC)
                        CALL implicit_poisson_solver_neumann(poisson_env, rhor, vhartree_rs, &
                                                             ehartree=ehartree)
                     CASE (MIXED_PERIODIC_BC)
                        CALL implicit_poisson_solver_mixed_periodic(poisson_env, rhor, vhartree_rs, &
                                                                    electric_enthalpy=ehartree)
                     CASE (MIXED_BC)
                        CALL implicit_poisson_solver_mixed(poisson_env, rhor, vhartree_rs, &
                                                           electric_enthalpy=ehartree)
                     END SELECT

                     #:if kindv == "r3d_rs"
                        CALL pw_copy(vhartree_rs, vhartree)
                     #:else
                        CALL pw_transfer(vhartree_rs, vhartree)
                     #:endif
                     CALL pw_transfer(rhor, rhog)

                     IF (PRESENT(aux_density)) THEN
                        #:if kindd == "r3d_rs"
                           CALL pw_copy(aux_density, rhor)
                        #:else
                           #:if kindd == "r3d_rs"
                              CALL pw_copy(aux_density, rhor)
                           #:else
                              CALL pw_transfer(aux_density, rhor)
                           #:endif
                        #:endif
                        ehartree = 0.5_dp*pw_integral_ab(rhor, vhartree_rs)
                     END IF

                     CALL pw_pool%give_back_pw(rhor)
                     CALL pw_pool%give_back_pw(vhartree_rs)

                  CASE DEFAULT
                     CALL cp_abort(__LOCATION__, &
                                   "unknown poisson method "// &
                                   cp_to_string(poisson_env%green_fft%method))
                  END SELECT

               CASE (use_rs_grid)

                  CALL pw_pool%create_pw(rhor)
                  #:if kindd == "r3d_rs"
                     CALL pw_copy(density, rhor)
                  #:else
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(density, rhor)
                     #:else
                        CALL pw_transfer(density, rhor)
                     #:endif
                  #:endif
                  CALL cp2k_distribution_to_z_slices(rhor, poisson_env%wavelet, rhor%pw_grid)
                  CALL ps_wavelet_solve(poisson_env%wavelet, rhor%pw_grid)
                  CALL z_slices_to_cp2k_distribution(rhor, poisson_env%wavelet, rhor%pw_grid)
                  #:if kindv == "r3d_rs"
                     CALL pw_copy(rhor, vhartree)
                  #:else
                     CALL pw_transfer(rhor, vhartree)
                  #:endif
                  CALL pw_transfer(rhor, rhog)
                  IF (PRESENT(ehartree)) THEN
                     IF (PRESENT(aux_density)) THEN
                        #:if kindd==kindv
                           ehartree = 0.5_dp*pw_integral_ab(aux_density, vhartree)
                        #:elif kindd=="r3d_rs"
                           ehartree = 0.5_dp*pw_integral_ab(aux_density, rhor)
                        #:else
                           ehartree = 0.5_dp*pw_integral_ab(aux_density, rhog)
                        #:endif
                     ELSE
                        #:if kindd==kindv
                           ehartree = 0.5_dp*pw_integral_ab(density, vhartree)
                        #:elif kindd=="r3d_rs"
                           ehartree = 0.5_dp*pw_integral_ab(density, rhor)
                        #:else
                           ehartree = 0.5_dp*pw_integral_ab(density, rhog)
                        #:endif
                     END IF
                  END IF
                  CALL pw_transfer(rhor, rhog)
                  IF (PRESENT(aux_density)) THEN
                     #:if kindd == "r3d_rs"
                        CALL pw_copy(aux_density, rhor)
                     #:else
                        #:if kindd == "r3d_rs"
                           CALL pw_copy(aux_density, rhor)
                        #:else
                           CALL pw_transfer(aux_density, rhor)
                        #:endif
                     #:endif
                     CALL cp2k_distribution_to_z_slices(rhor, poisson_env%wavelet, rhor%pw_grid)
                     CALL ps_wavelet_solve(poisson_env%wavelet, rhor%pw_grid)
                     CALL z_slices_to_cp2k_distribution(rhor, poisson_env%wavelet, rhor%pw_grid)
                     CALL pw_transfer(rhor, rhog_aux)
                  END IF
                  CALL pw_pool%give_back_pw(rhor)

               END SELECT

               IF (PRESENT(aux_density)) THEN
                  CALL calc_stress_and_gradient_${kindg}$ (poisson_env, rhog, ehartree, rhog_aux, h_stress, dvhartree=dvhartree)
               ELSE
                  CALL calc_stress_and_gradient_${kindg}$ (poisson_env, rhog, ehartree, h_stress=h_stress, dvhartree=dvhartree)
               END IF
               CALL slab_hartree_stress(poisson_env, density, ehartree, h_stress, aux_density, greenfn)

               CALL pw_pool%give_back_pw(rhog)
               IF (PRESENT(aux_density)) THEN
                  CALL pw_pool%give_back_pw(rhog_aux)
               END IF

               CALL timestop(handle)

            END SUBROUTINE pw_poisson_solve_v_dv_${kindd}$_${kindv}$_${kindg}$
         #:endfor
      #:endfor
   #:endfor

   #:for kind in ["r3d_rs", "c1d_gs"]
! **************************************************************************************************
!> \brief Hartree stress of a slab (PSOLVER ANALYTIC or MT): contract the strain derivative of the
!>        slab Coulomb kernel with the original reciprocal densities.
!> \param poisson_env Poisson environment.
!> \param density Original charge density before multiplication by the Coulomb kernel.
!> \param ehartree Hartree energy, supplying the existing plane-wave volume contribution.
!> \param h_stress Hartree virial in the physical periodic subspace.
!> \param aux_density Optional second density for the bilinear Hartree energy.
!> \param greenfn Optional custom kernel, whose strain dependence is unavailable.
! **************************************************************************************************
      SUBROUTINE slab_hartree_stress_${kind}$ (poisson_env, density, ehartree, h_stress, aux_density, greenfn)
         TYPE(pw_poisson_type), INTENT(IN)                  :: poisson_env
         TYPE(pw_${kind}$_type), INTENT(IN)                 :: density
         REAL(KIND=dp), INTENT(IN), OPTIONAL                :: ehartree
         REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: h_stress(3, 3)
         TYPE(pw_${kind}$_type), INTENT(IN), OPTIONAL       :: aux_density
         TYPE(pw_c1d_gs_type), INTENT(IN), OPTIONAL         :: greenfn

         INTEGER                                            :: alpha, beta, ig
         REAL(KIND=dp)                                      :: energy, slab_normal(3), strain(3, 3)
         TYPE(pw_c1d_gs_type)                               :: rho_aux_g, rho_g, weighted_g
         TYPE(pw_grid_type), POINTER                        :: grid
         TYPE(pw_pool_type), POINTER                        :: pool

         IF (.NOT. PRESENT(h_stress)) RETURN
         IF (poisson_env%used_grid /= use_gs_grid) RETURN
         IF (poisson_env%green_fft%method /= ANALYTIC2D .AND. poisson_env%green_fft%method /= MT2D) RETURN
         IF (PRESENT(greenfn)) THEN
            CPABORT("Slab stress for a custom Green function is not implemented")
         END IF
         pool => poisson_env%pw_pools(poisson_env%pw_level)%pool
         CALL pool%create_pw(rho_g)
         CALL pool%create_pw(weighted_g)
         #:if kind == "c1d_gs"
            CALL pw_copy(density, rho_g)
         #:else
            CALL pw_transfer(density, rho_g)
         #:endif
         IF (PRESENT(aux_density)) THEN
            CALL pool%create_pw(rho_aux_g)
            #:if kind == "c1d_gs"
               CALL pw_copy(aux_density, rho_aux_g)
            #:else
               CALL pw_transfer(aux_density, rho_aux_g)
            #:endif
         END IF
         grid => rho_g%pw_grid
         IF (PRESENT(ehartree)) THEN
            energy = ehartree
         ELSE
            weighted_g%array = rho_g%array*poisson_env%green_fft%influence_fn%array
            IF (PRESENT(aux_density)) THEN
               energy = 0.5_dp*pw_integral_ab(rho_aux_g, weighted_g)
            ELSE
               energy = 0.5_dp*pw_integral_ab(rho_g, weighted_g)
            END IF
         END IF
         slab_normal = poisson_env%green_fft%slab_normal
         ! Volume term, only for strain in the periodic plane
         DO alpha = 1, 3
            h_stress(:, alpha) = -energy*slab_normal(:)*slab_normal(alpha)
            h_stress(alpha, alpha) = h_stress(alpha, alpha) + energy
         END DO
         DO alpha = 1, 3
            DO beta = alpha, 3
               ! The Maxwell K**2 identity holds for K=4*pi/G**2.
               ! The slab kernel has an extra factor that also depends on the strain:
               ! use -1/2 rho_aux* rho dK/dstrain instead. The PW
               ! integral supplies volume, reciprocal multiplicity and MPI sum.
!$OMP PARALLEL DO IF(grid%ngpts_cut_local >= 8192) DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(grid,slab_normal,poisson_env,weighted_g,rho_g,alpha,beta) PRIVATE(strain)
               DO ig = 1, grid%ngpts_cut_local
                  CALL slab_kernel_strain(grid%g(:, ig), slab_normal, poisson_env%green_fft%slab_size, &
                                          REAL(poisson_env%green_fft%influence_fn%array(ig), KIND=dp), strain)
                  weighted_g%array(ig) = rho_g%array(ig)*strain(alpha, beta)
               END DO
!$OMP END PARALLEL DO
               IF (PRESENT(aux_density)) THEN
                  h_stress(alpha, beta) = h_stress(alpha, beta) &
                                          - 0.5_dp*pw_integral_ab(rho_aux_g, weighted_g)
               ELSE
                  h_stress(alpha, beta) = h_stress(alpha, beta) &
                                          - 0.5_dp*pw_integral_ab(rho_g, weighted_g)
               END IF
               h_stress(beta, alpha) = h_stress(alpha, beta)
            END DO
         END DO
         CALL pool%give_back_pw(rho_g)
         CALL pool%give_back_pw(weighted_g)
         IF (PRESENT(aux_density)) CALL pool%give_back_pw(rho_aux_g)
      END SUBROUTINE slab_hartree_stress_${kind}$
   #:endfor

! **************************************************************************************************
!> \brief Fill all three reciprocal Hartree derivatives on the source grid in one pass.
!> \param potential reciprocal Hartree potential
!> \param gradient three fields allocated from the same PW pool as potential
! **************************************************************************************************
   SUBROUTINE hartree_gradient_g(potential, gradient)
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: potential
      TYPE(pw_c1d_gs_type), DIMENSION(3), INTENT(INOUT)  :: gradient

      INTEGER                                            :: axis, ig

!$OMP PARALLEL DO IF(SIZE(potential%array) >= 8192) DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(potential,gradient) PRIVATE(axis)
      DO ig = 1, SIZE(potential%array)
         DO axis = 1, 3
            gradient(axis)%array(ig) = gaussi*(potential%array(ig)*potential%pw_grid%g(axis, ig))
         END DO
      END DO
!$OMP END PARALLEL DO
   END SUBROUTINE hartree_gradient_g

! **************************************************************************************************
!> \brief Stress from the strain derivative of the Gaussian charges of the Ewald sum,
!>        rho(G) = S(G) exp(-G**2/(8 alpha**2)), valid for every Coulomb kernel K(G):
!>
!>        stress_ab = -1/(4 alpha**2) V sum_G K(G) |rho(G)|**2 G_a G_b
!>                  = -1/(4 alpha**2) V sum_G (i G_a phi(G))* i G_b rho(G)
!>
!> \param rho_g density rho(G) of the Gaussian charges
!> \param dphi_g gradient i G_a phi(G) of the potential phi(G) = K(G) rho(G)
!> \param alpha Ewald parameter
!> \param pw_pool pool of the grid of rho_g and dphi_g
!> \param stress stress_ab
! **************************************************************************************************
   SUBROUTINE ewald_gaussian_stress(rho_g, dphi_g, alpha, pw_pool, stress)
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: rho_g
      TYPE(pw_c1d_gs_type), DIMENSION(3), INTENT(IN)     :: dphi_g
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT)        :: stress

      INTEGER                                            :: i, j, nd(3)
      TYPE(pw_c1d_gs_type)                               :: drho_g

      CALL pw_pool%create_pw(drho_g)
      DO j = 1, 3
         nd = 0
         nd(j) = 1
         CALL pw_derive(drho_g, rho_g, nd)
         DO i = 1, j
            stress(i, j) = -(0.5_dp/alpha)**2*pw_integral_ab(dphi_g(i), drho_g)
            stress(j, i) = stress(i, j)
         END DO
      END DO
      CALL pw_pool%give_back_pw(drho_g)
   END SUBROUTINE ewald_gaussian_stress

   #:for kind in ["c1d_gs", "r3d_rs"]
      SUBROUTINE calc_stress_and_gradient_${kind}$ (poisson_env, rhog, ehartree, rhog_aux, h_stress, dvhartree)
         TYPE(pw_poisson_type), INTENT(IN)                  :: poisson_env
         TYPE(pw_c1d_gs_type), INTENT(IN)                   :: rhog
         REAL(KIND=dp), INTENT(IN), OPTIONAL                :: ehartree
         TYPE(pw_c1d_gs_type), INTENT(IN), OPTIONAL         :: rhog_aux
         REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT), &
            OPTIONAL                                        :: h_stress
         TYPE(pw_${kind}$_type), DIMENSION(3), &
            INTENT(INOUT), OPTIONAL                         :: dvhartree

         CHARACTER(LEN=*), PARAMETER                        :: routineN = 'pw_poisson_set'

         INTEGER                                            :: alpha, beta, handle, i
         LOGICAL                                            :: calculate_stress
         REAL(KIND=dp)                                      :: ffa
         TYPE(pw_c1d_gs_type)                               :: dvg(3), dvg_aux(3)
         TYPE(pw_pool_type), POINTER                        :: pw_pool

         calculate_stress = PRESENT(h_stress)
         IF (calculate_stress .AND. poisson_env%used_grid == use_gs_grid) THEN
            ! Slabs use the strain derivative of their kernel, not the Maxwell stress.
            calculate_stress = poisson_env%green_fft%method /= ANALYTIC2D .AND. &
                               poisson_env%green_fft%method /= MT2D
         END IF
         IF (.NOT. (calculate_stress .OR. PRESENT(dvhartree))) RETURN

         CALL timeset(routineN, handle)

         pw_pool => poisson_env%pw_pools(poisson_env%pw_level)%pool

         DO i = 1, 3
            CALL pw_pool%create_pw(dvg(i))
            IF (calculate_stress .AND. PRESENT(rhog_aux)) THEN
               CALL pw_pool%create_pw(dvg_aux(i))
            END IF
         END DO
         CALL hartree_gradient_g(rhog, dvg)
         IF (calculate_stress .AND. PRESENT(rhog_aux)) CALL hartree_gradient_g(rhog_aux, dvg_aux)
         ! save the derivatives
         IF (PRESENT(dvhartree)) THEN
            DO i = 1, 3
               #:if kind == "c1d_gs"
                  CALL pw_copy(dvg(i), dvhartree(i))
               #:else
                  CALL pw_transfer(dvg(i), dvhartree(i))
               #:endif
            END DO
         END IF
         ! Calculate the contribution to the stress tensor this is only the contribution from
         ! the Greens FUNCTION and the volume factor of the plane waves
         IF (calculate_stress) THEN
            CPASSERT(PRESENT(ehartree))
            ffa = -1.0_dp/fourpi
            h_stress = 0.0_dp
            DO alpha = 1, 3
               h_stress(alpha, alpha) = ehartree
               IF (PRESENT(rhog_aux)) THEN
                  DO beta = alpha, 3
                     h_stress(alpha, beta) = h_stress(alpha, beta) &
                                             + ffa*pw_integral_ab(dvg_aux(alpha), dvg(beta))
                     h_stress(beta, alpha) = h_stress(alpha, beta)
                  END DO
               ELSE
                  DO beta = alpha, 3
                     h_stress(alpha, beta) = h_stress(alpha, beta) &
                                             + ffa*pw_integral_ab(dvg(alpha), dvg(beta))
                     h_stress(beta, alpha) = h_stress(alpha, beta)
                  END DO
               END IF
            END DO

            ! Handle the periodicity cases for the Stress Tensor
            SELECT CASE (poisson_env%used_grid)
            CASE (use_gs_grid)

               ! FFT based Poisson-Solver
               SELECT CASE (poisson_env%green_fft%method)
               CASE (PERIODIC3D, PS_IMPLICIT)
                  ! Do Nothing
               CASE (ANALYTIC1D, MT1D)
                  ! Zero the 2 non-periodic components
                  DO alpha = 1, 3
                     DO beta = alpha, 3
                        IF ((alpha /= poisson_env%green_fft%special_dimension) .OR. &
                            (beta /= poisson_env%green_fft%special_dimension)) THEN
                           h_stress(alpha, beta) = 0.0_dp
                           h_stress(beta, alpha) = 0.0_dp
                        END IF
                     END DO
                  END DO
                  CPABORT("Stress Tensor not tested for 1D systems.")
               CASE (ANALYTIC0D, MT0D, MULTIPOLE0D)
                  ! Zero the full stress tensor
                  h_stress = 0.0_dp
               CASE DEFAULT
                  CALL cp_abort(__LOCATION__, &
                                "unknown poisson method"// &
                                cp_to_string(poisson_env%green_fft%method))
               END SELECT

            CASE (use_rs_grid)

               ! Wavelet based Poisson-Solver
               SELECT CASE (poisson_env%wavelet%method)
               CASE (WAVELET3D)
                  ! Do Nothing
               CASE (WAVELET2D)
                  ! Zero the 1 non-periodic component
                  alpha = poisson_env%wavelet%special_dimension
                  h_stress(:, alpha) = 0.0_dp
                  h_stress(alpha, :) = 0.0_dp
                  CPABORT("Stress Tensor not tested for WAVELET 2D.")
               CASE (WAVELET1D)
                  ! Zero the 2 non-periodic components
                  CPABORT("WAVELET 1D not implemented!")
               CASE (WAVELET0D)
                  ! Zero the full stress tensor
                  h_stress = 0.0_dp
               END SELECT

            END SELECT
         END IF

         DO i = 1, 3
            CALL pw_pool%give_back_pw(dvg(i))
            IF (calculate_stress .AND. PRESENT(rhog_aux)) THEN
               CALL pw_pool%give_back_pw(dvg_aux(i))
            END IF
         END DO

         CALL timestop(handle)

      END SUBROUTINE calc_stress_and_gradient_${kind}$
   #:endfor

! **************************************************************************************************
!> \brief sets cell, grids and parameters used by the poisson solver
!>      You should call this at least once (and set everything)
!>      before using the poisson solver.
!>      Smart, doesn't set the thing twice to the same value
!>      Keeps track of the need to rebuild the poisson_env
!> \param poisson_env ...
!> \param cell_hmat ...
!> \param parameters ...
!> \param pw_pools ...
!> \param use_level ...
!> \param mt_super_ref_pw_grid ...
!> \param dct_pw_grid ...
!> \param force_rebuild ...
!> \author fawzi
!> \note
!>      Checks everything at the end. This means that after *each* call to
!>      this method the poisson env must be fully ready, so the first time
!>      you have to set everything at once. Change this behaviour?
! **************************************************************************************************
   SUBROUTINE pw_poisson_set(poisson_env, cell_hmat, parameters, pw_pools, use_level, &
                             mt_super_ref_pw_grid, dct_pw_grid, force_rebuild)

      TYPE(pw_poisson_type), INTENT(INOUT)               :: poisson_env
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN), &
         OPTIONAL                                        :: cell_hmat
      TYPE(pw_poisson_parameter_type), INTENT(IN), &
         OPTIONAL                                        :: parameters
      TYPE(pw_pool_p_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: pw_pools
      INTEGER, INTENT(IN), OPTIONAL                      :: use_level
      TYPE(pw_grid_type), OPTIONAL, POINTER              :: mt_super_ref_pw_grid, dct_pw_grid
      LOGICAL, INTENT(IN), OPTIONAL                      :: force_rebuild

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'pw_poisson_set'

      INTEGER                                            :: handle, i
      LOGICAL                                            :: same
      TYPE(pw_pool_p_type), DIMENSION(:), POINTER        :: tmp_pools

      CALL timeset(routineN, handle)

      IF (PRESENT(parameters)) poisson_env%parameters = parameters

      IF (PRESENT(cell_hmat)) THEN
         IF (ANY(poisson_env%cell_hmat /= cell_hmat)) THEN
            CALL pw_poisson_cleanup(poisson_env)
         END IF
         poisson_env%cell_hmat(:, :) = cell_hmat(:, :)
         poisson_env%rebuild = .TRUE.
      END IF

      IF (PRESENT(pw_pools)) THEN
         CPASSERT(ASSOCIATED(pw_pools))
         same = .FALSE.
         IF (ASSOCIATED(poisson_env%pw_pools)) THEN
            same = SIZE(poisson_env%pw_pools) == SIZE(pw_pools)
            IF (same) THEN
               DO i = 1, SIZE(pw_pools)
                  IF (.NOT. ASSOCIATED(poisson_env%pw_pools(i)%pool, &
                                       pw_pools(i)%pool)) same = .FALSE.
               END DO
            END IF
         END IF
         IF (.NOT. same) THEN
            poisson_env%rebuild = .TRUE.
            CALL pw_pools_copy(pw_pools, tmp_pools)
            CALL pw_pools_dealloc(poisson_env%pw_pools)
            poisson_env%pw_pools => tmp_pools
         END IF
      END IF

      IF (PRESENT(use_level)) poisson_env%pw_level = use_level

      IF (PRESENT(dct_pw_grid)) THEN
         IF (ASSOCIATED(dct_pw_grid)) THEN
            CALL pw_grid_retain(dct_pw_grid)
         END IF
         CALL pw_grid_release(poisson_env%dct_pw_grid)
         poisson_env%dct_pw_grid => dct_pw_grid
      END IF

      IF (PRESENT(mt_super_ref_pw_grid)) THEN
         IF (ASSOCIATED(mt_super_ref_pw_grid)) THEN
            CALL pw_grid_retain(mt_super_ref_pw_grid)
         END IF
         CALL pw_grid_release(poisson_env%mt_super_ref_pw_grid)
         poisson_env%mt_super_ref_pw_grid => mt_super_ref_pw_grid
      END IF

      IF (PRESENT(force_rebuild)) THEN
         IF (force_rebuild) poisson_env%rebuild = .TRUE.
      END IF

      CALL pw_poisson_check(poisson_env)

      CALL timestop(handle)

   END SUBROUTINE pw_poisson_set

! **************************************************************************************************
!> \brief computes the convolution f * u using reciprocal-space multiplication
!> \par
!>      Given two real-space functions f and u, this routine evaluates their
!>      convolution by transforming both to G space, multiplying their Fourier
!>      components, and transforming the product back to real space.
!> \param poisson_env   poisson environment
!> \param func          input function f in real space
!> \param convolution   convolution result (f * u) in real space
!> \param u             input function/kernel u in real space
!> \author Ziwei Chai
!> \date   12.03.2026
! **************************************************************************************************
   SUBROUTINE pw_func_u_convolution(poisson_env, func, convolution, u)

      TYPE(pw_poisson_type), POINTER                     :: poisson_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: func
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: convolution
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: u

      CHARACTER(LEN=*), PARAMETER :: routineN = 'pw_func_u_convolution'

      INTEGER                                            :: handle
      TYPE(pw_c1d_gs_type)                               :: funcg, ug
      TYPE(pw_grid_type), POINTER                        :: pw_grid
      TYPE(pw_pool_type), POINTER                        :: pw_pool

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(poisson_env))
      CALL pw_poisson_rebuild(poisson_env, func)

      ! point pw
      pw_pool => poisson_env%pw_pools(poisson_env%pw_level)%pool
      pw_grid => pw_pool%pw_grid
      ! func and u in G space
      CALL pw_pool%create_pw(funcg)
      CALL pw_pool%create_pw(ug)

      CALL pw_transfer(func, funcg)
      CALL pw_transfer(u, ug)

      funcg%array(:) = funcg%array(:)*ug%array(:)

      CALL pw_transfer(funcg, convolution)

      CALL pw_pool%give_back_pw(funcg)
      CALL pw_pool%give_back_pw(ug)

      CALL timestop(handle)

   END SUBROUTINE pw_func_u_convolution

END MODULE pw_poisson_methods
