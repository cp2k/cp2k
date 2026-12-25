!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Inverse reconstruction identities, conditioning and analytic field/operator responses.
! **************************************************************************************************
PROGRAM upf_inverse_unittest
   USE basis_set_types,                 ONLY: allocate_gto_basis_set,&
                                              deallocate_gto_basis_set,&
                                              gto_basis_set_type
   USE gaussian_basis_fields,           ONLY: gaussian_basis_fields_evaluate,&
                                              gaussian_basis_fields_periodic
   USE ieee_arithmetic,                 ONLY: ieee_quiet_nan,&
                                              ieee_value
   USE kinds,                           ONLY: dp
   USE lebedev,                         ONLY: deallocate_lebedev_grids,&
                                              init_lebedev_grids
   USE mathconstants,                   ONLY: pi
   USE mathlib,                         ONLY: det_3x3,&
                                              invmat
   USE orbital_pointers,                ONLY: init_orbital_pointers,&
                                              ncoset
   USE paw_core_kinetic,                ONLY: paw_core_field_type,&
                                              paw_core_tau,&
                                              paw_core_tau_value
   USE paw_dataset,                     ONLY: paw_kind_init
   USE paw_onecenter,                   ONLY: paw_onecenter_hartree
   USE paw_types,                       ONLY: paw_kind_type
   USE periodic_table,                  ONLY: init_periodic_table
   USE upf_core,                        ONLY: upf_core_fourier
   USE upf_inverse,                     ONLY: &
        upf_inverse_atomic_residual, upf_inverse_atomic_type, upf_inverse_basis, &
        upf_inverse_basis_response, upf_inverse_init, upf_inverse_operator, &
        upf_inverse_operator_response, upf_inverse_project, upf_inverse_project_response, &
        upf_inverse_type
   USE upf_inverse_coulomb,             ONLY: upf_inverse_coulomb_fourier_kernel
   USE upf_projector_integrals,         ONLY: upf_projector_angular_init,&
                                              upf_projector_type
   USE upf_types,                       ONLY: atom_upfpot_type,&
                                              upf_radial_weights

   IMPLICIT NONE
   REAL(dp), PARAMETER :: step = 1.e-5_dp
   REAL(dp) :: max_error = 0.0_dp
   CALL check_inverse()
   CALL check_atomic_residual()
   CALL check_gaussian_fields()
   CALL check_core_fourier()
   CALL check_fourier_coulomb()
   CALL check_paw_onecenter()
   CALL check_paw_core_tau()
   WRITE (*, '(A)') 'upf_inverse_unittest PASS'
CONTAINS

! **************************************************************************************************
!> \brief PAW angular symmetry, analytic Hartree correction and projector derivative for one s partial wave.
! **************************************************************************************************
   SUBROUTINE check_paw_onecenter()
      REAL(dp), PARAMETER                                :: c = SQRT(0.5_dp), occupation = 0.8_dp

      REAL(dp)                                           :: energy, potential(1, 1), &
                                                            rotations(3, 3, 2)
      TYPE(atom_upfpot_type)                             :: pot
      TYPE(paw_kind_type)                                :: cache
      TYPE(upf_projector_type)                           :: projectors

      pot%is_paw = .TRUE.
      pot%number_of_proj = 1
      ALLOCATE (pot%paw, pot%lbeta(1), pot%qijl(5, 1, 0:0))
      pot%lbeta = 0
      ALLOCATE (pot%r, SOURCE=[0.0_dp, 0.25_dp, 0.5_dp, 0.75_dp, 1.0_dp])
      pot%paw%cutoff_index = SIZE(pot%r)
      ALLOCATE (pot%rab(5), SOURCE=0.25_dp)
      ALLOCATE (pot%paw%rho_core(5), SOURCE=0.0_dp)
      ALLOCATE (pot%paw%ae_wfc, SOURCE=RESHAPE(SQRT(pot%r), [5, 1]))
      ALLOCATE (pot%paw%ps_wfc, SOURCE=0.5_dp*pot%paw%ae_wfc)
      pot%qijl(:, 1, 0) = 0.25_dp*pot%r
      CALL upf_projector_angular_init(pot%lbeta, 0, projectors)
      ! A half-turn exchanges the x axis with the xy diagonal. The six-point rule alone
      ! gives different fourth moments along these directions.
      rotations(:, :, 1) = RESHAPE([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      rotations(:, :, 2) = RESHAPE([c, c, 0.0_dp, c, -c, 0.0_dp, 0.0_dp, 0.0_dp, -1.0_dp], [3, 3])
      CALL init_lebedev_grids()
      CALL paw_kind_init(pot, projectors, 6, cache, rotations)
      CALL deallocate_lebedev_grids()
      ASSOCIATE (x => cache%xcgrid%directions(1, :), y => cache%xcgrid%directions(2, :), w => cache%xcgrid%wa)
         CALL check(ABS(SUM(w) - 4.0_dp*pi), 'PAW angular normalization')
         CALL check(ABS(SUM(w*(x**4 - (c*(x + y))**4))), 'PAW angular symmetry')
      END ASSOCIATE
      CALL paw_onecenter_hartree(cache%onecenter, RESHAPE([occupation], [1, 1]), energy, potential)
      ! The two radial sources are r and r/2. The s harmonic cancels the kernel's 4*pi factor.
      CALL check(ABS(energy - occupation**2/8.0_dp), 'PAW compensated Hartree energy', 2.e-15_dp)
      CALL check(ABS(potential(1, 1) - occupation/4.0_dp), 'PAW compensated Hartree derivative', 2.e-15_dp)
   END SUBROUTINE check_paw_onecenter

! **************************************************************************************************
!> \brief Signed shell/PW coupling, reciprocal zero limit and joint geometry response.
! **************************************************************************************************
   SUBROUTINE check_fourier_coulomb()
      INTEGER, PARAMETER                                 :: ng = 4, nh = 3, nr = 2

      COMPLEX(dp)                                        :: derivative(ng, nr, nh), &
                                                            kernel(ng, nr, nh), other(ng, nr, nh), &
                                                            samples(ng, nr, nh, 2)
      INTEGER                                            :: axis, info, l(nh), lm(nh), &
                                                            miller(3, ng), side
      REAL(dp) :: cell(3, 3), changed_cell(3, 3), dcell(3, 3), deformation(3, 3), dg(3, ng), &
         dp_center(3), dr(nr), dvolume, g(3, ng), inverse_cell(3, 3), position(3), radii(nr), &
         shift, volume

      radii = [0.3_dp, 1.2_dp]
      l = [0, 1, 2]
      lm = [1, 3, 7]
      g(:, 1) = 0.0_dp
      g(:, 2) = [0.7_dp, 0.0_dp, 0.0_dp]
      g(:, 3) = [0.3_dp, -0.2_dp, 0.4_dp]
      g(:, 4) = -g(:, 3)
      position = [0.2_dp, -0.7_dp, 0.4_dp]
      volume = 7.0_dp
      dr = [0.07_dp, -0.03_dp]
      dg = 0.13_dp - 0.1_dp*g
      dp_center = [-0.04_dp, 0.08_dp, 0.02_dp]
      CALL upf_inverse_coulomb_fourier_kernel(radii, l, lm, g, position, volume, kernel, derivative, &
                                              dr, dg, dp_center, 0.3_dp)
      CALL check(MAXVAL(ABS(kernel(1, :, 1) - SQRT(4*pi)/volume)), 'shell monopole Fourier normalization')
      CALL check(MAXVAL(ABS(kernel(1, :, 2:))), 'zero higher shell multipoles at G=0', 0.0_dp)
      CALL check(MAXVAL(ABS(kernel(2, :, 1) - SQRT(4*pi)/volume* &
                            EXP(CMPLX(0.0_dp, -DOT_PRODUCT(g(:, 2), position), dp))* &
                            SIN(0.7_dp*radii)/(0.7_dp*radii))), 'analytic spherical shell form factor')
      CALL check(MAXVAL(ABS(kernel(3, :, :) - CONJG(kernel(4, :, :)))), 'real density reciprocal conjugacy')
      CALL check(MAXVAL(ABS(derivative(1, :, 2) - CMPLX(0.0_dp, &
                                               -SQRT(12*pi)/volume*radii*dg(3, 1)/3.0_dp, dp))), 'dipole Fourier derivative at G=0')
      DO side = 1, 2
         shift = step*(2*side - 3)
         CALL upf_inverse_coulomb_fourier_kernel(radii + shift*dr, l, lm, g + shift*dg, &
                                                 position + shift*dp_center, volume + shift*0.3_dp, samples(:, :, :, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, :, 2) - samples(:, :, :, 1))/(2*step) - derivative)), &
                 'shell Fourier radius center reciprocal volume response', 2.e-9_dp)
      CALL upf_inverse_coulomb_fourier_kernel(radii, l, lm, g, position, volume, other)
      CALL check(MAXVAL(ABS(kernel - other)), 'optional Fourier response preserves forward map', 0.0_dp)

      ! A real grid needs independent boundary signs, beyond reciprocal conjugacy.
      cell = 0.0_dp
      DO axis = 1, 3
         cell(axis, axis) = REAL(8 - axis, dp)
      END DO
      miller(:, 1) = 0
      miller(:, 2) = [-3, 0, 0]
      miller(:, 3) = [-3, -3, 1]
      miller(:, 4) = [-3, -3, -3]
      lm(3) = 5
      position = 0.0_dp
      inverse_cell = cell
      CALL invmat(inverse_cell, info)
      IF (info /= 0) ERROR STOP 'Singular Fourier boundary cell'
      g = 2*pi*MATMUL(TRANSPOSE(inverse_cell), REAL(miller, dp))
      volume = det_3x3(cell)
      CALL upf_inverse_coulomb_fourier_kernel(radii, l, lm, g, position, volume, kernel, &
                                              cell=cell, grid_shape=[6, 6, 6])
      CALL check(MAXVAL(ABS(kernel(3:, :, 3))), 'independent atomic quadrupole boundary signs', 2.e-15_dp)
      cell(1, 2) = 0.3_dp
      cell(2, 3) = 0.2_dp
      inverse_cell = cell
      CALL invmat(inverse_cell, info)
      IF (info /= 0) ERROR STOP 'Singular sheared Fourier boundary cell'
      g = 2*pi*MATMUL(TRANSPOSE(inverse_cell), REAL(miller, dp))
      position = [0.2_dp, -0.7_dp, 0.4_dp]
      dcell = RESHAPE([0.03_dp, -0.01_dp, 0.02_dp, 0.01_dp, -0.02_dp, 0.01_dp, -0.02_dp, 0.03_dp, 0.01_dp], [3, 3])
      deformation = MATMUL(dcell, inverse_cell)
      dg = -MATMUL(TRANSPOSE(deformation), g)
      dvolume = volume*(deformation(1, 1) + deformation(2, 2) + deformation(3, 3))
      CALL upf_inverse_coulomb_fourier_kernel(radii, l, lm, g, position, volume, kernel, derivative, &
                                              dr, dg, dp_center, dvolume, cell, [6, 6, 6], dcell)
      DO side = 1, 2
         shift = step*(2*side - 3)
         changed_cell = cell + shift*dcell
         inverse_cell = changed_cell
         CALL invmat(inverse_cell, info)
         IF (info /= 0) ERROR STOP 'Singular displaced Fourier boundary cell'
         CALL upf_inverse_coulomb_fourier_kernel(radii + shift*dr, l, lm, &
                                               2*pi*MATMUL(TRANSPOSE(inverse_cell), REAL(miller, dp)), position + shift*dp_center, &
                                             det_3x3(changed_cell), samples(:, :, :, side), cell=changed_cell, grid_shape=[6, 6, 6])
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, :, 2) - samples(:, :, :, 1))/(2*step) - derivative)), &
                 'real boundary shell center and general cell response', 2.e-9_dp)
   END SUBROUTINE check_fourier_coulomb

! **************************************************************************************************
!> \brief Original core normalization, finite endpoint and joint phase/lattice/volume derivative.
! **************************************************************************************************
   SUBROUTINE check_core_fourier()
      COMPLEX(dp)                                        :: dg(3, 3), dr(3, 3), response(3), rho(3), &
                                                            samples(3, 2)
      INTEGER                                            :: side
      REAL(dp)                                           :: delta_g(3, 3), delta_r(3), g(3, 3), &
                                                            position(3), shift
      TYPE(atom_upfpot_type)                             :: pot

      ALLOCATE (pot%r(5), pot%rab(5), pot%rho_nlcc(5))
      pot%r(:) = [0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp]
      pot%rab = 0.5_dp
      pot%rho_nlcc(:) = [1.0_dp, 0.8_dp, 0.5_dp, 0.2_dp, 0.1_dp]
      pot%core_correction = .TRUE.
      g(:, 1) = 0.0_dp
      g(:, 2) = [0.3_dp, -0.2_dp, 0.4_dp]
      g(:, 3) = -g(:, 2)
      position = [0.2_dp, -0.3_dp, 0.1_dp]
      delta_r = [0.02_dp, 0.01_dp, -0.03_dp]
      delta_g = 0.02_dp*g
      CALL upf_core_fourier(pot, g, position, 3.0_dp, rho, dr, dg)
      CALL check(ABS(3.0_dp*rho(1) - 4.0_dp*pi/6.0_dp* &
                     SUM([1.0_dp, 4.0_dp, 2.0_dp, 4.0_dp, 1.0_dp]*pot%r**2*pot%rho_nlcc)), "Original core zero mode", 1.e-12_dp)
      CALL check(ABS(rho(3) - CONJG(rho(2))), "Original core Fourier reality", 1.e-12_dp)
      response = SUM(dr*SPREAD(delta_r, 2, 3), DIM=1) + SUM(dg*delta_g, DIM=1) - 0.01_dp*rho
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL upf_core_fourier(pot, g + shift*delta_g, position + shift*delta_r, &
                               3.0_dp*(1.0_dp + 0.01_dp*shift), samples(:, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, 2) - samples(:, 1))/(2.0_dp*step) - response)), "Original core joint response", 2.e-9_dp)
      pot%core_correction = .FALSE.
      CALL upf_core_fourier(pot, g, position, 3.0_dp, rho, dr, dg)
      CALL check(MAXVAL(ABS(rho)) + MAXVAL(ABS(dr)) + MAXVAL(ABS(dg)), "Absent partial core", 0.0_dp)
   END SUBROUTINE check_core_fourier

! **************************************************************************************************
!> \brief Check the smooth core, the radial wave and its finite tail between mesh points.
! **************************************************************************************************
   SUBROUTINE check_paw_core_tau()
      REAL(dp), PARAMETER :: samples(3) = [0.53_dp, 1.15_dp, 1.86_dp]

      INTEGER                                            :: col, i
      REAL(dp)                                           :: left, radius, right, slope, tau, unused
      REAL(dp), ALLOCATABLE                              :: table(:, :)
      TYPE(atom_upfpot_type)                             :: pot
      TYPE(paw_core_field_type)                          :: field

      CALL init_periodic_table()
      pot%symbol = 'Li'
      pot%zion = 1.0_dp
      pot%is_paw = .TRUE.
      ALLOCATE (pot%paw, pot%r(9), pot%rab(9))
      pot%r(:) = [(0.25_dp*i, i=1, 9)]
      pot%rab(:) = 0.25_dp
      pot%paw%cutoff_index = 4
      ALLOCATE (pot%paw%gipaw_core_orbitals, pot%paw%rho_core(9))
      ASSOCIATE (shell => pot%paw%gipaw_core_orbitals)
         ALLOCATE (shell%indices(1), shell%principal_quantum_numbers(1), shell%angular_momenta(1), shell%wfc(9, 1))
         shell%indices = 1
         shell%principal_quantum_numbers = 1
         shell%angular_momenta = 0
         ASSOCIATE (u => shell%wfc(:, 1))
            u(:) = pot%r*EXP(-pot%r)
            u(8:) = 0.0_dp
            u(:) = u/SQRT(SUM(upf_radial_weights(pot)*u**2))
            pot%paw%rho_core(:) = (u/pot%r)**2/(2.0_dp*pi)
         END ASSOCIATE
      END ASSOCIATE
      CALL paw_core_tau(pot, table, field)
      DO col = 1, 2
         DO i = 1, SIZE(pot%r)
            CALL paw_core_tau_value(field, pot%r(i), col == 1, tau, slope)
            CALL check(ABS(tau - table(i, col)), 'PAW core kinetic density at a radial node', 1.e-13_dp)
         END DO
         DO i = 1, SIZE(samples)
            radius = samples(i)
            CALL paw_core_tau_value(field, radius, col == 1, tau, slope)
            CALL paw_core_tau_value(field, radius - step, col == 1, left, unused)
            CALL paw_core_tau_value(field, radius + step, col == 1, right, unused)
            CALL check(ABS(slope - (right - left)/(2*step)), 'PAW core kinetic density derivative', 1.e-7_dp)
         END DO
      END DO
   END SUBROUTINE check_paw_core_tau

! **************************************************************************************************
!> \brief ...
! **************************************************************************************************
   SUBROUTINE check_inverse()
      INTEGER, PARAMETER                                 :: nb = 2, nf = 5, np = 3

      COMPLEX(KIND=dp) :: actual(nb, nb), b(np, nb), bd(np, np), chi(nf, nb), dchi(nf, nb), &
         dd(np, np), ddd(np, np), ddelta(nf, np), ddg(np, nb), delta(nf, np), dg(np, nb), &
         dgd(nb, np), dgg(nb, nb), donsite(np, np), dop(nf, nf), dprojector(np, nf), ds(nf, nb), &
         dw(np, nb), empty_b(0, nb), empty_delta(nf, 0), empty_q(0, 0), empty_w(0, nb), &
         gd(nb, np), gg(nb, nb), images(nf, nb, 2), onsite(np, np), op(nf, nf), projected(np, nb), &
         projector(np, nf), reference(nb, nb), response(nb, nb), sampled(nb, nb, 2), &
         shifted_chi(nf, nb), shifted_delta(nf, np), shifted_op(nf, nf), shifted_p(np, nf)
      COMPLEX(KIND=dp) :: shifted_q(np, np), soft(nf, nb), w(np, nb)
      INTEGER                                            :: i, info, j, phase, side
      REAL(KIND=dp)                                      :: shift
      TYPE(upf_inverse_type)                             :: inverse

      DO phase = 1, 2
         DO j = 1, nb
            DO i = 1, nf
               chi(i, j) = CMPLX(SIN(REAL(i + 2*j, dp)), (phase - 1)*COS(REAL(i*j, dp)), dp)
               dchi(i, j) = 0.07_dp*CMPLX(COS(REAL(i + j, dp)), (phase - 1)*SIN(REAL(2*i + j, dp)), dp)
            END DO
         END DO
         DO j = 1, np
            DO i = 1, nf
               delta(i, j) = 0.12_dp*CMPLX(COS(REAL(i*j, dp)), (phase - 1)*SIN(REAL(i + j, dp)), dp)
               ddelta(i, j) = 0.03_dp*CMPLX(SIN(REAL(i + 2*j, dp)), (phase - 1)*COS(REAL(i*j, dp)), dp)
               projector(j, i) = 0.15_dp*CMPLX(SIN(REAL(i + j, dp)), (phase - 1)*COS(REAL(2*i + j, dp)), dp)
               dprojector(j, i) = 0.02_dp*CMPLX(COS(REAL(i + j, dp)), (phase - 1)*SIN(REAL(i*j, dp)), dp)
            END DO
         END DO
         ! A non-Hermitian operator exposes an accidental conjugation/symmetrization.
         DO j = 1, nf
            DO i = 1, nf
               op(i, j) = CMPLX(0.1_dp*i - 0.05_dp*j, (phase - 1)*0.03_dp*(i + j), dp)
               dop(i, j) = CMPLX(0.02_dp*(i + j), (phase - 1)*0.01_dp*(i - j), dp)
            END DO
         END DO
         onsite = op(1:np, 1:np)*0.3_dp
         donsite = dop(1:np, 1:np)*0.4_dp
         bd = MATMUL(projector, delta)
         b = MATMUL(projector, chi)
         CALL upf_inverse_init(bd, inverse, info)
         IF (info /= 0 .OR. .NOT. inverse%ready) ERROR STOP 'Inverse factorization failed'
         CALL upf_inverse_project(inverse, b, w)
         CALL upf_inverse_basis(chi, delta, w, soft)
         projected = MATMUL(projector, soft)
         CALL check(MAXVAL(ABS(projected - w)), 'inverse projector identity')
         CALL check(MAXVAL(ABS(soft + MATMUL(delta, projected) - chi)), 'full reconstruction round trip')
         CALL upf_inverse_project_response(inverse, w, MATMUL(dprojector, chi) + MATMUL(projector, dchi), &
                                           MATMUL(dprojector, delta) + MATMUL(projector, ddelta), dw)
         CALL upf_inverse_basis_response(dchi, delta, ddelta, w, dw, ds)
         gg = MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(op, chi))
         gd = MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(op, delta))
         dg = MATMUL(CONJG(TRANSPOSE(delta)), MATMUL(op, chi))
         dd = MATMUL(CONJG(TRANSPOSE(delta)), MATMUL(op, delta))
         CALL upf_inverse_operator(gg, gd, dg, dd, onsite, w, actual)
         reference = MATMUL(CONJG(TRANSPOSE(soft)), MATMUL(op, soft)) + &
                     MATMUL(CONJG(TRANSPOSE(projected)), MATMUL(onsite, projected))
         CALL check(MAXVAL(ABS(actual - reference)), 'inverse operator versus direct fields')
         dgg = MATMUL(CONJG(TRANSPOSE(dchi)), MATMUL(op, chi)) + &
               MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(dop, chi) + MATMUL(op, dchi))
         dgd = MATMUL(CONJG(TRANSPOSE(dchi)), MATMUL(op, delta)) + &
               MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(dop, delta) + MATMUL(op, ddelta))
         ddg = MATMUL(CONJG(TRANSPOSE(ddelta)), MATMUL(op, chi)) + &
               MATMUL(CONJG(TRANSPOSE(delta)), MATMUL(dop, chi) + MATMUL(op, dchi))
         ddd = MATMUL(CONJG(TRANSPOSE(ddelta)), MATMUL(op, delta)) + &
               MATMUL(CONJG(TRANSPOSE(delta)), MATMUL(dop, delta) + MATMUL(op, ddelta))
         CALL upf_inverse_operator_response(dgg, gd, dg, dd, onsite, w, dgd, ddg, ddd, donsite, dw, response)
         DO side = 1, 2
            shift = (2*side - 3)*step
            shifted_chi = chi + shift*dchi
            shifted_delta = delta + shift*ddelta
            shifted_p = projector + shift*dprojector
            shifted_op = op + shift*dop
            shifted_q = onsite + shift*donsite
            CALL upf_inverse_init(MATMUL(shifted_p, shifted_delta), inverse, info)
            IF (info /= 0) ERROR STOP 'Displaced inverse factorization failed'
            CALL upf_inverse_project(inverse, MATMUL(shifted_p, shifted_chi), w)
            CALL upf_inverse_basis(shifted_chi, shifted_delta, w, images(:, :, side))
            projected = MATMUL(shifted_p, images(:, :, side))
            sampled(:, :, side) = MATMUL(CONJG(TRANSPOSE(images(:, :, side))), &
                                         MATMUL(shifted_op, images(:, :, side))) + &
                                  MATMUL(CONJG(TRANSPOSE(projected)), MATMUL(shifted_q, projected))
         END DO
         CALL check(MAXVAL(ABS(ds - (images(:, :, 2) - images(:, :, 1))/(2*step))), 'inverse basis response', 1.e-9_dp)
         CALL check(MAXVAL(ABS(response - (sampled(:, :, 2) - sampled(:, :, 1))/(2*step))), &
                    'inverse operator response', 1.e-9_dp)
      END DO

      CALL upf_inverse_init(empty_q, inverse, info)
      IF (info /= 0 .OR. .NOT. inverse%ready) ERROR STOP 'Empty inverse failed'
      CALL upf_inverse_project(inverse, empty_b, empty_w)
      CALL upf_inverse_basis(chi, empty_delta, empty_w, soft)
      CALL check(MAXVAL(ABS(soft - chi)), 'identity without reconstruction projectors')
      bd = CMPLX(0.0_dp, 0.0_dp, dp)
      bd(2, 2) = -1.0_dp
      CALL upf_inverse_init(bd, inverse, info)
      IF (info /= 2 .OR. inverse%ready) ERROR STOP 'Singular inverse accepted'
      bd(2, 2) = -1.0_dp + 1.e-12_dp
      CALL upf_inverse_init(bd, inverse, info, minimum_rcond=1.e-10_dp)
      IF (info /= np + 1 .OR. inverse%ready) ERROR STOP 'Ill-conditioned inverse accepted'
      bd(1, 1) = CMPLX(ieee_value(0.0_dp, ieee_quiet_nan), 0.0_dp, dp)
      CALL upf_inverse_init(bd, inverse, info)
      IF (info /= np + 2 .OR. inverse%ready) ERROR STOP 'Nonfinite inverse accepted'
   END SUBROUTINE check_inverse

! **************************************************************************************************
!> \brief Verify the one-center reduction against an explicit finite transformed operator.
!>        Nonzero closure residuals and off-diagonal channel couplings must remain present.
! **************************************************************************************************
   SUBROUTINE check_atomic_residual()
      COMPLEX(dp)                                        :: b(2, 2), chi(3, 2), coupling(2, 2), &
                                                            metric(2, 2), soft(3, 2), w(2, 2)
      COMPLEX(dp), ALLOCATABLE                           :: rs(:, :), rt(:, :)
      INTEGER                                            :: info
      REAL(dp)                                           :: delta(3, 2), hard(3, 2), ps(3, 2), &
                                                            q(2, 2), t(3, 3)
      TYPE(upf_inverse_atomic_type)                      :: atomic

      ps = RESHAPE([0.2_dp, 0.5_dp, -0.3_dp, 0.1_dp, -0.4_dp, 0.7_dp], [3, 2])
      delta = RESHAPE([0.3_dp, -0.1_dp, 0.2_dp, -0.2_dp, 0.4_dp, 0.1_dp], [3, 2])
      hard = ps + delta
      t = RESHAPE([1.0_dp, 0.2_dp, 0.1_dp, 0.2_dp, 2.0_dp, -0.3_dp, 0.1_dp, -0.3_dp, 1.5_dp], [3, 3])
      q = RESHAPE([0.4_dp, 0.1_dp, 0.1_dp, 0.6_dp], [2, 2])
      chi = CMPLX(ps, delta, dp)
      coupling = CMPLX(MATMUL(TRANSPOSE(ps), delta), 0.0_dp, dp)
      CALL upf_inverse_init(coupling, atomic%inverse, info)
      IF (info /= 0) ERROR STOP 'Atomic inverse failed'
      b = MATMUL(TRANSPOSE(ps), chi)
      CALL upf_inverse_project(atomic%inverse, b, w)
      CALL upf_inverse_basis(chi, CMPLX(delta, 0.0_dp, dp), w, soft)
      atomic%hard%nproj = 2
      ALLOCATE (atomic%kinetic, SOURCE=MATMUL(TRANSPOSE(hard), MATMUL(t, hard)) - MATMUL(TRANSPOSE(ps), MATMUL(t, ps)))
      ALLOCATE (atomic%difference_kinetic, SOURCE=MATMUL(TRANSPOSE(delta), MATMUL(t, delta)))
      ALLOCATE (atomic%wave_overlap, SOURCE=MATMUL(TRANSPOSE(hard), hard) - MATMUL(TRANSPOSE(ps), ps))
      ALLOCATE (atomic%difference_overlap, SOURCE=MATMUL(TRANSPOSE(delta), delta))
      CALL upf_inverse_atomic_residual(atomic, w, MATMUL(TRANSPOSE(delta), chi), MATMUL(TRANSPOSE(delta), MATMUL(t, chi)), rt, rs)
      CALL check(MAXVAL(ABS(MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(t, chi)) + rt - &
                            MATMUL(CONJG(TRANSPOSE(w)), MATMUL(atomic%kinetic, w)) - &
                            MATMUL(CONJG(TRANSPOSE(soft)), MATMUL(t, soft)))), 'atomic kinetic closure residual')
      metric = MATMUL(CONJG(TRANSPOSE(chi)), chi) + rs + &
               MATMUL(CONJG(TRANSPOSE(w)), MATMUL(q - atomic%wave_overlap, w))
      CALL check(MAXVAL(ABS(metric - MATMUL(CONJG(TRANSPOSE(soft)), soft) - &
                            MATMUL(CONJG(TRANSPOSE(w)), MATMUL(q, w)))), 'atomic metric closure residual')
      IF (MAXVAL(ABS(rt)) < 1.e-3_dp .OR. MAXVAL(ABS(rs)) < 1.e-3_dp) ERROR STOP 'Trivial closure test'
   END SUBROUTINE check_atomic_residual

! **************************************************************************************************
!> \brief ...
! **************************************************************************************************
   SUBROUTINE check_gaussian_fields()
      INTEGER, PARAMETER                                 :: nb = 11, nf = 5

      COMPLEX(dp)                                        :: dg(nf, nb, 3), dv(nf, nb), g(nf, nb, 3), &
                                                            gss(nf, nb, 3, 2), other(nf, nb), &
                                                            phase, v(nf, nb), vs(nf, nb, 2)
      INTEGER                                            :: axis, ico, image, images(3, 3), row, &
                                                            side, translated_images(3, 3)
      REAL(dp) :: bloch(3), cell(3, 3), center(3), dc(3, 3), dcenter(3), dk(3), dpnt(3, nf), &
         gradient(nf, nb, 3), gs(nf, nb, 3, 2), hh(nf, nb, 3, 3), samples(nf, nb, 2), shift, &
         value(nf, nb), x(3, nf), xp(3, nf)
      TYPE(gto_basis_set_type), POINTER                  :: basis

      NULLIFY (basis)
      CALL init_orbital_pointers(3)
      CALL allocate_gto_basis_set(basis)
      basis%nset = 2
      basis%nsgf = nb
      ALLOCATE (basis%lmax(2), basis%npgf(2), basis%nshell(2), basis%l(2, 2), &
                basis%first_sgf(2, 2), basis%last_sgf(2, 2), basis%zet(2, 2), basis%sphi(40, nb))
      basis%lmax = [3, 1]
      basis%npgf = [2, 1]
      basis%nshell = [2, 1]
      basis%l = 0
      basis%l(:, 1) = [0, 3]
      basis%l(1, 2) = 1
      basis%first_sgf = 0
      basis%last_sgf = 0
      basis%first_sgf(:, 1) = [1, 2]
      basis%last_sgf(:, 1) = [1, 8]
      basis%first_sgf(1, 2) = 9
      basis%last_sgf(1, 2) = 11
      basis%zet = 0.0_dp
      basis%zet(:, 1) = [.4_dp, .9_dp]
      basis%zet(1, 2) = .7_dp
      basis%sphi = 0.0_dp
      basis%sphi(1, 1) = .6_dp
      basis%sphi(21, 1) = -.2_dp
      DO row = 2, 8
         DO ico = ncoset(2) + 1, ncoset(3)
            basis%sphi(ico, row) = .03_dp*SIN(REAL(ico*row, dp))
            basis%sphi(ico + 20, row) = -.02_dp*COS(REAL(ico + row, dp))
         END DO
      END DO
      DO row = 9, nb
         DO ico = 2, 4
            basis%sphi(ico, row) = .1_dp*SIN(REAL(ico*row, dp))
         END DO
      END DO
      x(:, 1) = 0.0_dp
      x(:, 2) = [.3_dp, 0.0_dp, 0.0_dp]
      x(:, 3) = [0.0_dp, -.7_dp, 0.0_dp]
      x(:, 4) = [.23_dp, .51_dp, -.4_dp]
      x(:, 5) = [-.6_dp, .2_dp, .8_dp]
      CALL gaussian_basis_fields_evaluate(basis, x, value, gradient, hh)
      CALL check(MAXVAL(ABS(value(:, 1) - (.6_dp*EXP(-.4_dp*SUM(x*x, DIM=1)) &
                                           - .2_dp*EXP(-.9_dp*SUM(x*x, DIM=1))))), 'native signed s contraction')
      DO axis = 1, 3
         DO side = 1, 2
            xp = x
            xp(axis, :) = xp(axis, :) + (2*side - 3)*step
            CALL gaussian_basis_fields_evaluate(basis, xp, samples(:, :, side), gs(:, :, :, side))
         END DO
         CALL check(MAXVAL(ABS(gradient(:, :, axis) - (samples(:, :, 2) - samples(:, :, 1))/(2*step))), &
                    'contracted Gaussian point gradient', 2.e-8_dp)
         CALL check(MAXVAL(ABS(hh(:, :, :, axis) - (gs(:, :, :, 2) - gs(:, :, :, 1))/(2*step))), &
                    'contracted Gaussian origin/axis Hessian', 2.e-7_dp)
      END DO
      cell = RESHAPE([2.3_dp, .1_dp, .2_dp, .2_dp, 2.7_dp, -.1_dp, .1_dp, .3_dp, 2.1_dp], [3, 3])
      center = [.1_dp, -.2_dp, .3_dp]
      images = RESHAPE([0, 0, 0, 1, -1, 0, -1, 0, 1], [3, 3])
      bloch = [.23_dp, -.17_dp, .11_dp]
      dc = .03_dp*cell
      dcenter = [.07_dp, -.02_dp, .01_dp]
      dpnt = .02_dp*x
      dk = [.03_dp, .02_dp, -.01_dp]
      CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, bloch, v, g, dv, dg, dpnt, dcenter, dc, dk)
      DO side = 1, 2
         shift = (2*side - 3)*step
         CALL gaussian_basis_fields_periodic(basis, x + shift*dpnt, center + shift*dcenter, cell + shift*dc, &
                                             images, bloch + shift*dk, vs(:, :, side), gss(:, :, :, side))
      END DO
      CALL check(MAXVAL(ABS(dv - (vs(:, :, 2) - vs(:, :, 1))/(2*step))), 'native Gaussian Bloch joint response', 2.e-8_dp)
     CALL check(MAXVAL(ABS(dg - (gss(:, :, :, 2) - gss(:, :, :, 1))/(2*step))), 'native Gaussian Bloch gradient response', 2.e-7_dp)
      CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, -bloch, other)
      CALL check(MAXVAL(ABS(other - CONJG(v))), 'native Gaussian Bloch time reversal')
      DO image = 1, 3
         translated_images(:, image) = images(:, image) - [1, 0, 0]
      END DO
      CALL gaussian_basis_fields_periodic(basis, x, center + cell(:, 1), cell, translated_images, bloch, other)
      CALL check(MAXVAL(ABS(other - EXP(CMPLX(0.0_dp, -2*pi*bloch(1), dp))*v)), 'native Gaussian lattice representative')
      ! With r^2 <= 5, image 1 contributes everywhere, image 2 nowhere and image 3 only at the last point.
      CALL gaussian_basis_fields_evaluate(basis, x - SPREAD(center, 2, nf), value, gradient)
      xp(:, nf) = x(:, nf) - center - MATMUL(cell, REAL(images(:, 3), dp))
      samples(:, :, 1) = 0.0_dp
      gs(:, :, :, 1) = 0.0_dp
      CALL gaussian_basis_fields_evaluate(basis, xp(:, nf:nf), samples(nf:nf, :, 1), gs(nf:nf, :, :, 1))
      CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, bloch, v, g, dv, dg, &
                                          reduced_k_response=dk, cutoff_squared=5.0_dp)
      phase = EXP(CMPLX(0.0_dp, 2*pi*DOT_PRODUCT(bloch, REAL(images(:, 3), dp)), dp))
      CALL check(MAXVAL(ABS(v - value - phase*samples(:, :, 1))), 'screened Gaussian Bloch sum')
      CALL check(MAXVAL(ABS(g - gradient - phase*gs(:, :, :, 1))), 'screened Gaussian Bloch gradient')
      phase = phase*CMPLX(0.0_dp, 2*pi*DOT_PRODUCT(dk, REAL(images(:, 3), dp)), dp)
      CALL check(MAXVAL(ABS(dv - phase*samples(:, :, 1))), 'screened Gaussian phase response')
      CALL check(MAXVAL(ABS(dg - phase*gs(:, :, :, 1))), 'screened Gaussian gradient phase response')
      CALL deallocate_gto_basis_set(basis)
   END SUBROUTINE check_gaussian_fields

! **************************************************************************************************
!> \brief ...
!> \param value ...
!> \param label ...
!> \param tolerance ...
! **************************************************************************************************
   SUBROUTINE check(value, label, tolerance)
      REAL(KIND=dp), INTENT(IN)                          :: value
      CHARACTER(LEN=*), INTENT(IN)                       :: label
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: tolerance

      REAL(KIND=dp)                                      :: tol

      tol = 2.e-12_dp
      IF (PRESENT(tolerance)) tol = tolerance
      max_error = MAX(max_error, value)
      IF (value > tol) THEN
         WRITE (*, *) TRIM(label), value, tol
         ERROR STOP 'Inverse primitive mismatch'
      END IF
   END SUBROUTINE check
END PROGRAM upf_inverse_unittest
