!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief USPP and PAW three-center corrections to k-point RI-RHO and RI-RS exchange.
!>        Bloch phases and exchange weights are applied in the native RI contraction.
! **************************************************************************************************
MODULE qs_upf_inverse_hfx
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE dbt_api,                         ONLY: dbt_finalize,&
                                              dbt_type
   USE gaussian_basis_fields,           ONLY: gaussian_basis_fields_evaluate,&
                                              gaussian_basis_fields_periodic
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE lebedev,                         ONLY: deallocate_lebedev_grids,&
                                              init_lebedev_grids,&
                                              lebedev_grid
   USE mathconstants,                   ONLY: gaussi,&
                                              twopi
   USE mathlib,                         ONLY: inv_3x3
   USE paw_exchange,                    ONLY: paw_valence_augmentation_init
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_atomic_overlap
   USE qs_upf_inverse_lattice,          ONLY: qs_upf_inverse_lattice_prepare
   USE qs_upf_inverse_ri,               ONLY: qs_upf_ri_angular_grid,&
                                              qs_upf_ri_integrate_q,&
                                              qs_upf_ri_q_matrix,&
                                              qs_upf_ri_screening,&
                                              qs_upf_ri_transfer_blocks
   USE qs_upf_inverse_types,            ONLY: qs_upf_exchange_ao,&
                                              qs_upf_inverse_scf_type,&
                                              qs_upf_inverse_type
   USE ri_rs_kp_orbitals_on_grid,       ONLY: ao_image_values_on_grid
   USE ri_rs_kp_types,                  ONLY: ri_rs_kp_type
   USE upf_radial_fields,               ONLY: upf_radial_fields_evaluate
   USE upf_types,                       ONLY: upf_radial_weights
   USE uspp_augmentation,               ONLY: uspp_augmentation_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: qs_upf_inverse_hfx_lattice_centers, qs_upf_inverse_hfx_lattice_tensor
   PUBLIC :: qs_upf_inverse_hfx_lattice_adjoint, qs_upf_inverse_hfx_lattice_gradient

   PUBLIC :: qs_upf_ri_rs_kp

   TYPE grid_fit_type
      TYPE(ri_rs_kp_type), POINTER :: rs => NULL()
      REAL(dp), ALLOCATABLE :: phi(:, :)
      COMPLEX(dp), ALLOCATABLE :: rhs(:, :, :)
   END TYPE grid_fit_type

   TYPE reconstruction_type
      INTEGER :: center = 0, image(3) = 0
      LOGICAL :: active = .FALSE., left_active = .FALSE.
      REAL(dp), ALLOCATABLE :: w(:, :), dw(:, :)
   END TYPE reconstruction_type

CONTAINS

! **************************************************************************************************
!> \brief Project the USPP or PAW change of the three-center integrals onto the RI-RS grid.
!> \param state Projectors and orbital representations at the k points
!> \param kinds Atomic data
!> \param rs RI-RS collocation grid and q mesh
!> \param eps_ppnl Accuracy of the general inverse on the lattice
!> \param correction Additional fit right-hand sides at the q points owned by this rank
! **************************************************************************************************
   SUBROUTINE qs_upf_ri_rs_kp(state, kinds, rs, eps_ppnl, correction)
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         TARGET                                          :: state
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(ri_rs_kp_type), POINTER                       :: rs
      REAL(dp), INTENT(IN)                               :: eps_ppnl
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: correction(:, :, :)

      COMPLEX(dp), POINTER                               :: coefficients(:, :, :)
      INTEGER                                            :: first_q, i, ia, ik, info, j, n, nao, nl, &
                                                            nq
      INTEGER, ALLOCATABLE                               :: cells(:, :), centers(:, :), indices(:), &
                                                            shifted(:, :)
      INTEGER, POINTER                                   :: images(:, :)
      REAL(dp), ALLOCATABLE                              :: phi(:, :)
      TYPE(dbt_type)                                     :: empty(0)
      TYPE(grid_fit_type)                                :: fit
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: bases(:)
      TYPE(qs_upf_inverse_type), POINTER                 :: frame

      frame => qs_upf_exchange_ao(state%bloch)
      IF (.NOT. frame%atom_local .AND. .NOT. state%lattice%ready) THEN
         CALL qs_upf_inverse_lattice_prepare(frame, state%lattice, eps_ppnl, info)
         IF (info /= 0) THEN
            CPABORT("Could not converge the lattice inverse for RI-RS exchange")
         END IF
      END IF
      fit%rs => rs
      ASSOCIATE (comm => rs%ri_rs%para_env)
         first_q = MODULO(comm%mepos - 1, comm%num_pe) + 1
         nq = COUNT(rs%local_index_of_q(first_q::comm%num_pe) > 0)
      END ASSOCIATE
      nl = rs%ri_rs%n_grid_points
      ALLOCATE (fit%rhs(nl, rs%n_RI, nq), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
      IF (nq > 0) THEN
         ! Keep only AO images with support on the collocation grid.
         nao = rs%n_ao
         ALLOCATE (phi(nl, nao), indices(SIZE(rs%ao_image_cells, 2)))
         n = 0
         DO i = 1, SIZE(indices)
            CALL ao_image_values_on_grid(rs, rs%ri_rs%grid_points, i, phi)
            IF (ALL(phi == 0.0_dp)) CYCLE
            n = n + 1
            indices(n) = i
         END DO
         ALLOCATE (cells, SOURCE=rs%ao_image_cells(:, indices(:n)))
         ALLOCATE (fit%phi(nao*n, nl))
         DO i = 1, n
            CALL ao_image_values_on_grid(rs, rs%ri_rs%grid_points, indices(i), phi)
            fit%phi((i - 1)*nao + 1:i*nao, :) = TRANSPOSE(phi)
         END DO
         ALLOCATE (bases(rs%ri_rs%n_atom), shifted(3, n*rs%ri_rs%n_atom))
         DO ia = 1, SIZE(bases)
            ik = rs%ri_rs%particle_set(ia)%atomic_kind%kind_number
            bases(ia)%gto_basis_set => rs%ri_rs%basis_set_RI(ik)%gto_basis_set
            j = (ia - 1)*n
            shifted(:, j + 1:j + n) = cells - SPREAD(state%bloch%native_cell_shifts(:, ia), 2, n)
         END DO
         NULLIFY (coefficients)
         images => frame%images
         IF (.NOT. frame%atom_local) THEN
            images => state%lattice%inverse%images
            coefficients => state%lattice%coefficients
         END IF
         CALL qs_upf_inverse_hfx_lattice_centers(images, shifted, centers)
         CALL lattice_integrals(frame, kinds, state%bloch%augmentation%kinds, bases, cells, cells, centers, empty, &
                                state%bloch%native_cell_shifts, rs%ri_rs%ri_metric, images, coefficients, fit=fit)
      END IF
      CALL MOVE_ALLOC(fit%rhs, correction)
   END SUBROUTINE qs_upf_ri_rs_kp

! **************************************************************************************************
!> \brief Contract transition densities with the Gaussian collocation values on both sides.
!>        For each grid row l the coefficients are phi_mu(r_l-R), for all AO images R at once.
!>        A physical auxiliary image T relative to reconstruction cell C has the Bloch phase
!>        of T+C plus the folding shift of its atom in the RI-RS basis.
!> \param frame Orbital geometry
!> \param kind Kind of the augmentation center
!> \param aug Ultrasoft or PAW valence products
!> \param sources Difference functions overlapping this center
!> \param bases Auxiliary bases by atom
!> \param ao_images Nonzero AO images on the grid
!> \param centers Physical reconstruction cells
!> \param shifts Integer atom folding vectors
!> \param metric Short-range fitting metric
!> \param fit Local q points and their fit right-hand sides
!> \param images General inverse coefficient translations
!> \param coefficients General inverse projector coefficients
! **************************************************************************************************
   SUBROUTINE fit_center(frame, kind, aug, sources, bases, ao_images, centers, shifts, metric, fit, images, coefficients)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kind
      TYPE(uspp_augmentation_type), INTENT(IN)           :: aug
      TYPE(reconstruction_type), INTENT(INOUT)           :: sources(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: bases(:)
      INTEGER, INTENT(IN)                                :: ao_images(:, :), centers(:, :), &
                                                            shifts(:, :)
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      TYPE(grid_fit_type), INTENT(INOUT)                 :: fit
      INTEGER, INTENT(IN), OPTIONAL                      :: images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients(:, :, :)

      COMPLEX(dp)                                        :: phase
      COMPLEX(dp), ALLOCATABLE                           :: aux(:, :), density(:, :, :)
      INTEGER                                            :: batch, c, first, hi, i, ia, ik, &
                                                            image(3), iq, ir, ix, iy, iz, j, l, &
                                                            last, lm, lo, lower(3), n, nang, nl, &
                                                            np, nq, nr, rule, site, slot, upper(3)
      INTEGER, ALLOCATABLE                               :: cells(:, :), cols(:, :, :)
      REAL(dp)                                           :: delta_radius, frac(3), hinv(3, 3), &
                                                            omega, radius, reach(3), shift(3), &
                                                            support
      REAL(dp), ALLOCATABLE                              :: field(:, :), local(:, :), &
                                                            moments_lm(:, :), points(:, :), &
                                                            profile(:, :), u(:, :), w(:, :), &
                                                            wa(:), wr(:), ylm(:, :)

      ia = frame%center_atoms(sources(1)%center)
      ik = frame%center_kinds(sources(1)%center)
      delta_radius = frame%delta_cache(ik)%radius
      nq = SIZE(aug%weighted_q, 1)
      radius = MAX(aug%r(nq), delta_radius)
      hinv = inv_3x3(frame%cell)
      nl = SIZE(fit%phi, 2)
      ALLOCATE (cols(3, SIZE(bases), 0:SIZE(ao_images, 2)), w(aug%nproj, nl))
      ASSOCIATE (pot => kind%sgp_potential%upf_data, rs => fit%rs)
         ALLOCATE (wr(SIZE(pot%r)))
         wr(:) = upf_radial_weights(pot)*pot%r**2
         nr = MAX(nq, COUNT(pot%r < delta_radius))
         DO site = 1, SIZE(bases)
            lo = rs%i_RI_start_from_atom(site)
            hi = rs%i_RI_end_from_atom(site)
            IF (hi < lo) CYCLE
            ASSOCIATE (basis => bases(site)%gto_basis_set)
               CALL auto_ri_contraction_of_atom(rs%auto_ri, site, u)
               CALL qs_upf_ri_screening(basis, metric, support, omega)
               CALL qs_upf_ri_angular_grid(kind, basis, aug, rule, wa, ylm)
               nang = SIZE(wa)
               ALLOCATE (moments_lm(SIZE(ylm, 2), nl))
               shift = frame%positions(:, ia) - frame%positions(:, site)
               frac = MATMUL(hinv, shift)
               reach = (radius + support)*NORM2(hinv, DIM=2)
               lower = CEILING(frac - reach)
               upper = FLOOR(frac + reach)
               n = 0
               IF (ANY(upper < lower)) THEN
                  DEALLOCATE (moments_lm)
                  CYCLE
               END IF
               ALLOCATE (cells(3, PRODUCT(upper - lower + 1)))
               DO iz = lower(3), upper(3)
               DO iy = lower(2), upper(2)
               DO ix = lower(1), upper(1)
                  image = [ix, iy, iz]
                  IF (NORM2(shift - MATMUL(frame%cell, REAL(image, dp))) > radius + support) CYCLE
                  n = n + 1
                  cells(:, n) = image
               END DO
               END DO
               END DO
               ! Bound the auxiliary values and the rows of the fit to about 64 MiB or one shell.
               batch = MAX(1, (4*1024*1024)/nang/(basis%nsgf + nl*(1 + SIZE(fit%rhs, 3))))
               DO first = 1, nr, batch
                  last = MIN(nr, first + batch - 1)
                  np = (last - first + 1)*nang
                  ALLOCATE (points(3, np), profile(np, nl), density(np, nl, SIZE(fit%rhs, 3)), aux(np, basis%nsgf))
                  DO ir = first, last
                     i = (ir - first)*nang
                     points(:, i + 1:i + nang) = pot%r(ir)*lebedev_grid(rule)%r
                  END DO
                  density = 0.0_dp
                  DO c = 1, SIZE(centers, 2)
                     DO j = 1, SIZE(bases)
                        cols(:, j, 1:) = ao_images - SPREAD(centers(:, c) + shifts(:, j), 2, SIZE(ao_images, 2))
                     END DO
                     cols(:, :, 0) = cols(:, :, 1)
                     CALL project(frame, cols, sources(1), images, coefficients)
                     IF (.NOT. sources(1)%active) CYCLE
                     w(:, :) = MATMUL(sources(1)%w(:, rs%n_ao + 1:), fit%phi)
                     IF (ALL(w == 0.0_dp)) CYCLE
                     DO j = 2, SIZE(sources)
                        CALL project(frame, cols, sources(j), images, coefficients)
                     END DO
                     profile = 0.0_dp
                     DO ir = first, last
                        i = (ir - first)*nang
                        ASSOCIATE (rho => profile(i + 1:i + nang, :))
                           IF (ir <= nq) THEN
                              DO l = 0, aug%lmax
                                 DO lm = l*l + 1, (l + 1)**2
                                    moments_lm(lm, :) = SUM(w*MATMUL(qs_upf_ri_q_matrix(aug, ir, l, lm), w), DIM=1)
                                 END DO
                              END DO
                              rho = MATMUL(ylm, moments_lm)
                           END IF
                           IF (.NOT. frame%direct .AND. pot%r(ir) < delta_radius) THEN
                              CALL transition_fields(frame, sources, cols, points(:, i + 1:i + nang), field, local)
                              rho = rho + SPREAD(2.0_dp*wr(ir)*wa, 2, nl)*MATMUL(local, w)* &
                                    MATMUL(field(:, rs%n_ao + 1:), fit%phi)
                           END IF
                        END ASSOCIATE
                     END DO
                     DO iq = 1, rs%nkp
                        slot = rs%local_index_of_q(iq)
                        IF (slot == 0 .OR. MODULO(iq, rs%ri_rs%para_env%num_pe) /= rs%ri_rs%para_env%mepos) CYCLE
                        phase = EXP(gaussi*twopi*DOT_PRODUCT(rs%qpoints%xkp(:, iq), REAL(centers(:, c) + shifts(:, site), dp)))
                        density(:, :, slot) = density(:, :, slot) + phase*profile
                     END DO
                  END DO
                  points(:, :) = points + SPREAD(frame%positions(:, ia), 2, np)
                  DO iq = 1, rs%nkp
                     slot = rs%local_index_of_q(iq)
                     IF (slot == 0 .OR. MODULO(iq, rs%ri_rs%para_env%num_pe) /= rs%ri_rs%para_env%mepos) CYCLE
                     CALL gaussian_basis_fields_periodic(basis, points, frame%positions(:, site), frame%cell, cells(:, :n), &
                                                         rs%qpoints%xkp(:, iq), aux, cutoff_squared=support**2, omega=omega)
                     fit%rhs(:, lo:hi, slot) = fit%rhs(:, lo:hi, slot) + MATMUL(TRANSPOSE(density(:, :, slot)), MATMUL(aux, u))
                  END DO
                  DEALLOCATE (points, profile, density, aux)
               END DO
               DEALLOCATE (cells, moments_lm)
            END ASSOCIATE
         END DO
      END ASSOCIATE
   END SUBROUTINE fit_center

! **************************************************************************************************
!> \brief Enclose every retained reconstruction center for the left and right physical AO images.
!> \param coefficient_images Retained physical coefficient domain.
!> \param ao_images Right AO translations relative to the left reference cell.
!> \param center_images New rectangular enclosure of -D and R-D.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_centers(coefficient_images, ao_images, center_images)
      INTEGER, INTENT(IN)                                :: coefficient_images(:, :), ao_images(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: center_images(:, :)

      INTEGER                                            :: axis, image, ix, iy, iz, lower(3), &
                                                            upper(3)

      CPASSERT(SIZE(coefficient_images, 1) == 3 .AND. SIZE(coefficient_images, 2) > 0)
      CPASSERT(SIZE(ao_images, 1) == 3 .AND. SIZE(ao_images, 2) > 0)
      DO axis = 1, 3
         lower(axis) = MIN(-MAXVAL(coefficient_images(axis, :)), &
                           MINVAL(ao_images(axis, :)) - MAXVAL(coefficient_images(axis, :)))
         upper(axis) = MAX(-MINVAL(coefficient_images(axis, :)), &
                           MAXVAL(ao_images(axis, :)) - MINVAL(coefficient_images(axis, :)))
      END DO
      ALLOCATE (center_images(3, PRODUCT(upper - lower + 1)))
      image = 0
      DO iz = lower(3), upper(3)
      DO iy = lower(2), upper(2)
      DO ix = lower(1), upper(1)
         image = image + 1
         center_images(:, image) = [ix, iy, iz]
      END DO
      END DO
      END DO
   END SUBROUTINE qs_upf_inverse_hfx_lattice_centers

! **************************************************************************************************
!> \brief Add original transition corrections to physical AO image tensors before local RI fitting.
!>        Auxiliary sites are stacked by cell and then by atom, in the native RI order. AO images
!>        retain the supplied order. Reconstruction images are summed before any owner filtering.
!>        The common frame supplies original radial fields and geometry, never its Bloch-summed W.
!> \param frame Original basis and geometry for DIRECT, INVERSE_1C or general INVERSE.
!> \param kinds Atomic data.
!> \param augmentation Ultrasoft transition densities.
!> \param auxiliary_bases Native per-atom RI bases.
!> \param auxiliary_images Integer RI cells in native stacked order.
!> \param ao_images Integer right AO cells corresponding to tensors.
!> \param center_images Original reconstruction cells.
!> \param tensors Unfiltered (RI,AO0,AOR) tensors, including initially absent Gaussian blocks.
!> \param metric Native RI fitting metric.
!> \param coefficient_images Coupled physical translations, required for general INVERSE.
!> \param coupled_coefficients Full projector/AO W_Q in coefficient-image order.
!> \param native_cell_shifts Native atom-folding vectors for the RI image indices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_tensor(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, &
                                                ao_images, center_images, tensors, metric, &
                                                coefficient_images, coupled_coefficients, native_cell_shifts)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      INTEGER, INTENT(IN)                                :: auxiliary_images(:, :), ao_images(:, :), &
                                                            center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: tensors(:)
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :)
      INTEGER, INTENT(IN)                                :: native_cell_shifts(:, :)

      INTEGER                                            :: i

      CALL lattice_integrals(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, ao_images, center_images, &
                             tensors, native_cell_shifts, metric, coefficient_images, coupled_coefficients)
      DO i = 1, SIZE(tensors)
         CALL dbt_finalize(tensors(i))
      END DO
   END SUBROUTINE qs_upf_inverse_hfx_lattice_tensor

! **************************************************************************************************
!> \brief Transpose complete physical RI covectors into shared coefficients and explicit geometry.
!>        Outputs are replicated on the tensor communicator. Auxiliary centers follow their atoms
!>        and actual lattice translations. The caller reduces coefficient covectors across RI
!>        subgroups before differentiating their common defining quadrature. Native Gaussian,
!>        fitting-metric and bump derivatives are separate.
!> \param frame Original common physical geometry and reconstruction data.
!> \param kinds Atomic data.
!> \param augmentation Ultrasoft transition densities.
!> \param auxiliary_bases Native per-atom RI bases.
!> \param auxiliary_images RI cells in the forward cell/atom ordering.
!> \param ao_images Right AO cells in covector ordering.
!> \param center_images Complete reconstruction centers used in the forward tensor.
!> \param covectors Complete native energy derivatives in (RI,AO0,AOR) order.
!> \param coefficient_images Retained shared physical coefficient domain.
!> \param coupled_coefficients Prepared common coefficient sequence.
!> \param coefficients_covector New derivative of the shared coefficient sequence.
!> \param atom_geometry New explicit positive native Cartesian energy gradient.
!> \param cell_geometry New explicit cell-vector gradient at fixed Cartesian atoms.
!> \param metric Native RI fitting metric.
!> \param native_cell_shifts Native atom-folding vectors for the RI image indices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_adjoint(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, &
                                                 ao_images, center_images, covectors, coefficient_images, &
                                                 coupled_coefficients, coefficients_covector, atom_geometry, cell_geometry, &
                                                 metric, native_cell_shifts)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      INTEGER, INTENT(IN)                                :: auxiliary_images(:, :), ao_images(:, :), &
                                                            center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: covectors(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: coefficients_covector(:, :, :)
      REAL(dp), INTENT(OUT)                              :: atom_geometry(:, :), cell_geometry(3, 3)
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      INTEGER, INTENT(IN)                                :: native_cell_shifts(:, :)

      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      IF (PRESENT(coefficients_covector)) coefficients_covector = 0.0_dp
      CALL lattice_integrals(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, ao_images, center_images, &
                             covectors, native_cell_shifts, metric, coefficient_images, coupled_coefficients, &
                             coefficients_covector, atom_geometry, cell_geometry)
      IF (PRESENT(coefficients_covector)) CALL covectors(1)%pgrid%mp_comm_2d%sum(coefficients_covector)
      CALL covectors(1)%pgrid%mp_comm_2d%sum(atom_geometry)
      CALL covectors(1)%pgrid%mp_comm_2d%sum(cell_geometry)
   END SUBROUTINE qs_upf_inverse_hfx_lattice_adjoint

! **************************************************************************************************
!> \brief Contract complete physical AO image covectors with original transition geometry responses.
!>        The native owner supplies the derivative before restricting Gaussian derivative blocks,
!>        including local RI inverse, bump, density, spin and exchange weights. The same cell/atom
!>        auxiliary ordering and complete center sums as in the forward tensor are retained.
!>        The analytic DIRECT or INVERSE_1C projection response is included. Fitting-metric and
!>        ordinary Gaussian derivatives remain native. Outputs are summed once and replicated
!>        on the supplied tensor communicator, which may be a native RI subgroup.
!> \param frame Original atom-local reconstruction and physical geometry.
!> \param kinds Atomic data.
!> \param augmentation Ultrasoft transition densities.
!> \param auxiliary_bases Native per-atom RI bases.
!> \param auxiliary_images RI cells in the forward cell/atom ordering.
!> \param ao_images Right AO cells in covector ordering.
!> \param center_images Original reconstruction cells used for the forward tensor.
!> \param covectors Complete native energy derivatives in (RI,AO0,AOR) order.
!> \param atom_gradient Replicated positive Cartesian energy gradients.
!> \param strain_gradient Optional replicated affine-strain gradient, with atoms moving with the cell.
!> \param metric Native RI fitting metric.
!> \param native_cell_shifts Native atom-folding vectors for the RI image indices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_gradient(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, &
                                                  ao_images, center_images, covectors, atom_gradient, strain_gradient, metric, &
                                                  native_cell_shifts)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      INTEGER, INTENT(IN)                                :: auxiliary_images(:, :), ao_images(:, :), &
                                                            center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: covectors(:)
      REAL(dp), INTENT(OUT)                              :: atom_gradient(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: strain_gradient(3, 3)
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      INTEGER, INTENT(IN)                                :: native_cell_shifts(:, :)

      REAL(dp)                                           :: cell_geometry(3, 3)

      CPASSERT(frame%atom_local)
      CALL qs_upf_inverse_hfx_lattice_adjoint(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, &
                                              ao_images, center_images, covectors, atom_geometry=atom_gradient, &
                                              cell_geometry=cell_geometry, metric=metric, native_cell_shifts=native_cell_shifts)
      IF (PRESENT(strain_gradient)) THEN
         strain_gradient = MATMUL(atom_gradient, TRANSPOSE(frame%positions)) + &
                           MATMUL(cell_geometry, TRANSPOSE(frame%cell))
      END IF
   END SUBROUTINE qs_upf_inverse_hfx_lattice_gradient

! **************************************************************************************************
!> \brief Use the same image convention and quadrature for the forward and transposed maps.
!>        For center J the left AO, right AO and auxiliary images relative to the center
!>        are -J-nA, R-J-nB and S-J-nC. The n vectors fold the atoms into the native RI cell.
!> \param frame Reconstruction geometry.
!> \param kinds Atomic data.
!> \param augmentation Ultrasoft transition densities.
!> \param bases Auxiliary basis in atom order.
!> \param ri_images Native auxiliary images.
!> \param ao_images Native right orbital images.
!> \param centers Reconstruction images before folding.
!> \param tensors Three-center integrals or their energy derivatives.
!> \param shifts Integer atom folding vectors.
!> \param metric Native three-center fitting metric.
!> \param images Physical coefficient domain for the general inverse.
!> \param coefficients General inverse coefficients.
!> \param covector Derivative with respect to the general inverse coefficients.
!> \param atoms Cartesian derivatives.
!> \param cell Lattice-vector derivatives at fixed Cartesian positions.
!> \param fit Contract the transition integrals with RI-RS grid values instead of storing tensors.
! **************************************************************************************************
   SUBROUTINE lattice_integrals(frame, kinds, augmentation, bases, ri_images, ao_images, centers, tensors, shifts, metric, &
                                images, coefficients, covector, atoms, cell, fit)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: bases(:)
      INTEGER, INTENT(IN)                                :: ri_images(:, :), ao_images(:, :), &
                                                            centers(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: tensors(:)
      INTEGER, INTENT(IN)                                :: shifts(:, :)
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      INTEGER, INTENT(IN), OPTIONAL                      :: images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients(:, :, :)
      COMPLEX(dp), INTENT(INOUT), OPTIONAL               :: covector(:, :, :)
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: atoms(:, :), cell(3, 3)
      TYPE(grid_fit_type), INTENT(INOUT), OPTIONAL       :: fit

      INTEGER                                            :: aux_image(3), c, g, ia, ic, ik, ir, j, &
                                                            k, lower(3), nao, ngroup, nimg, nsite, &
                                                            nsource, offset, origin(3), other, &
                                                            site, upper(3)
      INTEGER, ALLOCATABLE                               :: cols(:, :, :), groups(:, :)
      LOGICAL                                            :: derivatives
      LOGICAL, ALLOCATABLE                               :: left(:)
      REAL(dp)                                           :: delta_radius, distance, omega, radius, &
                                                            support
      TYPE(reconstruction_type), ALLOCATABLE             :: sources(:)
      TYPE(uspp_augmentation_type), ALLOCATABLE, TARGET  :: paw(:)
      TYPE(uspp_augmentation_type), POINTER              :: aug

      derivatives = PRESENT(atoms)
      nao = SIZE(frame%coefficients, 2)
      nimg = SIZE(ao_images, 2)
      nsite = SIZE(bases)
      CPASSERT(ALL(SHAPE(shifts) == SHAPE(frame%positions)))
      CPASSERT(SIZE(shifts, 2) == nsite)
      CPASSERT(PRESENT(fit) .OR. SIZE(tensors) == nimg)
      CPASSERT(frame%atom_local .OR. (PRESENT(images) .AND. PRESENT(coefficients)))
      CPASSERT(.NOT. derivatives .OR. (frame%atom_local .NEQV. PRESENT(covector)))
      ALLOCATE (paw(SIZE(kinds)), cols(3, nsite, 0:nimg), groups(3, nsite), left(nao))
      ngroup = 0
      DO ia = 1, nsite
         IF (ANY(ALL(groups(:, :ngroup) == SPREAD(shifts(:, ia), 2, ngroup), DIM=1))) CYCLE
         ngroup = ngroup + 1
         groups(:, ngroup) = shifts(:, ia)
      END DO
      lower = MINVAL(centers, DIM=2)
      upper = MAXVAL(centers, DIM=2)
      CALL init_lebedev_grids()
      DO c = 1, SIZE(frame%center_atoms)
         ik = frame%center_kinds(c)
         ia = frame%center_atoms(c)
         aug => augmentation(ik)
         ASSOCIATE (pot => kinds(ik)%sgp_potential)
            IF (pot%upf_data%is_paw) THEN
               IF (paw(ik)%nproj == 0) CALL paw_valence_augmentation_init(pot%upf_data, pot%upf_projectors, paw(ik))
               aug => paw(ik)
            END IF
         END ASSOCIATE
         IF (aug%nproj == 0) CYCLE
         delta_radius = frame%delta_cache(ik)%radius
         radius = MAX(aug%r(SIZE(aug%weighted_q, 1)), delta_radius)
         ! Only the general inverse has overlapping reconstruction spheres.
         ALLOCATE (sources(1 + MERGE(0, SIZE(frame%center_atoms)*SIZE(frame%images, 2), frame%atom_local)))
         nsource = 1
         sources(1)%center = c
         sources(1)%image = 0
         IF (.NOT. frame%atom_local) THEN
            DO other = 1, SIZE(frame%center_atoms)
               DO j = 1, SIZE(frame%images, 2)
                  IF (other == c .AND. ALL(frame%images(:, j) == 0)) CYCLE
                  distance = NORM2(frame%positions(:, ia) - frame%positions(:, frame%center_atoms(other)) &
                                   - MATMUL(frame%cell, REAL(frame%images(:, j), dp)))
                  IF (distance >= delta_radius + frame%delta_cache(frame%center_kinds(other))%radius) CYCLE
                  nsource = nsource + 1
                  sources(nsource)%center = other
                  sources(nsource)%image = frame%images(:, j)
               END DO
            END DO
         END IF
         DO j = 1, nsource
            k = sources(j)%center
            ALLOCATE (sources(j)%w(frame%projector_last(k) - frame%projector_first(k) + 1, nao*(nimg + 1)))
            IF (derivatives) ALLOCATE (sources(j)%dw, MOLD=sources(j)%w)
         END DO
         IF (PRESENT(fit)) THEN
            CALL fit_center(frame, kinds(ik), aug, sources(:nsource), bases, ao_images, centers, shifts, &
                            metric, fit, images, coefficients)
            DEALLOCATE (sources)
            CYCLE
         END IF
         DO g = 1, ngroup
            left = .NOT. frame%atom_local
            DO j = 1, nsite
               IF (ALL(shifts(:, j) == groups(:, g))) left(frame%ao_first(j):frame%ao_last(j)) = .TRUE.
            END DO
            DO ic = 1, SIZE(centers, 2)
               origin = centers(:, ic) - groups(:, g)
               IF (.NOT. frame%atom_local) THEN
                  ! A retained coefficient image can occur on either side of the AO pair.
                  ! Visit the union of the shifted enclosures once, including right-only images.
                  DO j = 1, g - 1
                     IF (ALL(origin + groups(:, j) >= lower) .AND. ALL(origin + groups(:, j) <= upper)) EXIT
                  END DO
                  IF (j < g) CYCLE
               END IF
               DO j = 1, nsite
                  cols(:, j, 0) = -origin - shifts(:, j)
                  cols(:, j, 1:) = ao_images + SPREAD(cols(:, j, 0), 2, nimg)
               END DO
               DO j = 1, nsource
                  CALL project(frame, cols, sources(j), images, coefficients)
               END DO
               IF (.NOT. sources(1)%active) CYCLE
               ! A right-image projector can contribute only if a left projector or Gaussian
               ! reaches this sphere. Use the same support as moments, including derivatives.
               IF (.NOT. ANY(sources(:nsource)%left_active)) THEN
                  IF (frame%direct) CYCLE
                  DO j = 1, nsite
                     IF (.NOT. left(frame%ao_first(j))) CYCLE
                     distance = NORM2(frame%positions(:, ia) - frame%positions(:, j) - MATMUL(frame%cell, REAL(cols(:, j, 0), dp)))
                     IF (distance <= delta_radius + 2.0_dp*frame%bases(j)%gto_basis_set%kind_radius) EXIT
                  END DO
                  IF (j > nsite) CYCLE
               END IF
               ! A vanishing coefficient can have a nonzero derivative in the inverse representation.
               IF (.NOT. derivatives .OR. frame%direct) THEN
                  IF (ALL(sources(1)%w == 0.0_dp)) CYCLE
               END IF
               offset = 0
               DO ir = 1, SIZE(ri_images, 2)
                  DO site = 1, nsite
                     aux_image = ri_images(:, ir) - origin - shifts(:, site)
                     distance = NORM2(frame%positions(:, ia) - frame%positions(:, site) - MATMUL(frame%cell, REAL(aux_image, dp)))
                     ASSOCIATE (basis => bases(site)%gto_basis_set)
                        CALL qs_upf_ri_screening(basis, metric, support, omega)
                        IF (distance <= radius + support) THEN
                           CALL site_integrals(frame, kinds(ik), aug, sources(:nsource), cols, left, site, aux_image, basis, &
                                               tensors, offset, atoms, cell, support, omega)
                        END IF
                        offset = offset + basis%nsgf
                     END ASSOCIATE
                  END DO
               END DO
               IF (derivatives) THEN
                  DO j = 1, nsource
                     CALL project(frame, cols, sources(j), images, coefficients, covector, atoms, cell)
                  END DO
               END IF
            END DO
         END DO
         DEALLOCATE (sources)
      END DO
      CALL deallocate_lebedev_grids()
   END SUBROUTINE lattice_integrals

! **************************************************************************************************
!> \brief Project onto a single physical image or apply the transpose to its energy derivative.
!> \param frame Orbital and projector representation.
!> \param cols Physical images of the AO columns.
!> \param source Projector overlaps and their derivatives.
!> \param images Physical coefficient domain.
!> \param coefficients General inverse coefficients.
!> \param covector General inverse coefficient derivatives.
!> \param atoms Cartesian derivatives.
!> \param cell Lattice-vector derivatives at fixed atoms.
! **************************************************************************************************
   SUBROUTINE project(frame, cols, source, images, coefficients, covector, atoms, cell)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: cols(:, :, 0:)
      TYPE(reconstruction_type), INTENT(INOUT)           :: source
      INTEGER, INTENT(IN), OPTIONAL                      :: images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients(:, :, :)
      COMPLEX(dp), INTENT(INOUT), OPTIONAL               :: covector(:, :, :)
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: atoms(:, :), cell(3, 3)

      COMPLEX(dp), ALLOCATABLE                           :: gradient(:, :, :), val(:, :)
      INTEGER                                            :: atom, axis, b, c, first, hi, i, ik, &
                                                            image(3, 1), last, lo, nao, p, q, t
      REAL(dp)                                           :: total

      c = source%center
      ik = frame%center_kinds(c)
      atom = frame%center_atoms(c)
      p = frame%projector_first(c)
      q = frame%projector_last(c)
      nao = SIZE(frame%coefficients, 2)
      IF (.NOT. PRESENT(atoms)) THEN
         source%active = .FALSE.
         source%left_active = .FALSE.
         source%w = 0.0_dp
         IF (ALLOCATED(source%dw)) source%dw = 0.0_dp
      END IF
      DO b = 1, SIZE(frame%bases)
         first = frame%ao_first(b)
         last = frame%ao_last(b)
         IF (frame%atom_local) THEN
            ALLOCATE (val(q - p + 1, last - first + 1))
            IF (PRESENT(atoms)) ALLOCATE (gradient(q - p + 1, last - first + 1, 3))
         END IF
         DO i = 0, UBOUND(cols, 3)
            lo = first + i*nao
            hi = last + i*nao
            image(:, 1) = cols(:, b, i) - source%image
            IF (frame%atom_local) THEN
               ASSOCIATE (basis => frame%bases(b)%gto_basis_set, hard => frame%atomic_cache(ik)%hard)
                  IF (NORM2(frame%positions(:, b) - frame%positions(:, atom) + MATMUL(frame%cell, REAL(image(:, 1), dp))) > &
                      2.0_dp*MAXVAL(basis%set_radius) + hard%radius) CYCLE
                  source%active = .TRUE.
                  IF (i == 0) source%left_active = .TRUE.
               END ASSOCIATE
            ELSE
               DO t = 1, SIZE(images, 2)
                  IF (ANY(images(:, t) /= image(:, 1))) CYCLE
                  source%active = .TRUE.
                  IF (i == 0) source%left_active = .TRUE.
                  IF (PRESENT(atoms)) THEN
                     covector(p:q, first:last, t) = covector(p:q, first:last, t) + source%dw(:, lo:hi)
                  ELSE
                     source%w(:, lo:hi) = REAL(coefficients(p:q, first:last, t), dp)
                  END IF
                  EXIT
               END DO
            END IF
            IF (.NOT. frame%atom_local) CYCLE
            IF (PRESENT(atoms)) THEN
               IF (ALL(source%dw(:, lo:hi) == 0.0_dp)) CYCLE
               CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(ik)%hard, &
                                                  frame%positions(:, atom), frame%positions(:, b), frame%cell, image, &
                                                  [0.0_dp, 0.0_dp, 0.0_dp], val, gradient=gradient)
               DO axis = 1, 3
                  total = SUM(REAL(gradient(:, :, axis), dp)*source%dw(:, lo:hi))
                  atoms(axis, b) = atoms(axis, b) + total
                  atoms(axis, atom) = atoms(axis, atom) - total
                  cell(axis, :) = cell(axis, :) + total*REAL(image(:, 1), dp)
               END DO
            ELSE
               CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(ik)%hard, &
                                  frame%positions(:, atom), frame%positions(:, b), frame%cell, image, [0.0_dp, 0.0_dp, 0.0_dp], val)
               source%w(:, lo:hi) = REAL(val, dp)
            END IF
         END DO
         IF (ALLOCATED(val)) DEALLOCATE (val)
         IF (ALLOCATED(gradient)) DEALLOCATE (gradient)
      END DO
   END SUBROUTINE project

! **************************************************************************************************
!> \brief Factor the correction into W_L^T H_R + H_L^T W_R, with one moment H per AO image.
!>        For each auxiliary function A, H = Q[A] W/2 + integral A Delta (Delta W/2 - G).
!>        The first Delta is local to this sphere. The second includes all overlapping centers.
!> \param frame Reconstruction geometry.
!> \param kind Atomic data of the integration center.
!> \param aug USPP Q or PAW valence products.
!> \param sources Projectors for this sphere and its overlapping neighbors.
!> \param cols Physical images in native AO order.
!> \param left Left columns sharing the same folding vector.
!> \param site Auxiliary atom.
!> \param image Physical image of the auxiliary atom.
!> \param basis Auxiliary Gaussian basis.
!> \param tensors Native tensors or their energy derivatives.
!> \param offset First auxiliary index minus one.
!> \param atoms Cartesian derivatives.
!> \param cell Lattice-vector derivatives at fixed atoms.
!> \param support Integration radius of the auxiliary basis.
!> \param omega Short-range fitting parameter.
! **************************************************************************************************
  SUBROUTINE site_integrals(frame, kind, aug, sources, cols, left, site, image, basis, tensors, offset, atoms, cell, support, omega)
     TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
     TYPE(qs_kind_type), INTENT(IN)                     :: kind
     TYPE(uspp_augmentation_type), INTENT(IN)           :: aug
     TYPE(reconstruction_type), INTENT(INOUT)           :: sources(:)
     INTEGER, INTENT(IN)                                :: cols(:, :, 0:)
     LOGICAL, INTENT(IN)                                :: left(:)
     INTEGER, INTENT(IN)                                :: site, image(3)
     TYPE(gto_basis_set_type), INTENT(IN)               :: basis
     TYPE(dbt_type), INTENT(INOUT)                      :: tensors(:)
     INTEGER, INTENT(IN)                                :: offset
     REAL(dp), INTENT(INOUT), OPTIONAL                  :: atoms(:, :), cell(3, 3)
     REAL(dp), INTENT(IN)                               :: support, omega

     INTEGER, PARAMETER                                 :: batch_words = 8*1024*1024

     INTEGER                                            :: a, atom, axis, batch, first, hi, i, ir, &
                                                           j, last, lo, nang, nao, naux, ncol, np, &
                                                           nq, rule
     LOGICAL                                            :: derivatives, has_block
     REAL(dp)                                           :: radius, response, shift(3)
     REAL(dp), ALLOCATABLE :: aux(:, :), daux(:, :), dh(:, :, :), dq(:, :, :), fields(:, :), &
        grads(:, :, :), h(:, :, :), points(:, :), qaux(:, :, :), slice(:, :, :), wa(:), wr(:), &
        ylm(:, :)

      atom = frame%center_atoms(sources(1)%center)
      radius = frame%delta_cache(frame%center_kinds(sources(1)%center))%radius
      derivatives = PRESENT(atoms)
      nao = SIZE(left)
      ncol = SIZE(sources(1)%w, 2)
      np = aug%nproj
      nq = SIZE(aug%weighted_q, 1)
      batch = MAX(1, MIN(batch_words/nao/nao, batch_words/np/ncol))
      CALL qs_upf_ri_angular_grid(kind, basis, aug, rule, wa, ylm)
      nang = lebedev_grid(rule)%n
      shift = frame%positions(:, atom) - frame%positions(:, site) - MATMUL(frame%cell, REAL(image, dp))
      ALLOCATE (points(3, nang), fields(nang, basis%nsgf))
      IF (derivatives) ALLOCATE (grads(nang, basis%nsgf, 3))
      ASSOCIATE (directions => lebedev_grid(rule)%r, pot => kind%sgp_potential%upf_data, w => sources(1)%w)
         ALLOCATE (wr(SIZE(pot%r)))
         wr(:) = upf_radial_weights(pot)*pot%r**2
         DO first = 1, basis%nsgf, batch
            last = MIN(first + batch - 1, basis%nsgf)
            naux = last - first + 1
            ALLOCATE (slice(nao, nao, naux), h(np, ncol, naux), qaux(np, np, naux), SOURCE=0.0_dp)
            ALLOCATE (aux(nang, naux))
            IF (derivatives) THEN
               has_block = .FALSE.
               ALLOCATE (dh(np, ncol, naux), dq(np, np, naux), daux(nang, naux), SOURCE=0.0_dp)
               DO i = 1, SIZE(tensors)
                  lo = i*nao + 1
                  hi = lo + nao - 1
                  slice = 0.0_dp
                  CALL qs_upf_ri_transfer_blocks(tensors(i), slice, offset + first - 1, .TRUE.)
                  DO j = 1, nao
                     IF (.NOT. left(j)) slice(j, :, :) = 0.0_dp
                  END DO
                  IF (ALL(slice == 0.0_dp)) CYCLE
                  has_block = .TRUE.
                  DO a = 1, naux
                     dh(:, lo:hi, a) = MATMUL(w(:, :nao), slice(:, :, a))
                     dh(:, :nao, a) = dh(:, :nao, a) + MATMUL(w(:, lo:hi), TRANSPOSE(slice(:, :, a)))
                  END DO
               END DO
               ! A zero derivative tensor on this rank needs no radial quadrature.
               IF (.NOT. has_block) THEN
                  DEALLOCATE (slice, h, qaux, aux, dh, dq, daux)
                  CYCLE
               END IF
               DO a = 1, naux
                  dq(:, :, a) = 0.5_dp*MATMUL(dh(:, :, a), TRANSPOSE(w))
               END DO
            END IF
            DO ir = 1, SIZE(pot%r)
               IF (ir > nq .AND. pot%r(ir) >= radius) EXIT
               IF (ABS(NORM2(shift) - pot%r(ir)) > support) CYCLE
               points(:, :) = pot%r(ir)*directions
               CALL gaussian_basis_fields_evaluate(basis, points + SPREAD(shift, 2, nang), fields, gradient=grads, &
                                                   cutoff_squared=support**2, omega=omega)
               aux(:, :) = fields(:, first:last)
               CALL qs_upf_ri_integrate_q(aug, ir, ylm, aux, qaux, dq, daux)
               IF (.NOT. frame%direct .AND. pot%r(ir) < radius) THEN
                  CALL moments(frame, sources, cols, points, wa*wr(ir), aux, h, dh, daux, atoms, cell)
               END IF
               IF (derivatives) THEN
                  DO axis = 1, 3
                     response = SUM(daux*grads(:, first:last, axis))
                     atoms(axis, atom) = atoms(axis, atom) + response
                     atoms(axis, site) = atoms(axis, site) - response
                     cell(axis, :) = cell(axis, :) - response*REAL(image, dp)
                  END DO
               END IF
            END DO
            DO a = 1, naux
               h(:, :, a) = h(:, :, a) + 0.5_dp*MATMUL(qaux(:, :, a), w)
               IF (derivatives) sources(1)%dw(:, :) = sources(1)%dw + 0.5_dp*MATMUL(TRANSPOSE(qaux(:, :, a)), dh(:, :, a))
            END DO
            DO i = 1, SIZE(tensors)
               lo = i*nao + 1
               hi = lo + nao - 1
               IF (derivatives) THEN
                  slice = 0.0_dp
                  CALL qs_upf_ri_transfer_blocks(tensors(i), slice, offset + first - 1, .TRUE.)
                  DO j = 1, nao
                     IF (.NOT. left(j)) slice(j, :, :) = 0.0_dp
                  END DO
                  DO a = 1, naux
                     sources(1)%dw(:, lo:hi) = sources(1)%dw(:, lo:hi) + MATMUL(h(:, :nao, a), slice(:, :, a))
                     sources(1)%dw(:, :nao) = sources(1)%dw(:, :nao) + MATMUL(h(:, lo:hi, a), TRANSPOSE(slice(:, :, a)))
                  END DO
               ELSE
                  DO a = 1, naux
                     slice(:, :, a) = MATMUL(TRANSPOSE(w(:, :nao)), h(:, lo:hi, a)) + MATMUL(TRANSPOSE(h(:, :nao, a)), w(:, lo:hi))
                  END DO
                  DO j = 1, nao
                     IF (.NOT. left(j)) slice(j, :, :) = 0.0_dp
                  END DO
                  CALL qs_upf_ri_transfer_blocks(tensors(i), slice, offset + first - 1, .FALSE.)
               END IF
            END DO
            DEALLOCATE (slice, h, qaux, aux)
            IF (derivatives) DEALLOCATE (dh, dq, daux)
         END DO
      END ASSOCIATE
   END SUBROUTINE site_integrals

! **************************************************************************************************
!> \brief Return Delta of this center and Delta W/2 - G over all overlapping centers and AO images.
!> \param frame Geometry and radial functions
!> \param sources Reconstruction coefficients of overlapping centers
!> \param cols Physical AO images
!> \param points Cartesian displacements from the integration center
!> \param field Half the negative sum of soft and Gaussian orbital values
!> \param local Difference functions of the integration center
! **************************************************************************************************
   SUBROUTINE transition_fields(frame, sources, cols, points, field, local)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(reconstruction_type), INTENT(IN)              :: sources(:)
      INTEGER, INTENT(IN)                                :: cols(:, :, 0:)
      REAL(dp), INTENT(IN)                               :: points(:, :)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: field(:, :), local(:, :)

      INTEGER                                            :: atom, b, first, i, ik, j, last, nang, &
                                                            nao, np, origin
      REAL(dp)                                           :: radius, shift(3)
      REAL(dp), ALLOCATABLE                              :: delta(:, :), g(:, :)

      origin = frame%center_atoms(sources(1)%center)
      nang = SIZE(points, 2)
      nao = SIZE(frame%coefficients, 2)
      radius = NORM2(points(:, 1))
      ALLOCATE (field(nang, SIZE(sources(1)%w, 2)), SOURCE=0.0_dp)
      DO j = 1, SIZE(sources)
         ik = frame%center_kinds(sources(j)%center)
         atom = frame%center_atoms(sources(j)%center)
         shift = frame%positions(:, origin) - frame%positions(:, atom) - MATMUL(frame%cell, REAL(sources(j)%image, dp))
         np = SIZE(sources(j)%w, 1)
         ALLOCATE (delta(nang, np))
         DO i = 1, nang
            CALL upf_radial_fields_evaluate(frame%delta_cache(ik), points(:, i) + shift, delta(i, :))
         END DO
         field(:, :) = field + 0.5_dp*MATMUL(delta, sources(j)%w)
         IF (j == 1) CALL MOVE_ALLOC(delta, local)
         IF (ALLOCATED(delta)) DEALLOCATE (delta)
      END DO
      DO b = 1, SIZE(frame%bases)
         ASSOCIATE (basis => frame%bases(b)%gto_basis_set)
            ALLOCATE (g(nang, basis%nsgf))
            DO i = 0, UBOUND(cols, 3)
               shift = frame%positions(:, origin) - frame%positions(:, b) - MATMUL(frame%cell, REAL(cols(:, b, i), dp))
               IF (NORM2(shift) > radius + 2.0_dp*basis%kind_radius) CYCLE
               first = frame%ao_first(b) + i*nao
               last = frame%ao_last(b) + i*nao
               CALL gaussian_basis_fields_evaluate(basis, points + SPREAD(shift, 2, nang), g)
               field(:, first:last) = field(:, first:last) - g
            END DO
            DEALLOCATE (g)
         END ASSOCIATE
      END DO
   END SUBROUTINE transition_fields

! **************************************************************************************************
!> \brief Integrate the difference between the soft and Gaussian orbital products.
!>        The sphere moves rigidly with its atom. Only relative center positions enter.
!> \param frame Reconstruction geometry.
!> \param sources Projectors for all intersecting spheres.
!> \param cols Physical images in native AO order.
!> \param points Points relative to the integration center.
!> \param weights Radial and angular quadrature.
!> \param aux Auxiliary Gaussian values.
!> \param h Accumulated projector moments.
!> \param dh Derivative with respect to the moments.
!> \param daux Derivative with respect to auxiliary Gaussian values.
!> \param atoms Cartesian derivatives.
!> \param cell Lattice-vector derivatives at fixed atoms.
! **************************************************************************************************
   SUBROUTINE moments(frame, sources, cols, points, weights, aux, h, dh, daux, atoms, cell)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(reconstruction_type), INTENT(INOUT)           :: sources(:)
      INTEGER, INTENT(IN)                                :: cols(:, :, 0:)
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:), aux(:, :)
      REAL(dp), INTENT(INOUT)                            :: h(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: dh(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: daux(:, :)
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: atoms(:, :), cell(3, 3)

      INTEGER                                            :: a, atom, axis, b, first, i, ik, j, last, &
                                                            nang, nao, ncol, np, origin
      LOGICAL                                            :: derivatives
      REAL(dp)                                           :: radius, response, shift(3)
      REAL(dp), ALLOCATABLE :: delta(:, :), dg(:, :, :), direction(:, :), dw(:, :), field(:, :), &
         g(:, :), local(:, :), weighted(:, :), work(:, :)

      derivatives = PRESENT(atoms)
      origin = frame%center_atoms(sources(1)%center)
      nang = SIZE(points, 2)
      ncol = SIZE(h, 2)
      nao = SIZE(frame%coefficients, 2)
      radius = NORM2(points(:, 1))
      ALLOCATE (weighted(nang, SIZE(h, 1)))
      IF (derivatives) ALLOCATE (dW(nang, ncol), work(nang, ncol), SOURCE=0.0_dp)
      CALL transition_fields(frame, sources, cols, points, field, local)
      DO a = 1, SIZE(aux, 2)
         weighted(:, :) = local*SPREAD(weights*aux(:, a), 2, SIZE(local, 2))
         h(:, :, a) = h(:, :, a) + MATMUL(TRANSPOSE(weighted), field)
         IF (derivatives) THEN
            work(:, :) = MATMUL(local, dh(:, :, a))
            dw(:, :) = dw + work*SPREAD(weights*aux(:, a), 2, ncol)
            daux(:, a) = daux(:, a) + weights*SUM(field*work, DIM=2)
         END IF
      END DO
      IF (.NOT. derivatives) RETURN
      sources(1)%dw(:, :) = sources(1)%dw + 0.5_dp*MATMUL(TRANSPOSE(local), dw)
      DO j = 2, SIZE(sources)
         ik = frame%center_kinds(sources(j)%center)
         atom = frame%center_atoms(sources(j)%center)
         shift = frame%positions(:, origin) - frame%positions(:, atom) - MATMUL(frame%cell, REAL(sources(j)%image, dp))
         np = SIZE(sources(j)%w, 1)
         ALLOCATE (delta(nang, np), direction(3, np))
         DO i = 1, nang
            CALL upf_radial_fields_evaluate(frame%delta_cache(ik), points(:, i) + shift, delta(i, :), direction)
            DO axis = 1, 3
               response = 0.5_dp*DOT_PRODUCT(direction(axis, :), MATMUL(sources(j)%w, dw(i, :)))
               atoms(axis, origin) = atoms(axis, origin) + response
               atoms(axis, atom) = atoms(axis, atom) - response
               cell(axis, :) = cell(axis, :) - response*REAL(sources(j)%image, dp)
            END DO
         END DO
         sources(j)%dw(:, :) = sources(j)%dw + 0.5_dp*MATMUL(TRANSPOSE(delta), dw)
         DEALLOCATE (direction, delta)
      END DO
      DO b = 1, SIZE(frame%bases)
         ASSOCIATE (basis => frame%bases(b)%gto_basis_set)
            ALLOCATE (g(nang, basis%nsgf), dg(nang, basis%nsgf, 3))
            DO i = 0, UBOUND(cols, 3)
               shift = frame%positions(:, origin) - frame%positions(:, b) - MATMUL(frame%cell, REAL(cols(:, b, i), dp))
               IF (NORM2(shift) > radius + 2.0_dp*basis%kind_radius) CYCLE
               IF (b == origin .AND. ALL(cols(:, b, i) == 0)) CYCLE
               first = frame%ao_first(b) + i*nao
               last = frame%ao_last(b) + i*nao
               CALL gaussian_basis_fields_evaluate(basis, points + SPREAD(shift, 2, nang), g, gradient=dg)
               DO axis = 1, 3
                  response = -SUM(dw(:, first:last)*dg(:, :, axis))
                  atoms(axis, origin) = atoms(axis, origin) + response
                  atoms(axis, b) = atoms(axis, b) - response
                  cell(axis, :) = cell(axis, :) - response*REAL(cols(:, b, i), dp)
               END DO
            END DO
            DEALLOCATE (g, dg)
         END ASSOCIATE
      END DO
   END SUBROUTINE moments
END MODULE qs_upf_inverse_hfx
