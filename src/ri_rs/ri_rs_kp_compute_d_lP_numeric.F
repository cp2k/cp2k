!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Numerical integrals d_lP(R) for periodic RI-RS fitting.
!> \author Jan Wilhelm (with help of ChatGPT, GPT-6 Sol and GPT-6 Astra)
! **************************************************************************************************
MODULE ri_rs_kp_compute_d_lP_numeric
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp,&
                                              int_8,&
                                              int_size
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi
   USE mathlib,                         ONLY: gauss_legendre
   USE message_passing,                 ONLY: mp_comm_type
   USE omp_lib,                         ONLY: omp_in_parallel
   USE orbital_pointers,                ONLY: indco,&
                                              ncoset,&
                                              nso
   USE particle_types,                  ONLY: particle_type
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_kp_types,                  ONLY: ao_image_type,&
                                              d_lP_quadrature_grid_type,&
                                              radial_interpolation_type,&
                                              ri_rs_kp_type,&
                                              ri_rs_translation_map_type
   USE ri_rs_memory_budget,             ONLY: real_bytes
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_compute_d_lP_numeric'

   ! A radial moment tabulated at r_i² is used at r² only if α_max |r² - r_i²| <= eps_mesh_phase,
   ! with α_max the largest exponent of the Gaussians exp(-α r²) of the RI basis set.
   REAL(dp), PARAMETER :: eps_mesh_phase = 1.0E-8_dp
   ! Tolerance for integer lattice-metric ratios that allow tabulated radial moments.
   REAL(dp), PARAMETER :: eps_integer = 1.0E-10_dp
   ! Radial intervals of the tabulated bounds of the erfc RI potentials [bohr] and their number.
   REAL(dp), PARAMETER :: short_bound_spacing = 0.125_dp
   INTEGER, PARAMETER :: n_short_bounds = 1024
   ! Relative roundoff inflation of the tabulated potential bounds.
   REAL(dp), PARAMETER :: eps_bound_roundoff = 1.0E-10_dp
   ! Short-range radial grid in x = a r²: uniform spacing up to short_grid_switch, then
   ! geometric with ratio short_grid_ratio up to short_grid_xmax.
   REAL(dp), PARAMETER :: short_grid_spacing = 0.02_dp, short_grid_switch = 2.0_dp, &
                          short_grid_ratio = 1.01_dp, short_grid_xmax = 512.0_dp
   INTEGER, PARAMETER :: n_short_uniform = NINT(short_grid_switch/short_grid_spacing)
   ! Below this b = ω²/(a+ω²), far-field radial moments use the upward recurrence.
   REAL(dp), PARAMETER :: recurrence_b_max = 0.9_dp
   ! Radius [bohr] covered by the uniform-mesh radial moment tables.
   REAL(dp), PARAMETER :: mesh_table_radius = 40.0_dp
   REAL(dp), PARAMETER :: bytes_per_MiB = 1024.0_dp**2
   ! Largest batch of an MPI message and memory for the radial tables of all atoms.
   REAL(dp), PARAMETER :: message_batch_bytes = 32.0_dp*bytes_per_MiB, &
                          radial_table_budget = 256.0_dp*bytes_per_MiB

   PUBLIC :: compute_d_lP_cutoffs, d_lP_integration_accuracy, prepare_ao_images, &
             contract_selected_ri_potentials, tabulate_ri_potentials, write_ri_rs_progress, &
             map_cells_under_lattice_translations, ao_exponent_range, basis_exponent_range, &
             ri_potential_radii, weighted_ri_potential_gradients, sum_d_lP_R_over_mpi_ranks

CONTAINS

! **************************************************************************************************
!> \brief Automatic l/P cutoff from the overlap of the diffuse AO-field square and RI potential.
!>
!> Outside the metric cutoff sphere, conservative Gaussian envelopes are
!> f_l(r)² ~ exp[-α_AO |r-r_l|²], α_AO the most diffuse AO exponent of all kinds, and
!> v_PT(r) ~ exp[-α_RI (|r-R_PT|-r_c)²/2]. Maximizing their product over r gives
!> exp[-γ (|r_l-R_PT|-r_c)²], with 1/γ=1/α_AO+2/α_RI.
!> Both methods use the same EPS_FILTER-dependent lattice domain.
!> \param ri_rs_kp RI-RS k-point data
!> \param cutoffs cutoff radius |r_l - R_PT| of d_lP for the RI functions P of every atom
! **************************************************************************************************
   SUBROUTINE compute_d_lP_cutoffs(ri_rs_kp, cutoffs)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: cutoffs(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_d_lP_cutoffs'

      INTEGER                                            :: handle, iatom, ikind
      REAL(dp)                                           :: accuracy, ao_max, ao_min, ri_max, ri_min
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), POINTER                       :: particles(:)

      CALL timeset(routineN, handle)

      particles => ri_rs_kp%ri_rs%particle_set
      accuracy = d_lP_integration_accuracy(ri_rs_kp)
      ! The AO products at r_l contain the AOs of all atoms, not only those of the RI atom
      CALL ao_exponent_range(ri_rs_kp, ao_min, ao_max)
      ALLOCATE (cutoffs(ri_rs_kp%ri_rs%n_atom))
      DO iatom = 1, ri_rs_kp%ri_rs%n_atom
         ikind = particles(iatom)%atomic_kind%kind_number
         basis => ri_rs_kp%ri_rs%basis_set_RI(ikind)%gto_basis_set
         CALL basis_exponent_range(basis, ri_min, ri_max)
         cutoffs(iatom) = MAX(0.0_dp, ri_rs_kp%ri_rs%ri_metric%cutoff_radius) + &
                          SQRT(LOG(1.0_dp/accuracy)*(1.0_dp/ao_min + 2.0_dp/ri_min))
      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_d_lP_cutoffs

! **************************************************************************************************
!> \brief Sum the partial d_lP^T of the integration ranks; each rank keeps the l rows of its
!>        memory group for all its T cells.
!> For each batch of T cells, one all-to-all sends every rank its rows from all ranks, which the
!> receiving rank adds up: each rank sends and receives one partial array in total, all ranks
!> communicate and add at the same time, and no rank receives a full (l,P) plane.
!> \param comm Integration ranks that hold partial sums of the same T cells.
!> \param partial Partial sums indexed (l,P,T).
!> \param first_row First l row (index of partial) kept by this rank.
!> \param n_rows_kept Number of l rows kept by this rank.
!> \param rows Summed rows indexed (local l,P,T).
! **************************************************************************************************
   SUBROUTINE sum_d_lP_R_over_mpi_ranks(comm, partial, first_row, n_rows_kept, rows)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      REAL(dp), INTENT(IN)                               :: partial(:, :, :)
      INTEGER, INTENT(IN)                                :: first_row, n_rows_kept
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: rows(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sum_d_lP_R_over_mpi_ranks'

      INTEGER                                            :: block_cells, first_T, handle, ip, irank, &
                                                            it, last_T, n_cells, n_rows, nl, np, &
                                                            nranks, nt, position
      REAL(dp), ALLOCATABLE                              :: packed(:), received(:)
      INTEGER, DIMENSION(comm%num_pe)                    :: first_rows, last_rows, recv_counts, &
                                                            recv_offsets, send_counts, send_offsets

      CALL timeset(routineN, handle)

      nl = SIZE(partial, 1)
      np = SIZE(partial, 2)
      nt = SIZE(partial, 3)
      nranks = comm%num_pe
      CALL comm%allgather(first_row, first_rows)
      CALL comm%allgather(first_row + n_rows_kept - 1, last_rows)
      CPASSERT(first_rows(1) == 1 .AND. last_rows(nranks) == nl)
      ALLOCATE (rows(n_rows_kept, np, nt))
      IF (nranks == 1) THEN
         rows(:, :, :) = partial(:, :, :)
      ELSE IF (nl > 0 .AND. np > 0 .AND. nt > 0) THEN
         block_cells = MAX(1, MIN(nt, INT(message_batch_bytes/(real_bytes*REAL(nl, dp)*REAL(np, dp)))))
         IF (INT(nl, int_8)*INT(np, int_8)*INT(block_cells, int_8) > INT(HUGE(0), int_8)) THEN
            CPABORT('d_lP reduction block exceeds the MPI count range')
         END IF
         ALLOCATE (packed(nl*np*block_cells), received(n_rows_kept*np*block_cells*nranks))
         DO first_T = 1, nt, block_cells
            last_T = MIN(nt, first_T + block_cells - 1)
            n_cells = last_T - first_T + 1
            ! Destination blocks in rank order, each ordered (l,P,T) like rows.
            DO irank = 1, nranks
               n_rows = last_rows(irank) - first_rows(irank) + 1
               send_counts(irank) = n_rows*np*n_cells
               send_offsets(irank) = (first_rows(irank) - 1)*np*n_cells
               recv_counts(irank) = n_rows_kept*np*n_cells
               recv_offsets(irank) = (irank - 1)*n_rows_kept*np*n_cells
!$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) PRIVATE(it, ip, position) &
!$OMP             SHARED(first_T, last_T, np, n_rows, irank, first_rows, last_rows, partial, packed, send_offsets)
               DO it = first_T, last_T
                  DO ip = 1, np
                     position = send_offsets(irank) + ((it - first_T)*np + ip - 1)*n_rows
                     packed(position + 1:position + n_rows) = partial(first_rows(irank):last_rows(irank), ip, it)
                  END DO
               END DO
!$OMP END PARALLEL DO
            END DO
            CALL comm%alltoall(packed, send_counts, send_offsets, received, recv_counts, recv_offsets)
!$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) PRIVATE(it, ip, irank, position) &
!$OMP             SHARED(first_T, last_T, np, n_rows_kept, nranks, rows, received, recv_offsets)
            DO it = first_T, last_T
               DO ip = 1, np
                  rows(:, ip, it) = 0.0_dp
                  DO irank = 1, nranks
                     position = recv_offsets(irank) + ((it - first_T)*np + ip - 1)*n_rows_kept
                     rows(:, ip, it) = rows(:, ip, it) + received(position + 1:position + n_rows_kept)
                  END DO
               END DO
            END DO
!$OMP END PARALLEL DO
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE sum_d_lP_R_over_mpi_ranks

! **************************************************************************************************
!> \brief Return the smallest and largest positive AO primitive exponents for the grid heuristic.
!> \param ri_rs_kp ...
!> \param exponent_min ...
!> \param exponent_max ...
! **************************************************************************************************
   SUBROUTINE ao_exponent_range(ri_rs_kp, exponent_min, exponent_max)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(OUT)                              :: exponent_min, exponent_max

      INTEGER                                            :: ikind
      REAL(dp)                                           :: kind_max, kind_min

      exponent_min = HUGE(1.0_dp)
      exponent_max = 0.0_dp
      DO ikind = 1, SIZE(ri_rs_kp%ri_rs%basis_set_AO)
         IF (.NOT. ASSOCIATED(ri_rs_kp%ri_rs%basis_set_AO(ikind)%gto_basis_set)) CYCLE
         CALL basis_exponent_range(ri_rs_kp%ri_rs%basis_set_AO(ikind)%gto_basis_set, kind_min, &
                                   kind_max)
         exponent_min = MIN(exponent_min, kind_min)
         exponent_max = MAX(exponent_max, kind_max)
      END DO
   END SUBROUTINE ao_exponent_range

! **************************************************************************************************
!> \brief Accuracy of d_lP: the sparse-filter threshold EPS_FILTER.
!> \param ri_rs_kp ...
!> \return ...
! **************************************************************************************************
   FUNCTION d_lP_integration_accuracy(ri_rs_kp) RESULT(accuracy)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp)                                           :: accuracy

      IF (.NOT. ieee_is_finite(ri_rs_kp%eps_filter) .OR. &
          ri_rs_kp%eps_filter <= 0.0_dp .OR. ri_rs_kp%eps_filter >= 1.0_dp) THEN
         CPABORT('EPS_FILTER must be between zero and one for periodic RI-RS d_lP')
      END IF
      accuracy = ri_rs_kp%eps_filter
   END FUNCTION d_lP_integration_accuracy

! **************************************************************************************************
!> \brief Return the smallest and largest positive primitive exponent of one Gaussian basis.
!> \param basis ...
!> \param exponent_min ...
!> \param exponent_max ...
! **************************************************************************************************
   SUBROUTINE basis_exponent_range(basis, exponent_min, exponent_max)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(dp), INTENT(OUT)                              :: exponent_min, exponent_max

      INTEGER                                            :: ipgf, iset
      REAL(dp)                                           :: exponent

      CPASSERT(ASSOCIATED(basis))
      exponent_min = HUGE(1.0_dp)
      exponent_max = 0.0_dp
      DO iset = 1, basis%nset
         DO ipgf = 1, basis%npgf(iset)
            exponent = basis%zet(ipgf, iset)
            IF (exponent <= 0.0_dp) CYCLE
            exponent_min = MIN(exponent_min, exponent)
            exponent_max = MAX(exponent_max, exponent)
         END DO
      END DO
      IF (exponent_max <= 0.0_dp .OR. exponent_min == HUGE(1.0_dp)) THEN
         CPABORT('Gaussian basis set without positive primitive exponent')
      END IF

   END SUBROUTINE basis_exponent_range

! **************************************************************************************************
!> \brief Form each atom-local auxiliary potential's spherical coefficients just once.
!> Without AUTO_RI, the contraction U_Pp is the identity.
!> \param ri_rs_kp ...
!> \param settings ...
!> \param aux_potentials ...
! **************************************************************************************************
   SUBROUTINE tabulate_ri_potentials(ri_rs_kp, settings, aux_potentials)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_quadrature_grid_type), INTENT(IN)        :: settings
      TYPE(radial_interpolation_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: aux_potentials(:)

      CHARACTER(LEN=12)                                  :: spacing_text
      INTEGER                                            :: iatom, ikind, ip, nmesh
      REAL(dp)                                           :: mesh_bytes, mesh_displacement(3), &
                                                            mesh_spacing
      REAL(dp), ALLOCATABLE                              :: U_Pp(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), POINTER                       :: particles(:)

      particles => ri_rs_kp%ri_rs%particle_set
      cell => ri_rs_kp%ri_rs%cell
      ALLOCATE (aux_potentials(ri_rs_kp%ri_rs%n_atom))
      nmesh = 0
      mesh_bytes = 0.0_dp
      mesh_spacing = 0.0_dp
      DO iatom = 1, ri_rs_kp%ri_rs%n_atom
         ikind = particles(iatom)%atomic_kind%kind_number
         basis => ri_rs_kp%ri_rs%basis_set_RI(ikind)%gto_basis_set
         IF (ri_rs_kp%auto_ri%enabled) THEN
            CALL auto_ri_contraction_of_atom(ri_rs_kp%auto_ri, iatom, U_Pp)
         ELSE
            ALLOCATE (U_Pp(basis%nsgf, basis%nsgf), source=0.0_dp)
            DO ip = 1, basis%nsgf
               U_Pp(ip, ip) = 1.0_dp
            END DO
         END IF
         mesh_displacement = -pbc(particles(iatom)%r, cell)
         CALL prepare_contracted_potential(basis, U_Pp, aux_potentials(iatom), &
                                           MAX(0.0_dp, ri_rs_kp%ri_rs%ri_metric%omega), &
                                           radial_table_bytes=radial_table_budget/ &
                                           REAL(MAX(1, ri_rs_kp%ri_rs%n_atom), dp), &
                                           mesh_step=settings%step, &
                                           mesh_displacement=mesh_displacement)
         IF (ALLOCATED(aux_potentials(iatom)%mesh_moments)) THEN
            nmesh = nmesh + 1
            mesh_bytes = mesh_bytes + real_bytes*REAL(SIZE(aux_potentials(iatom)%mesh_moments, KIND=int_8), dp)
            mesh_spacing = aux_potentials(iatom)%mesh_spacing
         END IF
         DEALLOCATE (U_Pp)
      END DO
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         IF (nmesh > 0) THEN
            WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F12.1)') &
               'd_lP radial mesh storage [MiB/rank]', mesh_bytes/bytes_per_MiB
            WRITE (spacing_text, '(ES12.1E1)') mesh_spacing
            IF (INDEX(spacing_text, '*') > 0) WRITE (spacing_text, '(ES12.1E2)') mesh_spacing
            IF (INDEX(spacing_text, '*') > 0) WRITE (spacing_text, '(ES12.1E3)') mesh_spacing
            WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,A12)') &
               'd_lP radial mesh squared spacing [bohr^2]', spacing_text
         END IF
      END IF

   END SUBROUTINE tabulate_ri_potentials

! **************************************************************************************************
!> \brief Store nonzero atom-image coefficients ϕ_μ,R(r_l) in Eq. (1) once.
!> \param ri_rs_kp ...
!> \param grid_points ...
!> \param images ...
! **************************************************************************************************
   SUBROUTINE prepare_ao_images(ri_rs_kp, grid_points, images)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: grid_points(:, :)
      TYPE(ao_image_type), ALLOCATABLE, INTENT(OUT)      :: images(:)

      INTEGER                                            :: iatom, icell, iimage, ikind, maxao, nao
      REAL(dp)                                           :: center(3), cutoff2
      REAL(dp), ALLOCATABLE                              :: primary(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), POINTER                       :: particles(:)

      cell => ri_rs_kp%ri_rs%cell
      particles => ri_rs_kp%ri_rs%particle_set
      maxao = MAXVAL(ri_rs_kp%i_ao_end_from_atom - ri_rs_kp%i_ao_start_from_atom + 1)
      ALLOCATE (primary(SIZE(grid_points, 2), maxao))
      ALLOCATE (images(ri_rs_kp%ri_rs%n_atom*SIZE(ri_rs_kp%ao_image_cells, 2)))
      iimage = 0
      DO icell = 1, SIZE(ri_rs_kp%ao_image_cells, 2)
         DO iatom = 1, ri_rs_kp%ri_rs%n_atom
            ikind = particles(iatom)%atomic_kind%kind_number
            basis => ri_rs_kp%ri_rs%basis_set_AO(ikind)%gto_basis_set
            nao = ri_rs_kp%i_ao_end_from_atom(iatom) - ri_rs_kp%i_ao_start_from_atom(iatom) + 1
            center = pbc(particles(iatom)%r, cell) + &
                     MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(ri_rs_kp%ao_image_cells(:, icell), dp))
            cutoff2 = ri_rs_kp%ri_rs%radius_ao_per_atom(iatom)**2
            IF (ri_rs_kp%ri_rs%cutoff_radius_ri_ao > 0.0_dp) cutoff2 = ri_rs_kp%ri_rs%cutoff_radius_ri_ao**2
            primary = 0.0_dp
            CALL evaluate_ao_basis_on_grid(primary(:, 1:nao), grid_points, basis, center, cell, &
                                           cutoff_squared=cutoff2, minimum_image=.FALSE.)
            IF (.NOT. ANY(primary(:, 1:nao) /= 0.0_dp)) CYCLE
            iimage = iimage + 1
            images(iimage)%basis => basis
            images(iimage)%atom = iatom
            images(iimage)%cell = ri_rs_kp%ao_image_cells(:, icell)
            images(iimage)%center = center
            ALLOCATE (images(iimage)%primary(SIZE(grid_points, 2), nao))
            images(iimage)%primary(:, :) = primary(:, 1:nao)
            CALL pack_nonzero_ao_rows(images(iimage))
         END DO
      END DO

   END SUBROUTINE prepare_ao_images

! **************************************************************************************************
!> \brief Store only exactly nonzero l rows of Eq. (1) when at least half the rows are zero.
!> primary_l maps packed rows back to the original r_l; no finite AO coefficient is discarded.
!> \param image ...
! **************************************************************************************************
   SUBROUTINE pack_nonzero_ao_rows(image)
      TYPE(ao_image_type), INTENT(INOUT)                 :: image

      INTEGER                                            :: il, ipacked, nkeep, nl
      LOGICAL, ALLOCATABLE                               :: nonzero(:)
      REAL(dp), ALLOCATABLE                              :: primary(:, :)

      nl = SIZE(image%primary, 1)
      ALLOCATE (nonzero(nl))
      DO il = 1, nl
         nonzero(il) = ANY(ABS(image%primary(il, :)) > 0.0_dp)
      END DO
      nkeep = COUNT(nonzero)
      IF (nkeep == 0 .OR. nkeep > nl/2) RETURN
      ALLOCATE (primary(nkeep, SIZE(image%primary, 2)), image%primary_l(nkeep))
      ipacked = 0
      DO il = 1, nl
         IF (.NOT. nonzero(il)) CYCLE
         ipacked = ipacked + 1
         primary(ipacked, :) = image%primary(il, :)
         image%primary_l(ipacked) = il
      END DO
      CALL MOVE_ALLOC(primary, image%primary)

   END SUBROUTINE pack_nonzero_ao_rows

! **************************************************************************************************
!> \brief Smallest radius beyond which every potential V_P of an atom is negligible.
!> \param ri_rs_kp RI-RS k-point data
!> \param aux_potentials radial tables of V_P
!> \param accuracy accuracy of the integration of d_lP
!> \param radii radius of every atom
! **************************************************************************************************
   SUBROUTINE ri_potential_radii(ri_rs_kp, aux_potentials, accuracy, radii)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(radial_interpolation_type), INTENT(IN)        :: aux_potentials(:)
      REAL(dp), INTENT(IN)                               :: accuracy
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: radii(:)

      REAL(KIND=dp), PARAMETER :: neglected_potential = 1.0E-2_dp

      INTEGER                                            :: iatom, ikind, iradial
      REAL(KIND=dp)                                      :: exponent_max, exponent_min, omega2

! Potentials below this fraction of the accuracy are neglected

      ALLOCATE (radii(ri_rs_kp%ri_rs%n_atom))
      DO iatom = 1, ri_rs_kp%ri_rs%n_atom
         iradial = n_short_bounds - 1
         DO WHILE (iradial > 0)
            IF (aux_potentials(iatom)%short_bounds(iradial) > neglected_potential*accuracy) EXIT
            iradial = iradial - 1
         END DO
         radii(iatom) = REAL(iradial + 1, dp)*short_bound_spacing
         IF (iradial == n_short_bounds - 1) THEN
            ! Beyond the table: V_P of a Gaussian with the exponent β decays as
            ! exp(-r² β ω²/(β + ω²)), slowest for the smallest β
            ikind = ri_rs_kp%ri_rs%particle_set(iatom)%atomic_kind%kind_number
            CALL basis_exponent_range(ri_rs_kp%ri_rs%basis_set_RI(ikind)%gto_basis_set, &
                                      exponent_min, exponent_max)
            omega2 = ri_rs_kp%ri_rs%ri_metric%omega**2
            radii(iatom) = SQRT(radii(iatom)**2 + &
                                LOG(aux_potentials(iatom)%short_bounds(iradial)/ &
                                    (neglected_potential*accuracy))* &
                                (exponent_min + omega2)/(exponent_min*omega2))
         END IF
      END DO

   END SUBROUTINE ri_potential_radii

! **************************************************************************************************
!> \brief Transform spherical coefficients once; bound the radial tables by radial_table_bytes.
!> \param basis ...
!> \param U_Pp ...
!> \param contracted ...
!> \param attenuation ...
!> \param radial_table_bytes ...
!> \param mesh_step ...
!> \param mesh_displacement ...
! **************************************************************************************************
   SUBROUTINE prepare_contracted_potential(basis, U_Pp, contracted, attenuation, radial_table_bytes, &
                                           mesh_step, mesh_displacement)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(dp), INTENT(IN)                               :: U_Pp(:, :)
      TYPE(radial_interpolation_type), INTENT(OUT)       :: contracted
      REAL(dp), INTENT(IN)                               :: attenuation, radial_table_bytes, &
                                                            mesh_step(3, 3), mesh_displacement(3)

      INTEGER                                            :: ico, iopt, ipgf, irow, irow_packed, &
                                                            iset, isgf, ishell, l, ncart, &
                                                            ninterval, np, nrows
      LOGICAL, ALLOCATABLE                               :: angular_used(:)
      REAL(dp)                                           :: bytes_per_node, table_bytes
      REAL(dp), ALLOCATABLE                              :: full_abscissae(:), moments(:, :)

      ALLOCATE (angular_used(0:MAXVAL(basis%lmax)))
      CPASSERT(SIZE(U_Pp, 1) == basis%nsgf)
      np = SIZE(U_Pp, 2)
      nrows = 0
      DO iset = 1, basis%nset
         angular_used = .FALSE.
         DO ishell = 1, basis%nshell(iset)
            angular_used(basis%l(ishell, iset)) = .TRUE.
         END DO
         DO l = 0, basis%lmax(iset)
            IF (angular_used(l)) nrows = nrows + basis%npgf(iset)*(ncoset(l) - ncoset(l - 1))
         END DO
      END DO
      ! W_g,ia is independent of the contracted shell: sum its coefficients before evaluating W.
      ! Rows enumerate (set, primitive, distinct angular momentum, Cartesian monomial).
      ALLOCATE (contracted%coefficients(nrows, np), source=0.0_dp)
      irow_packed = 0
      DO iset = 1, basis%nset
         ncart = ncoset(basis%lmax(iset))
         angular_used = .FALSE.
         DO ishell = 1, basis%nshell(iset)
            angular_used(basis%l(ishell, iset)) = .TRUE.
         END DO
         DO ipgf = 1, basis%npgf(iset)
            DO l = 0, basis%lmax(iset)
               IF (.NOT. angular_used(l)) CYCLE
               DO ico = ncoset(l - 1) + 1, ncoset(l)
                  irow = (ipgf - 1)*ncart + ico
                  irow_packed = irow_packed + 1
                  DO ishell = 1, basis%nshell(iset)
                     IF (basis%l(ishell, iset) /= l) CYCLE
                     DO isgf = basis%first_sgf(ishell, iset), basis%last_sgf(ishell, iset)
                        DO iopt = 1, np
                           contracted%coefficients(irow_packed, iopt) = &
                              contracted%coefficients(irow_packed, iopt) + basis%sphi(irow, isgf)*U_Pp(isgf, iopt)
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
      DEALLOCATE (angular_used)
      IF (basis%nsgf < nrows) CALL prepare_spherical_potential_factorization(basis, U_Pp, contracted)
      contracted%attenuation = MAX(0.0_dp, attenuation)
      IF (contracted%attenuation > 0.0_dp) THEN
         CALL prepare_short_potential_bounds(basis, contracted%coefficients, contracted%attenuation, &
                                             contracted%short_bounds)
      END IF
      CALL prepare_radial_series(basis, contracted%attenuation, contracted%series, contracted%short_series)
      table_bytes = MAX(0.0_dp, radial_table_bytes)
      ! Budget the actual logarithmic nodes, including one primitive preparation buffer.
      bytes_per_node = real_bytes*REAL(MAXVAL(basis%lmax) + 8, dp)* &
                       REAL(MAXVAL(basis%npgf)*basis%nset + 1, dp)
      CALL prepare_short_radial_grid(short_grid_xmax, contracted%short_abscissae)
      table_bytes = MAX(0.0_dp, table_bytes - real_bytes*REAL(SIZE(contracted%short_abscissae), dp))
      ninterval = INT(MIN(REAL(SIZE(contracted%short_abscissae), dp), &
                          table_bytes/bytes_per_node)) - 1
      IF (ninterval < 1) THEN
         DEALLOCATE (contracted%short_abscissae)
         RETURN
      END IF
      IF (ninterval < UBOUND(contracted%short_abscissae, 1)) THEN
         CALL MOVE_ALLOC(contracted%short_abscissae, full_abscissae)
         ALLOCATE (contracted%short_abscissae(0:ninterval))
         contracted%short_abscissae(:) = full_abscissae(0:ninterval)
         DEALLOCATE (full_abscissae)
      END IF
      ! The angular momentum l_max + 1 enters the gradient of the potentials
      ALLOCATE (contracted%short_moments(0:MAXVAL(basis%lmax) + 7, &
                                         0:ninterval, MAXVAL(basis%npgf), basis%nset))
      DO iset = 1, basis%nset
         DO ipgf = 1, basis%npgf(iset)
            CALL prepare_short_radial_table(basis%zet(ipgf, iset), contracted%attenuation, &
                                            MAXVAL(basis%lmax) + 1, moments, ninterval, &
                                            abscissae=contracted%short_abscissae)
            contracted%short_moments(:, :, ipgf, iset) = moments
            DEALLOCATE (moments)
         END DO
      END DO
      ! Keep the generic radial lookup at all radii before using remaining storage for mesh nodes.
      table_bytes = MAX(0.0_dp, table_bytes - real_bytes*REAL(SIZE(contracted%short_moments, KIND=int_8), dp))
      CALL prepare_mesh_radial_moments(basis, contracted, mesh_step, mesh_displacement, table_bytes)

   END SUBROUTINE prepare_contracted_potential

! **************************************************************************************************
!> \brief Bound every contracted erfc potential over radial intervals without cancellation.
!> H_l(r) = (2 π/a) int_sqrt(b)^1 t^(2l) exp(-a r² t²) dt, b = ω²/(a+ω²), decreases with r.
!> On [r_lo, r_hi], |x^i y^j z^k| <= r_hi^l prod_d (n_d/l)^(n_d/2), l = i+j+k. Upper rectangle sums
!> at the maxima of the integrand bound H_l(r_lo); summing absolute contracted coefficients then
!> bounds every P and every direction. For each homogeneous polynomial, Cauchy also gives
!> |sum_α c_α r^α| <= r^l sqrt(sum_α c_α²/multinomial(l, α)); the smaller
!> angular bound is taken. Points beyond the last interval keep the Gaussian envelope bound.
!> \param basis ...
!> \param coefficients contracted Cartesian primitive rows of the RI functions P
!> \param omega attenuation of the erfc kernel
!> \param radial_bounds bound on |V_P(r)| for all P and r in each interval
! **************************************************************************************************
   SUBROUTINE prepare_short_potential_bounds(basis, coefficients, omega, radial_bounds)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(dp), INTENT(IN)                               :: coefficients(:, :), omega
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: radial_bounds(:)

      INTEGER, PARAMETER                                 :: n_rectangles = 32

      INTEGER                                            :: ico, idir, ifactor, il, ipgf, ipower, &
                                                            iq, ir, irow, iset, ishell, istart
      REAL(dp)                                           :: a, angular, integral, lower, &
                                                            multinomial, peak, radial_bound, rhi, &
                                                            rlo, thi, tlo, width, x
      REAL(dp), DIMENSION(SIZE(coefficients, 2))         :: bounds, cscale, sumsq, triangle
      LOGICAL :: angular_used(0:MAXVAL(basis%lmax))

      ALLOCATE (radial_bounds(0:n_short_bounds - 1))
      DO ir = 0, n_short_bounds - 1
         rlo = REAL(ir, dp)*short_bound_spacing
         rhi = REAL(ir + 1, dp)*short_bound_spacing
         bounds = 0.0_dp
         irow = 0
         DO iset = 1, basis%nset
            angular_used = .FALSE.
            DO ishell = 1, basis%nshell(iset)
               angular_used(basis%l(ishell, iset)) = .TRUE.
            END DO
            DO ipgf = 1, basis%npgf(iset)
               a = basis%zet(ipgf, iset)
               lower = SQRT(omega**2/(a + omega**2))
               width = 1.0_dp - lower
               x = a*rlo**2
               DO il = 0, basis%lmax(iset)
                  IF (.NOT. angular_used(il)) CYCLE
                  integral = 0.0_dp
                  DO iq = 0, n_rectangles - 1
                     tlo = lower + width*REAL(iq, dp)/REAL(n_rectangles, dp)
                     thi = lower + width*REAL(iq + 1, dp)/REAL(n_rectangles, dp)
                     peak = thi
                     IF (x > 0.0_dp) peak = MAX(tlo, MIN(thi, SQRT(REAL(il, dp)/x)))
                     integral = integral + width/REAL(n_rectangles, dp)*peak**(2*il)*EXP(-x*peak**2)
                  END DO
                  radial_bound = 2.0_dp*pi/a*integral*rhi**il
                  istart = irow
                  cscale = 0.0_dp
                  DO ico = 1, ncoset(il) - ncoset(il - 1)
                     cscale = MAX(cscale, ABS(coefficients(istart + ico, :)))
                  END DO
                  triangle = 0.0_dp
                  sumsq = 0.0_dp
                  DO ico = ncoset(il - 1) + 1, ncoset(il)
                     angular = 1.0_dp
                     multinomial = 1.0_dp
                     DO ifactor = 2, il
                        multinomial = multinomial*REAL(ifactor, dp)
                     END DO
                     DO idir = 1, 3
                        ipower = indco(idir, ico)
                        IF (ipower > 0) angular = angular*(REAL(ipower, dp)/REAL(il, dp))**(0.5_dp*REAL(ipower, dp))
                        DO ifactor = 2, ipower
                           multinomial = multinomial/REAL(ifactor, dp)
                        END DO
                     END DO
                     irow = irow + 1
                     triangle = triangle + ABS(coefficients(irow, :))*angular
                     sumsq = sumsq + (coefficients(irow, :)/MAX(TINY(1.0_dp), cscale))**2/multinomial
                  END DO
                  WHERE (cscale >= TINY(1.0_dp)) triangle = MIN(triangle, cscale*SQRT(sumsq))
                  bounds = bounds + triangle*MAX(TINY(1.0_dp), radial_bound)
               END DO
            END DO
         END DO
         CPASSERT(irow == SIZE(coefficients, 1))
         ! Inflate by roundoff.
         radial_bounds(ir) = MAX(TINY(1.0_dp), MAXVAL(bounds)*(1.0_dp + eps_bound_roundoff))
      END DO

   END SUBROUTINE prepare_short_potential_bounds

! **************************************************************************************************
!> \brief Split sphi into a common angular map and shell/primitive radial scales when exact.
!> This is checked against every spherical coefficient; arbitrary contracted or modified bases
!> retain the original Cartesian path if the factorization does not hold.
!> \param basis ...
!> \param U_Pp ...
!> \param contracted ...
! **************************************************************************************************
   SUBROUTINE prepare_spherical_potential_factorization(basis, U_Pp, contracted)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(dp), INTENT(IN)                               :: U_Pp(:, :)
      TYPE(radial_interpolation_type), INTENT(INOUT)     :: contracted

      INTEGER                                            :: c, first, ico, ipgf, iset, ishell, l, &
                                                            lmax, m, ncart, ref_c, ref_m, ref_p, &
                                                            ref_shell, row
      LOGICAL, ALLOCATABLE                               :: used(:)
      REAL(dp)                                           :: actual, expected, ref_abs, ref_value, &
                                                            scale
      REAL(dp), ALLOCATABLE                              :: angular_coeff(:, :, :, :), &
                                                            primitive_scale(:, :, :)

      IF (SIZE(U_Pp, 1) /= basis%nsgf) RETURN
      ALLOCATE (used(basis%nsgf), source=.FALSE.)
      ALLOCATE (angular_coeff(MAXVAL(ncoset(0:MAXVAL(basis%lmax)) - &
                                     ncoset(-1:MAXVAL(basis%lmax) - 1)), &
                              MAXVAL(nso(0:MAXVAL(basis%lmax))), &
                              0:MAXVAL(basis%lmax), basis%nset), source=0.0_dp)
      ALLOCATE (primitive_scale(MAXVAL(basis%npgf), MAXVAL(basis%nshell), basis%nset), &
                source=0.0_dp)
      DO iset = 1, basis%nset
         DO ishell = 1, basis%nshell(iset)
            l = basis%l(ishell, iset)
            first = basis%first_sgf(ishell, iset)
            IF (first < 1 .OR. basis%last_sgf(ishell, iset) /= first + nso(l) - 1) RETURN
            IF (basis%last_sgf(ishell, iset) > basis%nsgf) RETURN
            IF (ANY(used(first:first + nso(l) - 1))) RETURN
            used(first:first + nso(l) - 1) = .TRUE.
         END DO
      END DO
      IF (.NOT. ALL(used)) RETURN
      DO iset = 1, basis%nset
         lmax = basis%lmax(iset)
         DO l = 0, lmax
            ref_abs = 0.0_dp
            ref_shell = 0
            ncart = ncoset(l) - ncoset(l - 1)
            DO ishell = 1, basis%nshell(iset)
               IF (basis%l(ishell, iset) /= l) CYCLE
               first = basis%first_sgf(ishell, iset)
               DO ipgf = 1, basis%npgf(iset)
                  DO m = 1, nso(l)
                     DO c = 1, ncart
                        ico = ncoset(l - 1) + c
                        row = (ipgf - 1)*ncoset(lmax) + ico
                        actual = basis%sphi(row, first + m - 1)
                        IF (ABS(actual) > ref_abs) THEN
                           ref_abs = ABS(actual)
                           ref_value = actual
                           ref_shell = ishell
                           ref_p = ipgf
                           ref_c = c
                           ref_m = m
                        END IF
                     END DO
                  END DO
               END DO
            END DO
            IF (ref_shell == 0) CYCLE
            first = basis%first_sgf(ref_shell, iset)
            DO m = 1, nso(l)
               DO c = 1, ncart
                  ico = ncoset(l - 1) + c
                  row = (ref_p - 1)*ncoset(lmax) + ico
                  angular_coeff(c, m, l, iset) = basis%sphi(row, first + m - 1)
               END DO
            END DO
            DO ishell = 1, basis%nshell(iset)
               IF (basis%l(ishell, iset) /= l) CYCLE
               first = basis%first_sgf(ishell, iset)
               DO ipgf = 1, basis%npgf(iset)
                  row = (ipgf - 1)*ncoset(lmax) + ncoset(l - 1) + ref_c
                  scale = basis%sphi(row, first + ref_m - 1)/ref_value
                  primitive_scale(ipgf, ishell, iset) = scale
                  DO m = 1, nso(l)
                     DO c = 1, ncart
                        ico = ncoset(l - 1) + c
                        row = (ipgf - 1)*ncoset(lmax) + ico
                        actual = basis%sphi(row, first + m - 1)
                        expected = scale*angular_coeff(c, m, l, iset)
                        IF (ABS(actual - expected) > 64.0_dp*EPSILON(1.0_dp)* &
                            MAX(ref_abs, ABS(actual), ABS(expected))) RETURN
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
      CALL MOVE_ALLOC(angular_coeff, contracted%spherical_angular)
      CALL MOVE_ALLOC(primitive_scale, contracted%spherical_primitive)
      ALLOCATE (contracted%spherical_selection(SIZE(U_Pp, 1), SIZE(U_Pp, 2)))
      contracted%spherical_selection(:, :) = U_Pp
      contracted%spherical_factorized = .TRUE.

   END SUBROUTINE prepare_spherical_potential_factorization

! **************************************************************************************************
!> \brief Prepare the origin series in Eq. (2) once for a fixed basis and erfc(ω r)/r kernel.
!> The coefficients depend on neither the integration point nor the translated atomic center.
!> \param basis ...
!> \param omega ...
!> \param series ...
!> \param short_series ...
! **************************************************************************************************
   SUBROUTINE prepare_radial_series(basis, omega, series, short_series)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(dp), INTENT(IN)                               :: omega
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: series(:, :, :), short_series(:, :, :)

      INTEGER                                            :: in, ipgf, iset, lmax
      REAL(dp)                                           :: beta_ratio, exponent

      lmax = MAXVAL(basis%lmax)
      ALLOCATE (series(0:lmax + 24, MAXVAL(basis%npgf), basis%nset), &
                short_series(0:lmax + 24, MAXVAL(basis%npgf), basis%nset))
      DO iset = 1, basis%nset
         DO ipgf = 1, basis%npgf(iset)
            exponent = basis%zet(ipgf, iset)
            CALL origin_series(series(:, ipgf, iset))
            beta_ratio = omega**2/(exponent + omega**2)
            DO in = 0, UBOUND(series, 1)
               short_series(in, ipgf, iset) = series(in, ipgf, iset)* &
                                              (1.0_dp - beta_ratio**(REAL(in, dp) + 0.5_dp))
            END DO
         END DO
      END DO

   END SUBROUTINE prepare_radial_series

! **************************************************************************************************
!> \brief Evaluate the auxiliary potentials v_P(r) for the erfc(ω r)/r kernel.
!> For a primitive H_l(r) exp(-a r²), H_l is a homogeneous harmonic polynomial.
!> (1) Its potential is H_l(r) (-1/a)^l d^l F(s)/ds^l, s=r².
!> (2) For the full Coulomb kernel, F(r²)=π^(3/2) erf(sqrt(a)r)/(a^(3/2) r);
!> radial_potential_short subtracts the long-range part of erfc(ω r)/r.
!> The potential columns are the contracted functions P of contracted%coefficients
!> (AUTO_RI functions or the plain RI basis); a final GEMM applies the contraction.
!> The erfc kernel and its origin series are those prepared in contracted.
!> \param values ...
!> \param points ...
!> \param basis ...
!> \param center ...
!> \param contracted ...
! **************************************************************************************************
   SUBROUTINE contract_selected_ri_potentials(values, points, basis, center, contracted)
      REAL(dp), CONTIGUOUS, INTENT(OUT)                  :: values(:, :)
      REAL(dp), INTENT(IN)                               :: points(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(dp), INTENT(IN)                               :: center(3)
      TYPE(radial_interpolation_type), INTENT(IN), &
         TARGET                                          :: contracted

      INTEGER                                            :: iangular, ico, ig, imesh, ipgf, irow, &
                                                            iset, isgf, ishell, l, lmax, m, &
                                                            nchannels, ng, np, nrows, nwork
      INTEGER, ALLOCATABLE                               :: angular_count(:, :, :), &
                                                            angular_index(:), &
                                                            angular_term(:, :, :, :), &
                                                            mesh_channel(:), minimum_l(:)
      LOGICAL                                            :: factorized, in_table, parallel_points, &
                                                            tabulated, use_mesh
      LOGICAL, ALLOCATABLE                               :: angular_used(:, :)
      REAL(dp)                                           :: mesh_delta, mesh_position, omega, &
                                                            radial_sum, radius, radius2, &
                                                            relative(3), spherical_value, x
      REAL(dp), ALLOCATABLE :: angular_values(:, :, :), coordinate_power(:, :), long_radial(:), &
         monomial(:), radial(:), radial_channels(:, :, :), radial_mesh(:), work(:, :)
      REAL(dp), CONTIGUOUS, POINTER                      :: coefficient_matrix(:, :)
      REAL(dp), POINTER                                  :: series(:, :, :), short_series(:, :, :)

      ng = SIZE(points, 2)
      np = SIZE(values, 2)
      lmax = MAXVAL(basis%lmax)
      nrows = SIZE(contracted%coefficients, 1)
      factorized = contracted%spherical_factorized
      nwork = nrows
      IF (factorized) nwork = basis%nsgf
      ALLOCATE (angular_used(0:lmax, basis%nset), source=.FALSE.)
      ALLOCATE (minimum_l(basis%nset))
      DO iset = 1, basis%nset
         minimum_l(iset) = MINVAL(basis%l(1:basis%nshell(iset), iset))
         DO ishell = 1, basis%nshell(iset)
            angular_used(basis%l(ishell, iset), iset) = .TRUE.
         END DO
      END DO
      omega = contracted%attenuation
      ALLOCATE (work(nwork, ng))
      series => contracted%series
      short_series => contracted%short_series
      ! Primitive/angular row labels are invariant over the integration points.
      ! Evaluate each tabulated radial channel once, then apply its Cartesian monomial.
      nchannels = 0
      ALLOCATE (mesh_channel(nrows), angular_index(nrows))
      IF (ALLOCATED(contracted%mesh_moments)) THEN
         nchannels = SIZE(contracted%mesh_moments, 2)
         irow = 0
         DO iset = 1, basis%nset
            DO ipgf = 1, basis%npgf(iset)
               DO l = 0, basis%lmax(iset)
                  IF (.NOT. angular_used(l, iset)) CYCLE
                  DO ico = ncoset(l - 1) + 1, ncoset(l)
                     irow = irow + 1
                     mesh_channel(irow) = contracted%mesh_first(ipgf, iset) + l - minimum_l(iset)
                     angular_index(irow) = ico
                  END DO
               END DO
            END DO
         END DO
      END IF
      ! Preserve the order of the nonzero polynomial terms; omit only exact zeros.
      IF (factorized) THEN
         ALLOCATE (angular_count(MAXVAL(nso(0:lmax)), 0:lmax, basis%nset), source=0)
         ALLOCATE (angular_term(SIZE(contracted%spherical_angular, 1), MAXVAL(nso(0:lmax)), 0:lmax, basis%nset))
         DO iset = 1, basis%nset
            DO l = 0, basis%lmax(iset)
               IF (.NOT. angular_used(l, iset)) CYCLE
               DO m = 1, nso(l)
                  DO ico = ncoset(l - 1) + 1, ncoset(l)
                     IF (ABS(contracted%spherical_angular(ico - ncoset(l - 1), m, l, iset)) <= 0.0_dp) CYCLE
                     angular_count(m, l, iset) = angular_count(m, l, iset) + 1
                     angular_term(angular_count(m, l, iset), m, l, iset) = ico
                  END DO
               END DO
            END DO
         END DO
      END IF
      tabulated = ALLOCATED(contracted%short_moments)

      parallel_points = .TRUE.
!$    parallel_points = .NOT. omp_in_parallel()
      !$OMP PARALLEL DEFAULT(NONE) IF(parallel_points) &
      !$OMP SHARED(ng, points, center, basis, series, short_series, omega, &
      !$OMP work, indco, ncoset, lmax, angular_used, minimum_l, contracted, tabulated, &
      !$OMP nchannels, nrows, nwork, factorized, mesh_channel, angular_index, nso, angular_count, angular_term) &
      !$OMP PRIVATE(ig, ico, relative, radius, radius2, iset, ipgf, radial, monomial, l, irow, long_radial, &
      !$OMP x, in_table, coordinate_power, imesh, mesh_delta, mesh_position, use_mesh, radial_mesh, &
      !$OMP radial_channels, angular_values, isgf, m, radial_sum, spherical_value, iangular)
      ALLOCATE (radial(0:lmax), long_radial(0:lmax))
      ALLOCATE (monomial(ncoset(lmax)), coordinate_power(3, 0:lmax), radial_mesh(nchannels))
      IF (factorized) ALLOCATE (radial_channels(0:lmax, MAXVAL(basis%npgf), basis%nset), &
                                angular_values(MAXVAL(nso(0:lmax)), 0:lmax, basis%nset))
      !$OMP DO SCHEDULE(STATIC)
      DO ig = 1, ng
         relative = points(:, ig) - center
         radius2 = SUM(relative**2)
         coordinate_power(:, 0) = 1.0_dp
         DO l = 1, lmax
            coordinate_power(:, l) = coordinate_power(:, l - 1)*relative
         END DO
         DO ico = 1, SIZE(monomial)
            monomial(ico) = coordinate_power(1, indco(1, ico))* &
                            coordinate_power(2, indco(2, ico))*coordinate_power(3, indco(3, ico))
         END DO
         use_mesh = .FALSE.
         mesh_delta = 0.0_dp
         imesh = 0
         IF (ALLOCATED(contracted%mesh_moments)) THEN
            mesh_position = radius2/contracted%mesh_spacing - contracted%mesh_offset
            IF (mesh_position >= -0.5_dp .AND. mesh_position <= REAL(UBOUND(contracted%mesh_moments, 3), dp) + 0.5_dp) THEN
               imesh = NINT(mesh_position)
               IF (imesh >= 0 .AND. imesh <= UBOUND(contracted%mesh_moments, 3)) THEN
                  mesh_delta = radius2 - contracted%mesh_spacing*(REAL(imesh, dp) + contracted%mesh_offset)
                  use_mesh = ABS(mesh_delta) <= 64.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, radius2)
                  use_mesh = use_mesh .AND. contracted%mesh_exponent*ABS(mesh_delta) <= eps_mesh_phase
               END IF
            END IF
         END IF
         IF (use_mesh) THEN
            IF (factorized .AND. ALLOCATED(contracted%spherical_mesh_first)) THEN
               ! The radial shell contraction was formed once for each squared-radius node.
            ELSE
               radial_mesh(:) = contracted%mesh_moments(1, :, imesh) + &
                                mesh_delta*contracted%mesh_moments(2, :, imesh)
            END IF
            IF (factorized .AND. .NOT. ALLOCATED(contracted%spherical_mesh_first)) THEN
               DO iset = 1, basis%nset
                  DO ipgf = 1, basis%npgf(iset)
                     DO l = 0, basis%lmax(iset)
                        IF (.NOT. angular_used(l, iset)) CYCLE
                        radial_channels(l, ipgf, iset) = &
                           radial_mesh(contracted%mesh_first(ipgf, iset) + l - minimum_l(iset))
                     END DO
                  END DO
               END DO
            ELSE IF (.NOT. factorized) THEN
               DO irow = 1, nrows
                  work(irow, ig) = monomial(angular_index(irow))*radial_mesh(mesh_channel(irow))
               END DO
               CYCLE
            END IF
         ELSE
            radius = SQRT(radius2)
            irow = 0
            DO iset = 1, basis%nset
               DO ipgf = 1, basis%npgf(iset)
                  x = basis%zet(ipgf, iset)*radius2
                  in_table = .FALSE.
                  IF (tabulated) in_table = x <= contracted%short_abscissae(UBOUND(contracted%short_abscissae, 1))
                  IF (in_table) THEN
                     CALL evaluate_short_radial_table(x, contracted%short_abscissae, &
                                                      contracted%short_moments(minimum_l(iset):, :, ipgf, iset), &
                                                      radial(minimum_l(iset):basis%lmax(iset)))
                  ELSE
                     CALL radial_potential_short(radius, basis%zet(ipgf, iset), omega, &
                                                 series(:, ipgf, iset), short_series(:, ipgf, iset), &
                                                 radial(0:basis%lmax(iset)), long_radial)
                  END IF
                  IF (factorized) THEN
                     DO l = 0, basis%lmax(iset)
                        IF (angular_used(l, iset)) radial_channels(l, ipgf, iset) = radial(l)
                     END DO
                  ELSE
                     DO l = 0, basis%lmax(iset)
                        IF (.NOT. angular_used(l, iset)) CYCLE
                        DO ico = ncoset(l - 1) + 1, ncoset(l)
                           irow = irow + 1
                           work(irow, ig) = monomial(ico)*radial(l)
                        END DO
                     END DO
                  END IF
               END DO
            END DO
         END IF
         IF (factorized) THEN
            work(:, ig) = 0.0_dp
            DO iset = 1, basis%nset
               DO l = 0, basis%lmax(iset)
                  IF (.NOT. angular_used(l, iset)) CYCLE
                  DO m = 1, nso(l)
                     spherical_value = 0.0_dp
                     DO iangular = 1, angular_count(m, l, iset)
                        ico = angular_term(iangular, m, l, iset)
                        spherical_value = spherical_value + monomial(ico)* &
                                          contracted%spherical_angular(ico - ncoset(l - 1), m, l, iset)
                     END DO
                     angular_values(m, l, iset) = spherical_value
                  END DO
               END DO
               DO ishell = 1, basis%nshell(iset)
                  l = basis%l(ishell, iset)
                  IF (use_mesh .AND. ALLOCATED(contracted%spherical_mesh_first)) THEN
                     irow = contracted%spherical_mesh_first(ishell, iset)
                     radial_sum = contracted%mesh_moments(1, irow, imesh) + &
                                  mesh_delta*contracted%mesh_moments(2, irow, imesh)
                  ELSE
                     radial_sum = SUM(radial_channels(l, 1:basis%npgf(iset), iset)* &
                                      contracted%spherical_primitive(1:basis%npgf(iset), ishell, iset))
                  END IF
                  DO m = 1, nso(l)
                     isgf = basis%first_sgf(ishell, iset) + m - 1
                     work(isgf, ig) = radial_sum*angular_values(m, l, iset)
                  END DO
               END DO
            END DO
         END IF
      END DO
      !$OMP END DO
      DEALLOCATE (radial, long_radial)
      DEALLOCATE (monomial, coordinate_power, radial_mesh)
      IF (factorized) DEALLOCATE (radial_channels, angular_values)
      !$OMP END PARALLEL

      ! The caller supplies the full leading dimension; write only the active point rows.
      IF (factorized) THEN
         coefficient_matrix => contracted%spherical_selection
      ELSE
         coefficient_matrix => contracted%coefficients
      END IF
      CALL dgemm('T', 'N', ng, np, nwork, 1.0_dp, work, nwork, &
                 coefficient_matrix, nwork, 0.0_dp, values, SIZE(values, 1))
      IF (factorized) DEALLOCATE (angular_count, angular_term)
      DEALLOCATE (angular_used, minimum_l, mesh_channel, angular_index)

   END SUBROUTINE contract_selected_ri_potentials

! **************************************************************************************************
!> \brief Gaussian potential for erfc(ω r)/r via two full-Coulomb potentials.
!> With β=a ω²/(a+ω²), the long-range part equals the β potential
!> multiplied in angular channel l by (β/a)^(l+3/2). The origin coefficients
!> combine both terms before evaluation to avoid subtraction at r=0.
!> \param radius ...
!> \param exponent ...
!> \param omega ...
!> \param coefficients ...
!> \param short_coefficients ...
!> \param radial ...
!> \param long_radial ...
! **************************************************************************************************
   SUBROUTINE radial_potential_short(radius, exponent, omega, coefficients, short_coefficients, radial, long_radial)
      REAL(dp), INTENT(IN)                               :: radius, exponent, omega, &
                                                            coefficients(0:), &
                                                            short_coefficients(0:)
      REAL(dp), INTENT(OUT)                              :: radial(0:)
      REAL(dp), INTENT(INOUT)                            :: long_radial(0:)

      INTEGER                                            :: il
      REAL(dp)                                           :: beta, beta_ratio, lower_exp, &
                                                            ratio_power, root_x, &
                                                            two_pi_over_exponent, upper_exp, x

      IF (exponent*radius**2 < 0.5_dp) THEN
         CALL radial_potential(radius, exponent, short_coefficients, radial)
         RETURN
      END IF
      beta_ratio = omega**2/(exponent + omega**2)
      beta = exponent*beta_ratio
      x = exponent*radius**2
      IF (x >= REAL(2*UBOUND(radial, 1) + 8, dp)) THEN
         ! H_l(x,b)=integral_{sqrt(b)}^1 t^(2l) exp(-x t²) dt; radial_l=(2 π/a) H_l.
         ! Its upward recurrence is stable here and avoids subtracting two Coulomb derivatives.
         root_x = SQRT(x)
         two_pi_over_exponent = 2.0_dp*pi/exponent
         radial(0) = two_pi_over_exponent*SQRT(pi)/(2.0_dp*root_x)* &
                     (ERFC(SQRT(beta_ratio)*root_x) - ERFC(root_x))
         upper_exp = EXP(-x)
         lower_exp = EXP(-beta_ratio*x)
         ratio_power = SQRT(beta_ratio)
         DO il = 1, UBOUND(radial, 1)
            radial(il) = (REAL(2*il - 1, dp)*radial(il - 1) + &
                          two_pi_over_exponent*(ratio_power*lower_exp - upper_exp))/(2.0_dp*x)
            ratio_power = ratio_power*beta_ratio
         END DO
         RETURN
      END IF
      CALL radial_potential(radius, exponent, coefficients, radial)
      CALL radial_potential(radius, beta, coefficients, long_radial(0:UBOUND(radial, 1)))
      DO il = 0, UBOUND(radial, 1)
         radial(il) = radial(il) - beta_ratio**(REAL(il, dp) + 1.5_dp)*long_radial(il)
      END DO

   END SUBROUTINE radial_potential_short

! **************************************************************************************************
!> \brief Expand the full-Coulomb F of Eq. (2) in x=a r²: F=(2 π/a) sum_n c_n x^n near the origin.
!> The coefficients c_n are independent of the exponent a.
!> \param coefficients ...
! **************************************************************************************************
   SUBROUTINE origin_series(coefficients)
      REAL(dp), INTENT(OUT)                              :: coefficients(0:)

      INTEGER                                            :: ik, in
      REAL(dp) :: factorial, weight, terms(0:UBOUND(coefficients, 1))

      weight = 1.0_dp
      DO ik = 0, UBOUND(terms, 1)
         terms(ik) = weight
         weight = weight*2.0_dp/REAL(2*ik + 3, dp)
      END DO
      DO in = 0, UBOUND(coefficients, 1)
         coefficients(in) = 0.0_dp
         factorial = 1.0_dp
         DO ik = in, 0, -1
            coefficients(in) = coefficients(in) + factorial*terms(ik)
            factorial = -factorial/REAL(in - ik + 1, dp)
         END DO
      END DO

   END SUBROUTINE origin_series

! **************************************************************************************************
!> \brief Evaluate the radial derivatives in Eq. (1) by series or Taylor differentiation of (2).
!> The full Coulomb kernel is used; radial_potential_short forms erfc(ω r)/r from it.
!> \param radius ...
!> \param exponent ...
!> \param coefficients ...
!> \param radial ...
! **************************************************************************************************
   SUBROUTINE radial_potential(radius, exponent, coefficients, radial)
      REAL(dp), INTENT(IN)                               :: radius, exponent, coefficients(0:)
      REAL(dp), INTENT(OUT)                              :: radial(0:)

      INTEGER                                            :: ij, il, in, lmax
      REAL(dp) :: falling_factorial, power, prefactor, value, x, jet(0:UBOUND(radial, 1)), &
         gaussian(0:UBOUND(radial, 1)), derivative(0:UBOUND(radial, 1)), &
         bracket(0:UBOUND(radial, 1))

      lmax = UBOUND(radial, 1)
      x = exponent*radius**2
      IF (x < 0.5_dp) THEN
         DO il = 0, lmax
            value = 0.0_dp
            power = 1.0_dp
            DO in = il, UBOUND(coefficients, 1)
               falling_factorial = 1.0_dp
               DO ij = in - il + 1, in
                  falling_factorial = falling_factorial*REAL(ij, dp)
               END DO
               value = value + coefficients(in)*falling_factorial*power
               power = power*x
            END DO
            radial(il) = 2.0_dp*pi/exponent*(-1.0_dp)**il*value
         END DO
         RETURN
      END IF
      bracket(0:lmax) = 0.0_dp
      gaussian(0) = EXP(-exponent*radius**2)
      IF (lmax > 0) gaussian(1) = -2.0_dp*exponent*radius*gaussian(0)
      DO in = 2, lmax
         gaussian(in) = -2.0_dp*exponent* &
                        (radius*gaussian(in - 1) + gaussian(in - 2))/REAL(in, dp)
      END DO
      DO in = 1, lmax
         bracket(in) = bracket(in) + &
                       4.0_dp*SQRT(exponent/pi)*gaussian(in - 1)/REAL(in, dp)
      END DO
      bracket(0) = 2.0_dp*ERF(SQRT(exponent)*radius)
      prefactor = pi**1.5_dp/(2.0_dp*exponent**1.5_dp)
      jet(0) = bracket(0)/radius
      DO in = 1, lmax
         jet(in) = (bracket(in) - jet(in - 1))/radius
      END DO
      radial(0) = prefactor*jet(0)
      DO il = 1, lmax
         derivative(0:lmax) = 0.0_dp
         derivative(0) = jet(1)/(2.0_dp*radius)
         DO in = 1, lmax - il
            derivative(in) = (REAL(in + 1, dp)*jet(in + 1)/2.0_dp - derivative(in - 1))/radius
         END DO
         jet(0:lmax) = derivative(0:lmax)
         radial(il) = prefactor*(-1.0_dp/exponent)**il*jet(0)
      END DO

   END SUBROUTINE radial_potential

! **************************************************************************************************
!> \brief Place radial nodes at x=0.02 i up to x=2, then at x=2·1.01^(i-100).
!> The final node retains the original table extent. For a nearest-node displacement δ,
!> the sixth-order Taylor remainder of H_j is bounded by
!> |δ|⁷/7! integral_0^1 t^(2j+14) exp(-(x-|δ|) t²) dt.
!> On the geometric part |δ| <= 0.005 x, so this bound is below 1.1e-17 for j>=0.
!> This is an absolute bound before the Gaussian prefactor 2π/a; roundoff is separate.
!> \param xmax ...
!> \param abscissae ...
! **************************************************************************************************
   SUBROUTINE prepare_short_radial_grid(xmax, abscissae)
      REAL(dp), INTENT(IN)                               :: xmax
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: abscissae(:)

      INTEGER                                            :: ix, last

      CPASSERT(xmax > 0.0_dp)
      IF (xmax <= short_grid_switch) THEN
         last = CEILING(xmax/short_grid_spacing)
      ELSE
         last = n_short_uniform + CEILING(LOG(xmax/short_grid_switch)/LOG(short_grid_ratio))
      END IF
      ALLOCATE (abscissae(0:last))
      DO ix = 0, last - 1
         IF (ix <= n_short_uniform) THEN
            abscissae(ix) = short_grid_spacing*REAL(ix, dp)
         ELSE
            abscissae(ix) = short_grid_switch*EXP(REAL(ix - n_short_uniform, dp)*LOG(short_grid_ratio))
         END IF
      END DO
      abscissae(last) = xmax

   END SUBROUTINE prepare_short_radial_grid

! **************************************************************************************************
!> \brief Tabulate H_j(x,b)=integral_sqrt(b)^1 t^(2j) exp(-x t²) dt for erfc potentials.
!> A 64-point positive quadrature supplies near-field moments; a stable upward recurrence
!> supplies far-field moments for b<0.9. Narrow intervals retain quadrature to avoid cancellation.
!> Uniform mesh tables select spacing and offset; nonuniform lookup tables supply their abscissae.
!> The caller bounds storage, including one primitive preparation buffer.
!> \param a ...
!> \param omega ...
!> \param lmax ...
!> \param table ...
!> \param ninterval ...
!> \param point_spacing ...
!> \param point_offset ...
!> \param last_moment ...
!> \param abscissae ...
! **************************************************************************************************
   SUBROUTINE prepare_short_radial_table(a, omega, lmax, table, ninterval, point_spacing, point_offset, &
                                         last_moment, abscissae)
      REAL(dp), INTENT(IN)                               :: a, omega
      INTEGER, INTENT(IN)                                :: lmax
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: table(:, :)
      INTEGER, INTENT(IN)                                :: ninterval
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_spacing, point_offset
      INTEGER, INTENT(IN), OPTIONAL                      :: last_moment
      REAL(dp), INTENT(IN), OPTIONAL                     :: abscissae(0:)

      INTEGER, PARAMETER                                 :: n_legendre = 64

      INTEGER                                            :: ig, il, ix, last, order, quadrature_last
      REAL(dp) :: b, legendre_nodes(n_legendre), legendre_weights(n_legendre), lower, lower_exp, &
         offset, ratio_power, root_x, spacing, t, t2, term, two_pi_over_exponent, upper_exp, &
         width, x

      CPASSERT(PRESENT(point_spacing) .OR. PRESENT(abscissae))
      last = ninterval
      spacing = 0.0_dp
      offset = 0.0_dp
      order = lmax + 6
      IF (PRESENT(point_spacing)) spacing = point_spacing
      IF (PRESENT(point_offset)) offset = point_offset
      IF (PRESENT(last_moment)) order = last_moment
      ALLOCATE (table(0:order, 0:last), source=0.0_dp)
      b = omega**2/(a + omega**2)
      lower = SQRT(b)
      width = (a/(a + omega**2))/(1.0_dp + lower)
      quadrature_last = last
      IF (b < recurrence_b_max) THEN
         IF (PRESENT(abscissae)) THEN
            quadrature_last = COUNT(abscissae <= REAL(2*order + 8, dp)) - 1
         ELSE
            quadrature_last = INT(MIN(REAL(last, dp), MAX(0.0_dp, REAL(2*order + 8, dp)/spacing - offset)))
         END IF
      END IF
      CALL gauss_legendre(n_legendre, legendre_nodes, legendre_weights)
      DO ig = 1, n_legendre
         t = lower + 0.5_dp*width*(1.0_dp + legendre_nodes(ig))
         t2 = t*t
         DO ix = 0, quadrature_last
            x = spacing*(REAL(ix, dp) + offset)
            IF (PRESENT(abscissae)) x = abscissae(ix)
            term = 0.5_dp*width*legendre_weights(ig)*EXP(-x*t2)*2.0_dp*pi/a
            DO il = 0, UBOUND(table, 1)
               table(il, ix) = table(il, ix) + term
               term = term*t2
            END DO
         END DO
      END DO
      two_pi_over_exponent = 2.0_dp*pi/a
      DO ix = quadrature_last + 1, last
         x = spacing*(REAL(ix, dp) + offset)
         IF (PRESENT(abscissae)) x = abscissae(ix)
         root_x = SQRT(x)
         table(0, ix) = two_pi_over_exponent*SQRT(pi)/(2.0_dp*root_x)*(ERFC(lower*root_x) - ERFC(root_x))
         lower_exp = EXP(-b*x)
         upper_exp = EXP(-x)
         ratio_power = lower
         DO il = 1, UBOUND(table, 1)
            table(il, ix) = (REAL(2*il - 1, dp)*table(il - 1, ix) + &
                             two_pi_over_exponent*(ratio_power*lower_exp - upper_exp))/(2.0_dp*x)
            ratio_power = ratio_power*b
         END DO
      END DO

   END SUBROUTINE prepare_short_radial_table

! **************************************************************************************************
!> \brief Evaluate H_l at the nearest table point with its first six derivatives.
!> Since d^k H_l/dx^k=(-1)^k H_(l+k), the stored higher moments provide the derivatives.
!> The nonuniform-node error bound is given in prepare_short_radial_grid.
!> \param x ...
!> \param abscissae ...
!> \param table ...
!> \param radial ...
! **************************************************************************************************
   SUBROUTINE evaluate_short_radial_table(x, abscissae, table, radial)
      REAL(dp), INTENT(IN)                               :: x, abscissae(0:), table(0:, 0:)
      REAL(dp), INTENT(OUT)                              :: radial(0:)

      REAL(dp), PARAMETER :: &
         inverse(6) = [1.0_dp, 0.5_dp, 1.0_dp/3.0_dp, 0.25_dp, 0.2_dp, 1.0_dp/6.0_dp]

      INTEGER                                            :: ik, il, ileft, imiddle, iright, ix
      REAL(dp)                                           :: delta, value

      ileft = 0
      iright = UBOUND(abscissae, 1)
      DO WHILE (iright - ileft > 1)
         imiddle = (ileft + iright)/2
         IF (x < abscissae(imiddle)) THEN
            iright = imiddle
         ELSE
            ileft = imiddle
         END IF
      END DO
      ix = ileft
      IF (abscissae(iright) - x < x - abscissae(ileft)) ix = iright
      delta = abscissae(ix) - x
      DO il = 0, UBOUND(radial, 1)
         value = table(il + 6, ix)
         DO ik = 5, 0, -1
            value = table(il + ik, ix) + delta*value*inverse(ik + 1)
         END DO
         radial(il) = value
      END DO

   END SUBROUTINE evaluate_short_radial_table

! **************************************************************************************************
!> \brief Tabulate H_l(r²) only when squared mesh distances share a one-dimensional lattice.
!> With M=SᵀS and d=r_origin-r_atom, r²=nᵀMn+2nᵀSᵀd+d². Integer coefficients
!> in units q imply r²=q(i+offset). Whole-cell translations preserve this mesh.
!> H_l(s+δ)=H_l(s)-a δ H_(l+1)(s)+O((a δ)²); each lookup checks the residual.
!> Tables cover up to 40 bohr within the storage budget; other points use the generic lookup.
!> Account for all stored channels, their index map and the largest temporary moment table.
!> \param basis ...
!> \param contracted ...
!> \param step ...
!> \param displacement ...
!> \param table_bytes ...
! **************************************************************************************************
   SUBROUTINE prepare_mesh_radial_moments(basis, contracted, step, displacement, table_bytes)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(radial_interpolation_type), INTENT(INOUT)     :: contracted
      REAL(dp), INTENT(IN)                               :: step(3, 3), displacement(3)
      REAL(dp), INTENT(INOUT)                            :: table_bytes

      INTEGER :: idir, ifirst, il, ipgf, iset, ishell, jdir, last, max_l, max_primitive, &
         minimum_l, nchannels, nshell_total, nstored, shell_index
      LOGICAL                                            :: direct_shells
      REAL(dp)                                           :: bytes_per_node, index_bytes, linear(3), &
                                                            metric(3, 3), offset, ratio, &
                                                            required_bytes, spacing
      REAL(dp), ALLOCATABLE                              :: moments(:, :)

      IF (basis%nset < 1) RETURN
      IF (ANY(basis%nshell(1:basis%nset) < 1)) RETURN
      IF (ANY(basis%npgf(1:basis%nset) < 1)) RETURN
      IF (contracted%attenuation <= 0.0_dp .OR. table_bytes <= 0.0_dp) RETURN
      metric = MATMUL(TRANSPOSE(step), step)
      spacing = MIN(metric(1, 1), metric(2, 2), metric(3, 3))
      IF (spacing <= TINY(1.0_dp)) RETURN
      DO idir = 1, 3
         DO jdir = idir, 3
            ratio = metric(idir, jdir)/spacing
            IF (idir /= jdir) ratio = 2.0_dp*ratio
            IF (ABS(ratio - ANINT(ratio)) > eps_integer) RETURN
         END DO
      END DO
      linear = 2.0_dp*MATMUL(TRANSPOSE(step), displacement)/spacing
      IF (ANY(ABS(linear - ANINT(linear)) > eps_integer)) RETURN
      offset = MODULO(SUM(displacement**2)/spacing, 1.0_dp)
      IF (mesh_table_radius**2/spacing > REAL(HUGE(last) - 1, dp)) RETURN
      last = CEILING(mesh_table_radius**2/spacing)
      IF (last < 1) RETURN
      nchannels = 0
      DO iset = 1, basis%nset
         minimum_l = MINVAL(basis%l(1:basis%nshell(iset), iset))
         nchannels = nchannels + basis%npgf(iset)*(basis%lmax(iset) - minimum_l + 1)
      END DO
      nshell_total = SUM(basis%nshell(1:basis%nset))
      max_l = MAXVAL(basis%lmax(1:basis%nset))
      max_primitive = MAXVAL(basis%npgf(1:basis%nset))
      direct_shells = contracted%spherical_factorized .AND. nshell_total <= nchannels
      nstored = nchannels
      IF (direct_shells) nstored = nshell_total
      bytes_per_node = real_bytes*(2.0_dp*REAL(nstored, dp) + REAL(max_l + 2, dp))
      index_bytes = REAL(int_size, dp)*REAL(max_primitive, dp)*REAL(basis%nset, dp)
      IF (direct_shells) THEN
         index_bytes = index_bytes + &
                       REAL(int_size, dp)*REAL(MAXVAL(basis%nshell)*basis%nset, dp)
      END IF
      ! A smaller table still accelerates nearby points; its upper bound selects the generic fallback.
      last = MIN(last, INT(MIN(REAL(HUGE(last), dp), &
                               MAX(0.0_dp, (table_bytes - index_bytes)/bytes_per_node))) - 1)
      IF (last < 1) RETURN
      required_bytes = bytes_per_node*REAL(last + 1, dp) + index_bytes
      IF (required_bytes > table_bytes) RETURN
      ALLOCATE (contracted%mesh_moments(2, nstored, 0:last))
      ALLOCATE (contracted%mesh_first(max_primitive, basis%nset), source=0)
      contracted%mesh_spacing = spacing
      contracted%mesh_offset = offset
      IF (direct_shells) THEN
         ALLOCATE (contracted%spherical_mesh_first(MAXVAL(basis%nshell), basis%nset), source=0)
         shell_index = 0
         DO iset = 1, basis%nset
            DO ishell = 1, basis%nshell(iset)
               shell_index = shell_index + 1
               contracted%spherical_mesh_first(ishell, iset) = shell_index
            END DO
         END DO
         contracted%mesh_moments = 0.0_dp
      END IF
      ifirst = 1
      DO iset = 1, basis%nset
         minimum_l = MINVAL(basis%l(1:basis%nshell(iset), iset))
         DO ipgf = 1, basis%npgf(iset)
            contracted%mesh_exponent = MAX(contracted%mesh_exponent, basis%zet(ipgf, iset))
            contracted%mesh_first(ipgf, iset) = ifirst
            CALL prepare_short_radial_table(basis%zet(ipgf, iset), contracted%attenuation, &
                                            basis%lmax(iset), moments, last, &
                                            basis%zet(ipgf, iset)*spacing, offset, basis%lmax(iset) + 1)
            IF (direct_shells) THEN
               ! Accumulate primitive contributions in their original order for each shell.
               ! The larger primitive-channel table is never materialized.
               DO ishell = 1, basis%nshell(iset)
                  il = basis%l(ishell, iset)
                  shell_index = contracted%spherical_mesh_first(ishell, iset)
                  contracted%mesh_moments(1, shell_index, :) = &
                     contracted%mesh_moments(1, shell_index, :) + &
                     contracted%spherical_primitive(ipgf, ishell, iset)*moments(il, :)
                  contracted%mesh_moments(2, shell_index, :) = &
                     contracted%mesh_moments(2, shell_index, :) + &
                     contracted%spherical_primitive(ipgf, ishell, iset)*(-basis%zet(ipgf, iset)*moments(il + 1, :))
               END DO
               ifirst = ifirst + basis%lmax(iset) - minimum_l + 1
            ELSE
               DO il = minimum_l, basis%lmax(iset)
                  contracted%mesh_moments(1, ifirst, :) = moments(il, :)
                  contracted%mesh_moments(2, ifirst, :) = -basis%zet(ipgf, iset)*moments(il + 1, :)
                  ifirst = ifirst + 1
               END DO
            END IF
            DEALLOCATE (moments)
         END DO
      END DO
      table_bytes = table_bytes - required_bytes

   END SUBROUTINE prepare_mesh_radial_moments

! **************************************************************************************************
!> \brief Σ_P c_gP ∇V_P(r_g - R) with the potentials V_P of contract_selected_ri_potentials. For a
!>        primitive function with the polynomial H(r) of degree l and s = r²
!>
!>          V(r) = H(r) F_l(s),   dF_l/ds = -a F_(l+1),   ∇V = F_l ∇H - 2 a r H F_(l+1)
!>
!> \param weights c_gP, indexed (g, P)
!> \param points r_g, indexed (Cartesian direction, g)
!> \param basis RI basis set of the atom
!> \param center position R of the atom
!> \param contracted radial tables of V_P
!> \param gradients Σ_P c_gP ∇V_P(r_g - R), indexed (Cartesian direction, g)
! **************************************************************************************************
   SUBROUTINE weighted_ri_potential_gradients(weights, points, basis, center, contracted, gradients)
      REAL(dp), INTENT(IN)                               :: weights(:, :), points(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(dp), INTENT(IN)                               :: center(3)
      TYPE(radial_interpolation_type), INTENT(IN)        :: contracted
      REAL(dp), INTENT(OUT)                              :: gradients(:, :)

      INTEGER                                            :: i, ico, ig, ipgf, irow, iset, l, lmax, &
                                                            n_points, nrows, powers(3)
      LOGICAL                                            :: in_table
      REAL(dp)                                           :: exponent, monomial, relative(3), &
                                                            sum_derivatives(3), sum_monomials, x
      REAL(dp), ALLOCATABLE                              :: coordinate_power(:, :), long_radial(:), &
                                                            radial(:), weights_of_rows(:, :)

      n_points = SIZE(points, 2)
      nrows = SIZE(contracted%coefficients, 1)
      lmax = MAXVAL(basis%lmax)
      ALLOCATE (weights_of_rows(nrows, n_points), coordinate_power(3, 0:lmax), radial(0:lmax + 1), &
                long_radial(0:lmax + 1))
      CALL dgemm('N', 'T', nrows, n_points, SIZE(contracted%coefficients, 2), 1.0_dp, &
                 contracted%coefficients, nrows, weights, SIZE(weights, 1), 0.0_dp, weights_of_rows, nrows)
      gradients(:, :) = 0.0_dp
      DO ig = 1, n_points
         relative(:) = points(:, ig) - center
         coordinate_power(:, 0) = 1.0_dp
         DO l = 1, lmax
            coordinate_power(:, l) = coordinate_power(:, l - 1)*relative
         END DO
         irow = 0
         DO iset = 1, basis%nset
            DO ipgf = 1, basis%npgf(iset)
               exponent = basis%zet(ipgf, iset)
               x = exponent*SUM(relative**2)
               in_table = .FALSE.
               IF (ALLOCATED(contracted%short_moments)) THEN
                  in_table = x <= contracted%short_abscissae(UBOUND(contracted%short_abscissae, 1))
               END IF
               IF (in_table) THEN
                  CALL evaluate_short_radial_table(x, contracted%short_abscissae, &
                                                   contracted%short_moments(:, :, ipgf, iset), &
                                                   radial(0:basis%lmax(iset) + 1))
               ELSE
                  CALL radial_potential_short(NORM2(relative), exponent, contracted%attenuation, &
                                              contracted%series(:, ipgf, iset), &
                                              contracted%short_series(:, ipgf, iset), &
                                              radial(0:basis%lmax(iset) + 1), long_radial)
               END IF
               DO l = 0, basis%lmax(iset)
                  ! The rows of contracted%coefficients contain the angular momenta of the set only
                  IF (.NOT. ANY(basis%l(1:basis%nshell(iset), iset) == l)) CYCLE
                  sum_monomials = 0.0_dp
                  sum_derivatives(:) = 0.0_dp
                  DO ico = ncoset(l - 1) + 1, ncoset(l)
                     irow = irow + 1
                     powers(:) = indco(1:3, ico)
                     monomial = coordinate_power(1, powers(1))*coordinate_power(2, powers(2))* &
                                coordinate_power(3, powers(3))
                     sum_monomials = sum_monomials + weights_of_rows(irow, ig)*monomial
                     DO i = 1, 3
                        IF (powers(i) == 0) CYCLE
                        sum_derivatives(i) = sum_derivatives(i) + weights_of_rows(irow, ig)*powers(i)* &
                                             coordinate_power(i, powers(i) - 1)* &
                                             coordinate_power(MOD(i, 3) + 1, powers(MOD(i, 3) + 1))* &
                                             coordinate_power(MOD(i + 1, 3) + 1, powers(MOD(i + 1, 3) + 1))
                     END DO
                  END DO
                  gradients(:, ig) = gradients(:, ig) + radial(l)*sum_derivatives - &
                                     2.0_dp*exponent*radial(l + 1)*sum_monomials*relative
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE weighted_ri_potential_gradients

! **************************************************************************************************
!> \brief Map physical translations to signed mesh slots. A positive identity map retains explicit cells.
!> \param physical Integer image translations in the original integral domain.
!> \param map Mesh representatives, signed slots and number of output blocks.
!> \param mesh Regular reciprocal mesh size.
!> \param qpoints Actual reciprocal coordinates in lattice units.
!> \param fold_few_cells Fold the cells also if the mesh has more points than there are cells.
! **************************************************************************************************
   SUBROUTINE map_cells_under_lattice_translations(physical, map, mesh, qpoints, fold_few_cells)
      INTEGER, INTENT(IN)                                :: physical(:, :)
      TYPE(ri_rs_translation_map_type), INTENT(OUT)      :: map
      INTEGER, INTENT(IN), OPTIONAL                      :: mesh(3)
      REAL(dp), INTENT(IN), OPTIONAL                     :: qpoints(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: fold_few_cells

      INTEGER                                            :: bin, half_shift(3), i, ix, iy, iz, &
                                                            residue(3), wrap(3)
      INTEGER(int_8)                                     :: mesh_size
      LOGICAL                                            :: fold
      REAL(dp)                                           :: scaled(3)

      map%n_stored = SIZE(physical, 2)
      ALLOCATE (map%slot(map%n_stored))
      map%slot(:) = [(i, i=1, map%n_stored)]
      IF (.NOT. PRESENT(mesh) .OR. .NOT. PRESENT(qpoints)) RETURN
      IF (ANY(mesh < 1) .OR. SIZE(qpoints, 2) == 0) RETURN
      mesh_size = PRODUCT(INT(mesh, int_8))
      fold = mesh_size + 1 < map%n_stored
      IF (PRESENT(fold_few_cells)) fold = fold .OR. fold_few_cells
      IF (.NOT. fold) RETURN
      half_shift = MODULO(NINT(2.0_dp*mesh*qpoints(:, 1)), 2)
      DO i = 1, SIZE(qpoints, 2)
         scaled = mesh*qpoints(:, i) - 0.5_dp*half_shift
         IF (ANY(ABS(scaled - ANINT(scaled)) > 128.0_dp*EPSILON(1.0_dp)*MAXVAL(mesh))) RETURN
      END DO
      ALLOCATE (map%cells(3, INT(mesh_size)))
      bin = 0
      DO iz = 0, mesh(3) - 1
         DO iy = 0, mesh(2) - 1
            DO ix = 0, mesh(1) - 1
               bin = bin + 1
               map%cells(:, bin) = [ix, iy, iz]
            END DO
         END DO
      END DO
      DO i = 1, SIZE(physical, 2)
         residue = MODULO(physical(:, i), mesh)
         wrap = (physical(:, i) - residue)/mesh
         bin = 1 + residue(1) + mesh(1)*(residue(2) + mesh(2)*residue(3))
         map%slot(i) = (1 - 2*MODULO(DOT_PRODUCT(half_shift, wrap), 2))*bin
      END DO
      map%half_shift(:) = half_shift
      map%separate_gamma = ANY(half_shift /= 0)
      map%n_stored = INT(mesh_size) + MERGE(1, 0, map%separate_gamma)
   END SUBROUTINE map_cells_under_lattice_translations

! **************************************************************************************************
!> \brief Print one rank-local RI-RS work milestone without synchronizing MPI ranks.
!> Percentages count completed local units; time is the elapsed wall time since the phase began.
!> \param unit_nr ...
!> \param phase ...
!> \param n_done ...
!> \param n_total ...
!> \param next_progress ...
!> \param phase_start ...
! **************************************************************************************************
   SUBROUTINE write_ri_rs_progress(unit_nr, phase, n_done, n_total, next_progress, phase_start)
      INTEGER, INTENT(IN)                                :: unit_nr
      CHARACTER(LEN=*), INTENT(IN)                       :: phase
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_done, n_total
      INTEGER, INTENT(INOUT)                             :: next_progress
      REAL(KIND=dp), INTENT(IN)                          :: phase_start

      REAL(KIND=dp), PARAMETER :: milestones(9) = [0.1_dp, 0.3_dp, 1.0_dp, 3.0_dp, 10.0_dp, 30.0_dp&
         , 60.0_dp, 90.0_dp, 100.0_dp]

      CHARACTER(LEN=100)                                 :: progress_line
      CHARACTER(LEN=20)                                  :: count_text
      CHARACTER(LEN=40)                                  :: phase_text
      CHARACTER(LEN=64)                                  :: progress_format
      CHARACTER(LEN=8)                                   :: time_text
      INTEGER                                            :: count_width, i, n_extra_bytes, &
                                                            previous_progress
      REAL(KIND=dp)                                      :: percent_done, phase_time

      IF (unit_nr <= 0 .OR. n_total <= 0) RETURN
      percent_done = 100.0_dp*REAL(n_done, dp)/REAL(n_total, dp)
      previous_progress = next_progress
      DO WHILE (next_progress <= SIZE(milestones))
         IF (percent_done < milestones(next_progress)) EXIT
         next_progress = next_progress + 1
      END DO
      IF (next_progress == previous_progress) RETURN
      ! UTF-8 characters such as χ, Σ and τ take more bytes than screen columns.
      n_extra_bytes = COUNT([(IACHAR(phase(i:i)) >= 128 .AND. IACHAR(phase(i:i)) < 192, i=1, LEN(phase))])
      CPASSERT(LEN_TRIM(phase) - n_extra_bytes <= 32)
      WRITE (count_text, '(I0)') n_total
      count_width = LEN_TRIM(count_text)
      WRITE (progress_format, '(A,I0,A,I0,A,I0,A)') &
         '(A', 32 + n_extra_bytes, ',1X,I', count_width, ',A,I', count_width, ',1X,F5.1,A)'
      phase_text = phase
      WRITE (progress_line, progress_format) &
         phase_text, n_done, ' / ', n_total, percent_done, ' %'
      phase_time = m_walltime() - phase_start
      WRITE (time_text, '(F8.1)') phase_time
      IF (INDEX(time_text, '*') > 0) WRITE (time_text, '(ES8.1E3)') phase_time
      IF (LEN_TRIM(progress_line) - n_extra_bytes > 56) THEN
         WRITE (unit_nr, '(T2,A)') TRIM(phase)
         WRITE (unit_nr, '(T2,A)') TRIM(ADJUSTL(progress_line(34 + n_extra_bytes:)))
         progress_line = ''
         n_extra_bytes = 0
      END IF
      WRITE (progress_format, '(A,I0,A,I0,A)') '(T2,A,T', 60 + n_extra_bytes, ',A,T', 71 + n_extra_bytes, ',A,A)'
      WRITE (unit_nr, progress_format) TRIM(progress_line), 'Total time:', time_text, ' s'
      FLUSH (unit_nr)

   END SUBROUTINE write_ri_rs_progress

END MODULE ri_rs_kp_compute_d_lP_numeric
