!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Set-up of RI-RS with k-points: support radii of the AO and RI functions, the RI-RS grid
!>        {r_l}, the distribution of the q points over the ranks and the RI-RS coefficients Z_lP(q).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_setup
   USE auto_ri_types,                   ONLY: auto_ri_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE input_constants,                 ONLY: rskp_backend_gemm
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_grid_shape,&
                                              kpoint_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env
   USE qs_upf_inverse_hfx,              ONLY: qs_upf_ri_rs_kp
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_scf_type
   USE ri_rs_ao_on_grid,                ONLY: compute_ao_and_ri_support_radii
   USE ri_rs_grid_setup,                ONLY: setup_ri_rs_grid
   USE ri_rs_kp_compute_Z_lP,           ONLY: compute_Z_lP_q
   USE ri_rs_kp_types,                  ONLY: ri_rs_kp_type
   USE ri_rs_types,                     ONLY: ri_rs_env
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_setup'

   PUBLIC :: cells_of_k_mesh, eps_kpoint, full_k_mesh_of_scf, index_of_cell_of_k_mesh, &
             local_index_of_q_points_of_rank, indices_of_minus_q, ri_rs_kp_create

   ! Tolerance for a sum of fractional k-point coordinates to be a reciprocal lattice vector.
   REAL(KIND=dp), PARAMETER :: eps_kpoint = 1.0E-8_dp
   ! A shift of the k mesh further away from a multiple of 1/(2N) was written with too few digits
   REAL(KIND=dp), PARAMETER :: eps_rounded_shift = 1.0E-15_dp

CONTAINS

! **************************************************************************************************
!> \brief Creates the RI-RS k-point data: references to the data of the caller, the first and last
!>        AO and RI function of each atom, the cells R of the k mesh, the support radii, the RI-RS
!>        grid {r_l}, partner -q and local slot of every q point and the RI-RS coefficients Z_lP(q)
!>        of the q points owned by this rank.
!> \param ri_rs_kp RI-RS k-point data, allocated here
!> \param ri_rs RI-RS settings with ranks, output unit, atoms, cell, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param kpoints k mesh
!> \param nkp number of k points
!> \param auto_ri AUTO_RI basis
!> \param ao_image_cells cells R of the AO images ϕ_μ(r - R) on the RI-RS grid, (1:3, image)
!> \param ri_matrix_struct layout of the matrices in the RI basis
!> \param eps_filter filter threshold of the AOs
!> \param regularization_RI regularization of the RI metric
!> \param derivatives keep the intermediates of the derivatives with respect to Z_lP, M and V
!> \param qpoints mesh of the momentum transfers q = k - k' with the size of the k mesh; default:
!>        the k mesh
!> \param q_near_gamma further q points of χ, W and V in units of the reciprocal lattice vectors,
!>        with every q also -q; they follow the nkp mesh points in ri_rs_kp%qpoints
!> \param q_only_coulomb further q points of V alone, with every q also -q; they come last
!> \param hfx_env SCF environment for the USPP/PAW exchange fit
! **************************************************************************************************
   SUBROUTINE ri_rs_kp_create(ri_rs_kp, ri_rs, kpoints, nkp, auto_ri, ao_image_cells, &
                              ri_matrix_struct, eps_filter, regularization_RI, derivatives, &
                              qpoints, q_near_gamma, q_only_coulomb, hfx_env)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, INTENT(IN)                                :: nkp
      TYPE(auto_ri_type), INTENT(INOUT), TARGET          :: auto_ri
      INTEGER, INTENT(IN)                                :: ao_image_cells(:, :)
      TYPE(cp_fm_struct_type), POINTER                   :: ri_matrix_struct
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter, regularization_RI
      LOGICAL, INTENT(IN)                                :: derivatives
      TYPE(kpoint_type), OPTIONAL, POINTER               :: qpoints
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: q_near_gamma(:, :), q_only_coulomb(:, :)
      TYPE(qs_environment_type), OPTIONAL, POINTER       :: hfx_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'ri_rs_kp_create'

      COMPLEX(dp), ALLOCATABLE                           :: correction(:, :, :)
      INTEGER                                            :: first, handle, i_group, iatom, ikind, &
                                                            ikp, last, last_q_of_group(0:3), n_atom
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL timeset(routineN, handle)

      CPASSERT(.NOT. ASSOCIATED(ri_rs_kp))
      ALLOCATE (ri_rs_kp)
      ri_rs_kp%ri_rs => ri_rs
      ri_rs_kp%kpoints => kpoints
      ! The q mesh is a separate object only if its points differ from those of the k mesh
      ri_rs_kp%qpoints => kpoints
      IF (PRESENT(qpoints)) THEN
         CPASSERT(ALL(qpoints%nkp_grid == kpoints%nkp_grid))
         IF (ANY(ABS(qpoints%xkp(:, :nkp) - kpoints%xkp(:, :nkp)) > eps_kpoint)) THEN
            ri_rs_kp%qpoints => qpoints
         END IF
      END IF
      ri_rs_kp%nkp = nkp
      ri_rs_kp%n_q = nkp
      IF (PRESENT(q_near_gamma)) ri_rs_kp%n_q = nkp + SIZE(q_near_gamma, 2)
      ri_rs_kp%n_q_chi_W = ri_rs_kp%n_q
      IF (PRESENT(q_only_coulomb)) ri_rs_kp%n_q = ri_rs_kp%n_q + SIZE(q_only_coulomb, 2)
      IF (ri_rs_kp%n_q > nkp) THEN
         CPASSERT(.NOT. PRESENT(qpoints))
         NULLIFY (ri_rs_kp%qpoints)
         CALL kpoint_create(ri_rs_kp%qpoints)
         ri_rs_kp%owns_qpoints = .TRUE.
         ! transforms R -> q with GEMM, as the points lie off the q mesh
         ri_rs_kp%qpoints%rskp_transform = rskp_backend_gemm
         ri_rs_kp%qpoints%nkp_grid(:) = kpoints%nkp_grid
         ri_rs_kp%qpoints%nkp = nkp
         ALLOCATE (ri_rs_kp%qpoints%xkp(3, ri_rs_kp%n_q))
         ri_rs_kp%qpoints%xkp(:, :nkp) = kpoints%xkp(:, :nkp)
         IF (PRESENT(q_near_gamma)) ri_rs_kp%qpoints%xkp(:, nkp + 1:ri_rs_kp%n_q_chi_W) = &
            q_near_gamma
         IF (PRESENT(q_only_coulomb)) ri_rs_kp%qpoints%xkp(:, ri_rs_kp%n_q_chi_W + 1:) = &
            q_only_coulomb
      END IF
      ri_rs_kp%auto_ri => auto_ri
      ri_rs_kp%ri_matrix_struct => ri_matrix_struct
      ri_rs_kp%eps_filter = eps_filter
      ri_rs_kp%regularization_RI = regularization_RI
      ri_rs_kp%keep_derivative_intermediates = derivatives
      ALLOCATE (ri_rs_kp%ao_image_cells, SOURCE=ao_image_cells)

      ! AUTO_RI: the RI functions of an atom are the optimized contractions
      n_atom = ri_rs%n_atom
      ALLOCATE (ri_rs_kp%i_ao_start_from_atom(n_atom), ri_rs_kp%i_ao_end_from_atom(n_atom))
      ALLOCATE (ri_rs_kp%i_RI_start_from_atom(n_atom), ri_rs_kp%i_RI_end_from_atom(n_atom))
      ri_rs_kp%n_ao = 0
      ri_rs_kp%n_RI = 0
      DO iatom = 1, n_atom
         ri_rs_kp%i_ao_start_from_atom(iatom) = ri_rs_kp%n_ao + 1
         ri_rs_kp%n_ao = ri_rs_kp%n_ao + ri_rs%sizes_AO(iatom)
         ri_rs_kp%i_ao_end_from_atom(iatom) = ri_rs_kp%n_ao
         ri_rs_kp%i_RI_start_from_atom(iatom) = ri_rs_kp%n_RI + 1
         IF (auto_ri%enabled) THEN
            ri_rs_kp%n_RI = ri_rs_kp%n_RI + auto_ri%sizes_opt_RI(iatom)
         ELSE
            ikind = ri_rs%particle_set(iatom)%atomic_kind%kind_number
            ri_rs_kp%n_RI = ri_rs_kp%n_RI + ri_rs%basis_set_RI(ikind)%gto_basis_set%nsgf
         END IF
         ri_rs_kp%i_RI_end_from_atom(iatom) = ri_rs_kp%n_RI
      END DO

      ALLOCATE (ri_rs_kp%cells_R_of_k_mesh, SOURCE=cells_of_k_mesh(kpoints%nkp_grid))

      ! Index of q = 0 in the q mesh; 0 if it is not a mesh point (even shifted q meshes)
      ri_rs_kp%iq_zero = 0
      DO ikp = 1, nkp
         IF (ALL(ABS(ri_rs_kp%qpoints%xkp(:, ikp)) < eps_kpoint)) ri_rs_kp%iq_zero = ikp
      END DO

      CALL compute_ao_and_ri_support_radii(ri_rs, ri_rs%basis_set_AO, ri_rs%basis_set_RI, &
                                           ri_rs%ao_radius_factor*eps_filter, ri_rs%unit_nr)
      CALL setup_ri_rs_grid(ri_rs)
      ALLOCATE (ri_rs_kp%index_of_minus_q(ri_rs_kp%n_q))
      ! the partner -q is in the same group: mesh, q_near_gamma or q_only_coulomb
      last_q_of_group(0:3) = [0, nkp, ri_rs_kp%n_q_chi_W, ri_rs_kp%n_q]
      DO i_group = 1, 3
         first = last_q_of_group(i_group - 1) + 1
         last = last_q_of_group(i_group)
         CALL indices_of_minus_q(ri_rs_kp%qpoints%xkp(:, first:last), &
                                 ri_rs_kp%index_of_minus_q(first:last))
         ri_rs_kp%index_of_minus_q(first:last) = ri_rs_kp%index_of_minus_q(first:last) + first - 1
      END DO
      CALL local_index_of_q_points_of_rank(ri_rs_kp%index_of_minus_q, ri_rs%para_env%num_pe, &
                                           ri_rs_kp%local_index_of_q)
      IF (ri_rs%use_upf_augmentation) THEN
         CPASSERT(PRESENT(hfx_env))
         CALL get_qs_env(hfx_env, qs_kind_set=kinds, dft_control=control)
         CALL get_ks_env(hfx_env%ks_env, upf_inverse=state)
         CALL qs_upf_ri_rs_kp(state, kinds, ri_rs_kp, control%qs_control%eps_ppnl, correction)
      END IF
      CALL compute_Z_lP_q(ri_rs_kp, ri_rs%grid_points, ri_rs_kp%local_index_of_q, &
                          Z_lP_q=ri_rs_kp%Z_lP_q, Z_lP_zero=ri_rs_kp%Z_lP_zero, correction=correction)

      CALL timestop(handle)

   END SUBROUTINE ri_rs_kp_create

! **************************************************************************************************
!> \brief Find -q in the same mesh for every q; q is its own partner where -q ≡ q.
!> \param xkp q points in fractional coordinates
!> \param index_of_minus_q index of -q for every q
! **************************************************************************************************
   SUBROUTINE indices_of_minus_q(xkp, index_of_minus_q)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(OUT)                               :: index_of_minus_q(:)

      INTEGER                                            :: ikp, jkp
      REAL(KIND=dp)                                      :: q_sum(3)

      index_of_minus_q(:) = 0
      DO ikp = 1, SIZE(xkp, 2)
         DO jkp = 1, SIZE(xkp, 2)
            q_sum(:) = xkp(:, ikp) + xkp(:, jkp)
            IF (ALL(ABS(q_sum - ANINT(q_sum)) < eps_kpoint)) THEN
               index_of_minus_q(ikp) = jkp
               EXIT
            END IF
         END DO
         CPASSERT(index_of_minus_q(ikp) > 0)
      END DO
   END SUBROUTINE indices_of_minus_q

! **************************************************************************************************
!> \brief Number representative q points in native order within each cyclic owner.
!> \param index_of_minus_q ...
!> \param n_rank ...
!> \param local_index_of_q local slot for each q, with zero for its omitted partner
! **************************************************************************************************
   SUBROUTINE local_index_of_q_points_of_rank(index_of_minus_q, n_rank, local_index_of_q)
      INTEGER, INTENT(IN)                                :: index_of_minus_q(:), n_rank
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: local_index_of_q(:)

      INTEGER                                            :: iq, owner, counts(0:n_rank - 1)

      ALLOCATE (local_index_of_q(SIZE(index_of_minus_q)), SOURCE=0)
      counts(:) = 0
      DO iq = 1, SIZE(index_of_minus_q)
         IF (index_of_minus_q(iq) < iq) CYCLE
         owner = MODULO(iq, n_rank)
         counts(owner) = counts(owner) + 1
         local_index_of_q(iq) = counts(owner)
      END DO
   END SUBROUTINE local_index_of_q_points_of_rank

! **************************************************************************************************
!> \brief The full N1 x N2 x N3 k mesh of the SCF mesh, also when the SCF uses fewer k points
!>        (time-reversal symmetry), with the shift of the SCF mesh (MacDonald shifts on odd grids,
!>        half a mesh step on even Γ-centred grids) and every k point with weight 1/N_k. With
!>        gamma_centred, the Γ-centred mesh of the same size, q_i = (n_i - 1)/N_i folded into
!>        (-1/2, 1/2], n_i = 1, ..., N_i: the k mesh of GW and the mesh of q = k - k'.
!> \param kpoints_scf k points of the SCF
!> \param kpoints full k mesh, created here
!> \param gamma_centred create the Γ-centred mesh without the shift of the SCF mesh
! **************************************************************************************************
   SUBROUTINE full_k_mesh_of_scf(kpoints_scf, kpoints, gamma_centred)
      TYPE(kpoint_type), POINTER                         :: kpoints_scf, kpoints
      LOGICAL, INTENT(IN), OPTIONAL                      :: gamma_centred

      CHARACTER(LEN=2*default_string_length)             :: mesh_and_shift
      INTEGER                                            :: i_dim, ikp, ix, iy, iz
      INTEGER, DIMENSION(3)                              :: n_mesh, shift_in_half_steps
      LOGICAL                                            :: no_shift
      REAL(KIND=dp), DIMENSION(3)                        :: half_steps

      no_shift = .FALSE.
      IF (PRESENT(gamma_centred)) no_shift = gamma_centred
      NULLIFY (kpoints)
      CALL kpoint_create(kpoints)
      n_mesh(:) = kpoint_grid_shape(kpoints_scf)
      kpoints%kp_scheme = "GENERAL"
      kpoints%nkp_grid(:) = n_mesh
      kpoints%nkp = PRODUCT(n_mesh)
      kpoints%rskp_transform = kpoints_scf%rskp_transform
      kpoints%kp_shift(:) = kpoints_scf%kp_shift
      IF (no_shift) kpoints%kp_shift(:) = 0.0_dp
      DO i_dim = 1, 3
         IF ((kpoints_scf%gamma_centered .OR. no_shift) .AND. MODULO(n_mesh(i_dim), 2) == 0) THEN
            kpoints%kp_shift(i_dim) = kpoints%kp_shift(i_dim) + 0.5_dp/REAL(n_mesh(i_dim), dp)
         END IF
      END DO
      ! The mesh holds -k for every k only if the shift is a multiple of half a mesh step
      half_steps(:) = REAL(2*n_mesh, dp)*kpoints%kp_shift
      shift_in_half_steps(:) = NINT(half_steps)
      WRITE (mesh_and_shift, "(3(1X,I0),A,3(1X,F19.16))") n_mesh, " with the shift", &
         kpoints%kp_shift
      IF (ANY(ABS(half_steps - shift_in_half_steps) > eps_kpoint)) THEN
         CALL cp_abort(__LOCATION__, "RI-RS needs -k for every k-point k of the mesh"// &
                       TRIM(mesh_and_shift)//". For N k-points in a direction, the shift "// &
                       "must be a multiple of 1/(2N). Write it with at least 16 digits, "// &
                       "for example 0.0833333333333333 instead of 0.0833 for 1/12. "// &
                       "For a mesh with the Gamma point, use GAMMA_CENTERED instead of a shift.")
      ELSE IF (ANY(ABS(half_steps - shift_in_half_steps) > eps_rounded_shift*2*n_mesh)) THEN
         CALL cp_warn(__LOCATION__, "The k-point mesh"//TRIM(mesh_and_shift)// &
                      " has a rounded shift: a mesh with the Gamma point misses it "// &
                      "slightly. RI-RS uses the nearest multiple of 1/(2N) for N k-points "// &
                      "in a direction. For a mesh with the Gamma point, better use "// &
                      "GAMMA_CENTERED instead of a shift.")
      END IF
      ALLOCATE (kpoints%xkp(3, kpoints%nkp), kpoints%wkp(kpoints%nkp))
      ! The numerator is an integer: adding the rounded shift itself (0.08333333333333 for 1/12)
      ! would give 1E-15 instead of q = 0, where the Coulomb matrix V(q) ~ 1/q² is singular
      ikp = 0
      DO ix = 1, n_mesh(1)
         DO iy = 1, n_mesh(2)
            DO iz = 1, n_mesh(3)
               ikp = ikp + 1
               kpoints%xkp(:, ikp) = REAL(2*[ix, iy, iz] - n_mesh - 1 + shift_in_half_steps, dp)/ &
                                     REAL(2*n_mesh, dp)
            END DO
         END DO
      END DO
      kpoints%wkp(:) = 1.0_dp/REAL(kpoints%nkp, dp)

   END SUBROUTINE full_k_mesh_of_scf

! **************************************************************************************************
!> \brief The cells R = (i1, i2, i3) with -N_i/2 <= i_i < -N_i/2 + N_i of the N1 x N2 x N3 k mesh,
!>        the cells of the lattice transforms between the k mesh and real space
!> \param nkp_grid N1, N2, N3
!> \return cells, indexed (1:3, cell), i3 fastest
! **************************************************************************************************
   PURE FUNCTION cells_of_k_mesh(nkp_grid) RESULT(cells)
      INTEGER, INTENT(IN)                                :: nkp_grid(3)
      INTEGER, ALLOCATABLE                               :: cells(:, :)

      INTEGER                                            :: i1, i2, i3, i_cell, lower(3)

      lower(:) = -nkp_grid/2
      ALLOCATE (cells(3, PRODUCT(nkp_grid)))
      i_cell = 0
      DO i1 = lower(1), lower(1) + nkp_grid(1) - 1
         DO i2 = lower(2), lower(2) + nkp_grid(2) - 1
            DO i3 = lower(3), lower(3) + nkp_grid(3) - 1
               i_cell = i_cell + 1
               cells(:, i_cell) = [i1, i2, i3]
            END DO
         END DO
      END DO

   END FUNCTION cells_of_k_mesh

! **************************************************************************************************
!> \brief Index in cells_of_k_mesh of the cell that is equivalent to a given one in the supercell of
!>        the N1 x N2 x N3 k mesh, R mod N
!> \param cell cell R
!> \param nkp_grid N1, N2, N3
!> \return ...
! **************************************************************************************************
   PURE INTEGER FUNCTION index_of_cell_of_k_mesh(cell, nkp_grid)
      INTEGER, INTENT(IN)                                :: cell(3), nkp_grid(3)

      INTEGER                                            :: from_first(3)

      from_first(:) = MODULO(cell + nkp_grid/2, nkp_grid)
      index_of_cell_of_k_mesh = 1 + from_first(3) + nkp_grid(3)* &
                                (from_first(2) + nkp_grid(2)*from_first(1))

   END FUNCTION index_of_cell_of_k_mesh

END MODULE ri_rs_kp_setup
